#!/usr/bin/env python3
"""
Module 17: Regression Modeling Strategy, Splines & Missing Data
Reads frozen DGP CSVs:
  - ../../shared/dgp/mod17_rms_missing.csv
  - ../../shared/dgp/mod17_missing.csv
and writes outputs/out_py.json using zero-dependency Python stdlib.
"""

import csv
import json
import math
import random
from pathlib import Path

MOD_DIR = Path(__file__).resolve().parent.parent
CSV_COMPLETE = MOD_DIR.parent.parent / "shared" / "dgp" / "mod17_rms_missing.csv"
CSV_MISSING = MOD_DIR.parent.parent / "shared" / "dgp" / "mod17_missing.csv"
OUT_PATH = MOD_DIR / "outputs" / "out_py.json"


def expit(x: float) -> float:
    if x >= 0.0:
        z = math.exp(-x)
        return 1.0 / (1.0 + z)
    z = math.exp(x)
    return z / (1.0 + z)


def quantile_type7(vals: list[float], p: float) -> float:
    """Matches R quantile(..., type = 7) linear interpolation."""
    xs = sorted(vals)
    n = len(xs)
    h = (n - 1) * p
    lo = int(math.floor(h))
    hi = int(math.ceil(h))
    if lo == hi:
        return xs[lo]
    return xs[lo] + (h - lo) * (xs[hi] - xs[lo])


def pos_cube(u: float) -> float:
    return (u ** 3) if u > 0.0 else 0.0


def rcs4_basis(x: float, knots: list[float]) -> tuple[float, float, float]:
    """Harrell 4-knot Restricted Cubic Spline basis (norm = 2 scaling)."""
    t1, t2, t3, t4 = knots
    scale = (t4 - t1) ** 2
    s1 = x
    s2 = (
        pos_cube(x - t1)
        - pos_cube(x - t3) * (t4 - t1) / (t4 - t3)
        + pos_cube(x - t4) * (t3 - t1) / (t4 - t3)
    ) / scale
    s3 = (
        pos_cube(x - t2)
        - pos_cube(x - t3) * (t4 - t2) / (t4 - t3)
        + pos_cube(x - t4) * (t3 - t2) / (t4 - t3)
    ) / scale
    return s1, s2, s3


def solve_linear_system(a: list[list[float]], b: list[float]) -> list[float]:
    m = len(b)
    aug = [row[:] + [b[i]] for i, row in enumerate(a)]
    for col in range(m):
        pivot = max(range(col, m), key=lambda r: abs(aug[r][col]))
        aug[col], aug[pivot] = aug[pivot], aug[col]
        diag = aug[col][col]
        for j in range(col, m + 1):
            aug[col][j] /= diag
        for r in range(m):
            if r != col:
                factor = aug[r][col]
                for j in range(col, m + 1):
                    aug[r][j] -= factor * aug[col][j]
    return [aug[i][m] for i in range(m)]


def invert_matrix(a: list[list[float]]) -> list[list[float]]:
    m = len(a)
    inv_cols = []
    for j in range(m):
        e = [1.0 if i == j else 0.0 for i in range(m)]
        inv_cols.append(solve_linear_system(a, e))
    return [[inv_cols[j][i] for j in range(m)] for i in range(m)]


def cholesky(a: list[list[float]]) -> list[list[float]]:
    """Lower-triangular Cholesky decomposition L such that L L^T = A."""
    n = len(a)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                L[i][j] = math.sqrt(max(1e-15, a[i][i] - s))
            else:
                L[i][j] = (a[i][j] - s) / L[j][j]
    return L


def fit_ols(X: list[list[float]], y: list[float]) -> dict:
    n = len(y)
    p = len(X[0])
    xtx = [[0.0] * p for _ in range(p)]
    xty = [0.0] * p
    for row, yi in zip(X, y):
        for j in range(p):
            rj = row[j]
            xty[j] += rj * yi
            for k in range(j, p):
                xtx[j][k] += rj * row[k]
    for j in range(p):
        for k in range(j):
            xtx[j][k] = xtx[k][j]
    beta = solve_linear_system(xtx, xty)
    xtx_inv = invert_matrix(xtx)
    rss = 0.0
    for row, yi in zip(X, y):
        pred = sum(b * v for b, v in zip(beta, row))
        rss += (yi - pred) ** 2
    df = n - p
    sigma2 = rss / df
    return {
        "beta": beta,
        "xtx_inv": xtx_inv,
        "rss": rss,
        "df": df,
        "sigma2": sigma2,
    }


def fit_logistic(X: list[list[float]], y: list[int], max_iter: int = 35, tol: float = 1e-10) -> dict:
    """Exact Newton-Raphson / IRLS logistic regression."""
    n = len(y)
    p = len(X[0])
    beta = [0.0] * p
    y_mean = sum(y) / n
    beta[0] = math.log(max(1e-6, min(1.0 - 1e-6, y_mean)) / (1.0 - max(1e-6, min(1.0 - 1e-6, y_mean))))

    for _ in range(max_iter):
        grad = [0.0] * p
        hess = [[0.0] * p for _ in range(p)]
        for row, yi in zip(X, y):
            eta = sum(b * v for b, v in zip(beta, row))
            pi = expit(eta)
            w = max(1e-12, pi * (1.0 - pi))
            diff = yi - pi
            for j in range(p):
                rj = row[j]
                grad[j] += rj * diff
                for k in range(j, p):
                    hess[j][k] += w * rj * row[k]
        for j in range(p):
            for k in range(j):
                hess[j][k] = hess[k][j]
        step = solve_linear_system(hess, grad)
        beta = [b + s for b, s in zip(beta, step)]
        if max(abs(s) for s in step) < tol:
            break

    # Final evaluation
    ll = 0.0
    probs = []
    etas = []
    hess = [[0.0] * p for _ in range(p)]
    for row, yi in zip(X, y):
        eta = sum(b * v for b, v in zip(beta, row))
        pi = expit(eta)
        probs.append(pi)
        etas.append(eta)
        p_clip = max(1e-15, min(1.0 - 1e-15, pi))
        ll += yi * math.log(p_clip) + (1 - yi) * math.log(1.0 - p_clip)
        w = max(1e-12, pi * (1.0 - pi))
        for j in range(p):
            rj = row[j]
            for k in range(j, p):
                hess[j][k] += w * rj * row[k]
    for j in range(p):
        for k in range(j):
            hess[j][k] = hess[k][j]
    vcov = invert_matrix(hess)
    se = [math.sqrt(max(0.0, vcov[j][j])) for j in range(p)]
    aic = -2.0 * ll + 2.0 * p
    brier = sum((yi - pi) ** 2 for yi, pi in zip(y, probs)) / n
    return {
        "beta": beta,
        "se": se,
        "vcov": vcov,
        "ll": ll,
        "aic": aic,
        "brier": brier,
        "probs": probs,
        "etas": etas,
        "p": p,
    }


def c_index(y: list[int], scores: list[float]) -> float:
    """Exact AUROC / Harrell C-index via rank-sum (Mann-Whitney U)."""
    pairs = sorted(zip(scores, y), key=lambda t: t[0])
    n = len(pairs)
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and pairs[j + 1][0] == pairs[i][0]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg_rank
        i = j + 1
    n1 = sum(y)
    n0 = n - n1
    rank_sum_1 = sum(r for r, (_, yi) in zip(ranks, pairs) if yi == 1)
    return (rank_sum_1 - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def rubin_combine(q_list: list[float], u_list: list[float], df_com: float) -> dict:
    """Exact Rubin's Rules + Barnard-Rubin df + FMI."""
    m = len(q_list)
    q_bar = sum(q_list) / m
    W = sum(u_list) / m
    B = sum((q - q_bar) ** 2 for q in q_list) / (m - 1)
    T = W + (1.0 + 1.0 / m) * B
    se = math.sqrt(T)
    r = ((1.0 + 1.0 / m) * B) / W if W > 0 else 0.0
    lam = ((1.0 + 1.0 / m) * B) / T if T > 0 else 0.0
    nu_old = (m - 1) * ((1.0 + 1.0 / r) ** 2) if r > 1e-12 else 1e9
    nu_obs = ((df_com + 1.0) / (df_com + 3.0)) * df_com * (1.0 - lam)
    nu_br = 1.0 / (1.0 / nu_old + 1.0 / nu_obs)
    fmi = (r + 2.0 / (nu_br + 3.0)) / (r + 1.0)
    return {
        "q_bar": q_bar,
        "W": W,
        "B": B,
        "T": T,
        "se": se,
        "r": r,
        "nu_br": nu_br,
        "fmi": fmi,
    }


def load_complete() -> list[dict]:
    rows = []
    with CSV_COMPLETE.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({
                "patient_id": int(r["patient_id"]),
                "age": float(r["age"]),
                "bmi": float(r["bmi"]),
                "potassium": float(r["potassium"]),
                "sbp": float(r["sbp"]),
                "egfr": float(r["egfr"]),
                "crp": float(r["crp"]),
                "log_crp": float(r["log_crp"]),
                "diabetes": int(r["diabetes"]),
                "treatment": int(r["treatment"]),
                "Y": int(r["Y"]),
            })
    return rows


def load_missing() -> list[dict]:
    rows = []
    with CSV_MISSING.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({
                "patient_id": int(r["patient_id"]),
                "age": float(r["age"]),
                "bmi": float(r["bmi"]),
                "potassium": float(r["potassium"]),
                "sbp": float(r["sbp"]),
                "egfr": float(r["egfr"]),
                "log_crp": float(r["log_crp"]),
                "diabetes": int(r["diabetes"]),
                "treatment": int(r["treatment"]),
                "Y": int(r["Y"]),
                "egfr_mcar": None if r["egfr_mcar"] == "" else float(r["egfr_mcar"]),
                "egfr_mar": None if r["egfr_mar"] == "" else float(r["egfr_mar"]),
                "egfr_mnar": None if r["egfr_mnar"] == "" else float(r["egfr_mnar"]),
                "miss_mcar": int(r["miss_mcar"]),
                "miss_mar": int(r["miss_mar"]),
                "miss_mnar": int(r["miss_mnar"]),
            })
    return rows


def build_design_rcs(rows: list[dict], knots: list[float], egfr_vals: list[float] | None = None) -> list[list[float]]:
    X = []
    for idx, r in enumerate(rows):
        s1, s2, s3 = rcs4_basis(r["potassium"], knots)
        eg = r["egfr"] if egfr_vals is None else egfr_vals[idx]
        X.append([
            1.0,
            s1,
            s2,
            s3,
            eg / 10.0,
            r["age"],
            r["bmi"],
            r["sbp"],
            r["log_crp"],
            float(r["diabetes"]),
            float(r["treatment"]),
        ])
    return X


def run_mi_normal(
    rows: list[dict],
    col: str,
    knots: list[float],
    m: int = 50,
    seed: int = 2026,
    delta_shift: float = 0.0,
) -> dict:
    """Proper Bayesian Normal Linear Regression Multiple Imputation + Rubin's Rules."""
    rng = random.Random(seed)
    n = len(rows)
    y_vec = [r["Y"] for r in rows]

    # Build congenial imputation design matrix Z (includes Y and RCS(potassium))
    Z_all = []
    obs_idx = []
    mis_idx = []
    x_obs = []
    for i, r in enumerate(rows):
        s1, s2, s3 = rcs4_basis(r["potassium"], knots)
        Z_all.append([
            1.0,
            r["age"],
            r["bmi"],
            s1,
            s2,
            s3,
            r["sbp"],
            r["log_crp"],
            float(r["diabetes"]),
            float(r["treatment"]),
            float(r["Y"]),
        ])
        if r[col] is None:
            mis_idx.append(i)
        else:
            obs_idx.append(i)
            x_obs.append(r[col])

    Z_obs = [Z_all[i] for i in obs_idx]
    ols = fit_ols(Z_obs, x_obs)
    theta_hat = ols["beta"]
    L = cholesky(ols["xtx_inv"])
    rss = ols["rss"]
    df_imp = ols["df"]
    p_z = len(theta_hat)

    mean_q, mean_u = [], []
    beta_q, beta_u = [], []

    for _ in range(m):
        # Draw chi-square(df_imp) via Gamma(df_imp/2, 2)
        g = rng.gammavariate(df_imp / 2.0, 2.0)
        sigma2_star = rss / g
        sigma_star = math.sqrt(sigma2_star)

        z_draw = [rng.gauss(0.0, 1.0) for _ in range(p_z)]
        theta_star = [
            theta_hat[j] + sigma_star * sum(L[j][k] * z_draw[k] for k in range(j + 1))
            for j in range(p_z)
        ]

        egfr_comp = [0.0] * n
        for i in obs_idx:
            egfr_comp[i] = rows[i][col]
        for i in mis_idx:
            mu_i = sum(t * v for t, v in zip(theta_star, Z_all[i]))
            egfr_comp[i] = mu_i + sigma_star * rng.gauss(0.0, 1.0) + delta_shift

        # Estimand 1: Mean eGFR
        mu_d = sum(egfr_comp) / n
        var_d = sum((v - mu_d) ** 2 for v in egfr_comp) / (n - 1)
        mean_q.append(mu_d)
        mean_u.append(var_d / n)

        # Estimand 2: Adjusted log-OR per 10-unit eGFR in 4-knot RCS logistic model
        X_d = build_design_rcs(rows, knots, egfr_comp)
        fit_d = fit_logistic(X_d, y_vec)
        beta_q.append(fit_d["beta"][4])
        beta_u.append(fit_d["se"][4] ** 2)

    res_mean = rubin_combine(mean_q, mean_u, df_com=n - 1)
    res_beta = rubin_combine(beta_q, beta_u, df_com=n - 11)
    return {"mean": res_mean, "beta_egfr10": res_beta}


def main() -> None:
    rows = load_complete()
    mrows = load_missing()
    n = len(rows)
    y = [r["Y"] for r in rows]
    events = sum(y)

    # 1. Harrell 4-knot RCS knots for potassium (5th, 35th, 65th, 95th)
    k_vals = [r["potassium"] for r in rows]
    knots = [quantile_type7(k_vals, q) for q in (0.05, 0.35, 0.65, 0.95)]

    # Build 3 models: Dichotomized (K > 5.0), Linear K, 4-Knot RCS K
    X_dich = [
        [1.0, 1.0 if r["potassium"] > 5.0 else 0.0, r["egfr"] / 10.0, r["age"], r["bmi"], r["sbp"], r["log_crp"], float(r["diabetes"]), float(r["treatment"])]
        for r in rows
    ]
    X_lin = [
        [1.0, r["potassium"], r["egfr"] / 10.0, r["age"], r["bmi"], r["sbp"], r["log_crp"], float(r["diabetes"]), float(r["treatment"])]
        for r in rows
    ]
    X_rcs = build_design_rcs(rows, knots)

    fit_dich = fit_logistic(X_dich, y)
    fit_lin = fit_logistic(X_lin, y)
    fit_rcs = fit_logistic(X_rcs, y)

    c_dich = c_index(y, fit_dich["probs"])
    c_lin = c_index(y, fit_lin["probs"])
    c_rcs = c_index(y, fit_rcs["probs"])

    # Nonlinearity chunk LRT (RCS vs Linear, df = 2)
    lrt_nonlin = 2.0 * (fit_rcs["ll"] - fit_lin["ll"])
    p_nonlin = math.exp(-0.5 * lrt_nonlin)  # exact survival function of chi-square(df=2)

    # Predicted 30-day mortality at reference patient (mean covariates, diabetes=0, treatment=0)
    ref_egfr10 = sum(r["egfr"] for r in rows) / n / 10.0
    ref_age = sum(r["age"] for r in rows) / n
    ref_bmi = sum(r["bmi"] for r in rows) / n
    ref_sbp = sum(r["sbp"] for r in rows) / n
    ref_lcrp = sum(r["log_crp"] for r in rows) / n

    def pred_rcs_at_k(k_val: float) -> float:
        s1, s2, s3 = rcs4_basis(k_val, knots)
        x_row = [1.0, s1, s2, s3, ref_egfr10, ref_age, ref_bmi, ref_sbp, ref_lcrp, 0.0, 0.0]
        return expit(sum(b * v for b, v in zip(fit_rcs["beta"], x_row)))

    def pred_lin_at_k(k_val: float) -> float:
        x_row = [1.0, k_val, ref_egfr10, ref_age, ref_bmi, ref_sbp, ref_lcrp, 0.0, 0.0]
        return expit(sum(b * v for b, v in zip(fit_lin["beta"], x_row)))

    def pred_dich_at_k(k_val: float) -> float:
        x_row = [1.0, 1.0 if k_val > 5.0 else 0.0, ref_egfr10, ref_age, ref_bmi, ref_sbp, ref_lcrp, 0.0, 0.0]
        return expit(sum(b * v for b, v in zip(fit_dich["beta"], x_row)))

    # 2. Optimism-corrected Bootstrap Internal Validation (B = 200)
    rng_boot = random.Random(2026)
    B_boot = 200
    opt_c_list = []
    opt_brier_list = []
    cal_slope_list = []

    for _ in range(B_boot):
        idx = [rng_boot.randrange(n) for _ in range(n)]
        Xb = [X_rcs[i] for i in idx]
        yb = [y[i] for i in idx]
        fb = fit_logistic(Xb, yb)
        c_boot = c_index(yb, fb["probs"])
        brier_boot = fb["brier"]

        # Evaluate bootstrap model on original dataset
        etas_orig = [sum(b * v for b, v in zip(fb["beta"], row)) for row in X_rcs]
        probs_orig = [expit(e) for e in etas_orig]
        c_orig = c_index(y, probs_orig)
        brier_orig = sum((yi - pi) ** 2 for yi, pi in zip(y, probs_orig)) / n

        # Calibration slope on original dataset: logit(Y) = a + slope * eta_orig
        X_cal = [[1.0, e] for e in etas_orig]
        f_cal = fit_logistic(X_cal, y)

        opt_c_list.append(c_boot - c_orig)
        opt_brier_list.append(brier_orig - brier_boot)
        cal_slope_list.append(f_cal["beta"][1])

    opt_c = sum(opt_c_list) / B_boot
    opt_brier = sum(opt_brier_list) / B_boot
    c_rcs_corrected = c_rcs - opt_c
    brier_rcs_corrected = fit_rcs["brier"] + opt_brier
    cal_slope_shrinkage = sum(cal_slope_list) / B_boot

    # 3. Missing Data Comparisons (Oracle vs Complete Case vs Single Mean Imputation vs MI m=10)
    oracle_mean_egfr = sum(r["egfr"] for r in mrows) / n
    oracle_se_mean_egfr = math.sqrt(
        sum((r["egfr"] - oracle_mean_egfr) ** 2 for r in mrows) / (n - 1) / n
    )
    oracle_beta_egfr10 = fit_rcs["beta"][4]
    oracle_se_egfr10 = fit_rcs["se"][4]

    def eval_cc_and_single(col: str) -> dict:
        obs_rows = [r for r in mrows if r[col] is not None]
        n_cc = len(obs_rows)
        vals = [r[col] for r in obs_rows]
        cc_mean = sum(vals) / n_cc
        cc_se_mean = math.sqrt(sum((v - cc_mean) ** 2 for v in vals) / (n_cc - 1) / n_cc)
        X_cc = build_design_rcs(obs_rows, knots, vals)
        y_cc = [r["Y"] for r in obs_rows]
        f_cc = fit_logistic(X_cc, y_cc)

        # Single Mean Imputation
        imp_vals = [cc_mean if r[col] is None else r[col] for r in mrows]
        si_mean = sum(imp_vals) / n
        si_se_mean = math.sqrt(sum((v - si_mean) ** 2 for v in imp_vals) / (n - 1) / n)
        X_si = build_design_rcs(mrows, knots, imp_vals)
        f_si = fit_logistic(X_si, y)
        return {
            "n_cc": n_cc,
            "miss_rate": 1.0 - n_cc / n,
            "cc_mean": cc_mean,
            "cc_se_mean": cc_se_mean,
            "cc_beta": f_cc["beta"][4],
            "cc_se_beta": f_cc["se"][4],
            "si_mean": si_mean,
            "si_se_mean": si_se_mean,
            "si_beta": f_si["beta"][4],
            "si_se_beta": f_si["se"][4],
        }

    mcar_base = eval_cc_and_single("egfr_mcar")
    mar_base = eval_cc_and_single("egfr_mar")
    mnar_base = eval_cc_and_single("egfr_mnar")

    mi_mcar = run_mi_normal(mrows, "egfr_mcar", knots, m=50, seed=2026)
    mi_mar = run_mi_normal(mrows, "egfr_mar", knots, m=50, seed=2027)
    mi_mnar = run_mi_normal(mrows, "egfr_mnar", knots, m=50, seed=2028)
    mi_mnar_tip15 = run_mi_normal(mrows, "egfr_mnar", knots, m=50, seed=2028, delta_shift=15.0)

    out = {
        "_tolerances": {
            "boot_opt_c": 0.008,
            "boot_c_corrected": 0.008,
            "boot_opt_brier": 0.005,
            "boot_brier_corrected": 0.005,
            "boot_cal_slope": 0.03,
            "mi_mcar_mean": 0.8,
            "mi_mcar_se_mean": 0.15,
            "mi_mcar_fmi_mean": 0.10,
            "mi_mcar_beta": 0.035,
            "mi_mcar_se_beta": 0.015,
            "mi_mcar_W_beta": 0.002,
            "mi_mcar_B_beta": 0.002,
            "mi_mcar_T_beta": 0.002,
            "mi_mcar_fmi_beta": 0.12,
            "mi_mar_mean": 0.8,
            "mi_mar_se_mean": 0.15,
            "mi_mar_fmi_mean": 0.10,
            "mi_mar_beta": 0.035,
            "mi_mar_se_beta": 0.015,
            "mi_mar_W_beta": 0.002,
            "mi_mar_B_beta": 0.002,
            "mi_mar_T_beta": 0.002,
            "mi_mar_fmi_beta": 0.12,
            "mi_mnar_mean": 0.8,
            "mi_mnar_se_mean": 0.15,
            "mi_mnar_beta": 0.035,
            "mi_mnar_se_beta": 0.015,
            "mi_mnar_tip15_mean": 0.8,
            "mi_mnar_tip15_beta": 0.035,
        },
        "n": n,
        "events": events,
        "event_rate": round(events / n, 6),
        "epv_rcs": round(events / 10.0, 4),
        "fisher_info_median_dich": round(2.0 / math.pi, 6),
        "knot1": round(knots[0], 6),
        "knot2": round(knots[1], 6),
        "knot3": round(knots[2], 6),
        "knot4": round(knots[3], 6),
        # Dichotomized model (K > 5.0)
        "dich_ll": round(fit_dich["ll"], 6),
        "dich_aic": round(fit_dich["aic"], 6),
        "dich_brier": round(fit_dich["brier"], 6),
        "dich_c_index": round(c_dich, 6),
        "dich_beta_k_hi": round(fit_dich["beta"][1], 6),
        "dich_pred_k30": round(pred_dich_at_k(3.0), 6),
        "dich_pred_k42": round(pred_dich_at_k(4.2), 6),
        "dich_pred_k55": round(pred_dich_at_k(5.5), 6),
        # Linear model
        "lin_ll": round(fit_lin["ll"], 6),
        "lin_aic": round(fit_lin["aic"], 6),
        "lin_brier": round(fit_lin["brier"], 6),
        "lin_c_index": round(c_lin, 6),
        "lin_beta_k": round(fit_lin["beta"][1], 6),
        "lin_pred_k30": round(pred_lin_at_k(3.0), 6),
        "lin_pred_k42": round(pred_lin_at_k(4.2), 6),
        "lin_pred_k55": round(pred_lin_at_k(5.5), 6),
        # 4-Knot RCS model
        "rcs_ll": round(fit_rcs["ll"], 6),
        "rcs_aic": round(fit_rcs["aic"], 6),
        "rcs_brier": round(fit_rcs["brier"], 6),
        "rcs_c_index": round(c_rcs, 6),
        "rcs_lrt_nonlin": round(lrt_nonlin, 6),
        "rcs_p_nonlin": round(p_nonlin, 10),
        "rcs_pred_k30": round(pred_rcs_at_k(3.0), 6),
        "rcs_pred_k42": round(pred_rcs_at_k(4.2), 6),
        "rcs_pred_k55": round(pred_rcs_at_k(5.5), 6),
        # Bootstrap optimism-corrected validation
        "boot_opt_c": round(opt_c, 6),
        "boot_c_corrected": round(c_rcs_corrected, 6),
        "boot_opt_brier": round(opt_brier, 6),
        "boot_brier_corrected": round(brier_rcs_corrected, 6),
        "boot_cal_slope": round(cal_slope_shrinkage, 6),
        # Oracle complete-data eGFR metrics
        "oracle_mean_egfr": round(oracle_mean_egfr, 6),
        "oracle_se_mean_egfr": round(oracle_se_mean_egfr, 6),
        "oracle_beta_egfr10": round(oracle_beta_egfr10, 6),
        "oracle_se_egfr10": round(oracle_se_egfr10, 6),
        # Missingness rates
        "miss_rate_mcar": round(mcar_base["miss_rate"], 6),
        "miss_rate_mar": round(mar_base["miss_rate"], 6),
        "miss_rate_mnar": round(mnar_base["miss_rate"], 6),
        # Complete-Case & Single Mean Imputation (MCAR)
        "cc_mcar_mean": round(mcar_base["cc_mean"], 6),
        "cc_mcar_se_mean": round(mcar_base["cc_se_mean"], 6),
        "cc_mcar_beta": round(mcar_base["cc_beta"], 6),
        "cc_mcar_se_beta": round(mcar_base["cc_se_beta"], 6),
        "si_mcar_mean": round(mcar_base["si_mean"], 6),
        "si_mcar_se_mean": round(mcar_base["si_se_mean"], 6),
        "si_mcar_beta": round(mcar_base["si_beta"], 6),
        "si_mcar_se_beta": round(mcar_base["si_se_beta"], 6),
        # Complete-Case & Single Mean Imputation (MAR)
        "cc_mar_mean": round(mar_base["cc_mean"], 6),
        "cc_mar_se_mean": round(mar_base["cc_se_mean"], 6),
        "cc_mar_beta": round(mar_base["cc_beta"], 6),
        "cc_mar_se_beta": round(mar_base["cc_se_beta"], 6),
        "si_mar_mean": round(mar_base["si_mean"], 6),
        "si_mar_se_mean": round(mar_base["si_se_mean"], 6),
        "si_mar_beta": round(mar_base["si_beta"], 6),
        "si_mar_se_beta": round(mar_base["si_se_beta"], 6),
        # Complete-Case & Single Mean Imputation (MNAR)
        "cc_mnar_mean": round(mnar_base["cc_mean"], 6),
        "cc_mnar_se_mean": round(mnar_base["cc_se_mean"], 6),
        "cc_mnar_beta": round(mnar_base["cc_beta"], 6),
        "cc_mnar_se_beta": round(mnar_base["cc_se_beta"], 6),
        "si_mnar_mean": round(mnar_base["si_mean"], 6),
        "si_mnar_se_mean": round(mnar_base["si_se_mean"], 6),
        "si_mnar_beta": round(mnar_base["si_beta"], 6),
        "si_mnar_se_beta": round(mnar_base["si_se_beta"], 6),
        # Multiple Imputation (m = 10, Rubin's Rules)
        "mi_mcar_mean": round(mi_mcar["mean"]["q_bar"], 6),
        "mi_mcar_se_mean": round(mi_mcar["mean"]["se"], 6),
        "mi_mcar_fmi_mean": round(mi_mcar["mean"]["fmi"], 6),
        "mi_mcar_beta": round(mi_mcar["beta_egfr10"]["q_bar"], 6),
        "mi_mcar_se_beta": round(mi_mcar["beta_egfr10"]["se"], 6),
        "mi_mcar_W_beta": round(mi_mcar["beta_egfr10"]["W"], 6),
        "mi_mcar_B_beta": round(mi_mcar["beta_egfr10"]["B"], 6),
        "mi_mcar_T_beta": round(mi_mcar["beta_egfr10"]["T"], 6),
        "mi_mcar_fmi_beta": round(mi_mcar["beta_egfr10"]["fmi"], 6),
        "mi_mar_mean": round(mi_mar["mean"]["q_bar"], 6),
        "mi_mar_se_mean": round(mi_mar["mean"]["se"], 6),
        "mi_mar_fmi_mean": round(mi_mar["mean"]["fmi"], 6),
        "mi_mar_beta": round(mi_mar["beta_egfr10"]["q_bar"], 6),
        "mi_mar_se_beta": round(mi_mar["beta_egfr10"]["se"], 6),
        "mi_mar_W_beta": round(mi_mar["beta_egfr10"]["W"], 6),
        "mi_mar_B_beta": round(mi_mar["beta_egfr10"]["B"], 6),
        "mi_mar_T_beta": round(mi_mar["beta_egfr10"]["T"], 6),
        "mi_mar_fmi_beta": round(mi_mar["beta_egfr10"]["fmi"], 6),
        "mi_mnar_mean": round(mi_mnar["mean"]["q_bar"], 6),
        "mi_mnar_se_mean": round(mi_mnar["mean"]["se"], 6),
        "mi_mnar_beta": round(mi_mnar["beta_egfr10"]["q_bar"], 6),
        "mi_mnar_se_beta": round(mi_mnar["beta_egfr10"]["se"], 6),
        "mi_mnar_tip15_mean": round(mi_mnar_tip15["mean"]["q_bar"], 6),
        "mi_mnar_tip15_beta": round(mi_mnar_tip15["beta_egfr10"]["q_bar"], 6),
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {OUT_PATH} ({len(out) - 1} metrics)")
    print(f"  RCS vs Linear vs Dich AIC: {out['rcs_aic']:.2f} vs {out['lin_aic']:.2f} vs {out['dich_aic']:.2f}")
    print(f"  RCS Nonlinearity LRT: {out['rcs_lrt_nonlin']:.2f} (p={out['rcs_p_nonlin']:.2e})")
    print(f"  C-index (RCS apparent -> corrected): {out['rcs_c_index']:.4f} -> {out['boot_c_corrected']:.4f} (opt={out['boot_opt_c']:.4f}, cal_slope={out['boot_cal_slope']:.4f})")
    print(f"  Mean eGFR (MAR): Oracle={out['oracle_mean_egfr']:.2f}, CC={out['cc_mar_mean']:.2f}, SI={out['si_mar_mean']:.2f} (SE={out['si_mar_se_mean']:.3f}), MI={out['mi_mar_mean']:.2f} (SE={out['mi_mar_se_mean']:.3f}, FMI={out['mi_mar_fmi_mean']:.3f})")
    print(f"  Beta eGFR10 (MAR): Oracle={out['oracle_beta_egfr10']:.4f}, CC={out['cc_mar_beta']:.4f}, SI={out['si_mar_beta']:.4f} (SE={out['si_mar_se_beta']:.4f}), MI={out['mi_mar_beta']:.4f} (SE={out['mi_mar_se_beta']:.4f}, FMI={out['mi_mar_fmi_beta']:.3f})")
    print(f"  Mean eGFR (MNAR): Oracle={out['oracle_mean_egfr']:.2f}, CC={out['cc_mnar_mean']:.2f}, MI={out['mi_mnar_mean']:.2f}, MI+delta15={out['mi_mnar_tip15_mean']:.2f}")


if __name__ == "__main__":
    main()
