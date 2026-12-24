#!/usr/bin/env python3
"""
Generate deterministic seed-2026 datasets and genuine posterior draws for
Bayesian Studio Module 15: Imperfect Data Inside Bayes — Measurement Error,
Missingness & Latent Classes.

Writes: bayesian-studio-src/shared/data/bayes_m15_imperfect_data.csv

Contains four tidy record types (filtered via `record_type`):
  1. `meas_error`   (n = 120): Noisy biomarker regression (true slope 1.50,
                               known assay noise sigma_err = 0.76 -> naive ~0.95)
  2. `missing_mar`  (n = 120): MAR missing-covariate cohort (28.3% missing X)
  3. `blca_counts`  (16 rows): Exact 2x2x2 cell counts across 2 populations
                               (n = 600 total) with engineered conditional
                               dependence rho_{12|D+} = 0.40
  4. `blca_draws`   (2,000 rows): 400 posterior draws x 5 models
                               (Naive_2x2, Indep_BLCA_Flat, Indep_BLCA_Info,
                                Dep_BLCA_Flat, Dep_BLCA_Info)
"""

import csv
import math
import os
import random

SEED = 2026
OUT_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "bayes_m15_imperfect_data.csv",
)


def sigmoid(z: float) -> float:
    if z >= 0:
        ez = math.exp(-z)
        return 1.0 / (1.0 + ez)
    ez = math.exp(z)
    return ez / (1.0 + ez)


def logit(p: float) -> float:
    p = min(max(p, 1e-9), 1.0 - 1e-9)
    return math.log(p / (1.0 - p))


def log_sum_exp(a: float, b: float) -> float:
    m = a if a > b else b
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def log_beta_prior(p: float, a: float, b: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return -1e30
    return (a - 1.0) * math.log(p) + (b - 1.0) * math.log(1.0 - p)


def ols_slope_intercept(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    rss = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    se_slope = math.sqrt((rss / (n - 2)) / sxx)
    return slope, intercept, se_slope


def quantile(vals, q):
    s = sorted(vals)
    idx = q * (len(s) - 1)
    lo = int(math.floor(idx))
    hi = int(math.ceil(idx))
    if lo == hi:
        return s[lo]
    return s[lo] * (hi - idx) + s[hi] * (idx - lo)


def mean_sd(vals):
    m = sum(vals) / len(vals)
    v = sum((x - m) ** 2 for x in vals) / (len(vals) - 1)
    return m, math.sqrt(v)


def generate_measurement_error(rng: random.Random):
    """Dataset 1: n = 120 noisy biomarker regression cohort."""
    n = 120
    alpha_true = 2.0
    beta_true = 1.50
    sigma_y = 0.85
    sigma_err = 0.76

    x_raw = [rng.gauss(0.0, 1.0) for _ in range(n)]
    # Standardize x_true to exact mean 0, sd 1 so reliability ratio is textbook-clean
    mx, sdx = mean_sd(x_raw)
    x_true = [(x - mx) / sdx for x in x_raw]

    eps_err = [rng.gauss(0.0, sigma_err) for _ in range(n)]
    x_obs = [xt + e for xt, e in zip(x_true, eps_err)]
    y = [alpha_true + beta_true * xt + rng.gauss(0.0, sigma_y) for xt in x_true]

    rows = []
    for i in range(n):
        rows.append(
            {
                "record_type": "meas_error",
                "id": i + 1,
                "x_true": round(x_true[i], 4),
                "x_obs": round(x_obs[i], 4),
                "y": round(y[i], 4),
                "sigma_err": sigma_err,
            }
        )
    return rows, x_true, x_obs, y, sigma_err


def generate_missing_mar(rng: random.Random):
    """Dataset 2: n = 120 MAR missing-covariate cohort (exact 28.3% = 34/120 missing)."""
    n = 120
    alpha_true = 2.0
    beta_true = 1.50
    sigma_y = 0.85

    z_aux = [rng.gauss(0.0, 1.0) for _ in range(n)]
    # Biomarker X_true strongly correlated with auxiliary triage score Z_aux (r ~ 0.78)
    x_true = [0.78 * z + math.sqrt(1.0 - 0.78**2) * rng.gauss(0.0, 1.0) for z in z_aux]
    y = [alpha_true + beta_true * xt + rng.gauss(0.0, sigma_y) for xt in x_true]

    # MAR mechanism: missingness depends only on observed Z_aux (e.g., low-triage patients
    # less likely to get expensive assay). Calibrate intercept so ~28% (34/120) are missing.
    probs = [sigmoid(-1.38 - 1.15 * z) for z in z_aux]
    is_missing = [1 if rng.random() < p else 0 for p in probs]

    rows = []
    for i in range(n):
        rows.append(
            {
                "record_type": "missing_mar",
                "id": i + 1,
                "z_aux": round(z_aux[i], 4),
                "x_true": round(x_true[i], 4),
                "x_obs_mar": "" if is_missing[i] == 1 else round(x_true[i], 4),
                "y": round(y[i], 4),
                "is_missing": is_missing[i],
            }
        )
    return rows, z_aux, x_true, y, is_missing


def cell_probs_3test(pi, se1, sp1, se2, sp2, se3, sp3, rho12_pos):
    """
    Exact 8-cell multinomial probabilities for 3 tests (T1, T2, T3)
    with conditional covariance between T1 and T2 among diseased (D = 1):
      cov_{12|D+} = rho_{12|D+} * sqrt(Se1*(1-Se1)*Se2*(1-Se2))
    and conditional independence among non-diseased (D = 0) and for T3.
    Returns list of 8 probabilities ordered by (t1, t2, t3) in {0,1}^3,
    or None if Fréchet bounds are violated.
    """
    sd_prod = math.sqrt(se1 * (1.0 - se1) * se2 * (1.0 - se2))
    cov12 = rho12_pos * sd_prod

    # Joint (T1, T2 | D=1)
    p11_d1 = se1 * se2 + cov12
    p10_d1 = se1 * (1.0 - se2) - cov12
    p01_d1 = (1.0 - se1) * se2 - cov12
    p00_d1 = (1.0 - se1) * (1.0 - se2) + cov12

    if min(p11_d1, p10_d1, p01_d1, p00_d1) <= 1e-9:
        return None

    probs = []
    for t1 in (1, 0):
        for t2 in (1, 0):
            if t1 == 1 and t2 == 1:
                p12_1 = p11_d1
            elif t1 == 1 and t2 == 0:
                p12_1 = p10_d1
            elif t1 == 0 and t2 == 1:
                p12_1 = p01_d1
            else:
                p12_1 = p00_d1

            p12_0 = (1.0 - sp1 if t1 == 1 else sp1) * (1.0 - sp2 if t2 == 1 else sp2)

            for t3 in (1, 0):
                p3_1 = se3 if t3 == 1 else (1.0 - se3)
                p3_0 = (1.0 - sp3) if t3 == 1 else sp3

                log_p_d1 = math.log(pi) + math.log(p12_1) + math.log(p3_1)
                log_p_d0 = math.log(1.0 - pi) + math.log(p12_0) + math.log(p3_0)
                probs.append(math.exp(log_sum_exp(log_p_d1, log_p_d0)))
    return probs


def generate_blca_counts(rng: random.Random):
    """Dataset 3: 3-Test / 2-Population diagnostic cohort (n = 600, rho_{12|D+} = 0.40)."""
    truth = {
        "pi1": 0.18,
        "pi2": 0.58,
        "se1": 0.86,
        "sp1": 0.97,
        "se2": 0.80,
        "sp2": 0.95,
        "se3": 0.68,
        "sp3": 0.99,
        "rho12_pos": 0.40,
    }
    patterns = [(t1, t2, t3) for t1 in (1, 0) for t2 in (1, 0) for t3 in (1, 0)]
    counts_by_pop = {}
    rows = []

    for pop, pi_key, n_pop in ((1, "pi1", 300), (2, "pi2", 300)):
        probs = cell_probs_3test(
            truth[pi_key],
            truth["se1"],
            truth["sp1"],
            truth["se2"],
            truth["sp2"],
            truth["se3"],
            truth["sp3"],
            truth["rho12_pos"],
        )
        # Multinomial draw via inverse CDF
        counts = [0] * 8
        cdf = []
        acc = 0.0
        for p in probs:
            acc += p
            cdf.append(acc)
        cdf[-1] = 1.0
        for _ in range(n_pop):
            u = rng.random()
            for idx, c in enumerate(cdf):
                if u <= c:
                    counts[idx] += 1
                    break
        counts_by_pop[pop] = counts
        for (t1, t2, t3), cnt in zip(patterns, counts):
            rows.append(
                {
                    "record_type": "blca_counts",
                    "population": pop,
                    "t1": t1,
                    "t2": t2,
                    "t3": t3,
                    "count": cnt,
                }
            )
    return rows, counts_by_pop, patterns, truth


def sample_blca_mh(
    rng: random.Random,
    counts_by_pop,
    priors,
    model_dependence: bool,
    n_warmup: int = 12000,
    n_keep: int = 400,
    thin: int = 25,
):
    """
    Metropolis-Hastings sampler on unconstrained parameters with exact
    log-sum-exp marginalization of D_i in {0, 1} and label-switching
    identifiability constraint (Se_k + Sp_k > 1).
    """
    # Parameters: [pi1, pi2, se1, sp1, se2, sp2, se3, sp3, (rho12_pos)]
    init_p = [0.20, 0.55, 0.85, 0.96, 0.80, 0.94, 0.70, 0.98]
    u = [logit(p) for p in init_p]
    if model_dependence:
        # Map rho12_pos in (-0.2, 0.75) via scaled sigmoid
        u.append(logit((0.35 + 0.2) / 0.95))

    dim = len(u)
    step = [0.16, 0.14, 0.18, 0.22, 0.18, 0.20, 0.16, 0.26]
    if model_dependence:
        step.append(0.32)

    def unpack(vec):
        ps = [sigmoid(v) for v in vec[:8]]
        rho = -0.2 + 0.95 * sigmoid(vec[8]) if model_dependence else 0.0
        return ps, rho

    def log_post(vec):
        ps, rho = unpack(vec)
        pi1, pi2, se1, sp1, se2, sp2, se3, sp3 = ps

        # Label-switching constraint: Se_k + Sp_k > 1
        if (se1 + sp1 <= 1.0) or (se2 + sp2 <= 1.0) or (se3 + sp3 <= 1.0):
            return -1e30

        # Exact log-likelihood across both populations
        ll = 0.0
        for pop, pi in ((1, pi1), (2, pi2)):
            probs = cell_probs_3test(pi, se1, sp1, se2, sp2, se3, sp3, rho)
            if probs is None:
                return -1e30
            for cnt, p in zip(counts_by_pop[pop], probs):
                if cnt > 0:
                    ll += cnt * math.log(max(p, 1e-15))

        # Beta priors + logit Jacobian log(p*(1-p))
        lp = 0.0
        names = ("pi1", "pi2", "se1", "sp1", "se2", "sp2", "se3", "sp3")
        for p, nm in zip(ps, names):
            a, b = priors[nm]
            lp += log_beta_prior(p, a, b) + math.log(max(p * (1.0 - p), 1e-15))

        if model_dependence:
            # Prior on rho12_pos mapped to (0,1) via s = (rho + 0.2)/0.95
            s = (rho + 0.2) / 0.95
            ra, rb = priors["rho12_pos"]
            lp += log_beta_prior(s, ra, rb) + math.log(max(s * (1.0 - s), 1e-15))

        return ll + lp

    curr_lp = log_post(u)
    total_iters = n_warmup + n_keep * thin
    draws = []
    accepts = [0] * dim
    trials = [0] * dim

    for it in range(total_iters):
        # Component-wise random-walk updates (clean mixing across correlated coords)
        for j in range(dim):
            prop = u[:]
            prop[j] += rng.gauss(0.0, step[j])
            prop_lp = log_post(prop)
            trials[j] += 1
            if prop_lp > curr_lp or math.log(rng.random()) < (prop_lp - curr_lp):
                u = prop
                curr_lp = prop_lp
                accepts[j] += 1

        # Occasional joint proposal on (se1, se2, rho) to eliminate ridge autocorrelation
        if model_dependence and (it % 2 == 0):
            prop = u[:]
            dz = rng.gauss(0.0, 0.12)
            prop[2] += dz
            prop[4] += dz
            prop[8] -= 2.2 * dz
            prop_lp = log_post(prop)
            if prop_lp > curr_lp or math.log(rng.random()) < (prop_lp - curr_lp):
                u = prop
                curr_lp = prop_lp

        # Simple Robbins-Monro step adaptation during first half of warmup
        if it > 0 and it < n_warmup // 2 and it % 400 == 0:
            for j in range(dim):
                rate = accepts[j] / max(trials[j], 1)
                if rate < 0.25:
                    step[j] *= 0.85
                elif rate > 0.50:
                    step[j] *= 1.15
                accepts[j] = 0
                trials[j] = 0

        if it >= n_warmup and ((it - n_warmup) % thin == 0):
            ps, rho = unpack(u)
            se1, se2 = ps[2], ps[4]
            cov12 = rho * math.sqrt(se1 * (1.0 - se1) * se2 * (1.0 - se2))
            draws.append(
                {
                    "pi1": ps[0],
                    "pi2": ps[1],
                    "se1": ps[2],
                    "sp1": ps[3],
                    "se2": ps[4],
                    "sp2": ps[5],
                    "se3": ps[6],
                    "sp3": ps[7],
                    "rho12_pos": rho,
                    "cov12_pos": cov12,
                }
            )

    return draws


def sample_naive_2x2(rng: random.Random, counts_by_pop, patterns, n_keep: int = 400):
    """
    Naive 2x2 evaluation treating imperfect T3 (Culture, Se3 = 0.68) as a gold standard.
    Pooled across both populations using Beta(1, 1) conjugate posteriors.
    """
    tp1 = fn1 = fp1 = tn1 = 0
    tp2 = fn2 = fp2 = tn2 = 0
    pos_pop1 = tot_pop1 = pos_pop2 = tot_pop2 = 0

    for pop in (1, 2):
        for (t1, t2, t3), cnt in zip(patterns, counts_by_pop[pop]):
            if pop == 1:
                tot_pop1 += cnt
                if t3 == 1:
                    pos_pop1 += cnt
            else:
                tot_pop2 += cnt
                if t3 == 1:
                    pos_pop2 += cnt

            if t3 == 1:
                if t1 == 1:
                    tp1 += cnt
                else:
                    fn1 += cnt
                if t2 == 1:
                    tp2 += cnt
                else:
                    fn2 += cnt
            else:
                if t1 == 1:
                    fp1 += cnt
                else:
                    tn1 += cnt
                if t2 == 1:
                    fp2 += cnt
                else:
                    tn2 += cnt

    draws = []
    for _ in range(n_keep):
        draws.append(
            {
                "pi1": rng.betavariate(1 + pos_pop1, 1 + tot_pop1 - pos_pop1),
                "pi2": rng.betavariate(1 + pos_pop2, 1 + tot_pop2 - pos_pop2),
                "se1": rng.betavariate(1 + tp1, 1 + fn1),
                "sp1": rng.betavariate(1 + tn1, 1 + fp1),
                "se2": rng.betavariate(1 + tp2, 1 + fn2),
                "sp2": rng.betavariate(1 + tn2, 1 + fp2),
                "se3": 1.0,
                "sp3": 1.0,
                "rho12_pos": 0.0,
                "cov12_pos": 0.0,
            }
        )
    return draws


def main():
    rng = random.Random(SEED)

    me_rows, x_true, x_obs, y_me, sigma_err = generate_measurement_error(rng)
    mar_rows, z_aux, x_mar_true, y_mar, is_miss = generate_missing_mar(rng)
    blca_count_rows, counts_by_pop, patterns, truth = generate_blca_counts(rng)

    # Prior specifications: Weak/Flat vs Informative Literature Beta priors
    flat_priors = {
        "pi1": (1.0, 1.0),
        "pi2": (1.0, 1.0),
        "se1": (1.5, 1.0),
        "sp1": (2.0, 1.0),
        "se2": (1.5, 1.0),
        "sp2": (2.0, 1.0),
        "se3": (1.5, 1.0),
        "sp3": (2.0, 1.0),
        "rho12_pos": (1.5, 1.5),
    }
    info_priors = {
        "pi1": (2.0, 8.0),      # Prior mean 0.20 (SD 0.12)
        "pi2": (6.0, 4.0),      # Prior mean 0.60 (SD 0.15)
        "se1": (21.5, 3.5),     # Prior mean 0.86 (SD 0.068)
        "sp1": (29.1, 0.9),     # Prior mean 0.97 (SD 0.031)
        "se2": (20.0, 5.0),     # Prior mean 0.80 (SD 0.078)
        "sp2": (28.5, 1.5),     # Prior mean 0.95 (SD 0.039)
        "se3": (17.0, 8.0),     # Prior mean 0.68 (SD 0.091)
        "sp3": (39.6, 0.4),     # Prior mean 0.99 (SD 0.016)
        "rho12_pos": (3.2, 2.2),  # Mildly informative around rho ~ 0.36
    }

    models = [
        ("Naive_2x2", sample_naive_2x2(rng, counts_by_pop, patterns, n_keep=400)),
        ("Indep_BLCA_Flat", sample_blca_mh(rng, counts_by_pop, flat_priors, False)),
        ("Indep_BLCA_Info", sample_blca_mh(rng, counts_by_pop, info_priors, False)),
        ("Dep_BLCA_Flat", sample_blca_mh(rng, counts_by_pop, flat_priors, True)),
        ("Dep_BLCA_Info", sample_blca_mh(rng, counts_by_pop, info_priors, True)),
    ]

    draw_rows = []
    for m_name, draws in models:
        for idx, d in enumerate(draws, start=1):
            draw_rows.append(
                {
                    "record_type": "blca_draws",
                    "model": m_name,
                    "draw": idx,
                    "pi1": round(d["pi1"], 4),
                    "pi2": round(d["pi2"], 4),
                    "se1": round(d["se1"], 4),
                    "sp1": round(d["sp1"], 4),
                    "se2": round(d["se2"], 4),
                    "sp2": round(d["sp2"], 4),
                    "se3": round(d["se3"], 4),
                    "sp3": round(d["sp3"], 4),
                    "rho12_pos": round(d["rho12_pos"], 4),
                    "cov12_pos": round(d["cov12_pos"], 4),
                }
            )

    fieldnames = [
        "record_type",
        "id",
        "z_aux",
        "x_true",
        "x_obs",
        "x_obs_mar",
        "y",
        "sigma_err",
        "is_missing",
        "population",
        "t1",
        "t2",
        "t3",
        "count",
        "model",
        "draw",
        "pi1",
        "pi2",
        "se1",
        "sp1",
        "se2",
        "sp2",
        "se3",
        "sp3",
        "rho12_pos",
        "cov12_pos",
    ]

    all_rows = me_rows + mar_rows + blca_count_rows + draw_rows
    with open(OUT_PATH, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for r in all_rows:
            writer.writerow(r)

    # Print verification summary
    b_true_fit, _, se_true = ols_slope_intercept(x_true, y_me)
    b_naive_fit, _, se_naive = ols_slope_intercept(x_obs, y_me)
    miss_pct = 100.0 * sum(is_miss) / len(is_miss)

    print(f"Wrote {len(all_rows)} rows to {OUT_PATH}")
    print(f"\n[Dataset 1: Measurement Error, n={len(me_rows)}, sigma_err={sigma_err}]")
    print(f"  OLS(Y ~ X_true): slope = {b_true_fit:.3f} (SE = {se_true:.3f})")
    print(f"  OLS(Y ~ X_obs) : slope = {b_naive_fit:.3f} (SE = {se_naive:.3f})  [attenuation = {100*(1 - b_naive_fit/b_true_fit):.1f}%]")

    print(f"\n[Dataset 2: MAR Missingness, n={len(mar_rows)}]")
    print(f"  Missing X_obs_mar: {sum(is_miss)}/{len(is_miss)} ({miss_pct:.1f}%)")
    cc_x = [x for x, m in zip(x_mar_true, is_miss) if m == 0]
    cc_y = [y for y, m in zip(y_mar, is_miss) if m == 0]
    b_full, _, se_full = ols_slope_intercept(x_mar_true, y_mar)
    b_cc, _, se_cc = ols_slope_intercept(cc_x, cc_y)
    print(f"  Full-data slope : {b_full:.3f} (SE = {se_full:.3f})")
    print(f"  Complete-case   : {b_cc:.3f} (SE = {se_cc:.3f})")

    print(f"\n[Dataset 3: BLCA 2x2x2 Counts, n=600]")
    for pop in (1, 2):
        print(f"  Pop {pop}: {dict(zip(patterns, counts_by_pop[pop]))} (sum={sum(counts_by_pop[pop])})")

    print(f"\n[BLCA Posterior Summaries vs Truth: Se1={truth['se1']}, Sp1={truth['sp1']}, Se2={truth['se2']}, Sp2={truth['sp2']}, Se3={truth['se3']}, Sp3={truth['sp3']}, rho={truth['rho12_pos']}]")
    for m_name, draws in models:
        se1_m, se1_s = mean_sd([d["se1"] for d in draws])
        sp1_m, sp1_s = mean_sd([d["sp1"] for d in draws])
        se2_m, se2_s = mean_sd([d["se2"] for d in draws])
        sp2_m, sp2_s = mean_sd([d["sp2"] for d in draws])
        se3_m, se3_s = mean_sd([d["se3"] for d in draws])
        rho_m, rho_s = mean_sd([d["rho12_pos"] for d in draws])
        print(
            f"  {m_name:16s} | Se1={se1_m:.3f}±{se1_s:.3f} Sp1={sp1_m:.3f}±{sp1_s:.3f} | "
            f"Se2={se2_m:.3f}±{se2_s:.3f} Sp2={sp2_m:.3f}±{sp2_s:.3f} | "
            f"Se3={se3_m:.3f}±{se3_s:.3f} | rho={rho_m:.3f}±{rho_s:.3f}"
        )


if __name__ == "__main__":
    main()
