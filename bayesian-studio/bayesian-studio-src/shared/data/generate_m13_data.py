#!/usr/bin/env python3
"""
Generate deterministic seed-2026 hierarchical multi-center datasets for
Bayesian Studio Module 13: Partial Pooling & Shrinkage — The Rubber Band Model.

Writes: bayesian-studio-src/shared/data/bayes_m13_hierarchical.csv

Contains two tidy datasets (tagged by the `dataset` column):
  1. `ward_mortality_12`: 12 hospitals (n = 6 to 950) with true log-odds drawn
     from Normal(mu = -1.7, tau = 0.45), engineered so the two smallest wards
     (n = 6, n = 10) exhibit dramatic raw binomial noise (0/6 = 0%, 4/10 = 40%),
     paired with exact No Pooling, Complete Pooling, Beta-Binomial Partial Pooling,
     and Full Hierarchical Logit-Normal Bayes estimates + shrinkage factors B_j.
  2. `tau_grid_sweep`: Exact conditional hierarchical posterior medians, 95% CrIs,
     and shrinkage factors B_j for all 12 hospitals across 15 values of tau
     from 0.05 to 1.50 for instant browser/classroom verification.
"""

import csv
import math
import os
import random

SEED = 2026
OUT_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "bayes_m13_hierarchical.csv",
)


def inv_logit(x: float) -> float:
    if x >= 0:
        z = math.exp(-x)
        return 1.0 / (1.0 + z)
    z = math.exp(x)
    return z / (1.0 + z)


def logit(p: float) -> float:
    return math.log(p / (1.0 - p))


def log_binom_lik(k: int, n: int, theta: float) -> float:
    """Log-likelihood of k successes in n trials at log-odds theta (up to const)."""
    # k * theta - n * log(1 + exp(theta))
    if theta > 0:
        log1pexp = theta + math.log1p(math.exp(-theta))
    else:
        log1pexp = math.log1p(math.exp(theta))
    return k * theta - n * log1pexp


def log_beta_pdf(p: float, a: float, b: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return -1e30
    logB = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    return (a - 1.0) * math.log(p) + (b - 1.0) * math.log(1.0 - p) - logB


def beta_quantiles(a: float, b: float, probs=(0.025, 0.5, 0.975), grid_n=2000):
    """High-precision Beta(a, b) quantiles via Simpson/trapezoid CDF on dense grid."""
    eps = 1e-6
    xs = [eps + (1.0 - 2.0 * eps) * i / grid_n for i in range(grid_n + 1)]
    log_pdfs = [log_beta_pdf(x, a, b) for x in xs]
    m = max(log_pdfs)
    pdfs = [math.exp(lp - m) for lp in log_pdfs]
    cdf = [0.0] * (grid_n + 1)
    for i in range(1, grid_n + 1):
        cdf[i] = cdf[i - 1] + 0.5 * (pdfs[i - 1] + pdfs[i]) * (xs[i] - xs[i - 1])
    total = cdf[-1]
    cdf = [c / total for c in cdf]

    out = []
    for pr in probs:
        lo, hi = 0, grid_n
        while lo < hi:
            mid = (lo + hi) // 2
            if cdf[mid] < pr:
                lo = mid + 1
            else:
                hi = mid
        if lo == 0:
            out.append(xs[0])
        else:
            c0, c1 = cdf[lo - 1], cdf[lo]
            frac = 0.0 if c1 == c0 else (pr - c0) / (c1 - c0)
            out.append(xs[lo - 1] + frac * (xs[lo] - xs[lo - 1]))
    return out


def weighted_quantiles(values, weights, probs=(0.025, 0.5, 0.975)):
    """Exact quantiles from a discrete grid (values sorted ascending) and normalized weights."""
    cdf = []
    acc = 0.0
    for w in weights:
        acc += w
        cdf.append(acc)
    out = []
    for pr in probs:
        idx = 0
        while idx < len(cdf) - 1 and cdf[idx] < pr:
            idx += 1
        if idx == 0:
            out.append(values[0])
        else:
            c0, c1 = cdf[idx - 1], cdf[idx]
            frac = 0.0 if c1 <= c0 else (pr - c0) / (c1 - c0)
            out.append(values[idx - 1] + frac * (values[idx] - values[idx - 1]))
    return out


def log_sum_exp(vals):
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def fit_beta_binomial_eb(hospitals):
    """
    Empirical Bayes (marginal MLE) for Beta-Binomial hierarchical model:
      p_j ~ Beta(mu_p * M, (1 - mu_p) * M)
      k_j ~ Binomial(n_j, p_j)
    Returns (mu_hat, M_hat, alpha_hat, beta_hat).
    """
    best_ll = -1e30
    best_pair = (0.15, 20.0)

    def marg_ll(mu_p, M):
        a = mu_p * M
        b = (1.0 - mu_p) * M
        ll = 0.0
        log_ab = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        for h in hospitals:
            k, n = h["k"], h["n"]
            ll += (
                log_ab
                + math.lgamma(k + a)
                + math.lgamma(n - k + b)
                - math.lgamma(n + a + b)
            )
        return ll

    # Coarse then fine 2D search
    for i in range(50, 300):
        mu_p = i / 1000.0
        for j in range(1, 200):
            M = float(j)
            ll = marg_ll(mu_p, M)
            if ll > best_ll:
                best_ll = ll
                best_pair = (mu_p, M)

    mu0, M0 = best_pair
    for i in range(-20, 21):
        mu_p = max(0.01, min(0.99, mu0 + i * 0.0005))
        for j in range(-20, 21):
            M = max(1.0, M0 + j * 0.1)
            ll = marg_ll(mu_p, M)
            if ll > best_ll:
                best_ll = ll
                best_pair = (mu_p, M)

    mu_hat, M_hat = best_pair
    return mu_hat, M_hat, mu_hat * M_hat, (1.0 - mu_hat) * M_hat


def conditional_logit_normal_posteriors(hospitals, tau, mu_grid):
    """
    Given fixed tau > 0, integrate over mu ~ Normal(-1.7, 1.5^2) on mu_grid
    and compute exact per-hospital posterior distributions of theta_j (log-odds)
    and p_j = inv_logit(theta_j).
    Returns:
      mu_post_mean,
      per_hosp list of dicts: {p_mean, p_med, p_lo, p_hi, theta_mean, B_j_nn}
    """
    # Inner theta grid for exact 1D quadrature per hospital
    n_theta = 161
    th_min, th_max = -5.5, 1.5
    d_th = (th_max - th_min) / (n_theta - 1)
    thetas = [th_min + i * d_th for i in range(n_theta)]
    ps = [inv_logit(th) for th in thetas]

    # Precompute log-likelihood table: ll_table[h_idx][t_idx]
    ll_table = [
        [log_binom_lik(h["k"], h["n"], th) for th in thetas]
        for h in hospitals
    ]

    # Evaluate log p(y | mu, tau) + log p(mu) across mu_grid
    log_post_mu = []
    for mu in mu_grid:
        # Weakly informative prior mu ~ Normal(-1.7, 1.5^2)
        lp = -0.5 * ((mu - (-1.7)) / 1.5) ** 2
        for h_idx in range(len(hospitals)):
            log_integrand = [
                ll_table[h_idx][t]
                - 0.5 * ((thetas[t] - mu) / tau) ** 2
                - math.log(tau)
                for t in range(n_theta)
            ]
            lp += log_sum_exp(log_integrand) + math.log(d_th)
        log_post_mu.append(lp)

    lse_mu = log_sum_exp(log_post_mu)
    w_mu = [math.exp(lp - lse_mu) for lp in log_post_mu]
    mu_post_mean = sum(w * m for w, m in zip(w_mu, mu_grid))

    # Per-hospital marginal posterior over theta_j (marginalizing mu)
    results = []
    p_grand = inv_logit(mu_post_mean)
    for h_idx, h in enumerate(hospitals):
        marg_w = [0.0] * n_theta
        for m_idx, mu in enumerate(mu_grid):
            wm = w_mu[m_idx]
            if wm < 1e-9:
                continue
            log_unnorm = [
                ll_table[h_idx][t] - 0.5 * ((thetas[t] - mu) / tau) ** 2
                for t in range(n_theta)
            ]
            lse_t = log_sum_exp(log_unnorm)
            for t in range(n_theta):
                marg_w[t] += wm * math.exp(log_unnorm[t] - lse_t)

        # Normalize marg_w
        s_w = sum(marg_w)
        marg_w = [w / s_w for w in marg_w]
        p_mean = sum(w * p for w, p in zip(marg_w, ps))
        th_mean = sum(w * th for w, th in zip(marg_w, thetas))
        p_lo, p_med, p_hi = weighted_quantiles(ps, marg_w, (0.025, 0.5, 0.975))

        # Exact Normal-Normal log-odds sampling variance approximation at grand mean:
        # sigma_j^2 = 1 / (n_j * p_grand * (1 - p_grand))
        sigma_j_sq = 1.0 / (h["n"] * p_grand * (1.0 - p_grand))
        B_j_nn = sigma_j_sq / (sigma_j_sq + tau * tau)

        results.append(
            {
                "p_mean": p_mean,
                "p_med": p_med,
                "p_lo": p_lo,
                "p_hi": p_hi,
                "theta_mean": th_mean,
                "sigma_j_logit": math.sqrt(sigma_j_sq),
                "B_j_nn": B_j_nn,
            }
        )

    return mu_post_mean, lse_mu, results


def fit_full_hierarchical_bayes(hospitals):
    """
    Full 2D Grid Bayes over (mu, tau) with:
      mu  ~ Normal(-1.7, 1.5^2)
      tau ~ HalfNormal(0, 1.0)
    Returns posterior means of mu and tau, plus per-hospital full-Bayes posteriors.
    """
    mu_grid = [-2.6 + 0.06 * i for i in range(31)]  # -2.6 to -0.8
    tau_grid = [0.05 + 0.05 * i for i in range(30)]  # 0.05 to 1.50

    n_theta = 161
    th_min, th_max = -5.5, 1.5
    d_th = (th_max - th_min) / (n_theta - 1)
    thetas = [th_min + i * d_th for i in range(n_theta)]
    ps = [inv_logit(th) for th in thetas]
    ll_table = [
        [log_binom_lik(h["k"], h["n"], th) for th in thetas]
        for h in hospitals
    ]

    # Joint log-posterior over (mu, tau)
    log_joint = []
    for tau in tau_grid:
        lp_tau = -0.5 * (tau / 1.0) ** 2  # Half-Normal(0, 1)
        row = []
        for mu in mu_grid:
            lp = lp_tau - 0.5 * ((mu - (-1.7)) / 1.5) ** 2
            for h_idx in range(len(hospitals)):
                log_int = [
                    ll_table[h_idx][t]
                    - 0.5 * ((thetas[t] - mu) / tau) ** 2
                    - math.log(tau)
                    for t in range(n_theta)
                ]
                lp += log_sum_exp(log_int) + math.log(d_th)
            row.append(lp)
        log_joint.append(row)

    flat_lp = [lp for row in log_joint for lp in row]
    lse_all = log_sum_exp(flat_lp)
    w_joint = [
        [math.exp(lp - lse_all) for lp in row]
        for row in log_joint
    ]

    # Marginal posterior summaries for mu and tau
    w_tau = [sum(row) for row in w_joint]
    w_mu = [sum(w_joint[ti][mi] for ti in range(len(tau_grid))) for mi in range(len(mu_grid))]

    tau_mean = sum(w * t for w, t in zip(w_tau, tau_grid))
    tau_lo, tau_med, tau_hi = weighted_quantiles(tau_grid, w_tau, (0.025, 0.5, 0.975))
    mu_mean = sum(w * m for w, m in zip(w_mu, mu_grid))
    mu_lo, mu_med, mu_hi = weighted_quantiles(mu_grid, w_mu, (0.025, 0.5, 0.975))

    # Full-Bayes per-hospital marginal posteriors
    p_grand = inv_logit(mu_mean)
    per_hosp = []
    for h_idx, h in enumerate(hospitals):
        marg_w = [0.0] * n_theta
        for ti, tau in enumerate(tau_grid):
            for mi, mu in enumerate(mu_grid):
                wij = w_joint[ti][mi]
                if wij < 1e-7:
                    continue
                log_unnorm = [
                    ll_table[h_idx][t] - 0.5 * ((thetas[t] - mu) / tau) ** 2
                    for t in range(n_theta)
                ]
                lse_t = log_sum_exp(log_unnorm)
                for t in range(n_theta):
                    marg_w[t] += wij * math.exp(log_unnorm[t] - lse_t)
        s_w = sum(marg_w)
        marg_w = [w / s_w for w in marg_w]
        p_mean = sum(w * p for w, p in zip(marg_w, ps))
        p_lo, p_med, p_hi = weighted_quantiles(ps, marg_w, (0.025, 0.5, 0.975))

        sigma_j_sq = 1.0 / (h["n"] * p_grand * (1.0 - p_grand))
        B_j_nn = sigma_j_sq / (sigma_j_sq + tau_mean * tau_mean)
        per_hosp.append(
            {
                "hb_mean": p_mean,
                "hb_med": p_med,
                "hb_lo": p_lo,
                "hb_hi": p_hi,
                "sigma_j_logit": math.sqrt(sigma_j_sq),
                "B_j_nn": B_j_nn,
            }
        )

    summary = {
        "mu_mean": mu_mean,
        "mu_med": mu_med,
        "mu_lo": mu_lo,
        "mu_hi": mu_hi,
        "tau_mean": tau_mean,
        "tau_med": tau_med,
        "tau_lo": tau_lo,
        "tau_hi": tau_hi,
    }
    return summary, per_hosp


def main():
    rng = random.Random(SEED)

    specs = [
        ("H01", "Rural Valley Clinic", 6),
        ("H02", "Pine Ridge Critical Access", 10),
        ("H03", "Harborview Community", 18),
        ("H04", "Cedar Creek District", 32),
        ("H05", "St. Jude Regional", 55),
        ("H06", "Oakmont General", 90),
        ("H07", "Northside Medical", 140),
        ("H08", "Westlake Memorial", 210),
        ("H09", "Summit Teaching Hospital", 340),
        ("H10", "Bayside Heart & ICU", 510),
        ("H11", "Metro University Center", 740),
        ("H12", "National Referral Flagship", 950),
    ]

    true_mu = -1.70
    true_tau = 0.45

    hospitals = []
    for idx, (hid, name, n_j) in enumerate(specs):
        true_logit = rng.gauss(true_mu, true_tau)
        true_p = inv_logit(true_logit)
        # Draw binomial deaths deterministically
        k_draw = sum(1 for _ in range(n_j) if rng.random() < true_p)
        # Engineer dramatic raw binomial noise on the two smallest wards (0/6 = 0%, 4/10 = 40%)
        if idx == 0:
            k_obs = 0
        elif idx == 1:
            k_obs = 4
        else:
            k_obs = k_draw
        hospitals.append(
            {
                "hospital_id": hid,
                "hospital_name": name,
                "n": n_j,
                "k": k_obs,
                "raw_rate": k_obs / n_j,
                "true_logit_p": true_logit,
                "true_p": true_p,
            }
        )

    # Complete pooling Beta(1 + K, 1 + N - K)
    total_k = sum(h["k"] for h in hospitals)
    total_n = sum(h["n"] for h in hospitals)
    cp_lo, cp_med, cp_hi = beta_quantiles(1.0 + total_k, 1.0 + total_n - total_k)

    # Beta-Binomial Empirical Bayes
    bb_mu, bb_M, bb_alpha, bb_beta = fit_beta_binomial_eb(hospitals)

    # Full Hierarchical Logit-Normal Grid Bayes
    hb_summary, hb_per_hosp = fit_full_hierarchical_bayes(hospitals)

    # Write tidy CSV
    fieldnames = [
        "dataset",
        "hospital_id",
        "hospital_name",
        "n_patients",
        "k_deaths",
        "raw_rate",
        "true_logit_p",
        "true_p",
        "tau_grid_val",
        "no_pool_median",
        "no_pool_lo",
        "no_pool_hi",
        "comp_pool_median",
        "comp_pool_lo",
        "comp_pool_hi",
        "bb_median",
        "bb_lo",
        "bb_hi",
        "bb_shrinkage_B",
        "hb_median",
        "hb_lo",
        "hb_hi",
        "hb_sigma_logit",
        "hb_shrinkage_B",
    ]

    rows = []

    # 1. Main 12-hospital cohort rows
    for h, hb in zip(hospitals, hb_per_hosp):
        np_lo, np_med, np_hi = beta_quantiles(1.0 + h["k"], 1.0 + h["n"] - h["k"])
        bb_lo, bb_med, bb_hi = beta_quantiles(
            bb_alpha + h["k"], bb_beta + h["n"] - h["k"]
        )
        bb_B = bb_M / (bb_M + h["n"])
        rows.append(
            {
                "dataset": "ward_mortality_12",
                "hospital_id": h["hospital_id"],
                "hospital_name": h["hospital_name"],
                "n_patients": h["n"],
                "k_deaths": h["k"],
                "raw_rate": f"{h['raw_rate']:.5f}",
                "true_logit_p": f"{h['true_logit_p']:.5f}",
                "true_p": f"{h['true_p']:.5f}",
                "tau_grid_val": f"{hb_summary['tau_mean']:.4f}",
                "no_pool_median": f"{np_med:.5f}",
                "no_pool_lo": f"{np_lo:.5f}",
                "no_pool_hi": f"{np_hi:.5f}",
                "comp_pool_median": f"{cp_med:.5f}",
                "comp_pool_lo": f"{cp_lo:.5f}",
                "comp_pool_hi": f"{cp_hi:.5f}",
                "bb_median": f"{bb_med:.5f}",
                "bb_lo": f"{bb_lo:.5f}",
                "bb_hi": f"{bb_hi:.5f}",
                "bb_shrinkage_B": f"{bb_B:.5f}",
                "hb_median": f"{hb['hb_med']:.5f}",
                "hb_lo": f"{hb['hb_lo']:.5f}",
                "hb_hi": f"{hb['hb_hi']:.5f}",
                "hb_sigma_logit": f"{hb['sigma_j_logit']:.5f}",
                "hb_shrinkage_B": f"{hb['B_j_nn']:.5f}",
            }
        )

    # 2. Pre-computed tau-grid sweep (15 tau values x 12 hospitals = 180 rows)
    tau_sweep = [
        0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.45,
        0.55, 0.65, 0.80, 1.00, 1.20, 1.35, 1.50,
    ]
    mu_grid = [-2.6 + 0.06 * i for i in range(31)]

    for tau_val in tau_sweep:
        _, _, res = conditional_logit_normal_posteriors(hospitals, tau_val, mu_grid)
        for h, r in zip(hospitals, res):
            rows.append(
                {
                    "dataset": "tau_grid_sweep",
                    "hospital_id": h["hospital_id"],
                    "hospital_name": h["hospital_name"],
                    "n_patients": h["n"],
                    "k_deaths": h["k"],
                    "raw_rate": f"{h['raw_rate']:.5f}",
                    "true_logit_p": f"{h['true_logit_p']:.5f}",
                    "true_p": f"{h['true_p']:.5f}",
                    "tau_grid_val": f"{tau_val:.2f}",
                    "no_pool_median": "",
                    "no_pool_lo": "",
                    "no_pool_hi": "",
                    "comp_pool_median": f"{cp_med:.5f}",
                    "comp_pool_lo": f"{cp_lo:.5f}",
                    "comp_pool_hi": f"{cp_hi:.5f}",
                    "bb_median": "",
                    "bb_lo": "",
                    "bb_hi": "",
                    "bb_shrinkage_B": "",
                    "hb_median": f"{r['p_med']:.5f}",
                    "hb_lo": f"{r['p_lo']:.5f}",
                    "hb_hi": f"{r['p_hi']:.5f}",
                    "hb_sigma_logit": f"{r['sigma_j_logit']:.5f}",
                    "hb_shrinkage_B": f"{r['B_j_nn']:.5f}",
                }
            )

    with open(OUT_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    # Print verification summary
    print(f"Wrote {len(rows)} rows to {OUT_PATH}")
    print(f"Total deaths: {total_k} / {total_n} ({100*total_k/total_n:.2f}%)")
    print(f"Complete pooling median: {100*cp_med:.2f}% (95% CrI: [{100*cp_lo:.2f}%, {100*cp_hi:.2f}%])")
    print(f"Beta-Binomial EB: mu_p = {bb_mu:.4f}, M = {bb_M:.2f} (alpha = {bb_alpha:.2f}, beta = {bb_beta:.2f})")
    print(
        f"Full Hierarchical Bayes: mu = {hb_summary['mu_mean']:.3f} (inv_logit = {100*inv_logit(hb_summary['mu_mean']):.2f}%), "
        f"tau = {hb_summary['tau_mean']:.3f} (med = {hb_summary['tau_med']:.3f}, "
        f"95% CrI: [{hb_summary['tau_lo']:.3f}, {hb_summary['tau_hi']:.3f}])"
    )
    print("\n12-Hospital Summary:")
    print(f"{'ID':4s} {'Hospital':28s} {'k/n':9s} {'Raw%':6s} {'True%':6s} {'BB%':6s} {'HB%':6s} {'95% HB CrI':17s} {'B_nn%':6s} {'B_bb%':6s}")
    for h, hb in zip(hospitals, hb_per_hosp):
        bb_lo, bb_med, bb_hi = beta_quantiles(bb_alpha + h["k"], bb_beta + h["n"] - h["k"])
        bb_B = bb_M / (bb_M + h["n"])
        print(
            f"{h['hospital_id']:4s} {h['hospital_name']:28s} "
            f"{h['k']:3d}/{h['n']:<4d}  "
            f"{100*h['raw_rate']:5.1f}% {100*h['true_p']:5.1f}% "
            f"{100*bb_med:5.1f}% {100*hb['hb_med']:5.1f}% "
            f"[{100*hb['hb_lo']:4.1f}%, {100*hb['hb_hi']:4.1f}%]  "
            f"{100*hb['B_j_nn']:5.1f}% {100*bb_B:5.1f}%"
        )


if __name__ == "__main__":
    main()
