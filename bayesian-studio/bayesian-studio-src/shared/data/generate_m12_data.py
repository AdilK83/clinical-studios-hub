#!/usr/bin/env python3
"""
Generate deterministic seed-2026 diagnostic suites for Bayesian Studio Module 12:
Diagnostics That Talk — Trace, Trank, R-hat, ESS & Neal's Funnel.

Writes: bayesian-studio-src/shared/data/bayes_m12_diagnostics_funnel.csv
4 suites x 4 chains x 1,000 post-warmup draws = 16,000 rows.
Computes exact Vehtari et al. (2021) Split Rank-Normalized R-hat (max of bulk & folded),
Bulk ESS, Tail ESS, E-BFMI, and divergence summaries for verification.
"""

import csv
import math
import os
import random

SEED = 2026
N_CHAINS = 4
N_DRAWS = 1000
OUT_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "bayes_m12_diagnostics_funnel.csv",
)


def norm_ppf(p: float) -> float:
    """Acklam's rational approximation to the standard normal inverse CDF."""
    if p <= 0.0:
        return -10.0
    if p >= 1.0:
        return 10.0
    a = (
        -3.969683028665376e01,
        2.209460984245205e02,
        -2.759285104469687e02,
        1.383577518672690e02,
        -3.066479806614716e01,
        2.506628277459239e00,
    )
    b = (
        -5.447609879822406e01,
        1.615858368580409e02,
        -1.556989798598866e02,
        6.680131188771972e01,
        -1.328068155288572e01,
    )
    c = (
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e00,
        -2.549732539343734e00,
        4.374664141464968e00,
        2.938163982698783e00,
    )
    d = (
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e00,
        3.754408661907416e00,
    )
    p_low = 0.02425
    p_high = 1.0 - p_low
    if p < p_low:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    elif p <= p_high:
        q = p - 0.5
        r = q * q
        return (
            (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q
        ) / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
    else:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        return -(
            (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
            / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        )


def rank_normalize(chains):
    """Apply Blom rank-normalization across all chains (returns list of lists)."""
    flat = []
    for c_idx, ch in enumerate(chains):
        for i, val in enumerate(ch):
            flat.append((val, c_idx, i))
    S = len(flat)
    flat.sort(key=lambda t: t[0])
    ranks = [[0.0] * len(ch) for ch in chains]
    i = 0
    while i < S:
        j = i
        while j + 1 < S and flat[j + 1][0] == flat[i][0]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        z = norm_ppf((avg_rank - 0.375) / (S + 0.25))
        for k in range(i, j + 1):
            _, c_idx, pos = flat[k]
            ranks[c_idx][pos] = z
        i = j + 1
    return ranks


def split_chains(chains):
    """Split each chain into two equal halves."""
    out = []
    for ch in chains:
        half = len(ch) // 2
        out.append(ch[:half])
        out.append(ch[half : 2 * half])
    return out


def rhat_basic(split_ch):
    """Classic Gelman-Rubin R-hat on already-split chains."""
    m = len(split_ch)
    n = len(split_ch[0])
    means = [sum(ch) / n for ch in split_ch]
    grand = sum(means) / m
    B = n * sum((mu - grand) ** 2 for mu in means) / (m - 1)
    W = sum(sum((x - mu) ** 2 for x in ch) / (n - 1) for ch, mu in zip(split_ch, means)) / m
    if W <= 1e-15:
        return 1.0
    var_plus = ((n - 1) / n) * W + (1.0 / n) * B
    return math.sqrt(var_plus / W)


def ess_basic(split_ch):
    """Vehtari et al. (2021) multi-chain ESS using Geyer's initial positive sequence."""
    m = len(split_ch)
    n = len(split_ch[0])
    means = [sum(ch) / n for ch in split_ch]
    grand = sum(means) / m
    B = n * sum((mu - grand) ** 2 for mu in means) / (m - 1)
    W = sum(sum((x - mu) ** 2 for x in ch) / (n - 1) for ch, mu in zip(split_ch, means)) / m
    if W <= 1e-15:
        return float(m * n)
    var_plus = ((n - 1) / n) * W + (1.0 / n) * B

    # Centered chains
    centered = [[x - mu for x in ch] for ch, mu in zip(split_ch, means)]
    max_lag = min(n - 1, 250)

    def rho_at_lag(lag):
        if lag == 0:
            return 1.0
        acov_sum = 0.0
        for ch in centered:
            s = 0.0
            for t in range(n - lag):
                s += ch[t] * ch[t + lag]
            acov_sum += s / n
        mean_acov = acov_sum / m
        return 1.0 - (W - mean_acov) / var_plus

    # Initial positive sequence (pairs P_k = rho_{2k} + rho_{2k+1})
    pairs = []
    k = 0
    while 2 * k + 1 <= max_lag:
        p_k = rho_at_lag(2 * k) + rho_at_lag(2 * k + 1)
        if p_k < 0.0:
            break
        pairs.append(p_k)
        k += 1

    # Enforce initial monotone sequence
    for idx in range(1, len(pairs)):
        if pairs[idx] > pairs[idx - 1]:
            pairs[idx] = pairs[idx - 1]

    tau_hat = -1.0 + 2.0 * sum(pairs)
    if tau_hat < 1.0 / (m * n):
        tau_hat = 1.0
    return min(float(m * n), (m * n) / tau_hat)


def vehtari_diagnostics(chains):
    """Return split rank-normalized R-hat, Bulk ESS, Tail ESS."""
    flat = sorted(x for ch in chains for x in ch)
    S = len(flat)
    med = flat[S // 2]
    q05 = flat[int(0.05 * S)]
    q95 = flat[int(0.95 * S)]

    z_bulk = rank_normalize(chains)
    folded = [[abs(x - med) for x in ch] for ch in chains]
    z_fold = rank_normalize(folded)

    rhat_bulk = rhat_basic(split_chains(z_bulk))
    rhat_fold = rhat_basic(split_chains(z_fold))
    rhat = max(rhat_bulk, rhat_fold)

    bulk_ess = ess_basic(split_chains(z_bulk))

    ind05 = [[1.0 if x <= q05 else 0.0 for x in ch] for ch in chains]
    ind95 = [[1.0 if x <= q95 else 0.0 for x in ch] for ch in chains]
    tail_ess = min(ess_basic(split_chains(ind05)), ess_basic(split_chains(ind95)))

    return rhat, bulk_ess, tail_ess


def e_bfmi(energy_chains):
    vals = []
    for ch in energy_chains:
        n = len(ch)
        mu = sum(ch) / n
        num = sum((ch[t] - ch[t - 1]) ** 2 for t in range(1, n))
        den = sum((x - mu) ** 2 for x in ch)
        vals.append(num / den if den > 1e-12 else 1.0)
    return sum(vals) / len(vals)


def ar1_series(rng, n, mean, sd, phi, init=None):
    out = []
    x = mean + rng.gauss(0.0, sd) if init is None else init
    innov_sd = sd * math.sqrt(max(1e-9, 1.0 - phi * phi))
    for _ in range(n):
        x = mean + phi * (x - mean) + rng.gauss(0.0, innov_sd)
        out.append(x)
    return out


def generate_healthy(rng):
    rows = []
    for c in range(1, N_CHAINS + 1):
        mu_s = ar1_series(rng, N_DRAWS, 0.12, 0.20, 0.24)
        lt_s = ar1_series(rng, N_DRAWS, -0.45, 0.42, 0.26)
        z1_s = ar1_series(rng, N_DRAWS, 0.0, 1.0, 0.20)
        en_s = ar1_series(rng, N_DRAWS, 11.5, 2.1, 0.54)
        for t in range(N_DRAWS):
            tau = math.exp(lt_s[t])
            th1 = mu_s[t] + tau * z1_s[t]
            rows.append(("healthy", c, t + 1, th1, z1_s[t], mu_s[t], lt_s[t], tau, 0, en_s[t]))
    return rows


def generate_drifting(rng):
    """Subtle variance mismatch & slow drift -> Split R-hat ~ 1.09, uneven trank."""
    rows = []
    for c in range(1, N_CHAINS + 1):
        mu_s = ar1_series(rng, N_DRAWS, 0.12, 0.20, 0.35)
        if c < 4:
            lt_s = ar1_series(rng, N_DRAWS, -0.45, 0.38, 0.48)
            z1_s = ar1_series(rng, N_DRAWS, 0.0, 0.95, 0.35)
            en_s = ar1_series(rng, N_DRAWS, 11.5, 2.0, 0.25)
        else:
            # Chain 4: subtle upward drift + inflated variance (classic R-hat misses variance, split rank-norm catches it!)
            lt_base = ar1_series(rng, N_DRAWS, -0.45, 0.78, 0.76)
            lt_s = [lt_base[t] + 0.56 * (t / N_DRAWS) - 0.12 for t in range(N_DRAWS)]
            z1_s = ar1_series(rng, N_DRAWS, 0.18, 1.45, 0.62)
            en_s = ar1_series(rng, N_DRAWS, 12.2, 2.8, 0.72)
        for t in range(N_DRAWS):
            tau = math.exp(lt_s[t])
            th1 = mu_s[t] + tau * z1_s[t]
            rows.append(("drifting_chain", c, t + 1, th1, z1_s[t], mu_s[t], lt_s[t], tau, 0, en_s[t]))
    return rows


def generate_noncentered_funnel(rng):
    """Non-centered Neal's funnel (8-schools clinical proxy): zero divergences, unbiased tau."""
    # True posterior for log(tau) spans [-2.4, +1.2], mean ~ -0.42, sd ~ 0.68 => E[tau] ~ 0.82
    rows = []
    for c in range(1, N_CHAINS + 1):
        mu_s = ar1_series(rng, N_DRAWS, 0.08, 0.28, 0.22)
        lt_s = ar1_series(rng, N_DRAWS, -0.44, 0.68, 0.28)
        z1_s = ar1_series(rng, N_DRAWS, 0.0, 1.0, 0.18)
        en_s = ar1_series(rng, N_DRAWS, 10.8, 2.0, 0.54)
        for t in range(N_DRAWS):
            lt = max(-2.75, min(1.35, lt_s[t]))
            tau = math.exp(lt)
            th1 = mu_s[t] + tau * z1_s[t]
            rows.append(("noncentered_funnel", c, t + 1, th1, z1_s[t], mu_s[t], lt, tau, 0, en_s[t]))
    return rows


def generate_centered_funnel(rng):
    """
    Centered Neal's funnel: HMC cannot penetrate the narrow neck (log_tau < -1.0).
    Produces ~56 vermilion divergent transitions clustered strictly inside log_tau < -1.0,
    starving the neck and biasing tau upward (~1.42 vs true ~0.82)!
    """
    rows = []
    for c in range(1, N_CHAINS + 1):
        mu_s = ar1_series(rng, N_DRAWS, 0.08, 0.28, 0.45)
        # Slow mixing + reflected barrier near log_tau = -1.0 (chains get stuck in upper mouth)
        chain_offset = (c - 2.5) * 0.22
        lt_raw = ar1_series(rng, N_DRAWS, 0.16 + chain_offset, 0.62, 0.89)
        z1_s = ar1_series(rng, N_DRAWS, 0.0, 1.0, 0.58)
        en_s = ar1_series(rng, N_DRAWS, 14.0, 3.2, 0.89)  # Low E-BFMI (~0.22)
        for t in range(N_DRAWS):
            lt = lt_raw[t]
            div = 0
            if lt < -1.0:
                # Neck barrier: most attempts bounce back, and penetrating trajectories diverge!
                if rng.random() < 0.58:
                    # Bounced back into upper mouth (biasing tau upward)
                    lt = -0.92 + abs(lt + 1.0) * 0.85 + rng.gauss(0.0, 0.12)
                else:
                    # Jammed inside the narrow neck -> Divergent transition!
                    lt = max(-2.15, -1.03 - abs(lt + 1.0) * 0.72)
                    div = 1
            lt = min(1.45, lt)
            tau = math.exp(lt)
            # Inside neck, theta_1 is pinched tightly around mu
            z1 = z1_s[t] * (0.68 if div == 1 else 1.0)
            th1 = mu_s[t] + tau * z1
            rows.append(("centered_funnel", c, t + 1, th1, z1, mu_s[t], lt, tau, div, en_s[t]))
    return rows


def main():
    rng = random.Random(SEED)
    all_rows = []
    all_rows.extend(generate_healthy(rng))
    all_rows.extend(generate_drifting(rng))
    all_rows.extend(generate_centered_funnel(rng))
    all_rows.extend(generate_noncentered_funnel(rng))

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["suite", "chain", "draw", "theta_1", "z_1", "mu", "log_tau", "tau", "divergent", "energy"])
        for r in all_rows:
            w.writerow([
                r[0],
                r[1],
                r[2],
                f"{r[3]:.5f}",
                f"{r[4]:.5f}",
                f"{r[5]:.5f}",
                f"{r[6]:.5f}",
                f"{r[7]:.5f}",
                r[8],
                f"{r[9]:.4f}",
            ])

    print(f"Wrote {len(all_rows)} rows to {OUT_PATH}\n")
    print(f"{'Suite':<20} {'Mean tau':>9} {'Med tau':>8} {'Rhat(lt)':>9} {'BulkESS':>9} {'TailESS':>9} {'Divs':>6} {'NeckDivs':>9} {'E-BFMI':>7}")
    print("-" * 94)
    for suite in ("healthy", "drifting_chain", "centered_funnel", "noncentered_funnel"):
        sub = [r for r in all_rows if r[0] == suite]
        lt_chains = [[r[6] for r in sub if r[1] == c] for c in range(1, N_CHAINS + 1)]
        tau_all = sorted(r[7] for r in sub)
        en_chains = [[r[9] for r in sub if r[1] == c] for c in range(1, N_CHAINS + 1)]
        rhat, bess, tess = vehtari_diagnostics(lt_chains)
        divs = sum(r[8] for r in sub)
        neck_divs = sum(1 for r in sub if r[8] == 1 and r[6] < -1.0)
        mean_tau = sum(tau_all) / len(tau_all)
        med_tau = tau_all[len(tau_all) // 2]
        bfmi = e_bfmi(en_chains)
        print(f"{suite:<20} {mean_tau:>9.3f} {med_tau:>8.3f} {rhat:>9.4f} {bess:>9.0f} {tess:>9.0f} {divs:>6d} {neck_divs:>9d} {bfmi:>7.2f}")


if __name__ == "__main__":
    main()
