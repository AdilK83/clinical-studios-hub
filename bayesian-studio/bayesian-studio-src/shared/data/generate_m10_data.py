#!/usr/bin/env python3
"""
Deterministic Seed-2026 Data Generator for Module 10:
Metropolis-Hastings Random Walk — Animated Particles & Proposal Tuning

Pure Python stdlib (zero external dependencies).
Outputs:
  bayesian-studio-src/shared/data/bayes_m10_mh_walk.csv
"""

import csv
import math
import random
from pathlib import Path

SEED = 2026
N_STEPS = 1500
RHO_VALLEY = 0.92


def log_target(theta1: float, theta2: float, target: str) -> float:
    if target == "round_bowl":
        return -0.5 * (theta1 * theta1 + theta2 * theta2) - math.log(2.0 * math.pi)
    elif target == "correlated_valley":
        rho = RHO_VALLEY
        inv_1mr2 = 1.0 / (1.0 - rho * rho)
        q = theta1 * theta1 - 2.0 * rho * theta1 * theta2 + theta2 * theta2
        return -0.5 * inv_1mr2 * q - math.log(2.0 * math.pi * math.sqrt(1.0 - rho * rho))
    elif target == "twin_peaks":
        s2 = 0.55 * 0.55
        c = -math.log(2.0 * math.pi * s2)
        lp1 = c - 0.5 * ((theta1 + 2.0) ** 2 + (theta2 + 2.0) ** 2) / s2
        lp2 = c - 0.5 * ((theta1 - 2.0) ** 2 + (theta2 - 2.0) ** 2) / s2
        m = max(lp1, lp2)
        return math.log(0.5) + m + math.log(math.exp(lp1 - m) + math.exp(lp2 - m))
    else:
        raise ValueError(f"Unknown target: {target}")


def run_mh_chain(
    target: str,
    sigma_prop: float,
    n_steps: int,
    start: tuple[float, float],
    rng: random.Random,
):
    rows = []
    t1, t2 = start
    lp_curr = log_target(t1, t2, target)
    for step in range(1, n_steps + 1):
        p1 = t1 + rng.gauss(0.0, sigma_prop)
        p2 = t2 + rng.gauss(0.0, sigma_prop)
        lp_prop = log_target(p1, p2, target)
        u = max(1e-15, rng.random())
        if math.log(u) < (lp_prop - lp_curr):
            t1, t2 = p1, p2
            lp_curr = lp_prop
            acc = 1
        else:
            acc = 0
        rows.append((step, t1, t2, p1, p2, lp_curr, acc))
    return rows


def autocorr_and_ess(x: list[float], max_lag: int = 80):
    n = len(x)
    mean_x = sum(x) / n
    xc = [v - mean_x for v in x]
    var = sum(v * v for v in xc) / n
    if var < 1e-12:
        return 1.0, 1.0
    acf = []
    for k in range(1, min(max_lag, n - 1) + 1):
        c_k = sum(xc[i] * xc[i + k] for i in range(n - k)) / (n * var)
        acf.append(c_k)
    # Geyer initial positive sequence (sum pairs while positive)
    tau = 1.0
    for k in range(0, len(acf) - 1, 2):
        pair_sum = acf[k] + acf[k + 1]
        if pair_sum <= 0.0:
            break
        tau += 2.0 * pair_sum
    ess = n / max(1.0, tau)
    return acf[0], ess


def build_exact_contours():
    """Exact 2D contour coordinates (50%, 80%, 95% HPD ellipses / twin-peak rings)."""
    rows = []
    masses = [(0.50, "50%"), (0.80, "80%"), (0.95, "95%")]
    n_pts = 48
    angles = [2.0 * math.pi * i / n_pts for i in range(n_pts)]

    # 1. Round bowl
    for mass, label in masses:
        r = math.sqrt(-2.0 * math.log(1.0 - mass))
        for idx, a in enumerate(angles, start=1):
            t1 = r * math.cos(a)
            t2 = r * math.sin(a)
            lp = log_target(t1, t2, "round_bowl")
            rows.append(("contour", "round_bowl", label, "", idx, t1, t2, "", "", lp, "", mass))

    # 2. Correlated valley (rho = 0.92)
    s_major = math.sqrt(1.0 + RHO_VALLEY)
    s_minor = math.sqrt(1.0 - RHO_VALLEY)
    inv_s2 = 1.0 / math.sqrt(2.0)
    for mass, label in masses:
        r = math.sqrt(-2.0 * math.log(1.0 - mass))
        for idx, a in enumerate(angles, start=1):
            u = r * s_major * math.cos(a)
            v = r * s_minor * math.sin(a)
            t1 = inv_s2 * (u - v)
            t2 = inv_s2 * (u + v)
            lp = log_target(t1, t2, "correlated_valley")
            rows.append(("contour", "correlated_valley", label, "", idx, t1, t2, "", "", lp, "", mass))

    # 3. Twin peaks
    sigma_tp = 0.55
    for comp_name, (mx, my) in [("peak_a", (-2.0, -2.0)), ("peak_b", (2.0, 2.0))]:
        for mass, label in masses:
            r = sigma_tp * math.sqrt(-2.0 * math.log(1.0 - mass))
            for idx, a in enumerate(angles, start=1):
                t1 = mx + r * math.cos(a)
                t2 = my + r * math.sin(a)
                lp = log_target(t1, t2, "twin_peaks")
                rows.append(("contour", "twin_peaks", f"{comp_name}_{label}", "", idx, t1, t2, "", "", lp, "", mass))

    return rows


def main():
    rng = random.Random(SEED)
    out_path = Path(__file__).resolve().parent / "bayes_m10_mh_walk.csv"

    configs = [
        ("round_bowl", "too_small", 0.05, (-2.5, 2.0)),
        ("round_bowl", "goldilocks", 1.65, (-2.5, 2.0)),
        ("round_bowl", "too_large", 8.00, (-2.5, 2.0)),
        ("correlated_valley", "isotropic_valley", 1.65, (-2.2, -2.0)),
        ("twin_peaks", "trapped_mode", 0.65, (-2.0, -2.0)),
    ]

    all_rows = []
    print("=== Module 10 Pre-Computed Chains (Seed 2026, N = 1,500 steps) ===")
    for target, regime, sigma_prop, start in configs:
        chain = run_mh_chain(target, sigma_prop, N_STEPS, start, rng)
        t1_all = [r[1] for r in chain]
        t1_post = t1_all[250:]
        acc_rate = 100.0 * sum(r[6] for r in chain) / len(chain)
        lag1, ess = autocorr_and_ess(t1_post)
        m1 = sum(t1_post) / len(t1_post)
        sd1 = math.sqrt(sum((v - m1) ** 2 for v in t1_post) / (len(t1_post) - 1))
        print(
            f"  {target:18s} | {regime:16s} | sigma={sigma_prop:4.2f} | "
            f"acc={acc_rate:5.1f}% | lag1_acf={lag1:+.3f} | ESS(post-250)={ess:6.1f} | "
            f"mean(t1)={m1:+.3f} | sd(t1)={sd1:.3f}"
        )
        for step, t1, t2, p1, p2, lp, acc in chain:
            all_rows.append((
                "chain",
                target,
                regime,
                f"{sigma_prop:.2f}",
                step,
                f"{t1:.6f}",
                f"{t2:.6f}",
                f"{p1:.6f}",
                f"{p2:.6f}",
                f"{lp:.6f}",
                acc,
                "",
            ))

    contour_rows = build_exact_contours()
    for r in contour_rows:
        all_rows.append((
            r[0], r[1], r[2], r[3], r[4],
            f"{r[5]:.6f}", f"{r[6]:.6f}", r[7], r[8], f"{r[9]:.6f}", r[10], f"{r[11]:.2f}"
        ))

    header = [
        "record_type",
        "target",
        "regime",
        "sigma_prop",
        "step",
        "theta1",
        "theta2",
        "prop_theta1",
        "prop_theta2",
        "log_p",
        "accepted",
        "contour_mass",
    ]

    with out_path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(all_rows)

    print(f"\nWrote {len(all_rows)} rows ({out_path.stat().st_size:,} bytes) to {out_path}")


if __name__ == "__main__":
    main()
