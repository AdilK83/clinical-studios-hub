#!/usr/bin/env python3
"""
Deterministic Seed-2026 Data Generator for Bayesian Studio Module 09:
Why We Sample — The Curse of Dimensionality & The Typical Set.

Generates:
  1. shared/data/bayes_m09_typical_set.csv
     Exact analytical + 10,000-draw simulated radial distributions for
     standard multivariate Gaussians N(0, I_D) across D = 1, 2, 5, 10, 25, 50, 100.
  2. shared/data/bayes_m09_grid_explosion.csv
     Grid evaluation count (100^D), memory, runtime, outer-5% hypercube crust
     volume fraction (1 - 0.90^D), and probability mass within r <= 1 of mode
     for D = 1..50.
"""

import csv
import math
import os
import random

SEED = 2026
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def chi_pdf(r: float, d: int) -> float:
    """Exact Chi(D) probability density for radial norm ||x|| of N(0, I_D)."""
    if r <= 0.0:
        if d == 1:
            return math.sqrt(2.0 / math.pi)
        return 0.0
    log_p = (
        (1.0 - 0.5 * d) * math.log(2.0)
        - math.lgamma(0.5 * d)
        + (d - 1.0) * math.log(r)
        - 0.5 * r * r
    )
    return math.exp(log_p)


def log_mvn_density(r: float, d: int) -> float:
    """Exact log-density of N(0, I_D) evaluated at radius r."""
    return -0.5 * d * math.log(2.0 * math.pi) - 0.5 * r * r


def regularized_lower_gamma(s: float, x: float) -> float:
    """P(s, x) = gamma(s, x) / Gamma(s) via series expansion (exact for x <= s+1)."""
    if x <= 0.0:
        return 0.0
    # Series works rapidly for x = 0.5 and all s >= 0.5
    term = 1.0 / s
    total = term
    for k in range(1, 200):
        term *= x / (s + k)
        total += term
        if term < 1e-16 * total:
            break
    log_pref = s * math.log(x) - x - math.lgamma(s)
    return math.exp(log_pref) * total


def main() -> None:
    rng = random.Random(SEED)
    dims = [1, 2, 5, 10, 25, 50, 100]
    n_sim = 10000

    # Radial grid: 0.0 to 14.0 in steps of 0.1 (141 points)
    dr = 0.1
    radii = [round(i * dr, 4) for i in range(141)]

    typical_rows = []
    print("=== Module 09 Analytical + Seed-2026 Simulated Radial Summary ===")
    for d in dims:
        # Simulate 10,000 draws from N(0, I_D)
        sim_r = []
        for _ in range(n_sim):
            sq = 0.0
            for _ in range(d):
                z = rng.gauss(0.0, 1.0)
                sq += z * z
            sim_r.append(math.sqrt(sq))

        mean_sim = sum(sim_r) / n_sim
        sd_sim = math.sqrt(sum((x - mean_sim) ** 2 for x in sim_r) / (n_sim - 1))
        frac_r1 = sum(1 for x in sim_r if x <= 1.0) / n_sim
        frac_r2 = sum(1 for x in sim_r if x <= 2.0) / n_sim
        r_mode = math.sqrt(max(0, d - 1))
        p_exact_r1 = regularized_lower_gamma(0.5 * d, 0.5)

        # Bin simulated radii into histogram matching radii grid (bin width dr = 0.1)
        counts = [0] * len(radii)
        for val in sim_r:
            idx = int(round(val / dr))
            if 0 <= idx < len(radii):
                counts[idx] += 1

        print(
            f"D={d:3d} | r_mode={r_mode:5.2f} | sim_mean={mean_sim:5.2f} (SD={sd_sim:.2f}) "
            f"| sim P(r<=1)={frac_r1*100:6.3f}% (exact={p_exact_r1*100:8.5f}%) "
            f"| sim P(r<=2)={frac_r2*100:6.3f}%"
        )

        for idx, r in enumerate(radii):
            log_dens = log_mvn_density(r, d)
            dens_norm = math.exp(-0.5 * r * r)  # normalized to 1 at r = 0
            shell_vol = (r ** (d - 1)) if (r > 0.0 or d == 1) else 0.0
            log_shell_vol = (d - 1.0) * math.log(r) if r > 0.0 else (0.0 if d == 1 else float("-inf"))
            mass_dens = chi_pdf(r, d)
            # Half-bin correction at r = 0
            bin_width = 0.5 * dr if idx == 0 else dr
            emp_dens = counts[idx] / (n_sim * bin_width)

            typical_rows.append(
                {
                    "dimension": d,
                    "radius": f"{r:.2f}",
                    "log_density": f"{log_dens:.6f}",
                    "density_norm": f"{dens_norm:.8e}",
                    "log_shell_volume": f"{log_shell_vol:.6f}" if math.isfinite(log_shell_vol) else "-Inf",
                    "shell_volume_factor": f"{shell_vol:.8e}",
                    "mass_density": f"{mass_dens:.8e}",
                    "sim_empirical_density": f"{emp_dens:.6f}",
                    "r_mode_theory": f"{r_mode:.4f}",
                    "r_mean_sim": f"{mean_sim:.4f}",
                    "frac_within_r1": f"{frac_r1:.6f}",
                    "seed": SEED,
                }
            )

    typical_path = os.path.join(OUT_DIR, "bayes_m09_typical_set.csv")
    with open(typical_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(typical_rows[0].keys()))
        writer.writeheader()
        writer.writerows(typical_rows)

    # Grid explosion table for D = 1..50 (100 bins per dimension)
    grid_rows = []
    bins = 100
    for d in range(1, 51):
        log10_evals = 2 * d
        evals_sci = f"1e+{log10_evals}" if log10_evals >= 12 else str(bins**d)
        # 8 bytes per float64 -> GB = 8 * 10^(2D - 9)
        log10_mem_gb = math.log10(8.0) + 2 * d - 9.0
        # Runtime at 1 billion (1e9) evaluations/sec -> sec = 10^(2D - 9)
        log10_runtime_sec = 2 * d - 9.0
        crust_5pct = 1.0 - (0.90**d)
        r_mode = math.sqrt(d - 1)
        p_r1 = regularized_lower_gamma(0.5 * d, 0.5)

        grid_rows.append(
            {
                "dimension": d,
                "bins_per_dim": bins,
                "grid_evals": evals_sci,
                "log10_grid_evals": log10_evals,
                "log10_memory_gb": f"{log10_mem_gb:.4f}",
                "log10_runtime_sec": f"{log10_runtime_sec:.4f}",
                "outer_5pct_crust_frac": f"{crust_5pct:.8f}",
                "typical_set_mode_r": f"{r_mode:.4f}",
                "exact_prob_within_r1": f"{p_r1:.8e}",
                "seed": SEED,
            }
        )

    grid_path = os.path.join(OUT_DIR, "bayes_m09_grid_explosion.csv")
    with open(grid_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(grid_rows[0].keys()))
        writer.writeheader()
        writer.writerows(grid_rows)

    # Extra verification for Stage 6 (p = 45 biomarkers)
    p_45_r1 = regularized_lower_gamma(45.0 / 2.0, 0.5)
    p_45_r2 = regularized_lower_gamma(45.0 / 2.0, 2.0)
    print(f"\n=== Stage 6 Verification (p = 45 biomarkers) ===")
    print(f"r_mode = sqrt(44) = {math.sqrt(44):.4f}, sqrt(45) = {math.sqrt(45):.4f}")
    print(f"Exact P(||theta - theta_MAP|| <= 1) = {p_45_r1:.4e}")
    print(f"Exact P(||theta - theta_MAP|| <= 2) = {p_45_r2:.4e}")
    print(f"Hypercube outer 5% crust at D = 45: {(1 - 0.90**45)*100:.4f}%")
    print(f"Wrote {len(typical_rows)} rows to {typical_path}")
    print(f"Wrote {len(grid_rows)} rows to {grid_path}")


if __name__ == "__main__":
    main()
