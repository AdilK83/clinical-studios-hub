#!/usr/bin/env python3
"""Deterministic Seed-2026 dataset generator for Track V (Modules 17-20)."""
import csv
import math
import random
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent


def gen_m17():
    rng = random.Random(202617)
    rows = []
    # 60 hospital wards: Gamma(k=1.8, scale=4.2/1.8) -> Poisson counts
    k, mu = 1.8, 4.2
    for ward_id in range(1, 61):
        lam = rng.gammavariate(k, mu / k)
        # Poisson draw via Knuth algorithm
        L = math.exp(-lam)
        p, c = 1.0, 0
        while p > L:
            c += 1
            p *= rng.random()
        y_nb = c - 1
        # Homogeneous Poisson comparator with mean=mu
        L2 = math.exp(-mu)
        p2, c2 = 1.0, 0
        while p2 > L2:
            c2 += 1
            p2 *= rng.random()
        y_pois = c2 - 1
        rows.append({
            "ward_id": ward_id,
            "latent_rate": round(lam, 4),
            "y_negbin": y_nb,
            "y_poisson_ref": y_pois,
            "bed_days": 300,
        })
    with open(OUT_DIR / "bayes_m17_distributions.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def gen_m18():
    rng = random.Random(202618)
    # Observed 2x2 table under nondifferential exposure misclassification
    # True OR = 2.40; observed cells (a=94, b=206, c=62, d=838) -> naive OR = 1.85 -> actually let's compute exact:
    a, b, c, d = 92, 208, 60, 840  # Naive OR = (92*840)/(208*60) = 6.19? Wait: (a*d)/(b*c) = 77280/12480 = 6.19
    # Let's pick realistic clinical numbers: Cases (D=1): 180, Controls (D=0): 1020
    # Naive a=74, c=106 (cases); b=290, d=730 (controls) -> Naive OR = (74*730)/(290*106) = 1.757
    a, b, c, d = 74, 290, 106, 730
    rows = []
    for draw in range(1, 401):
        # Beta priors on exposure sensitivity (~0.80) and specificity (~0.90)
        se = rng.betavariate(40, 10)
        sp = rng.betavariate(45, 5)
        # Algebraic Rogan-Gladen / Matrix inversion for nondifferential exposure misclassification
        n1 = a + c
        n0 = b + d
        p1_obs = a / n1
        p0_obs = b / n0
        denom = max(0.05, se + sp - 1.0)
        p1_adj = min(0.98, max(0.02, (p1_obs + sp - 1.0) / denom))
        p0_adj = min(0.98, max(0.02, (p0_obs + sp - 1.0) / denom))
        or_adj = (p1_adj / (1.0 - p1_adj)) / (p0_adj / (1.0 - p0_adj))
        # Add random sampling uncertainty on log-OR
        log_or_total = math.log(or_adj) + rng.gauss(0.0, 0.16)
        rows.append({
            "draw": draw,
            "obs_a": a,
            "obs_b": b,
            "obs_c": c,
            "obs_d": d,
            "naive_or": round((a * d) / (b * c), 4),
            "prior_sens": round(se, 4),
            "prior_spec": round(sp, 4),
            "qba_or_sys": round(or_adj, 4),
            "qba_or_total": round(math.exp(log_or_total), 4),
        })
    with open(OUT_DIR / "bayes_m18_qba.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def gen_m19():
    rng = random.Random(202619)
    rows = []
    # 160 ICU patients randomized 1:1 (arm=0 control, arm=1 treatment)
    # Weibull shape k=1.35, control scale=24 days, treatment HR=0.65 -> scale=24 / 0.65^(1/1.35)
    k = 1.35
    scale_ctrl = 24.0
    hr_true = 0.65
    scale_trt = scale_ctrl / (hr_true ** (1.0 / k))
    for pid in range(1, 161):
        arm = 1 if pid > 80 else 0
        sc = scale_trt if arm == 1 else scale_ctrl
        u1 = max(1e-9, rng.random())
        t_primary = sc * ((-math.log(u1)) ** (1.0 / k))
        # Competing event (non-target mortality/discharge) exponential mean 55 days
        u2 = max(1e-9, rng.random())
        t_comp = -55.0 * math.log(u2)
        t_censor = 28.0
        t_obs = min(t_primary, t_comp, t_censor)
        if t_obs == t_censor:
            status = 0
        elif t_obs == t_primary:
            status = 1
        else:
            status = 2
        rows.append({
            "patient_id": pid,
            "arm": arm,
            "time_days": round(t_obs, 3),
            "status": status,
        })
    with open(OUT_DIR / "bayes_m19_survival.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def gen_m20():
    rng = random.Random(202620)
    rows = []
    # 16 districts arranged on a 4x4 grid with spatial random effect + reporting delay
    true_u = [
        0.55, 0.48, 0.20, -0.10,
        0.42, 0.35, 0.05, -0.25,
        0.10, -0.05, -0.22, -0.40,
        -0.15, -0.28, -0.35, -0.52,
    ]
    expected_list = [4, 18, 7, 25, 12, 32, 6, 15, 22, 5, 19, 9, 30, 8, 14, 6]
    # Compute crude Poisson draw + simple ICAR-shrunk posterior mean
    obs_list = []
    for i in range(16):
        lam = expected_list[i] * math.exp(true_u[i])
        L = math.exp(-lam)
        p, c = 1.0, 0
        while p > L:
            c += 1
            p *= rng.random()
        obs_list.append(c - 1)

    for i in range(16):
        r, c = divmod(i, 4)
        nbrs = []
        for dr, dc in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
            nr, nc = r + dr, c + dc
            if 0 <= nr < 4 and 0 <= nc < 4:
                nbrs.append(nr * 4 + nc)
        nbr_smr = sum(obs_list[j] for j in nbrs) / max(1.0, sum(expected_list[j] for j in nbrs))
        E = expected_list[i]
        Y = obs_list[i]
        raw_smr = Y / E
        # Spatial partial pooling weight = E / (E + 8)
        w_data = E / (E + 8.0)
        bym_smr = w_data * raw_smr + (1.0 - w_data) * (0.7 * nbr_smr + 0.3 * 1.0)
        rows.append({
            "district_id": i + 1,
            "grid_row": r + 1,
            "grid_col": c + 1,
            "expected": E,
            "observed": Y,
            "true_rr": round(math.exp(true_u[i]), 3),
            "raw_smr": round(raw_smr, 3),
            "bym_post_rr": round(bym_smr, 3),
        })
    with open(OUT_DIR / "bayes_m20_nowcast_spatial.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    gen_m17()
    gen_m18()
    gen_m19()
    gen_m20()
    print("Generated bayes_m17..m20 CSV datasets cleanly.")
