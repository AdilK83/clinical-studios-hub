#!/usr/bin/env python3
"""
Deterministic seed-2026 data generator for Module 16:
Bayesian Decision Theory & Trial Monitoring — From Posterior to Action.

Outputs:
  bayesian-studio-src/shared/data/bayes_m16_decision_monitoring.csv

Contains three tidy slices (identified by the `dataset` column):
  1. `trial_stream`    : Interim sequential trial summaries (n = 60, 120, 180, 240, 300)
                         for Promising (OR=1.75), Borderline (OR=1.32), and Futile (OR=1.05) drugs,
                         including exact Beta-Binomial posteriors and Monte Carlo PPoS.
  2. `posterior_draws` : 200 pre-computed posterior draws of (p_ctrl, p_trt, rd) per scenario & look.
  3. `loss_matrix`     : Expected loss curves across disease probability p in [0, 1] for 3 clinical
                         action profiles: Symmetrical (1:1), High-Missed-Harm / Sepsis (10:1),
                         and High-Treatment-Harm / Toxic Chemo (1:4).
"""

import csv
import math
import random
from pathlib import Path

SEED = 2026
PRIOR_A = 2.0
PRIOR_B = 2.0
P_CTRL_TRUE = 0.40
MCID = 0.05
N_FINAL = 300
LOOKS = [60, 120, 180, 240, 300]
FINAL_SUCCESS_THRESH = 0.975  # Declare efficacy at N=300 if P(RD > 0 | data) > 0.975


def normal_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def beta_diff_prob_gt(a_t: float, b_t: float, a_c: float, b_c: float, threshold: float = 0.0) -> float:
    """Analytical Normal approximation to P(Beta(a_t,b_t) - Beta(a_c,b_c) > threshold).
    Accurate to <0.001 for n_arm >= 30 (a+b >= 34)."""
    mu_t = a_t / (a_t + b_t)
    var_t = (a_t * b_t) / ((a_t + b_t) ** 2 * (a_t + b_t + 1.0))
    mu_c = a_c / (a_c + b_c)
    var_c = (a_c * b_c) / ((a_c + b_c) ** 2 * (a_c + b_c + 1.0))
    diff_mu = mu_t - mu_c
    diff_sd = math.sqrt(var_t + var_c)
    if diff_sd <= 0:
        return 1.0 if diff_mu > threshold else 0.0
    return 1.0 - normal_cdf((threshold - diff_mu) / diff_sd)


def rbinom(rng: random.Random, n: int, p: float) -> int:
    return sum(1 for _ in range(n) if rng.random() < p)


def compute_ppos(
    rng: random.Random,
    y_c: int,
    y_t: int,
    n_arm: int,
    n_final_arm: int,
    n_sim: int = 4000,
) -> float:
    a_c = PRIOR_A + y_c
    b_c = PRIOR_B + (n_arm - y_c)
    a_t = PRIOR_A + y_t
    b_t = PRIOR_B + (n_arm - y_t)
    n_rem_arm = n_final_arm - n_arm

    if n_rem_arm <= 0:
        p_final = beta_diff_prob_gt(a_t, b_t, a_c, b_c, 0.0)
        return 1.0 if p_final > FINAL_SUCCESS_THRESH else 0.0

    successes = 0
    for _ in range(n_sim):
        p_c = rng.betavariate(a_c, b_c)
        p_t = rng.betavariate(a_t, b_t)
        yc_rem = rbinom(rng, n_rem_arm, p_c)
        yt_rem = rbinom(rng, n_rem_arm, p_t)
        p_fin = beta_diff_prob_gt(
            a_t + yt_rem,
            b_t + (n_rem_arm - yt_rem),
            a_c + yc_rem,
            b_c + (n_rem_arm - yc_rem),
            0.0,
        )
        if p_fin > FINAL_SUCCESS_THRESH:
            successes += 1
    return successes / n_sim


def p_trt_from_or(p_ctrl: float, odds_ratio: float) -> float:
    odds_c = p_ctrl / (1.0 - p_ctrl)
    odds_t = odds_c * odds_ratio
    return odds_t / (1.0 + odds_t)


def main() -> None:
    data_rng = random.Random(SEED)
    mc_rng = random.Random(SEED + 1000)

    scenarios = [
        ("promising", "Promising Drug (OR = 1.75)", 1.75),
        ("borderline", "Borderline Drug (OR = 1.45)", 1.45),
        ("futile", "Futile Drug (OR = 1.05)", 1.05),
    ]

    fieldnames = [
        "dataset",
        "scenario",
        "scenario_label",
        "true_or",
        "n_total",
        "n_arm",
        "y_ctrl",
        "y_trt",
        "rd_obs",
        "rd_post_mean",
        "rd_post_sd",
        "rd_ci_lo",
        "rd_ci_hi",
        "prob_gt_0",
        "prob_gt_mcid",
        "ppos",
        "stopping_status",
        "draw_id",
        "p_ctrl_draw",
        "p_trt_draw",
        "rd_draw",
        "profile",
        "profile_label",
        "loss_fn",
        "loss_fp",
        "harm_ratio_fn_fp",
        "threshold_pt",
        "p_disease",
        "el_treat",
        "el_wait",
        "optimal_action",
        "expected_loss_opt",
    ]

    rows = []
    n_final_arm = N_FINAL // 2

    # Common Random Numbers (CRN) from seed 2026 in 1:1 randomized pairs:
    # all 3 drugs evaluated on the exact same 150 control + 150 treatment patient draws
    u_ctrl = []
    u_trt = []
    for _ in range(n_final_arm):
        u_ctrl.append(data_rng.random())
        u_trt.append(data_rng.random())
    ctrl_outcomes = [1 if u < P_CTRL_TRUE else 0 for u in u_ctrl]

    print("=== Module 16 Seed-2026 Trial Stream Summary (Common Random Numbers) ===")
    for sc_key, sc_label, true_or in scenarios:
        p_t_true = p_trt_from_or(P_CTRL_TRUE, true_or)
        trt_outcomes = [1 if u < p_t_true else 0 for u in u_trt]

        print(f"\nScenario: {sc_label} (true p_ctrl={P_CTRL_TRUE:.3f}, p_trt={p_t_true:.4f}, RD={p_t_true - P_CTRL_TRUE:+.4f})")
        for n_tot in LOOKS:
            n_arm = n_tot // 2
            y_c = sum(ctrl_outcomes[:n_arm])
            y_t = sum(trt_outcomes[:n_arm])
            rd_obs = (y_t / n_arm) - (y_c / n_arm)

            a_c, b_c = PRIOR_A + y_c, PRIOR_B + (n_arm - y_c)
            a_t, b_t = PRIOR_A + y_t, PRIOR_B + (n_arm - y_t)

            # Exact posterior moments
            mu_c = a_c / (a_c + b_c)
            var_c = (a_c * b_c) / ((a_c + b_c) ** 2 * (a_c + b_c + 1.0))
            mu_t = a_t / (a_t + b_t)
            var_t = (a_t * b_t) / ((a_t + b_t) ** 2 * (a_t + b_t + 1.0))
            rd_mean = mu_t - mu_c
            rd_sd = math.sqrt(var_t + var_c)

            # Draw 2000 samples for exact empirical quantiles and store 200 in CSV
            draws_c = [mc_rng.betavariate(a_c, b_c) for _ in range(2000)]
            draws_t = [mc_rng.betavariate(a_t, b_t) for _ in range(2000)]
            draws_rd = [t - c for t, c in zip(draws_t, draws_c)]
            sorted_rd = sorted(draws_rd)
            ci_lo = sorted_rd[int(0.025 * len(sorted_rd))]
            ci_hi = sorted_rd[int(0.975 * len(sorted_rd))]
            prob_gt_0 = beta_diff_prob_gt(a_t, b_t, a_c, b_c, 0.0)
            prob_gt_mcid = beta_diff_prob_gt(a_t, b_t, a_c, b_c, MCID)

            ppos = compute_ppos(mc_rng, y_c, y_t, n_arm, n_final_arm, n_sim=4000)

            if n_tot < N_FINAL:
                if ppos >= 0.95:
                    status = "Stop for Success"
                elif ppos <= 0.10:
                    status = "Stop for Futility"
                else:
                    status = "Continue Enrolling"
            else:
                status = "Final Efficacy Declared" if prob_gt_0 > FINAL_SUCCESS_THRESH else "Final Trial Negative"

            print(
                f"  n={n_tot:3d} | y_c={y_c:2d}/{n_arm:3d}, y_t={y_t:2d}/{n_arm:3d} | "
                f"RD_post={rd_mean:+.4f} (SD={rd_sd:.4f}) | "
                f"P(>0)={100*prob_gt_0:5.1f}% | P(>MCID)={100*prob_gt_mcid:5.1f}% | "
                f"PPoS={100*ppos:5.1f}% -> {status}"
            )

            rows.append({
                "dataset": "trial_stream",
                "scenario": sc_key,
                "scenario_label": sc_label,
                "true_or": f"{true_or:.2f}",
                "n_total": n_tot,
                "n_arm": n_arm,
                "y_ctrl": y_c,
                "y_trt": y_t,
                "rd_obs": f"{rd_obs:.5f}",
                "rd_post_mean": f"{rd_mean:.5f}",
                "rd_post_sd": f"{rd_sd:.5f}",
                "rd_ci_lo": f"{ci_lo:.5f}",
                "rd_ci_hi": f"{ci_hi:.5f}",
                "prob_gt_0": f"{prob_gt_0:.5f}",
                "prob_gt_mcid": f"{prob_gt_mcid:.5f}",
                "ppos": f"{ppos:.5f}",
                "stopping_status": status,
            })

            for idx in range(200):
                rows.append({
                    "dataset": "posterior_draws",
                    "scenario": sc_key,
                    "scenario_label": sc_label,
                    "true_or": f"{true_or:.2f}",
                    "n_total": n_tot,
                    "n_arm": n_arm,
                    "draw_id": idx + 1,
                    "p_ctrl_draw": f"{draws_c[idx]:.5f}",
                    "p_trt_draw": f"{draws_t[idx]:.5f}",
                    "rd_draw": f"{draws_rd[idx]:.5f}",
                })

    # Dataset 2: Decision Loss Matrix Table (3 clinical action profiles)
    profiles = [
        ("symmetrical", "Symmetrical (1:1 Neutral)", 1.0, 1.0),
        ("sepsis_high_fn", "High-Missed-Harm / Sepsis (10:1 FN:FP)", 10.0, 1.0),
        ("chemo_high_fp", "High-Treatment-Harm / Toxic Chemo (1:4 FN:FP)", 1.0, 4.0),
    ]

    print("\n=== Clinical Action Profiles (Threshold p_t = L_FP / (L_FN + L_FP)) ===")
    for prof_key, prof_label, loss_fn, loss_fp in profiles:
        pt = loss_fp / (loss_fn + loss_fp)
        ratio = loss_fn / loss_fp
        print(f"  {prof_label:46s} | L_FN={loss_fn:4.1f}, L_FP={loss_fp:4.1f} | p_t = {100*pt:5.1f}%")
        for step in range(51):
            p = step * 0.02
            el_treat = (1.0 - p) * loss_fp
            el_wait = p * loss_fn
            opt_act = "Treat" if el_treat <= el_wait else "Withhold"
            el_opt = min(el_treat, el_wait)
            rows.append({
                "dataset": "loss_matrix",
                "profile": prof_key,
                "profile_label": prof_label,
                "loss_fn": f"{loss_fn:.2f}",
                "loss_fp": f"{loss_fp:.2f}",
                "harm_ratio_fn_fp": f"{ratio:.4f}",
                "threshold_pt": f"{pt:.5f}",
                "p_disease": f"{p:.2f}",
                "el_treat": f"{el_treat:.5f}",
                "el_wait": f"{el_wait:.5f}",
                "optimal_action": opt_act,
                "expected_loss_opt": f"{el_opt:.5f}",
            })

    out_path = Path(__file__).resolve().parent / "bayes_m16_decision_monitoring.csv"
    with out_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow(r)

    print(f"\nWrote {len(rows)} rows to {out_path}")


if __name__ == "__main__":
    main()
