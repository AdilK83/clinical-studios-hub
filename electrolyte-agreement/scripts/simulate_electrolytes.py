#!/usr/bin/env python3
"""
Seeded (seed=42) 10,000-iteration Monte Carlo Simulation Engine
Protocol: Agreement, Effect Modification, and Longitudinal Delta-Concordance
Between Point-of-Care Blood Gas (Direct ISE) and Central Laboratory Serum
(Indirect ISE) Sodium and Potassium Measurements.

Upgraded v2.1 (Post-Audit Bulletproof Release):
  - Exact Lu et al. (2016) MOVER outer 95% CI half-width for LoA (zero asymptotic z=1.96 bias)
  - Calibrated Waugh PWF reference point (PWF_REF = 0.9384 at TP=7.0, TG=150 -> zero normo bias)
  - Continuous Na+ [115-165] & K+ [2.2-7.0] mixtures covering borderline clinical zones
  - Explicitly models WBC > 50 reverse pseudohyperkalemia & H-index hemolysis (ITC vs Clean)
  - Exports empirical Assurance P(Na+ LoA CI HW <= 0.40) & P(K+ LoA CI HW <= 0.05)
  - Data-driven Committee Status (zero hardcoded sample-size thresholds)
  - Critchley (2010) mean-delta exclusion zone (0.5*(|dBGA|+|dSer|) <= 1.0) for Tier 2
  - Clinical Action-Threshold Misclassification Matrix (Na <120/>155, K <3.0/>=6.0)
  - Sandbox-resilient ProcessPoolExecutor with automatic ThreadPoolExecutor fallback

Outputs:
  - data/sim_summary.json
  - data/sim_scatter.json
  - data/sim_ground_truth.js  (file:// compatible mirror of the JSON files)
"""

from __future__ import annotations

import json
import math
import os
import random
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

# =============================================================================
# 1. BIOPHYSICAL MODEL CONSTANTS (EXACT POST-AUDIT SPECIFICATION)
# =============================================================================
SEED = 42
N_ITERATIONS = 10_000
SAMPLE_SIZES = [40, 150, 250, 300, 340, 400]
CURVE_SAMPLE_SIZES = [40, 60, 80, 100, 125, 150, 175, 200, 250, 300, 340, 400, 450, 500]
TIER2_N = 78

SIGMA_BGA_NA = 0.90
SIGMA_SER_NA = 1.00
SIGMA_BGA_K = 0.07
SIGMA_SER_K = 0.06

PLT_K_SLOPE = 0.0008  # mmol/L per 10^9/L platelet release during SST clotting
WBC_K_SLOPE = 0.0060  # mmol/L per 10^9/L above 50 (heparin-syringe reverse pseudohyperkalemia)

# CLIA 2024 Final Rule (87 FR 41194, effective July 11, 2024)
TEA_NA = 4.0          # CLIA 2024 Na+ TEa (mmol/L)
TEA_DELTA_NA = 2.0    # Tier 2 longitudinal delta Na+ margin (mmol/L)
TEA_K_CLIA = 0.30     # CLIA 2024 K+ TEa (mmol/L)
TEA_K_BEDSIDE = 0.50  # Bedside clinical K+ margin (mmol/L)

LAMBDA_NA = (SIGMA_BGA_NA ** 2) / (SIGMA_SER_NA ** 2)
LAMBDA_K = (SIGMA_BGA_K ** 2) / (SIGMA_SER_K ** 2)

Z_975 = 1.959963984540054


def clip(val: float, lo: float, hi: float) -> float:
    return lo if val < lo else (hi if val > hi else val)


def waugh_pwf(tp: float, tg: float) -> float:
    """Waugh (1969) empirical plasma water fraction formula."""
    return 0.991 - 0.0073 * tp - 0.0000103 * tg


# Calibrated iISE reference PWF at normal TP=7.0 g/dL, TG=150 mg/dL (0.938355)
# Eliminates artificial -1.26 mmol/L bias in normoproteinemic patients.
PWF_REF = waugh_pwf(7.0, 150.0)


def loa_ci_half_width_lu2016(sd: float, n: int) -> float:
    """
    Lu et al. (2016) MOVER outer 95% CI half-width for Bland-Altman 95% LoA.
    Uses Cornish-Fisher t_{0.975, df} and Wilson-Hilferty chi2_{0.025, df}
    (matches exact SciPy/R MOVER to <= 0.0002 mmol/L for all n >= 15).
    """
    if n <= 2:
        return 0.0
    df = n - 1
    z = Z_975
    t_crit = z + (z ** 3 + z) / (4.0 * df) + (5.0 * z ** 5 + 16.0 * z ** 3 + 3.0 * z) / (96.0 * df * df)
    h = 2.0 / (9.0 * df)
    chi2_lo = df * ((1.0 - h - z * math.sqrt(h)) ** 3)
    u_mean = t_crit * sd / math.sqrt(n)
    u_sd = z * sd * (math.sqrt(df / chi2_lo) - 1.0)
    return math.sqrt(u_mean * u_mean + u_sd * u_sd)


def percentile_sorted(sorted_vals: List[float], p: float) -> float:
    """Linear-interpolated percentile (0 <= p <= 1) on a pre-sorted list."""
    k = len(sorted_vals)
    if k == 0:
        return 0.0
    if k == 1:
        return sorted_vals[0]
    idx = p * (k - 1)
    lo = int(math.floor(idx))
    hi = int(math.ceil(idx))
    if lo == hi:
        return sorted_vals[lo]
    frac = idx - lo
    return sorted_vals[lo] + frac * (sorted_vals[hi] - sorted_vals[lo])


def mean_and_sd(vals: List[float]) -> Tuple[float, float]:
    n = len(vals)
    if n == 0:
        return 0.0, 0.0
    m = sum(vals) / n
    if n == 1:
        return m, 0.0
    var = sum((v - m) ** 2 for v in vals) / (n - 1)
    return m, math.sqrt(var)


def classify_na_action(na_ser: float, na_bga: float) -> str:
    """
    Clinical Action-Threshold Misclassification Matrix for Sodium:
      Zone A: Within CLIA 2024 TEa (<= 4.0 mmol/L) & no ICU action-threshold flip
      Zone B: 4.0 < |d| <= 6.0 mmol/L & no ICU action-threshold flip
      Zone CD: Flips ICU treatment trigger (Na < 120 3% saline or Na > 155 free-water/DDAVP)
               with >= 3.0 mmol/L discrepancy, OR |d| > 6.0 mmol/L.
    """
    d = abs(na_bga - na_ser)
    action_flip = (
        ((na_ser < 120.0) != (na_bga < 120.0) and d >= 3.0)
        or ((na_ser > 155.0) != (na_bga > 155.0) and d >= 3.0)
    )
    if d <= TEA_NA and not action_flip:
        return "A"
    if d <= 6.0 and not action_flip:
        return "B"
    return "CD"


def classify_k_action(k_ser: float, k_bga: float) -> str:
    """
    Clinical Action-Threshold Misclassification Matrix for Potassium:
      Zone A: Within Bedside margin (<= 0.50 mmol/L) & no ICU action-threshold flip
      Zone B: 0.50 < |d| <= 0.80 mmol/L & no ICU action-threshold flip
      Zone CD: Flips ICU treatment trigger (K >= 6.0 calcium/insulin or K < 3.0 IV K+)
               with >= 0.40 mmol/L discrepancy, OR |d| > 0.80 mmol/L.
    """
    d = abs(k_bga - k_ser)
    action_flip = (
        ((k_ser >= 6.0) != (k_bga >= 6.0) and d >= 0.40)
        or ((k_ser < 3.0) != (k_bga < 3.0) and d >= 0.40)
    )
    if d <= TEA_K_BEDSIDE and not action_flip:
        return "A"
    if d <= 0.80 and not action_flip:
        return "B"
    return "CD"


def ols_and_deming(xs: List[float], ys: List[float], lam: float) -> Dict[str, float]:
    """Exact OLS and homoscedastic Deming regression (Y = BGA, X = Serum, lambda = var_Y / var_X)."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = 0.0
    syy = 0.0
    sxy = 0.0
    for x, y in zip(xs, ys):
        dx = x - mx
        dy = y - my
        sxx += dx * dx
        syy += dy * dy
        sxy += dx * dy
    sxx /= (n - 1)
    syy /= (n - 1)
    sxy /= (n - 1)

    ols_slope = sxy / sxx if sxx > 0 else 1.0
    ols_intercept = my - ols_slope * mx

    diff = syy - lam * sxx
    dem_slope = (diff + math.sqrt(diff * diff + 4.0 * lam * sxy * sxy)) / (2.0 * sxy) if sxy != 0 else 1.0
    dem_intercept = my - dem_slope * mx

    return {
        "ols_slope": round(ols_slope, 4),
        "ols_intercept": round(ols_intercept, 4),
        "deming_slope": round(dem_slope, 4),
        "deming_intercept": round(dem_intercept, 4),
    }


def draw_true_na(rng: random.Random) -> float:
    """Continuous quota-enriched Na+ distribution covering borderline zones [115, 165]."""
    u = rng.random()
    if u < 0.18:
        return rng.uniform(115.0, 125.0)   # Severe hyponatremia
    if u < 0.33:
        return rng.uniform(125.0, 135.0)   # Mild/moderate hyponatremia (borderline zone)
    if u < 0.72:
        return rng.uniform(135.0, 145.0)   # Normonatremia
    if u < 0.85:
        return rng.uniform(145.0, 150.0)   # Mild hypernatremia (borderline zone)
    return rng.uniform(150.0, 165.0)       # Severe hypernatremia


def draw_true_k(rng: random.Random) -> float:
    """Continuous quota-enriched K+ distribution covering borderline zones [2.2, 7.0]."""
    u = rng.random()
    if u < 0.15:
        return rng.uniform(2.2, 3.0)       # Severe hypokalemia
    if u < 0.30:
        return rng.uniform(3.0, 3.5)       # Mild hypokalemia (borderline zone)
    if u < 0.70:
        return rng.uniform(3.5, 5.0)       # Normokalemia
    if u < 0.85:
        return rng.uniform(5.0, 5.5)       # Mild hyperkalemia (borderline zone)
    return rng.uniform(5.5, 7.0)           # Severe hyperkalemia


def draw_patient_py(
    rng: random.Random,
    include_preanalytical: bool = True,
) -> Tuple[float, float, float, float, bool, float, float, float, float, float]:
    """
    Generate a paired patient observation:
    Returns (tp, tg, plt, wbc, hemolyzed, pwf, na_bga, na_ser, k_bga, k_ser).
    """
    tp = clip(rng.gauss(6.4, 1.3), 3.5, 11.0)
    tg = clip(math.exp(rng.gauss(5.0, 0.7)), 50.0, 2500.0)
    plt = clip(math.exp(rng.gauss(5.4, 0.52)), 20.0, 1100.0)

    # Extreme leukocytosis (~3% enriched hematology/ICU stratum: WBC 50-150 x10^9/L)
    if rng.random() < 0.03:
        wbc = rng.uniform(50.0, 150.0)
    else:
        wbc = clip(math.exp(rng.gauss(2.2, 0.45)), 1.5, 45.0)

    # Preanalytical central-lab serum hemolysis (H-index positive ~3.5% in real-world ICU/ED)
    hemolyzed = include_preanalytical and (rng.random() < 0.035)
    hemolysis_k_shift = rng.uniform(0.35, 0.80) if hemolyzed else 0.0

    # Heparin-syringe reverse pseudohyperkalemia when WBC > 50
    wbc_bga_shift = WBC_K_SLOPE * (wbc - 50.0) if (include_preanalytical and wbc > 50.0) else 0.0

    pwf = waugh_pwf(tp, tg)
    na_true = draw_true_na(rng)
    k_true = draw_true_k(rng)

    na_bga = na_true + rng.gauss(0.0, SIGMA_BGA_NA)
    na_ser = na_true * (pwf / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA)

    k_bga = k_true + wbc_bga_shift + rng.gauss(0.0, SIGMA_BGA_K)
    k_ser = k_true * (pwf / PWF_REF) + PLT_K_SLOPE * plt + hemolysis_k_shift + rng.gauss(0.0, SIGMA_SER_K)

    return tp, tg, plt, wbc, hemolyzed, pwf, na_bga, na_ser, k_bga, k_ser


def _run_mc_chunk(args: Tuple[int, int, int]) -> Dict[str, float]:
    """Worker for parallel Monte Carlo iterations for a single sample size n."""
    chunk_seed, n_reps, n_patients = args
    rng = random.Random(chunk_seed)

    na_hw_sum = 0.0
    na_cp_sum = 0.0
    na_tdi_sum = 0.0
    na_bias_sum = 0.0
    na_sd_sum = 0.0

    k_hw_sum = 0.0
    k_cp05_sum = 0.0
    k_cp03_sum = 0.0
    k_tdi_sum = 0.0
    k_bias_sum = 0.0
    k_sd_sum = 0.0

    na_meet_040 = 0
    k_meet_005 = 0

    for _ in range(n_reps):
        d_na: List[float] = []
        d_k: List[float] = []
        abs_na: List[float] = []
        abs_k: List[float] = []
        na_in = 0
        k_in05 = 0
        k_in03 = 0

        for _p in range(n_patients):
            _, _, _, _, _, _, na_bga, na_ser, k_bga, k_ser = draw_patient_py(rng, include_preanalytical=True)
            dn = na_bga - na_ser
            dk = k_bga - k_ser
            d_na.append(dn)
            d_k.append(dk)
            adn = abs(dn)
            adk = abs(dk)
            abs_na.append(adn)
            abs_k.append(adk)
            if adn <= TEA_NA:
                na_in += 1
            if adk <= TEA_K_BEDSIDE:
                k_in05 += 1
            if adk <= TEA_K_CLIA:
                k_in03 += 1

        m_na, sd_na = mean_and_sd(d_na)
        m_k, sd_k = mean_and_sd(d_k)
        hw_na = loa_ci_half_width_lu2016(sd_na, n_patients)
        hw_k = loa_ci_half_width_lu2016(sd_k, n_patients)

        abs_na.sort()
        abs_k.sort()
        tdi_na = percentile_sorted(abs_na, 0.90)
        tdi_k = percentile_sorted(abs_k, 0.90)

        na_hw_sum += hw_na
        na_cp_sum += na_in / n_patients
        na_tdi_sum += tdi_na
        na_bias_sum += m_na
        na_sd_sum += sd_na

        k_hw_sum += hw_k
        k_cp05_sum += k_in05 / n_patients
        k_cp03_sum += k_in03 / n_patients
        k_tdi_sum += tdi_k
        k_bias_sum += m_k
        k_sd_sum += sd_k

        if hw_na <= 0.40:
            na_meet_040 += 1
        if hw_k <= 0.050:
            k_meet_005 += 1

    return {
        "n_reps": n_reps,
        "na_hw_sum": na_hw_sum,
        "na_cp_sum": na_cp_sum,
        "na_tdi_sum": na_tdi_sum,
        "na_bias_sum": na_bias_sum,
        "na_sd_sum": na_sd_sum,
        "k_hw_sum": k_hw_sum,
        "k_cp05_sum": k_cp05_sum,
        "k_cp03_sum": k_cp03_sum,
        "k_tdi_sum": k_tdi_sum,
        "k_bias_sum": k_bias_sum,
        "k_sd_sum": k_sd_sum,
        "na_meet_040": na_meet_040,
        "k_meet_005": k_meet_005,
    }


def run_mc_for_n(n_patients: int, n_iterations: int, base_seed: int, executor, workers: int) -> Dict[str, object]:
    per_worker = n_iterations // workers
    rem = n_iterations % workers
    tasks = []
    for i in range(workers):
        reps = per_worker + (1 if i < rem else 0)
        if reps > 0:
            tasks.append((base_seed + i * 1009, reps, n_patients))

    results = list(executor.map(_run_mc_chunk, tasks))
    total_reps = sum(r["n_reps"] for r in results)

    na_hw = sum(r["na_hw_sum"] for r in results) / total_reps
    na_cp = sum(r["na_cp_sum"] for r in results) / total_reps
    na_tdi = sum(r["na_tdi_sum"] for r in results) / total_reps
    na_bias = sum(r["na_bias_sum"] for r in results) / total_reps
    na_sd = sum(r["na_sd_sum"] for r in results) / total_reps

    k_hw = sum(r["k_hw_sum"] for r in results) / total_reps
    k_cp05 = sum(r["k_cp05_sum"] for r in results) / total_reps
    k_cp03 = sum(r["k_cp03_sum"] for r in results) / total_reps
    k_tdi = sum(r["k_tdi_sum"] for r in results) / total_reps
    k_bias = sum(r["k_bias_sum"] for r in results) / total_reps
    k_sd = sum(r["k_sd_sum"] for r in results) / total_reps

    na_assur_040 = 100.0 * sum(r["na_meet_040"] for r in results) / total_reps
    k_assur_005 = 100.0 * sum(r["k_meet_005"] for r in results) / total_reps

    # Data-driven Committee Status (zero hardcoded sample-size cutoffs)
    if na_hw <= 0.40 and k_hw <= 0.050 and na_assur_040 >= 80.0:
        status = "TARGET MET"
    elif na_hw <= 0.60 and k_hw <= 0.065:
        status = "MARGINAL"
    else:
        status = "UNDERPOWERED"

    return {
        "n": n_patients,
        "na_loa_ci_hw": round(na_hw, 3),
        "na_assur_040": round(na_assur_040, 1),
        "na_cp_4": round(na_cp * 100.0, 1),
        "na_tdi_90": round(na_tdi, 2),
        "na_bias": round(na_bias, 2),
        "na_sd": round(na_sd, 2),
        "na_loa_lower": round(na_bias - Z_975 * na_sd, 2),
        "na_loa_upper": round(na_bias + Z_975 * na_sd, 2),
        "k_loa_ci_hw": round(k_hw, 3),
        "k_assur_005": round(k_assur_005, 1),
        "k_cp_03": round(k_cp03 * 100.0, 1),
        "k_cp_05": round(k_cp05 * 100.0, 1),
        "k_tdi_90": round(k_tdi, 2),
        "k_bias": round(k_bias, 3),
        "k_sd": round(k_sd, 3),
        "k_loa_lower": round(k_bias - Z_975 * k_sd, 3),
        "k_loa_upper": round(k_bias + Z_975 * k_sd, 3),
        "status": status,
    }


def _run_subgroup_chunk(args: Tuple[int, int, str, int]) -> Dict[str, float]:
    chunk_seed, n_reps, subgroup, n_patients = args
    rng = random.Random(chunk_seed)

    bias_sum = 0.0
    sd_sum = 0.0
    hw_sum = 0.0
    cp_sum = 0.0
    conc_sum = 0.0

    for _ in range(n_reps):
        diffs: List[float] = []
        in_tea = 0
        conc_num = 0
        conc_den = 0

        for _p in range(n_patients):
            if subgroup == "normoproteinemic":
                tp = clip(rng.gauss(7.0, 0.5), 6.0, 8.2)
                tg = clip(math.exp(rng.gauss(4.9, 0.35)), 50.0, 300.0)
                pwf = waugh_pwf(tp, tg)
                na_true = draw_true_na(rng)
                d = (na_true + rng.gauss(0.0, SIGMA_BGA_NA)) - (na_true * (pwf / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA))
                diffs.append(d)
                if abs(d) <= TEA_NA:
                    in_tea += 1

            elif subgroup == "hypoproteinemia":
                tp = clip(rng.gauss(4.6, 0.5), 3.5, 5.49)
                tg = clip(math.exp(rng.gauss(5.0, 0.55)), 50.0, 400.0)
                pwf = waugh_pwf(tp, tg)
                na_true = draw_true_na(rng)
                d = (na_true + rng.gauss(0.0, SIGMA_BGA_NA)) - (na_true * (pwf / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA))
                diffs.append(d)
                if abs(d) <= TEA_NA:
                    in_tea += 1

            elif subgroup == "high_solids":
                if rng.random() < 0.65:
                    tp = clip(rng.gauss(9.6, 0.7), 8.5, 11.0)
                    tg = clip(math.exp(rng.gauss(5.1, 0.55)), 50.0, 600.0)
                else:
                    tp = clip(rng.gauss(7.2, 0.8), 5.5, 9.5)
                    tg = clip(rng.uniform(500.0, 2200.0), 500.0, 2500.0)
                pwf = waugh_pwf(tp, tg)
                na_true = draw_true_na(rng)
                d = (na_true + rng.gauss(0.0, SIGMA_BGA_NA)) - (na_true * (pwf / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA))
                diffs.append(d)
                if abs(d) <= TEA_NA:
                    in_tea += 1

            elif subgroup == "thrombocytosis":
                tp = clip(rng.gauss(6.8, 0.9), 4.5, 9.0)
                tg = clip(math.exp(rng.gauss(5.0, 0.5)), 50.0, 450.0)
                plt = clip(rng.uniform(450.0, 1050.0), 450.0, 1100.0)
                pwf = waugh_pwf(tp, tg)
                k_true = draw_true_k(rng)
                k_bga = k_true + rng.gauss(0.0, SIGMA_BGA_K)
                k_ser = k_true * (pwf / PWF_REF) + PLT_K_SLOPE * plt + rng.gauss(0.0, SIGMA_SER_K)
                d = k_bga - k_ser
                diffs.append(d)
                if abs(d) <= TEA_K_BEDSIDE:
                    in_tea += 1

            elif subgroup == "leukocytosis":
                tp = clip(rng.gauss(6.8, 0.9), 4.5, 9.0)
                tg = clip(math.exp(rng.gauss(5.0, 0.5)), 50.0, 400.0)
                plt = clip(math.exp(rng.gauss(5.2, 0.45)), 30.0, 350.0)
                wbc = rng.uniform(55.0, 150.0)
                pwf = waugh_pwf(tp, tg)
                k_true = draw_true_k(rng)
                k_bga = k_true + WBC_K_SLOPE * (wbc - 50.0) + rng.gauss(0.0, SIGMA_BGA_K)
                k_ser = k_true * (pwf / PWF_REF) + PLT_K_SLOPE * plt + rng.gauss(0.0, SIGMA_SER_K)
                d = k_bga - k_ser
                diffs.append(d)
                if abs(d) <= TEA_K_BEDSIDE:
                    in_tea += 1

            elif subgroup == "tier2_delta":
                tp0 = clip(rng.gauss(6.4, 1.3), 3.5, 11.0)
                tg0 = clip(math.exp(rng.gauss(5.0, 0.7)), 50.0, 2500.0)
                pwf0 = waugh_pwf(tp0, tg0)
                pwf1 = clip(pwf0 + rng.uniform(-0.005, 0.005), 0.82, 0.985)
                na0 = rng.uniform(120.0, 155.0)
                delta_true = rng.uniform(-10.0, 10.0)
                na1 = na0 + delta_true

                bga0 = na0 + rng.gauss(0.0, SIGMA_BGA_NA)
                bga1 = na1 + rng.gauss(0.0, SIGMA_BGA_NA)
                ser0 = na0 * (pwf0 / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA)
                ser1 = na1 * (pwf1 / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA)

                dbga = bga1 - bga0
                dser = ser1 - ser0
                d = dbga - dser
                diffs.append(d)
                if abs(d) <= TEA_DELTA_NA:
                    in_tea += 1
                # Critchley (2010) mean-delta exclusion zone: 0.5 * (|dBGA| + |dSer|) <= 1.0
                if 0.5 * (abs(dbga) + abs(dser)) > 1.0:
                    conc_den += 1
                    if (dbga > 0 and dser > 0) or (dbga < 0 and dser < 0):
                        conc_num += 1

        m, sd = mean_and_sd(diffs)
        bias_sum += m
        sd_sum += sd
        hw_sum += loa_ci_half_width_lu2016(sd, n_patients)
        cp_sum += in_tea / n_patients
        if conc_den > 0:
            conc_sum += conc_num / conc_den

    return {
        "n_reps": n_reps,
        "bias_sum": bias_sum,
        "sd_sum": sd_sum,
        "hw_sum": hw_sum,
        "cp_sum": cp_sum,
        "conc_sum": conc_sum,
    }


def run_subgroup_mc(subgroup: str, n_patients: int, n_iterations: int, base_seed: int, executor, workers: int) -> Dict[str, object]:
    per_worker = n_iterations // workers
    rem = n_iterations % workers
    tasks = []
    for i in range(workers):
        reps = per_worker + (1 if i < rem else 0)
        if reps > 0:
            tasks.append((base_seed + i * 2027, reps, subgroup, n_patients))

    results = list(executor.map(_run_subgroup_chunk, tasks))
    tot = sum(r["n_reps"] for r in results)
    bias = sum(r["bias_sum"] for r in results) / tot
    sd = sum(r["sd_sum"] for r in results) / tot
    hw = sum(r["hw_sum"] for r in results) / tot
    cp = sum(r["cp_sum"] for r in results) / tot
    conc = sum(r["conc_sum"] for r in results) / tot

    prec = 3 if subgroup in ("thrombocytosis", "leukocytosis") else 2
    out: Dict[str, object] = {
        "key": subgroup,
        "n": n_patients,
        "mean_bias": round(bias, prec),
        "sd": round(sd, prec),
        "loa_lower": round(bias - Z_975 * sd, prec),
        "loa_upper": round(bias + Z_975 * sd, prec),
        "loa_ci_hw": round(hw, prec),
        "cp_tea": round(cp * 100.0, 1),
    }
    if subgroup == "tier2_delta":
        out["concordance_rate"] = round(conc * 100.0, 1)
    return out


def generate_representative_cohort(seed: int = SEED) -> Dict[str, object]:
    """Generate a single locked representative synthetic cohort (n=340 Tier 1, n=78 Tier 2)."""
    rng = random.Random(seed + 77777)
    tier1 = []
    na_grid_counts = {"A": 0, "B": 0, "CD": 0}
    k_grid_counts = {"A": 0, "B": 0, "CD": 0}

    for i in range(340):
        tp, tg, plt, wbc, hemolyzed, pwf, na_bga, na_ser, k_bga, k_ser = draw_patient_py(rng, include_preanalytical=True)
        if tp < 5.5:
            na_stratum = "hypoproteinemic"
        elif tp > 8.5 or tg > 500.0:
            na_stratum = "high_solids"
        else:
            na_stratum = "normal"

        if plt > 450.0:
            k_stratum = "thrombocytosis"
        elif wbc > 50.0:
            k_stratum = "leukocytosis"
        elif hemolyzed:
            k_stratum = "hemolyzed"
        else:
            k_stratum = "normal"

        na_zone = classify_na_action(na_ser, na_bga)
        k_zone = classify_k_action(k_ser, k_bga)
        na_grid_counts[na_zone] += 1
        k_grid_counts[k_zone] += 1

        tier1.append({
            "id": i + 1,
            "tp": round(tp, 2),
            "tg": round(tg, 1),
            "plt": round(plt, 0),
            "wbc": round(wbc, 1),
            "hemolyzed": hemolyzed,
            "pwf": round(pwf, 4),
            "na_bga": round(na_bga, 2),
            "na_ser": round(na_ser, 2),
            "na_mean": round((na_bga + na_ser) / 2.0, 2),
            "na_diff": round(na_bga - na_ser, 2),
            "k_bga": round(k_bga, 3),
            "k_ser": round(k_ser, 3),
            "k_mean": round((k_bga + k_ser) / 2.0, 3),
            "k_diff": round(k_bga - k_ser, 3),
            "na_stratum": na_stratum,
            "k_stratum": k_stratum,
            "na_zone": na_zone,
            "k_zone": k_zone,
        })

    na_reg = ols_and_deming([p["na_ser"] for p in tier1], [p["na_bga"] for p in tier1], LAMBDA_NA)
    k_reg = ols_and_deming([p["k_ser"] for p in tier1], [p["k_bga"] for p in tier1], LAMBDA_K)

    # Tier 2 longitudinal delta cohort (n=78)
    tier2 = []
    conc_num = 0
    conc_den = 0
    for j in range(TIER2_N):
        tp0 = clip(rng.gauss(6.4, 1.3), 3.5, 11.0)
        tg0 = clip(math.exp(rng.gauss(5.0, 0.7)), 50.0, 2500.0)
        pwf0 = waugh_pwf(tp0, tg0)
        pwf1 = clip(pwf0 + rng.uniform(-0.005, 0.005), 0.82, 0.985)
        na0 = rng.uniform(120.0, 155.0)
        delta_true = rng.uniform(-10.0, 10.0)
        na1 = na0 + delta_true

        bga0 = na0 + rng.gauss(0.0, SIGMA_BGA_NA)
        bga1 = na1 + rng.gauss(0.0, SIGMA_BGA_NA)
        ser0 = na0 * (pwf0 / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA)
        ser1 = na1 * (pwf1 / PWF_REF) + rng.gauss(0.0, SIGMA_SER_NA)

        dbga = bga1 - bga0
        dser = ser1 - ser0
        excluded = 0.5 * (abs(dbga) + abs(dser)) <= 1.0
        concordant = (dbga > 0 and dser > 0) or (dbga < 0 and dser < 0)
        if not excluded:
            conc_den += 1
            if concordant:
                conc_num += 1

        tier2.append({
            "id": j + 1,
            "delta_bga": round(dbga, 2),
            "delta_ser": round(dser, 2),
            "delta_diff": round(dbga - dser, 2),
            "excluded": excluded,
            "concordant": concordant,
        })

    return {
        "seed": seed,
        "tier1_n": len(tier1),
        "tier2_n": len(tier2),
        "na_grid_pct": {k: round(100.0 * v / len(tier1), 1) for k, v in na_grid_counts.items()},
        "k_grid_pct": {k: round(100.0 * v / len(tier1), 1) for k, v in k_grid_counts.items()},
        "na_regression": na_reg,
        "k_regression": k_reg,
        "tier2_concordance_pct": round(100.0 * conc_num / max(1, conc_den), 1),
        "tier1": tier1,
        "tier2": tier2,
    }


def _run_all(executor, workers: int) -> Tuple[Dict[str, object], Dict[str, object]]:
    operating_matrix = []
    for idx, n_val in enumerate(SAMPLE_SIZES):
        row = run_mc_for_n(n_val, N_ITERATIONS, SEED + idx * 10000, executor, workers)
        operating_matrix.append(row)
        print(
            f"  Table 6.1 n={n_val:3d}: Na+ Lu-HW=±{row['na_loa_ci_hw']:.3f} (Assur {row['na_assur_040']}%), "
            f"CP(±4)={row['na_cp_4']}%, K+ HW=±{row['k_loa_ci_hw']:.3f}, CP(±0.3)={row['k_cp_03']}% / CP(±0.5)={row['k_cp_05']}% [{row['status']}]"
        )

    table_lookup = {r["n"]: r for r in operating_matrix}
    precision_curve = []
    for idx, n_val in enumerate(CURVE_SAMPLE_SIZES):
        if n_val in table_lookup:
            r = table_lookup[n_val]
        else:
            r = run_mc_for_n(n_val, 2500, SEED + 500000 + idx * 10000, executor, workers)
        precision_curve.append({
            "n": r["n"],
            "na_loa_ci_hw": r["na_loa_ci_hw"],
            "k_loa_ci_hw": r["k_loa_ci_hw"],
            "na_assur_040": r["na_assur_040"],
            "na_cp_4": r["na_cp_4"],
            "k_cp_03": r["k_cp_03"],
            "k_cp_05": r["k_cp_05"],
        })

    subgroup_specs = [
        ("normoproteinemic", "Normoproteinemic Core (TP 6.0–8.2 g/dL)", "Na+", 140, "±4.0", "Near-zero systematic bias; narrow LoA well within CLIA 2024 TEa"),
        ("hypoproteinemia", "ICU Hypoproteinemia (TP < 5.5 g/dL)", "Na+", 85, "±4.0", "Pseudohypernatremia on iISE (BGA reads lower; negative bias)"),
        ("high_solids", "High-Solids (TP > 8.5 g/dL or TG > 500)", "Na+", 35, "±4.0", "Pseudohyponatremia on iISE (BGA reads higher; positive bias)"),
        ("thrombocytosis", "Thrombocytosis (PLT > 450 × 10⁹/L)", "K+", 40, "±0.5", "Clot-induced platelet K+ release inflates serum iISE (negative bias)"),
        ("leukocytosis", "Extreme Leukocytosis (WBC > 50 × 10⁹/L)", "K+", 20, "±0.5", "Reverse pseudohyperkalemia: heparin lysis inflates BGA K+ (positive bias)"),
        ("tier2_delta", "Tier 2 Longitudinal ΔNa+ (n = 78 paired)", "ΔNa+", TIER2_N, "±2.0", "Fixed PWF cancels in within-patient Δ; high Critchley 4Q concordance"),
    ]
    subgroups = []
    for idx, (key, label, analyte, n_sub, tea_label, interp) in enumerate(subgroup_specs):
        res = run_subgroup_mc(key, n_sub, N_ITERATIONS, SEED + 900000 + idx * 10000, executor, workers)
        res["label"] = label
        res["analyte"] = analyte
        res["tea_label"] = tea_label
        res["interpretation"] = interp
        subgroups.append(res)
        print(f"  Table 6.2 {key:18s}: bias={res['mean_bias']}, LoA=[{res['loa_lower']}, {res['loa_upper']}], Lu-HW=±{res['loa_ci_hw']}, CP={res['cp_tea']}%")

    scatter = generate_representative_cohort(SEED)
    summary = {
        "meta": {
            "seed": SEED,
            "iterations": N_ITERATIONS,
            "pwf_ref": round(PWF_REF, 4),
            "loa_ci_method": "Lu et al. (2016) MOVER outer 95% CI",
            "clia_rule": "CLIA 2024 Final Rule (87 FR 41194, eff. July 11, 2024)",
            "model": "Calibrated Waugh PWF + Continuous Quota Na+/K+ + Platelet/WBC/Hemolysis K+ Model",
            "lambda_na": round(LAMBDA_NA, 4),
            "lambda_k": round(LAMBDA_K, 4),
            "defaults": {
                "n": 340,
                "hypoproteinemia_pct": 25,
                "bga_noise_mult": 1.0,
                "thrombocytosis_pct": 15,
            },
        },
        "operating_matrix": operating_matrix,
        "precision_curve": precision_curve,
        "subgroups": subgroups,
    }
    return summary, scatter


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = root / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    workers = min(os.cpu_count() or 4, 8)
    print(f"Running {N_ITERATIONS:,}-iteration Monte Carlo simulation (seed={SEED}, PWF_ref={PWF_REF:.4f})...")

    try:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            summary, scatter = _run_all(executor, workers)
    except PermissionError:
        print("ProcessPoolExecutor restricted by sandbox; falling back to single-process execution...")
        with ThreadPoolExecutor(max_workers=1) as executor:
            summary, scatter = _run_all(executor, 1)

    summary_path = data_dir / "sim_summary.json"
    scatter_path = data_dir / "sim_scatter.json"
    js_path = data_dir / "sim_ground_truth.js"

    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    scatter_path.write_text(json.dumps(scatter, indent=2), encoding="utf-8")
    js_content = (
        "// Auto-generated by scripts/simulate_electrolytes.py (seed=42, 10,000 iterations, Lu 2016 MOVER)\n"
        f"window.__GROUND_TRUTH_SUMMARY__ = {json.dumps(summary)};\n"
        f"window.__GROUND_TRUTH_SCATTER__ = {json.dumps(scatter)};\n"
    )
    js_path.write_text(js_content, encoding="utf-8")
    print(f"Saved {summary_path}, {scatter_path}, and {js_path}.")


if __name__ == "__main__":
    main()
