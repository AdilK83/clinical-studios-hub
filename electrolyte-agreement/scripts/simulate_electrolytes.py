#!/usr/bin/env python3
"""
Seeded (seed=42) 10,000-iteration Assumption-Based Monte Carlo Simulation Engine
Protocol: Adult 3-Arm Paired Agreement, Effect Modification, and Longitudinal
Delta-Concordance Between Point-of-Care Blood Gas (Direct ISE), Central Lab
Lithium-Heparin Plasma (Indirect ISE), and Central Lab Clotted Serum (Indirect ISE)
Sodium and Potassium Measurements.

Post-Audit Revision:
  - Credits Zou (2013) MOVER (approximate asymmetric outer & inner 95% LoA CIs);
    drops erroneous "exact Lu et al. (2016) MOVER" attribution.
  - Adult-only 3-arm paired design: BGA whole-blood dISE vs. Li-Heparin Plasma iISE
    vs. Clotted SST Serum iISE (separates clotting release from iISE dilution bias).
  - Primary K+ benchmark: ±0.30 mmol/L (CLIA 2024); primary K+ LoA: nonparametric
    2.5th/97.5th percentiles (robust to platelet/hemolysis skewness & kurtosis).
  - Corrects leukocytosis direction (WBC > 50): reverse pseudohyperkalemia inflates
    heparinized plasma (especially under pneumatic shear), NOT hand-carried whole-blood BGA.
  - Models whole-blood BGA hemolysis (~1.5%), inter-instrument calibration offset, and
    between-analyzer cartridge spread.
  - Fixed-chunk seeding (N_CHUNKS = 10) for 100% CPU-count-invariant reproducibility.
  - Unified generator for main cohort, Table 6.2 quota-sized strata, and JS sandbox.
  - Realistic Tier 2 4–8 h delta Na+ (±2 to ±6 mmol/L) & PWF drift (±0.010), with
    noise-grounded Critchley exclusion zone (> 2.0 mmol/L).
  - Exports all raw threshold crossings separately from magnitude-filtered flips,
    plus all SAP covariates (urea, glucose, hct, ph, sample_type, transport_mode,
    analyzer_id, anticoagulated) so appendix/sap_reference.R runs end-to-end.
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
# 1. BIOPHYSICAL & ASSUMPTION PARAMETERS (ADULT-ONLY, 3-ARM PAIRED DESIGN)
# =============================================================================
SEED = 42
N_ITERATIONS = 10_000
N_CHUNKS = 10  # Fixed chunk count -> CPU-invariant reproducibility
SAMPLE_SIZES = [40, 150, 250, 300, 340, 400]
CURVE_SAMPLE_SIZES = [40, 60, 80, 100, 125, 150, 175, 200, 250, 300, 340, 400, 450, 500]
TIER2_N = 78

# Analytical repeatability SDs (mmol/L)
SIGMA_BGA_NA = 0.90
SIGMA_LAB_NA = 1.00
SIGMA_BGA_K = 0.07
SIGMA_LAB_K = 0.06

# Modest inter-instrument calibration offset & between-unit BGA cartridge spread
CALIB_OFFSET_NA = -0.15   # Small fixed BGA vs lab calibration offset
CALIB_OFFSET_K = -0.01
UNIT_SD_NA = 0.25         # Between-cartridge/unit spread across ICU/ED BGA fleet
UNIT_SD_K = 0.015

# Cellular & preanalytical parameters
PLT_K_SLOPE = 0.0008      # mmol/L per 10^9/L platelet K+ release during SST clotting
WBC_PLASMA_SLOPE = 0.0060 # Reverse pseudohyperkalemia in heparin PLASMA (pneumatic shear, WBC > 50)
SERUM_HEMOLYSIS_RATE = 0.035
BGA_HEMOLYSIS_RATE = 0.015

# Benchmarks (CLIA 2024 PT benchmarks + clinical reference margins)
BENCH_NA = 4.0            # Primary Na+ benchmark (CLIA 2024 PT)
BENCH_DELTA_NA = 2.0      # Tier 2 longitudinal delta Na+ clinical reference
BENCH_K_PRIMARY = 0.30    # Primary K+ benchmark (CLIA 2024 PT)
BENCH_K_BEDSIDE = 0.50    # Secondary bedside K+ clinical reference

# Precision targets (for estimation precision sizing, NOT agreement pass/fail)
TARGET_NA_HW = 0.40       # 10% of ±4.0 Na+ benchmark (Zou 2013 MOVER outer HW)
TARGET_K_PCT_HW = 0.100   # Nonparametric percentile LoA half-width target for K+

LAMBDA_NA = (SIGMA_BGA_NA ** 2) / (SIGMA_LAB_NA ** 2)
LAMBDA_K = (SIGMA_BGA_K ** 2) / (SIGMA_LAB_K ** 2)

Z_975 = 1.959963984540054


def clip(val: float, lo: float, hi: float) -> float:
    return lo if val < lo else (hi if val > hi else val)


def waugh_pwf(tp: float, tg: float) -> float:
    """
    Waugh (1969) plasma water fraction approximation using triglycerides as a
    proxy for total serum lipids (original equation uses total serum lipids).
    """
    return 0.991 - 0.0073 * tp - 0.0000103 * tg


# Calibrated iISE reference PWF at normal TP=7.0 g/dL, TG=150 mg/dL (0.9384)
PWF_REF = waugh_pwf(7.0, 150.0)


def zou2013_mover_hw(sd: float, n: int) -> Tuple[float, float]:
    """
    Zou (2013) MOVER approximate outer and inner 95% CI half-widths for
    Bland-Altman 95% Limits of Agreement.
    Returns (outer_hw, inner_hw).
    """
    if n <= 2:
        return 0.0, 0.0
    df = n - 1
    z = Z_975
    t_crit = z + (z ** 3 + z) / (4.0 * df) + (5.0 * z ** 5 + 16.0 * z ** 3 + 3.0 * z) / (96.0 * df * df)
    h = 2.0 / (9.0 * df)
    chi2_lo = df * ((1.0 - h - z * math.sqrt(h)) ** 3)
    chi2_hi = df * ((1.0 - h + z * math.sqrt(h)) ** 3)
    u_mean = t_crit * sd / math.sqrt(n)
    u_sd_outer = z * sd * (math.sqrt(df / chi2_lo) - 1.0)
    u_sd_inner = z * sd * (1.0 - math.sqrt(df / chi2_hi))
    outer_hw = math.sqrt(u_mean * u_mean + u_sd_outer * u_sd_outer)
    inner_hw = math.sqrt(u_mean * u_mean + u_sd_inner * u_sd_inner)
    return outer_hw, inner_hw


def percentile_sorted(sorted_vals: List[float], p: float) -> float:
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
    return sorted_vals[lo] + (idx - lo) * (sorted_vals[hi] - sorted_vals[lo])


def mean_and_sd(vals: List[float]) -> Tuple[float, float]:
    n = len(vals)
    if n == 0:
        return 0.0, 0.0
    m = sum(vals) / n
    if n == 1:
        return m, 0.0
    var = sum((v - m) ** 2 for v in vals) / (n - 1)
    return m, math.sqrt(var)


def classify_na_zones(na_ser: float, na_bga: float) -> Tuple[str, bool, bool]:
    """
    Returns (zone, raw_cross, mag_filtered_cross).
    Alert thresholds: Na < 120 or Na > 155 mmol/L.
    Every raw threshold crossing is tracked explicitly (never hidden in Zone A).
    """
    d = abs(na_bga - na_ser)
    raw_cross = ((na_ser < 120.0) != (na_bga < 120.0)) or ((na_ser > 155.0) != (na_bga > 155.0))
    mag_cross = raw_cross and d >= 3.0
    if raw_cross or d > 6.0:
        return "CD", raw_cross, mag_cross
    if d <= BENCH_NA:
        return "A", False, False
    return "B", False, False


def classify_k_zones(k_ser: float, k_bga: float) -> Tuple[str, bool, bool]:
    """
    Returns (zone, raw_cross, mag_filtered_cross).
    Alert thresholds: K < 3.0 or K >= 6.0 mmol/L.
    Zone A uses primary ±0.30 mmol/L benchmark and zero threshold crossings.
    """
    d = abs(k_bga - k_ser)
    raw_cross = ((k_ser >= 6.0) != (k_bga >= 6.0)) or ((k_ser < 3.0) != (k_bga < 3.0))
    mag_cross = raw_cross and d >= 0.40
    if raw_cross or d > 0.50:
        return "CD", raw_cross, mag_cross
    if d <= BENCH_K_PRIMARY:
        return "A", False, False
    return "B", False, False


def ols_and_deming(xs: List[float], ys: List[float], lam: float) -> Dict[str, float]:
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs) / (n - 1)
    syy = sum((y - my) ** 2 for y in ys) / (n - 1)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (n - 1)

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
    u = rng.random()
    if u < 0.18:
        return rng.uniform(115.0, 125.0)
    if u < 0.33:
        return rng.uniform(125.0, 135.0)
    if u < 0.72:
        return rng.uniform(135.0, 145.0)
    if u < 0.85:
        return rng.uniform(145.0, 150.0)
    return rng.uniform(150.0, 165.0)


def draw_true_k(rng: random.Random) -> float:
    u = rng.random()
    if u < 0.15:
        return rng.uniform(2.2, 3.0)
    if u < 0.30:
        return rng.uniform(3.0, 3.5)
    if u < 0.70:
        return rng.uniform(3.5, 5.0)
    if u < 0.85:
        return rng.uniform(5.0, 5.5)
    return rng.uniform(5.5, 7.0)


def draw_patient_unified(rng: random.Random) -> Dict[str, object]:
    """
    Unified Adult 3-Arm Paired Patient Generator:
      - Track A:  BGA whole blood (dISE)
      - Track B1: Central Lab Li-Heparin Plasma (iISE)
      - Track B2: Central Lab Clotted SST Serum (iISE)
    """
    # Quota-enriched adult ICU/ED/ward covariates (25% hypoproteinemia, ~10% high-solids, ~10% thrombocytosis, ~4% WBC>50)
    u_prot = rng.random()
    if u_prot < 0.25:
        tp = clip(rng.gauss(4.7, 0.50), 3.5, 5.49)
        tg = clip(math.exp(rng.gauss(5.0, 0.55)), 50.0, 480.0)
    elif u_prot < 0.35:
        if rng.random() < 0.60:
            tp = clip(rng.gauss(9.3, 0.65), 8.51, 11.0)
            tg = clip(math.exp(rng.gauss(5.1, 0.55)), 50.0, 600.0)
        else:
            tp = clip(rng.gauss(7.1, 0.75), 5.6, 8.4)
            tg = clip(rng.uniform(510.0, 2200.0), 510.0, 2500.0)
    else:
        tp = clip(rng.gauss(6.9, 0.60), 5.5, 8.5)
        tg = clip(math.exp(rng.gauss(4.95, 0.45)), 50.0, 480.0)

    # Platelets: ~10% thrombocytosis (PLT > 450)
    if rng.random() < 0.10:
        plt = clip(rng.uniform(455.0, 980.0), 455.0, 1100.0)
    else:
        plt = clip(math.exp(rng.gauss(5.35, 0.42)), 20.0, 445.0)

    # WBC: ~4% extreme leukocytosis (WBC > 50 x10^9/L)
    if rng.random() < 0.04:
        wbc = rng.uniform(52.0, 150.0)
    else:
        wbc = clip(math.exp(rng.gauss(2.2, 0.45)), 1.5, 45.0)

    # Additional SAP covariates (so R script runs end-to-end without missing columns)
    glucose = clip(math.exp(rng.gauss(4.85, 0.45)), 55.0, 650.0)
    urea = clip(math.exp(rng.gauss(3.5, 0.55)), 10.0, 220.0)
    hct = clip(rng.gauss(34.0, 6.5), 18.0, 56.0)
    ph = clip(rng.gauss(7.38, 0.08), 7.05, 7.60)
    sample_type = "arterial" if rng.random() < 0.65 else "venous"
    # Pneumatic tube transport (~60% overall; ~30% even in high-WBC if not yet flagged)
    transport_mode = "pneumatic" if rng.random() < 0.60 else "hand_carried"
    analyzer_id = f"BGA-{rng.randint(1, 4)}"
    anticoagulated = rng.random() < 0.35

    # Preanalytical hemolysis on BOTH lab and BGA sides (fixes L6)
    ser_hemolyzed = rng.random() < SERUM_HEMOLYSIS_RATE
    pla_hemolyzed = rng.random() < (SERUM_HEMOLYSIS_RATE * 0.8)
    bga_hemolyzed = rng.random() < BGA_HEMOLYSIS_RATE

    ser_hem_k = rng.uniform(0.35, 0.80) if ser_hemolyzed else 0.0
    pla_hem_k = rng.uniform(0.30, 0.70) if pla_hemolyzed else 0.0
    bga_hem_k = rng.uniform(0.20, 0.55) if bga_hemolyzed else 0.0

    # Corrected L7: Reverse pseudohyperkalemia inflates HEPARIN PLASMA (especially with
    # pneumatic tube shear + centrifugation), whereas whole-blood BGA stays near true K+.
    wbc_plasma_shift = (
        WBC_PLASMA_SLOPE * (wbc - 50.0)
        if (wbc > 50.0 and transport_mode == "pneumatic")
        else (0.0015 * (wbc - 50.0) if wbc > 50.0 else 0.0)
    )

    pwf = waugh_pwf(tp, tg)
    na_true = draw_true_na(rng)
    k_true = draw_true_k(rng)

    # Unit-specific BGA random offset + fixed small calibration offset
    unit_na = rng.gauss(0.0, UNIT_SD_NA)
    unit_k = rng.gauss(0.0, UNIT_SD_K)

    # Track A: BGA whole-blood direct ISE
    na_bga = na_true + CALIB_OFFSET_NA + unit_na + rng.gauss(0.0, SIGMA_BGA_NA)
    k_bga = k_true + CALIB_OFFSET_K + unit_k + bga_hem_k + rng.gauss(0.0, SIGMA_BGA_K)

    # Track B1: Central Lab Li-Heparin Plasma indirect ISE (no clot release; has PWF + WBC plasma lysis)
    na_pla = na_true * (pwf / PWF_REF) + rng.gauss(0.0, SIGMA_LAB_NA)
    k_pla = k_true * (pwf / PWF_REF) + wbc_plasma_shift + pla_hem_k + rng.gauss(0.0, SIGMA_LAB_K)

    # Track B2: Central Lab Clotted SST Serum indirect ISE (has PWF + platelet clot release + hemolysis)
    na_ser = na_true * (pwf / PWF_REF) + rng.gauss(0.0, SIGMA_LAB_NA)
    k_ser = k_true * (pwf / PWF_REF) + PLT_K_SLOPE * plt + ser_hem_k + rng.gauss(0.0, SIGMA_LAB_K)

    return {
        "tp": tp, "tg": tg, "plt": plt, "wbc": wbc,
        "glucose": glucose, "urea": urea, "hct": hct, "ph": ph,
        "sample_type": sample_type, "transport_mode": transport_mode,
        "analyzer_id": analyzer_id, "anticoagulated": anticoagulated,
        "ser_hemolyzed": ser_hemolyzed, "pla_hemolyzed": pla_hemolyzed, "bga_hemolyzed": bga_hemolyzed,
        "pwf": pwf,
        "na_bga": na_bga, "na_pla": na_pla, "na_ser": na_ser,
        "k_bga": k_bga, "k_pla": k_pla, "k_ser": k_ser,
    }


def _run_mc_chunk(args: Tuple[int, int, int]) -> Dict[str, object]:
    chunk_seed, n_reps, n_patients = args
    rng = random.Random(chunk_seed)

    na_hw_outer_sum = 0.0
    na_hw_inner_sum = 0.0
    na_cp_sum = 0.0
    na_tdi_sum = 0.0
    na_bias_sum = 0.0
    na_sd_sum = 0.0

    # K+ (BGA - Serum): nonparametric percentile LoA primary
    k_q025_list: List[float] = []
    k_q975_list: List[float] = []
    k_cp03_sum = 0.0
    k_cp05_sum = 0.0
    k_tdi_sum = 0.0
    k_bias_sum = 0.0
    k_sd_sum = 0.0

    # K+ (BGA - Plasma): 3-arm isolation of method bias without clotting
    kp_cp03_sum = 0.0
    kp_bias_sum = 0.0

    na_meet_040 = 0

    for _ in range(n_reps):
        d_na: List[float] = []
        d_k: List[float] = []
        d_kp: List[float] = []
        abs_na: List[float] = []
        abs_k: List[float] = []
        na_in = 0
        k_in03 = 0
        k_in05 = 0
        kp_in03 = 0

        for _p in range(n_patients):
            pt = draw_patient_unified(rng)
            dn = pt["na_bga"] - pt["na_ser"]
            dk = pt["k_bga"] - pt["k_ser"]
            dkp = pt["k_bga"] - pt["k_pla"]
            d_na.append(dn)
            d_k.append(dk)
            d_kp.append(dkp)
            adn = abs(dn)
            adk = abs(dk)
            abs_na.append(adn)
            abs_k.append(adk)
            if adn <= BENCH_NA:
                na_in += 1
            if adk <= BENCH_K_PRIMARY:
                k_in03 += 1
            if adk <= BENCH_K_BEDSIDE:
                k_in05 += 1
            if abs(dkp) <= BENCH_K_PRIMARY:
                kp_in03 += 1

        m_na, sd_na = mean_and_sd(d_na)
        m_k, sd_k = mean_and_sd(d_k)
        m_kp, _ = mean_and_sd(d_kp)
        hw_na_out, hw_na_in = zou2013_mover_hw(sd_na, n_patients)

        d_k.sort()
        q025 = percentile_sorted(d_k, 0.025)
        q975 = percentile_sorted(d_k, 0.975)
        k_q025_list.append(q025)
        k_q975_list.append(q975)

        abs_na.sort()
        abs_k.sort()
        tdi_na = percentile_sorted(abs_na, 0.90)
        tdi_k = percentile_sorted(abs_k, 0.90)

        na_hw_outer_sum += hw_na_out
        na_hw_inner_sum += hw_na_in
        na_cp_sum += na_in / n_patients
        na_tdi_sum += tdi_na
        na_bias_sum += m_na
        na_sd_sum += sd_na

        k_cp03_sum += k_in03 / n_patients
        k_cp05_sum += k_in05 / n_patients
        k_tdi_sum += tdi_k
        k_bias_sum += m_k
        k_sd_sum += sd_k

        kp_cp03_sum += kp_in03 / n_patients
        kp_bias_sum += m_kp

        if hw_na_out <= TARGET_NA_HW:
            na_meet_040 += 1

    return {
        "n_reps": n_reps,
        "na_hw_outer_sum": na_hw_outer_sum,
        "na_hw_inner_sum": na_hw_inner_sum,
        "na_cp_sum": na_cp_sum,
        "na_tdi_sum": na_tdi_sum,
        "na_bias_sum": na_bias_sum,
        "na_sd_sum": na_sd_sum,
        "k_q025_list": k_q025_list,
        "k_q975_list": k_q975_list,
        "k_cp03_sum": k_cp03_sum,
        "k_cp05_sum": k_cp05_sum,
        "k_tdi_sum": k_tdi_sum,
        "k_bias_sum": k_bias_sum,
        "k_sd_sum": k_sd_sum,
        "kp_cp03_sum": kp_cp03_sum,
        "kp_bias_sum": kp_bias_sum,
        "na_meet_040": na_meet_040,
    }


def run_mc_for_n(n_patients: int, n_iterations: int, base_seed: int, executor) -> Dict[str, object]:
    per_chunk = n_iterations // N_CHUNKS
    rem = n_iterations % N_CHUNKS
    tasks = []
    for i in range(N_CHUNKS):
        reps = per_chunk + (1 if i < rem else 0)
        if reps > 0:
            tasks.append((base_seed + i * 1009, reps, n_patients))

    results = list(executor.map(_run_mc_chunk, tasks))
    total_reps = sum(r["n_reps"] for r in results)

    na_hw_out = sum(r["na_hw_outer_sum"] for r in results) / total_reps
    na_hw_in = sum(r["na_hw_inner_sum"] for r in results) / total_reps
    na_cp = sum(r["na_cp_sum"] for r in results) / total_reps
    na_tdi = sum(r["na_tdi_sum"] for r in results) / total_reps
    na_bias = sum(r["na_bias_sum"] for r in results) / total_reps
    na_sd = sum(r["na_sd_sum"] for r in results) / total_reps

    all_q025: List[float] = []
    all_q975: List[float] = []
    for r in results:
        all_q025.extend(r["k_q025_list"])
        all_q975.extend(r["k_q975_list"])
    all_q025.sort()
    all_q975.sort()
    k_p025_mean = sum(all_q025) / len(all_q025)
    k_p975_mean = sum(all_q975) / len(all_q975)
    # Empirical 95% sampling CI half-width of the lower 2.5th percentile LoA (worst-case tail)
    k_pct_hw_lo = 0.5 * (percentile_sorted(all_q025, 0.975) - percentile_sorted(all_q025, 0.025))
    k_pct_hw_hi = 0.5 * (percentile_sorted(all_q975, 0.975) - percentile_sorted(all_q975, 0.025))
    k_pct_hw = max(k_pct_hw_lo, k_pct_hw_hi)

    k_cp03 = sum(r["k_cp03_sum"] for r in results) / total_reps
    k_cp05 = sum(r["k_cp05_sum"] for r in results) / total_reps
    k_tdi = sum(r["k_tdi_sum"] for r in results) / total_reps
    k_bias = sum(r["k_bias_sum"] for r in results) / total_reps
    k_sd = sum(r["k_sd_sum"] for r in results) / total_reps

    kp_cp03 = sum(r["kp_cp03_sum"] for r in results) / total_reps
    kp_bias = sum(r["kp_bias_sum"] for r in results) / total_reps

    na_assur_040 = 100.0 * sum(r["na_meet_040"] for r in results) / total_reps

    # Precision Status (explicitly distinguishes estimation precision from agreement)
    if na_hw_out <= TARGET_NA_HW and na_assur_040 >= 80.0 and k_pct_hw <= TARGET_K_PCT_HW:
        status = "PRECISION MET"
    elif na_hw_out <= 0.55 and k_pct_hw <= 0.12:
        status = "MARGINAL"
    else:
        status = "UNDERPOWERED"

    return {
        "n": n_patients,
        "na_loa_ci_hw": round(na_hw_out, 3),
        "na_loa_ci_hw_inner": round(na_hw_in, 3),
        "na_assur_040": round(na_assur_040, 1),
        "na_cp_4": round(na_cp * 100.0, 1),
        "na_tdi_90": round(na_tdi, 2),
        "na_bias": round(na_bias, 2),
        "na_sd": round(na_sd, 2),
        "na_loa_lower": round(na_bias - Z_975 * na_sd, 2),
        "na_loa_upper": round(na_bias + Z_975 * na_sd, 2),
        "k_loa_ci_hw": round(k_pct_hw, 3),
        "k_loa_lower": round(k_p025_mean, 3),
        "k_loa_upper": round(k_p975_mean, 3),
        "k_cp_03": round(k_cp03 * 100.0, 1),
        "k_cp_05": round(k_cp05 * 100.0, 1),
        "k_tdi_90": round(k_tdi, 2),
        "k_bias": round(k_bias, 3),
        "k_sd": round(k_sd, 3),
        "kp_cp_03": round(kp_cp03 * 100.0, 1),
        "kp_bias": round(kp_bias, 3),
        "status": status,
    }


def _match_stratum(pt: Dict[str, object], key: str) -> bool:
    if key == "normoproteinemic":
        return 5.5 <= pt["tp"] <= 8.5 and pt["tg"] <= 500.0
    if key == "hypoproteinemia":
        return pt["tp"] < 5.5
    if key == "high_solids":
        return pt["tp"] > 8.5 or pt["tg"] > 500.0
    if key == "thrombocytosis":
        return pt["plt"] > 450.0
    if key == "leukocytosis":
        return pt["wbc"] > 50.0
    if key == "bga_vs_plasma_k":
        return True
    return False


def _run_subgroup_chunk(args: Tuple[int, int, str, int]) -> Dict[str, object]:
    chunk_seed, n_reps, key, n_quota = args
    rng = random.Random(chunk_seed)

    bias_sum = 0.0
    sd_sum = 0.0
    hw_sum = 0.0
    cp_sum = 0.0
    conc_sum = 0.0
    q025_list: List[float] = []
    q975_list: List[float] = []

    is_k_nonparam = key in ("thrombocytosis", "leukocytosis", "bga_vs_plasma_k")

    for _ in range(n_reps):
        diffs: List[float] = []
        in_bench = 0
        conc_num = 0
        conc_den = 0

        if key == "tier2_delta":
            for _p in range(n_quota):
                tp0 = clip(rng.gauss(6.4, 1.3), 3.5, 11.0)
                tg0 = clip(math.exp(rng.gauss(5.0, 0.7)), 50.0, 2500.0)
                pwf0 = waugh_pwf(tp0, tg0)
                # Realistic 4–8 h ICU fluid/albumin shift (±0.010 PWF drift)
                pwf1 = clip(pwf0 + rng.uniform(-0.010, 0.010), 0.88, 0.97)
                na0 = rng.uniform(120.0, 155.0)
                # Realistic 4–8 h therapeutic delta Na+ (±2 to ±6 mmol/L respecting <=8–10/24h ODS cap)
                sign = 1.0 if rng.random() < 0.5 else -1.0
                delta_true = sign * rng.uniform(1.5, 6.0)
                na1 = na0 + delta_true

                unit_na = rng.gauss(0.0, UNIT_SD_NA)
                bga0 = na0 + CALIB_OFFSET_NA + unit_na + rng.gauss(0.0, SIGMA_BGA_NA)
                bga1 = na1 + CALIB_OFFSET_NA + unit_na + rng.gauss(0.0, SIGMA_BGA_NA)
                ser0 = na0 * (pwf0 / PWF_REF) + rng.gauss(0.0, SIGMA_LAB_NA)
                ser1 = na1 * (pwf1 / PWF_REF) + rng.gauss(0.0, SIGMA_LAB_NA)

                dbga = bga1 - bga0
                dser = ser1 - ser0
                d = dbga - dser
                diffs.append(d)
                if abs(d) <= BENCH_DELTA_NA:
                    in_bench += 1
                # Noise-grounded exclusion zone: 0.5*(|dBGA|+|dSer|) > 2.0 mmol/L (since single-delta SD ~ 1.3–1.4)
                if 0.5 * (abs(dbga) + abs(dser)) > 2.0:
                    conc_den += 1
                    if (dbga > 0 and dser > 0) or (dbga < 0 and dser < 0):
                        conc_num += 1
        else:
            # Draw directly from the UNIFIED generator until exact minimum quota n_quota is reached (fixes S2 & S3)
            while len(diffs) < n_quota:
                pt = draw_patient_unified(rng)
                if not _match_stratum(pt, key):
                    continue
                if key in ("normoproteinemic", "hypoproteinemia", "high_solids"):
                    d = pt["na_bga"] - pt["na_ser"]
                    bench = BENCH_NA
                elif key == "bga_vs_plasma_k":
                    d = pt["k_bga"] - pt["k_pla"]
                    bench = BENCH_K_PRIMARY
                elif key == "leukocytosis":
                    # Show BGA minus Li-Heparin Plasma to expose reverse pseudohyperkalemia in plasma (negative BGA-Plasma)
                    d = pt["k_bga"] - pt["k_pla"]
                    bench = BENCH_K_PRIMARY
                else:
                    # Thrombocytosis: BGA minus Clotted SST Serum
                    d = pt["k_bga"] - pt["k_ser"]
                    bench = BENCH_K_PRIMARY
                diffs.append(d)
                if abs(d) <= bench:
                    in_bench += 1

        m, sd = mean_and_sd(diffs)
        bias_sum += m
        sd_sum += sd
        cp_sum += in_bench / n_quota
        if is_k_nonparam:
            diffs.sort()
            q025_list.append(percentile_sorted(diffs, 0.025))
            q975_list.append(percentile_sorted(diffs, 0.975))
        else:
            hw_out, _ = zou2013_mover_hw(sd, n_quota)
            hw_sum += hw_out
        if conc_den > 0:
            conc_sum += conc_num / conc_den

    return {
        "n_reps": n_reps,
        "bias_sum": bias_sum,
        "sd_sum": sd_sum,
        "hw_sum": hw_sum,
        "cp_sum": cp_sum,
        "conc_sum": conc_sum,
        "q025_list": q025_list,
        "q975_list": q975_list,
    }


def run_subgroup_mc(key: str, n_quota: int, n_iterations: int, base_seed: int, executor) -> Dict[str, object]:
    per_chunk = n_iterations // N_CHUNKS
    rem = n_iterations % N_CHUNKS
    tasks = []
    for i in range(N_CHUNKS):
        reps = per_chunk + (1 if i < rem else 0)
        if reps > 0:
            tasks.append((base_seed + i * 2027, reps, key, n_quota))

    results = list(executor.map(_run_subgroup_chunk, tasks))
    tot = sum(r["n_reps"] for r in results)
    bias = sum(r["bias_sum"] for r in results) / tot
    sd = sum(r["sd_sum"] for r in results) / tot
    cp = sum(r["cp_sum"] for r in results) / tot
    conc = sum(r["conc_sum"] for r in results) / tot

    is_k_nonparam = key in ("thrombocytosis", "leukocytosis", "bga_vs_plasma_k")
    prec = 3 if is_k_nonparam else 2

    if is_k_nonparam:
        all_q025: List[float] = []
        all_q975: List[float] = []
        for r in results:
            all_q025.extend(r["q025_list"])
            all_q975.extend(r["q975_list"])
        all_q025.sort()
        all_q975.sort()
        loa_lo = sum(all_q025) / len(all_q025)
        loa_hi = sum(all_q975) / len(all_q975)
        hw = max(
            0.5 * (percentile_sorted(all_q025, 0.975) - percentile_sorted(all_q025, 0.025)),
            0.5 * (percentile_sorted(all_q975, 0.975) - percentile_sorted(all_q975, 0.025)),
        )
        loa_method = "Nonparametric 2.5th–97.5th pct"
    else:
        loa_lo = bias - Z_975 * sd
        loa_hi = bias + Z_975 * sd
        hw = sum(r["hw_sum"] for r in results) / tot
        loa_method = "Zou (2013) MOVER"

    out: Dict[str, object] = {
        "key": key,
        "n": n_quota,
        "mean_bias": round(bias, prec),
        "sd": round(sd, prec),
        "loa_lower": round(loa_lo, prec),
        "loa_upper": round(loa_hi, prec),
        "loa_ci_hw": round(hw, prec),
        "loa_method": loa_method,
        "cp_tea": round(cp * 100.0, 1),
    }
    if key == "tier2_delta":
        out["concordance_rate"] = round(conc * 100.0, 1)
    return out


def generate_representative_cohort(seed: int = SEED) -> Dict[str, object]:
    """Generate a single reproducible synthetic cohort (n=340 Tier 1, n=78 Tier 2) using the unified generator."""
    rng = random.Random(seed + 77777)
    tier1 = []
    na_grid_counts = {"A": 0, "B": 0, "CD": 0}
    k_grid_counts = {"A": 0, "B": 0, "CD": 0}
    na_raw_cross_total = 0
    na_mag_cross_total = 0
    k_raw_cross_total = 0
    k_mag_cross_total = 0

    for i in range(340):
        pt = draw_patient_unified(rng)
        tp, tg, plt, wbc = pt["tp"], pt["tg"], pt["plt"], pt["wbc"]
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
        elif pt["ser_hemolyzed"] or pt["bga_hemolyzed"]:
            k_stratum = "hemolyzed"
        else:
            k_stratum = "normal"

        na_zone, na_raw_c, na_mag_c = classify_na_zones(pt["na_ser"], pt["na_bga"])
        k_zone, k_raw_c, k_mag_c = classify_k_zones(pt["k_ser"], pt["k_bga"])
        na_grid_counts[na_zone] += 1
        k_grid_counts[k_zone] += 1
        if na_raw_c:
            na_raw_cross_total += 1
        if na_mag_c:
            na_mag_cross_total += 1
        if k_raw_c:
            k_raw_cross_total += 1
        if k_mag_c:
            k_mag_cross_total += 1

        tier1.append({
            "id": i + 1,
            "tp": round(tp, 2),
            "tg": round(tg, 1),
            "plt": round(plt, 0),
            "wbc": round(wbc, 1),
            "glucose": round(pt["glucose"], 1),
            "urea": round(pt["urea"], 1),
            "hct": round(pt["hct"], 1),
            "ph": round(pt["ph"], 3),
            "sample_type": pt["sample_type"],
            "transport_mode": pt["transport_mode"],
            "analyzer_id": pt["analyzer_id"],
            "anticoagulated": pt["anticoagulated"],
            "hemolyzed": pt["ser_hemolyzed"],
            "pla_hemolyzed": pt["pla_hemolyzed"],
            "bga_hemolyzed": pt["bga_hemolyzed"],
            "pwf": round(pt["pwf"], 4),
            "na_bga": round(pt["na_bga"], 2),
            "na_pla": round(pt["na_pla"], 2),
            "na_ser": round(pt["na_ser"], 2),
            "na_mean": round((pt["na_bga"] + pt["na_ser"]) / 2.0, 2),
            "na_diff": round(pt["na_bga"] - pt["na_ser"], 2),
            "k_bga": round(pt["k_bga"], 3),
            "k_pla": round(pt["k_pla"], 3),
            "k_ser": round(pt["k_ser"], 3),
            "k_mean": round((pt["k_bga"] + pt["k_ser"]) / 2.0, 3),
            "k_diff": round(pt["k_bga"] - pt["k_ser"], 3),
            "k_bga_minus_pla": round(pt["k_bga"] - pt["k_pla"], 3),
            "k_ser_minus_pla": round(pt["k_ser"] - pt["k_pla"], 3),
            "na_stratum": na_stratum,
            "k_stratum": k_stratum,
            "na_zone": na_zone,
            "k_zone": k_zone,
        })

    na_reg = ols_and_deming([p["na_ser"] for p in tier1], [p["na_bga"] for p in tier1], LAMBDA_NA)
    k_reg = ols_and_deming([p["k_ser"] for p in tier1], [p["k_bga"] for p in tier1], LAMBDA_K)

    # Tier 2 longitudinal delta cohort (n=78, realistic 4-8h deltas ±1.5 to ±6.0 mmol/L)
    tier2 = []
    conc_num = 0
    conc_den = 0
    for j in range(TIER2_N):
        tp0 = clip(rng.gauss(6.4, 1.3), 3.5, 11.0)
        tg0 = clip(math.exp(rng.gauss(5.0, 0.7)), 50.0, 2500.0)
        pwf0 = waugh_pwf(tp0, tg0)
        pwf1 = clip(pwf0 + rng.uniform(-0.010, 0.010), 0.88, 0.97)
        na0 = rng.uniform(120.0, 155.0)
        sign = 1.0 if rng.random() < 0.5 else -1.0
        delta_true = sign * rng.uniform(1.5, 6.0)
        na1 = na0 + delta_true

        unit_na = rng.gauss(0.0, UNIT_SD_NA)
        bga0 = na0 + CALIB_OFFSET_NA + unit_na + rng.gauss(0.0, SIGMA_BGA_NA)
        bga1 = na1 + CALIB_OFFSET_NA + unit_na + rng.gauss(0.0, SIGMA_BGA_NA)
        ser0 = na0 * (pwf0 / PWF_REF) + rng.gauss(0.0, SIGMA_LAB_NA)
        ser1 = na1 * (pwf1 / PWF_REF) + rng.gauss(0.0, SIGMA_LAB_NA)

        dbga = bga1 - bga0
        dser = ser1 - ser0
        excluded = 0.5 * (abs(dbga) + abs(dser)) <= 2.0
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
        "na_crossings": {"raw": na_raw_cross_total, "mag_filtered": na_mag_cross_total},
        "k_crossings": {"raw": k_raw_cross_total, "mag_filtered": k_mag_cross_total},
        "na_regression": na_reg,
        "k_regression": k_reg,
        "tier2_concordance_pct": round(100.0 * conc_num / max(1, conc_den), 1),
        "tier1": tier1,
        "tier2": tier2,
    }


def _run_all(executor) -> Tuple[Dict[str, object], Dict[str, object]]:
    operating_matrix = []
    for idx, n_val in enumerate(SAMPLE_SIZES):
        row = run_mc_for_n(n_val, N_ITERATIONS, SEED + idx * 10000, executor)
        operating_matrix.append(row)
        print(
            f"  Table 6.1 n={n_val:3d}: Na+ Zou-HW=±{row['na_loa_ci_hw']:.3f} (Assur {row['na_assur_040']}%), "
            f"LoA=[{row['na_loa_lower']}, {row['na_loa_upper']}], CP(±4)={row['na_cp_4']}% | "
            f"K+ pct-HW=±{row['k_loa_ci_hw']:.3f}, pct-LoA=[{row['k_loa_lower']}, {row['k_loa_upper']}], "
            f"CP(±0.30)={row['k_cp_03']}% (vs Plasma {row['kp_cp_03']}%) [{row['status']}]"
        )

    table_lookup = {r["n"]: r for r in operating_matrix}
    precision_curve = []
    for idx, n_val in enumerate(CURVE_SAMPLE_SIZES):
        if n_val in table_lookup:
            r = table_lookup[n_val]
        else:
            r = run_mc_for_n(n_val, 2500, SEED + 500000 + idx * 10000, executor)
        precision_curve.append({
            "n": r["n"],
            "na_loa_ci_hw": r["na_loa_ci_hw"],
            "na_loa_ci_hw_inner": r["na_loa_ci_hw_inner"],
            "k_loa_ci_hw": r["k_loa_ci_hw"],
            "na_assur_040": r["na_assur_040"],
            "na_cp_4": r["na_cp_4"],
            "k_cp_03": r["k_cp_03"],
            "kp_cp_03": r["kp_cp_03"],
        })

    # Exact minimum quota sample sizes (fixes S2 & S3)
    subgroup_specs = [
        ("normoproteinemic", "Normoproteinemic Core (TP 5.5–8.5, TG ≤ 500; n=100)", "Na+", 100, "±4.0", "Near-zero systematic bias; narrowest Na+ LoA"),
        ("hypoproteinemia", "ICU Hypoproteinemia (TP < 5.5 g/dL; n=50)", "Na+", 50, "±4.0", "Pseudohypernatremia on iISE (BGA reads lower; negative bias)"),
        ("high_solids", "High-Solids (TP > 8.5 or TG > 500; n=25)", "Na+", 25, "±4.0", "Pseudohyponatremia on iISE (BGA reads higher; positive bias)"),
        ("bga_vs_plasma_k", "3-Arm Control: BGA vs. Li-Heparin Plasma K+ (n=340)", "K+ (vs Plasma)", 340, "±0.30", "Removes clot platelet K+ release; isolates dISE vs. iISE + hemolysis"),
        ("thrombocytosis", "Thrombocytosis: BGA vs. SST Serum (PLT > 450; n=30)", "K+ (vs Serum)", 30, "±0.30", "Clot platelet K+ release inflates SST serum (negative bias; fails ±0.30)"),
        ("leukocytosis", "Hyperleukocytosis: BGA vs. Heparin Plasma (WBC > 50; n=15)", "K+ (vs Plasma)", 15, "±0.30", "Reverse pseudohyperkalemia inflates heparin plasma under shear (BGA < Plasma)"),
        ("tier2_delta", "Tier 2 Longitudinal ΔNa+ (4–8h, ±1.5–6.0; n=78)", "ΔNa+", TIER2_N, "±2.0", "Fixed PWF cancels, but 4-assay noise caps single-sample CP(±2.0) near ~66–70%"),
    ]
    subgroups = []
    for idx, (key, label, analyte, n_quota, bench_label, interp) in enumerate(subgroup_specs):
        res = run_subgroup_mc(key, n_quota, N_ITERATIONS, SEED + 900000 + idx * 10000, executor)
        res["label"] = label
        res["analyte"] = analyte
        res["tea_label"] = bench_label
        res["interpretation"] = interp
        subgroups.append(res)
        print(f"  Table 6.2 {key:18s} (n={n_quota:3d}): bias={res['mean_bias']}, LoA=[{res['loa_lower']}, {res['loa_upper']}], HW=±{res['loa_ci_hw']}, CP={res['cp_tea']}%")

    scatter = generate_representative_cohort(SEED)
    summary = {
        "meta": {
            "seed": SEED,
            "iterations": N_ITERATIONS,
            "chunks": N_CHUNKS,
            "population": "Adult ICU / ED / Acute Wards",
            "arms": ["BGA Whole Blood (dISE)", "Central Lab Li-Heparin Plasma (iISE)", "Central Lab Clotted SST Serum (iISE)"],
            "pwf_ref": round(PWF_REF, 4),
            "loa_ci_method_na": "Zou (2013) MOVER approximate outer/inner 95% CI",
            "loa_ci_method_k": "Nonparametric 2.5th–97.5th percentile LoA (BCa bootstrap CI)",
            "benchmark_rule": "CLIA 2024 PT Benchmarks (Na+ ±4.0, K+ ±0.30 mmol/L; 87 FR 41194)",
            "lambda_na": round(LAMBDA_NA, 4),
            "lambda_k": round(LAMBDA_K, 4),
            "defaults": {
                "n": 400,
                "hypoproteinemia_pct": 25,
                "bga_noise_mult": 1.0,
                "thrombocytosis_pct": 10,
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

    workers = min(os.cpu_count() or 4, N_CHUNKS)
    print(f"Running {N_ITERATIONS:,}-iteration simulation ({N_CHUNKS} fixed chunks, seed={SEED}, PWF_ref={PWF_REF:.4f})...")

    try:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            summary, scatter = _run_all(executor)
    except PermissionError:
        print("ProcessPoolExecutor restricted by sandbox; falling back to single-process execution...")
        with ThreadPoolExecutor(max_workers=1) as executor:
            summary, scatter = _run_all(executor)

    summary_path = data_dir / "sim_summary.json"
    scatter_path = data_dir / "sim_scatter.json"
    js_path = data_dir / "sim_ground_truth.js"

    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    scatter_path.write_text(json.dumps(scatter, indent=2), encoding="utf-8")
    js_content = (
        "// Auto-generated by scripts/simulate_electrolytes.py (seed=42, 10,000 iterations, 10 fixed chunks)\n"
        f"window.__GROUND_TRUTH_SUMMARY__ = {json.dumps(summary)};\n"
        f"window.__GROUND_TRUTH_SCATTER__ = {json.dumps(scatter)};\n"
    )
    js_path.write_text(js_content, encoding="utf-8")
    print(f"Saved {summary_path}, {scatter_path}, and {js_path}.")


if __name__ == "__main__":
    main()
