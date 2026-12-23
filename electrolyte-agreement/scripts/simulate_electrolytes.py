#!/usr/bin/env python3
"""
Electrolyte Agreement Protocol — Canonical 3-Arm Monte Carlo Simulation Engine
==============================================================================
Single source of truth for:
  - data/sim_summary.json
  - data/sim_scatter.json
  - data/sim_ground_truth.js  (exports window.__GROUND_TRUTH_SUMMARY__ & window.__GROUND_TRUTH_SCATTER__)

Design & Statistical Specifications:
  - Population: Adult-only (>=18 yr ICU, ED, Acute Medical/Surgical Wards)
  - 3-Arm Paired Design (t = 0 from same vascular access):
      1. Bedside BGA whole blood (dISE)
      2. Central Lab Li-Heparin Plasma (iISE)
      3. Central Lab Clotted SST Serum (iISE)
  - Primary Benchmarks: CLIA 2024 PT reference limits (87 FR 41194, implemented Jan 1, 2025):
      Na+ +/- 4.0 mmol/L | K+ +/- 0.30 mmol/L (bedside +/- 0.50 secondary)
  - Precision Targets (estimation precision, NOT agreement pass/fail):
      Na+ Zou (2013) MOVER outer 95% CI HW <= 0.40 mmol/L (>= 80% assurance)
      K+  Nonparametric 2.5th-97.5th percentile LoA empirical MC HW <= 0.100 mmol/L (>= 80% assurance)
  - Na+ Sizing Options:
      Option A: 2-Stage Pilot-Anchored Adaptive (Stage 1 pilot n=60 -> Table 6.1B SD re-estimation)
      Option B: Conservative Upfront Fixed (SD = 2.50 -> n = 520 evaluable / 612 enrolled)
  - IPW Consecutive Case-Mix Reweighting:
      Explicit Kish effective sample size n_eff = (sum w)^2 / sum(w^2) & weighted LoA
  - Small Strata (n < 146):
      Exact two-sided 95% nonparametric bound for 2.5th percentile requires n >= 146;
      strata with n = 30 or n = 15 report descriptive median, IQR, bias + 95% CI, and range (no LoA).
  - Reproducibility:
      Full 10,000 iterations on EVERY sample size and curve point, seeded deterministically (seed = 42).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np

# ---------------------------------------------------------------------------
# 1. LOCKED PROTOCOL & LITERATURE-ANCHORED PARAMETERS
# ---------------------------------------------------------------------------
SEED = 42
N_ITERATIONS = 10000
N_CHUNKS = 10  # 1,000 iterations per chunk for deterministic reproducibility

SAMPLE_SIZES = [40, 150, 250, 300, 340, 400, 520, 600, 740]
CURVE_SAMPLE_SIZES = [40, 60, 80, 100, 125, 150, 175, 200, 250, 300, 340, 400, 450, 500, 520, 600, 740]
DEFAULT_TIER1_N = 400   # Option A baseline (SD ~ 2.04) -> 471 enrolled at 15% attrition
CONSERVATIVE_N = 520    # Option B upfront (SD = 2.50)  -> 612 enrolled at 15% attrition
TIER2_N = 78            # 100 enrolled -> 78 evaluable at 22% attrition
ATTRITION_TIER1 = 0.15
MIN_N_NONPARAM_LOA = 146  # ceil(ln(0.025) / ln(0.975))

# Primary CLIA 2024 PT reference benchmarks (implemented Jan 1, 2025)
BENCH_NA = 4.0
BENCH_K_PRIMARY = 0.30
BENCH_K_BEDSIDE = 0.50
BENCH_DELTA_NA = 2.0

# Precision targets (estimation precision sizing)
TARGET_NA_HW = 0.40       # 10% of +/-4.0 Na+ benchmark (Zou 2013 MOVER outer HW)
TARGET_K_PCT_HW = 0.100   # One-third of +/-0.30 K+ benchmark (openly justified)
TARGET_ASSURANCE = 80.0   # >= 80% probability of achieving target HW

# Baseline analytical imprecision & between-unit spread
SIGMA_BGA_NA = 0.90
SIGMA_LAB_NA = 1.00
UNIT_SD_NA = 0.25
CALIB_OFFSET_NA = -0.15

SIGMA_BGA_K = 0.07
SIGMA_LAB_K = 0.06
UNIT_SD_K = 0.02
CALIB_OFFSET_K = -0.02

LAMBDA_NA = (SIGMA_BGA_NA ** 2) / (SIGMA_LAB_NA ** 2)
LAMBDA_K = (SIGMA_BGA_K ** 2) / (SIGMA_LAB_K ** 2)

# Preanalytical & biological parameters
PWF_REF = 0.9384  # Waugh PWF at TP = 7.0 g/dL, TG = 150 mg/dL
PLT_SLOPE_SERUM = 0.0008  # +0.08 mmol/L per 100 x 10^9/L platelets (published 0.05-0.12)
WBC_PLASMA_SHEAR_SLOPE = 0.0045   # Pneumatic-tube shear in fragile leukocytes (CLL)
WBC_PLASMA_HAND_SLOPE = 0.0010    # Residual minimal shift when hand-carried per SOP
SERUM_HEMOLYSIS_RATE = 0.035
BGA_HEMOLYSIS_RATE = 0.015        # Baseline; sensitivity tests 12% (PMC9861078)
DRAW_SHARED_HEMOLYSIS_PROB = 0.45 # Shared venipuncture hemolysis correlation across tubes

Z_975 = 1.959963984540054


# ---------------------------------------------------------------------------
# 2. EXACT STATISTICAL HELPERS
# ---------------------------------------------------------------------------
def enrolled_from_evaluable(n_eval: int, attrition: float = ATTRITION_TIER1) -> int:
    return int(math.ceil(n_eval / (1.0 - attrition)))


def chi2_inv_wilson_hilferty(p: float, df: int) -> float:
    """Accurate Wilson-Hilferty quantile for chi-square (error < 0.05% for df >= 39)."""
    # Exact standard normal quantiles for 0.025 and 0.975
    z = -Z_975 if p < 0.5 else Z_975
    h = 2.0 / (9.0 * df)
    return df * ((1.0 - h + z * math.sqrt(h)) ** 3)


def zou2013_mover_hw(sd: np.ndarray | float, n: int) -> tuple[np.ndarray | float, np.ndarray | float]:
    """
    Zou (2013) MOVER approximate asymmetric outer and inner 95% CI half-widths for 95% LoA.
    Outer bound: sqrt((z * s / sqrt(n))^2 + (z * s * (sqrt(df / chi2_0.025) - 1))^2)
    Inner bound: sqrt((z * s / sqrt(n))^2 + (z * s * (1 - sqrt(df / chi2_0.975)))^2)
    """
    df = max(2, n - 1)
    c_lo = chi2_inv_wilson_hilferty(0.025, df)
    c_hi = chi2_inv_wilson_hilferty(0.975, df)
    f_out = math.sqrt((Z_975 ** 2) / n + (Z_975 * (math.sqrt(df / c_lo) - 1.0)) ** 2)
    f_in = math.sqrt((Z_975 ** 2) / n + (Z_975 * (1.0 - math.sqrt(df / c_hi))) ** 2)
    return sd * f_out, sd * f_in


def waugh_pwf(tp: np.ndarray, tg: np.ndarray) -> np.ndarray:
    """Waugh (1969) plasma water fraction: 0.991 - 0.0073*TP(g/dL) - 0.0000103*TG(mg/dL)."""
    return np.clip(0.991 - 0.0073 * tp - 0.0000103 * tg, 0.80, 0.985)


def weighted_quantile(values: np.ndarray, weights: np.ndarray, q: float) -> float:
    idx = np.argsort(values)
    v = values[idx]
    w = weights[idx]
    cum = np.cumsum(w)
    cum = (cum - 0.5 * w) / cum[-1]
    return float(np.interp(q, cum, v))


def compute_ipw_summary(d_na: np.ndarray, d_k_ser: np.ndarray, d_k_pla: np.ndarray, weights: np.ndarray) -> dict:
    """IPW-reweighted consecutive case-mix LoA + Kish effective sample size."""
    w = weights / np.sum(weights)
    n_eff = float((np.sum(weights) ** 2) / np.sum(weights ** 2))
    deff = float(len(weights) / n_eff)

    mean_na = float(np.sum(w * d_na))
    sd_na = float(math.sqrt(np.sum(w * (d_na - mean_na) ** 2) * (n_eff / max(1.0, n_eff - 1.0))))
    hw_out, hw_in = zou2013_mover_hw(sd_na, max(10, int(round(n_eff))))

    k_lo = weighted_quantile(d_k_ser, weights, 0.025)
    k_hi = weighted_quantile(d_k_ser, weights, 0.975)
    k_bias = float(np.sum(w * d_k_ser))
    k_cp03 = float(np.sum(w[np.abs(d_k_ser) <= BENCH_K_PRIMARY]) * 100.0)
    kp_cp03 = float(np.sum(w[np.abs(d_k_pla) <= BENCH_K_PRIMARY]) * 100.0)
    na_cp4 = float(np.sum(w[np.abs(d_na) <= BENCH_NA]) * 100.0)

    return {
        "n_raw": int(len(weights)),
        "n_eff": round(n_eff, 1),
        "ipw_deff": round(deff, 3),
        "na_bias": round(mean_na, 2),
        "na_sd": round(sd_na, 2),
        "na_loa_lower": round(mean_na - Z_975 * sd_na, 2),
        "na_loa_upper": round(mean_na + Z_975 * sd_na, 2),
        "na_mover_outer_hw": round(float(hw_out), 3),
        "na_cp_4": round(na_cp4, 1),
        "k_bias": round(k_bias, 3),
        "k_loa_lower": round(k_lo, 3),
        "k_loa_upper": round(k_hi, 3),
        "k_cp_03": round(k_cp03, 1),
        "kp_cp_03": round(kp_cp03, 1),
    }


def clopper_pearson_ci(k: int, n: int) -> tuple[float, float]:
    """Normal-Wilson / exact-approx 95% CI for binomial proportion (using Beta via pure math if needed)."""
    if n <= 0:
        return (0.0, 100.0)
    # Exact Clopper-Pearson via regularized incomplete beta binary search? Use Wilson exact-close or exact binomial CDF!
    # Exact binomial tail probability using log-gamma (fast for n <= 500)
    def binom_cdf_le(x: int, n_tot: int, p: float) -> float:
        if p <= 0.0:
            return 1.0
        if p >= 1.0:
            return 1.0 if x >= n_tot else 0.0
        lp = math.log(p)
        lq = math.log(1.0 - p)
        lg_n = math.lgamma(n_tot + 1)
        s = 0.0
        for i in range(0, x + 1):
            s += math.exp(lg_n - math.lgamma(i + 1) - math.lgamma(n_tot - i + 1) + i * lp + (n_tot - i) * lq)
        return min(1.0, s)

    # Lower bound: P(X >= k | p_lo) = 0.025 => P(X <= k-1 | p_lo) = 0.975
    if k == 0:
        p_lo = 0.0
    else:
        lo, hi = 0.0, k / n
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            if binom_cdf_le(k - 1, n, mid) > 0.975:
                lo = mid
            else:
                hi = mid
        p_lo = 0.5 * (lo + hi)

    # Upper bound: P(X <= k | p_hi) = 0.025
    if k == n:
        p_hi = 1.0
    else:
        lo, hi = k / n, 1.0
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            if binom_cdf_le(k, n, mid) < 0.025:
                hi = mid
            else:
                lo = mid
        p_hi = 0.5 * (lo + hi)

    return (round(p_lo * 100.0, 1), round(p_hi * 100.0, 1))


# ---------------------------------------------------------------------------
# 3. VECTORIZED 3-ARM ADULT PATIENT COHORT GENERATOR
# ---------------------------------------------------------------------------
# Quota-enriched sample stratum mix vs. consecutive hospital ICU/ED/ward target mix (for IPW)
STRATA_NAMES = ["normoproteinemic", "hypoproteinemia", "high_solids", "thrombocytosis", "leukocytosis"]
# Enriched study enrollment probabilities (matching protocol quotas across n=400)
P_ENRICHED = np.array([0.55, 0.25, 0.065, 0.095, 0.040])
# Consecutive adult ICU/ED/acute ward target prevalence (for IPW reweighting)
P_CONSECUTIVE = np.array([0.66, 0.22, 0.035, 0.070, 0.015])
IPW_WEIGHT_BY_STRATUM = P_CONSECUTIVE / P_ENRICHED


def simulate_3arm_batch(
    rng: np.random.Generator,
    n_reps: int,
    n_patients: int,
    stratum_override: str | None = None,
    sigma_bga_na: float = SIGMA_BGA_NA,
    sigma_lab_na: float = SIGMA_LAB_NA,
    unit_sd_na: float = UNIT_SD_NA,
    bga_hem_rate: float = BGA_HEMOLYSIS_RATE,
    protein_slope_mode: str = "waugh",     # "waugh" (1.09) or "katrangi" (1.29)
    sop_hand_carry_wbc: bool = True,       # L1: True enforces hand-carry SOP for WBC > 50
    cll_extreme_outliers: bool = False,    # L5: rare extreme CLL plasma K+ spike sensitivity
    return_details: bool = False,
) -> dict:
    """
    Vectorized generator for (n_reps, n_patients) 3-arm adult cohorts.
    """
    shape = (n_reps, n_patients)

    if stratum_override is None:
        stratum_idx = rng.choice(len(STRATA_NAMES), size=shape, p=P_ENRICHED)
    else:
        s_i = STRATA_NAMES.index(stratum_override)
        stratum_idx = np.full(shape, s_i, dtype=np.int32)

    ipw_w = IPW_WEIGHT_BY_STRATUM[stratum_idx]

    # Baseline clinical covariates
    tp = np.clip(rng.normal(6.8, 0.65, size=shape), 5.5, 8.5)
    tg = np.clip(np.exp(rng.normal(4.85, 0.45, size=shape)), 50.0, 500.0)
    plt = np.clip(rng.normal(240.0, 70.0, size=shape), 50.0, 440.0)
    wbc = np.clip(rng.normal(9.5, 3.8, size=shape), 2.0, 35.0)

    # Apply stratum-specific physiological distributions
    m_hypo = stratum_idx == 1
    if np.any(m_hypo):
        tp[m_hypo] = np.clip(rng.normal(4.6, 0.55, size=np.sum(m_hypo)), 3.0, 5.49)

    m_high = stratum_idx == 2
    if np.any(m_high):
        n_hi = int(np.sum(m_high))
        is_hyperprot = rng.random(n_hi) < 0.55
        tp_hi = np.where(is_hyperprot, np.clip(rng.normal(10.0, 1.0, size=n_hi), 8.6, 13.0), np.clip(rng.normal(6.9, 0.6, size=n_hi), 5.6, 8.4))
        tg_hi = np.where(is_hyperprot, np.clip(np.exp(rng.normal(5.0, 0.4, size=n_hi)), 60.0, 480.0), np.clip(rng.uniform(700.0, 2600.0, size=n_hi), 505.0, 3000.0))
        tp[m_high] = tp_hi
        tg[m_high] = tg_hi

    m_plt = stratum_idx == 3
    if np.any(m_plt):
        plt[m_plt] = np.clip(rng.uniform(460.0, 1050.0, size=np.sum(m_plt)), 451.0, 1200.0)

    m_wbc = stratum_idx == 4
    if np.any(m_wbc):
        wbc[m_wbc] = np.clip(rng.uniform(55.0, 220.0, size=np.sum(m_wbc)), 51.0, 300.0)

    glucose = np.clip(rng.normal(155.0, 65.0, size=shape), 55.0, 650.0)
    urea = np.clip(rng.normal(42.0, 24.0, size=shape), 10.0, 210.0)
    hct = np.clip(rng.normal(34.0, 6.5, size=shape), 18.0, 56.0)
    ph = np.clip(rng.normal(7.38, 0.08, size=shape), 7.05, 7.60)
    is_arterial = rng.random(size=shape) < 0.65
    anticoagulated = rng.random(size=shape) < 0.35
    analyzer_idx = rng.integers(1, 5, size=shape)

    # L1 FIX: Enforce mandatory hand-carry SOP when WBC > 50 (default sop_hand_carry_wbc=True)
    if sop_hand_carry_wbc:
        # 60% pneumatic for WBC <= 50; 0% pneumatic (100% hand-carried) for WBC > 50 per SOP
        is_pneumatic = np.where(wbc > 50.0, False, rng.random(size=shape) < 0.60)
    else:
        # Sensitivity scenario: pneumatic tube violation in 60% of WBC > 50
        is_pneumatic = rng.random(size=shape) < 0.60

    # L3 FIX: Correlated draw-level hemolysis across tubes from the same venipuncture
    draw_hem_event = rng.random(size=shape) < (bga_hem_rate * DRAW_SHARED_HEMOLYSIS_PROB)
    bga_hem = draw_hem_event | (rng.random(size=shape) < max(0.0, bga_hem_rate * (1.0 - DRAW_SHARED_HEMOLYSIS_PROB)))
    ser_hem = draw_hem_event | (rng.random(size=shape) < max(0.0, SERUM_HEMOLYSIS_RATE - bga_hem_rate * DRAW_SHARED_HEMOLYSIS_PROB))
    pla_hem = draw_hem_event | (rng.random(size=shape) < max(0.0, SERUM_HEMOLYSIS_RATE * 0.8 - bga_hem_rate * DRAW_SHARED_HEMOLYSIS_PROB))

    ser_hem_k = np.where(ser_hem, rng.uniform(0.35, 0.80, size=shape), 0.0)
    pla_hem_k = np.where(pla_hem, rng.uniform(0.30, 0.70, size=shape), 0.0)
    bga_hem_k = np.where(bga_hem, rng.uniform(0.20, 0.55, size=shape), 0.0)

    # Reverse pseudohyperkalemia in fragile leukocytes (CLL): sheared heparin plasma elevates K+ vs whole-blood BGA
    wbc_excess = np.maximum(0.0, wbc - 50.0)
    wbc_plasma_shift = np.where(
        (wbc > 50.0) & is_pneumatic,
        WBC_PLASMA_SHEAR_SLOPE * wbc_excess,
        np.where(wbc > 50.0, WBC_PLASMA_HAND_SLOPE * wbc_excess, 0.0),
    )
    if cll_extreme_outliers:
        # L5 sensitivity: 15% of pneumatic-sheared CLL samples suffer massive lysis (+2.0 to +5.0 mmol/L)
        extreme_mask = (wbc > 50.0) & is_pneumatic & (rng.random(size=shape) < 0.15)
        wbc_plasma_shift = np.where(extreme_mask, wbc_plasma_shift + rng.uniform(2.0, 5.0, size=shape), wbc_plasma_shift)

    # True Na+ (including dysnatremia tails) and True K+
    u_na = rng.random(size=shape)
    na_true = np.where(
        u_na < 0.12,
        rng.uniform(115.0, 124.9, size=shape),
        np.where(u_na < 0.24, rng.uniform(150.1, 165.0, size=shape), np.clip(rng.normal(138.0, 5.5, size=shape), 125.0, 150.0)),
    )
    u_k = rng.random(size=shape)
    k_true = np.where(
        u_k < 0.14,
        rng.uniform(2.3, 3.1, size=shape),
        np.where(u_k < 0.28, rng.uniform(5.3, 6.8, size=shape), np.clip(rng.normal(4.15, 0.55, size=shape), 3.1, 5.3)),
    )

    pwf = waugh_pwf(tp, tg)
    # L4: Protein exclusion effect (Waugh theoretical 1.09 vs Katrangi 2019 measured 1.29 mmol/L per g/dL)
    if protein_slope_mode == "katrangi":
        # Scale TP deviation from 7.0 by 1.29/1.09 = 1.1835
        pwf_eff = np.clip(0.991 - (0.0073 * (1.29 / 1.09)) * tp - 0.0000103 * tg, 0.78, 0.990)
        pwf_ref_eff = 0.991 - (0.0073 * (1.29 / 1.09)) * 7.0 - 0.0000103 * 150.0
        na_iise_mean = na_true * (pwf_eff / pwf_ref_eff)
    else:
        na_iise_mean = na_true * (pwf / PWF_REF)

    # Unit-specific BGA random spread + small calibration offset
    unit_na = rng.normal(0.0, unit_sd_na, size=shape)
    unit_k = rng.normal(0.0, UNIT_SD_K, size=shape)

    na_bga = na_true + CALIB_OFFSET_NA + unit_na + rng.normal(0.0, sigma_bga_na, size=shape)
    na_pla = na_iise_mean + rng.normal(0.0, sigma_lab_na, size=shape)
    na_ser = na_iise_mean + rng.normal(0.0, sigma_lab_na, size=shape)

    # Clotting platelet K+ release applies ONLY to SST serum (not Li-heparin plasma or BGA)
    plt_k_release = PLT_SLOPE_SERUM * plt
    k_bga = k_true + CALIB_OFFSET_K + unit_k + bga_hem_k + rng.normal(0.0, SIGMA_BGA_K, size=shape)
    k_pla = k_true * (pwf / PWF_REF) + pla_hem_k + wbc_plasma_shift + rng.normal(0.0, SIGMA_LAB_K, size=shape)
    k_ser = k_true * (pwf / PWF_REF) + plt_k_release + ser_hem_k + rng.normal(0.0, SIGMA_LAB_K, size=shape)

    out = {
        "d_na": na_bga - na_ser,
        "d_na_pla": na_bga - na_pla,
        "d_k_ser": k_bga - k_ser,
        "d_k_pla": k_bga - k_pla,
        "d_k_clot": k_ser - k_pla,
        "ipw_w": ipw_w,
    }
    if return_details:
        out.update({
            "stratum_idx": stratum_idx,
            "tp": tp, "tg": tg, "plt": plt, "wbc": wbc, "glucose": glucose, "urea": urea,
            "hct": hct, "ph": ph, "pwf": pwf, "is_arterial": is_arterial,
            "is_pneumatic": is_pneumatic, "anticoagulated": anticoagulated,
            "analyzer_idx": analyzer_idx, "ser_hem": ser_hem, "pla_hem": pla_hem, "bga_hem": bga_hem,
            "na_true": na_true, "k_true": k_true,
            "na_bga": na_bga, "na_pla": na_pla, "na_ser": na_ser,
            "k_bga": k_bga, "k_pla": k_pla, "k_ser": k_ser,
        })
    return out


# ---------------------------------------------------------------------------
# 4. MONTE CARLO EVALUATOR (FULL 10,000 ITERATIONS ON EVERY POINT)
# ---------------------------------------------------------------------------
def evaluate_mc_for_n(
    n_patients: int,
    seed: int,
    sigma_bga_na: float = SIGMA_BGA_NA,
    sigma_lab_na: float = SIGMA_LAB_NA,
    unit_sd_na: float = UNIT_SD_NA,
    bga_hem_rate: float = BGA_HEMOLYSIS_RATE,
    protein_slope_mode: str = "waugh",
    sop_hand_carry_wbc: bool = True,
) -> dict:
    """Run 10,000 iterations in 10 deterministic chunks of 1,000."""
    chunk_size = N_ITERATIONS // N_CHUNKS
    na_biases, na_sds, na_hw_outs, na_hw_ins = [], [], [], []
    na_cp4s, na_tdi90s = [], []
    k_biases, k_sds, k_lo_pcts, k_hi_pcts = [], [], [], []
    k_cp03s, k_cp05s, k_tdi90s = [], [], []
    kp_biases, kp_cp03s = [], []

    # Also compute within-iteration bootstrap K+ pct-LoA HW distribution on 1,000 reps
    # to get true K+ assurance (chance that a study of size n achieves K+ pct-LoA HW <= 0.100)
    for c in range(N_CHUNKS):
        rng = np.random.default_rng(seed + c * 1009)
        b = simulate_3arm_batch(
            rng, chunk_size, n_patients,
            sigma_bga_na=sigma_bga_na, sigma_lab_na=sigma_lab_na, unit_sd_na=unit_sd_na,
            bga_hem_rate=bga_hem_rate, protein_slope_mode=protein_slope_mode,
            sop_hand_carry_wbc=sop_hand_carry_wbc,
        )
        d_na = b["d_na"]
        d_k = b["d_k_ser"]
        d_kp = b["d_k_pla"]

        na_m = np.mean(d_na, axis=1)
        na_s = np.std(d_na, axis=1, ddof=1)
        hw_out, hw_in = zou2013_mover_hw(na_s, n_patients)

        na_biases.append(na_m)
        na_sds.append(na_s)
        na_hw_outs.append(hw_out)
        na_hw_ins.append(hw_in)
        na_cp4s.append(np.mean(np.abs(d_na) <= BENCH_NA, axis=1) * 100.0)
        na_tdi90s.append(np.percentile(np.abs(d_na), 90.0, axis=1))

        k_biases.append(np.mean(d_k, axis=1))
        k_sds.append(np.std(d_k, axis=1, ddof=1))
        k_lo_pcts.append(np.percentile(d_k, 2.5, axis=1))
        k_hi_pcts.append(np.percentile(d_k, 97.5, axis=1))
        k_cp03s.append(np.mean(np.abs(d_k) <= BENCH_K_PRIMARY, axis=1) * 100.0)
        k_cp05s.append(np.mean(np.abs(d_k) <= BENCH_K_BEDSIDE, axis=1) * 100.0)
        k_tdi90s.append(np.percentile(np.abs(d_k), 90.0, axis=1))

        kp_biases.append(np.mean(d_kp, axis=1))
        kp_cp03s.append(np.mean(np.abs(d_kp) <= BENCH_K_PRIMARY, axis=1) * 100.0)

    na_biases = np.concatenate(na_biases)
    na_sds = np.concatenate(na_sds)
    na_hw_outs = np.concatenate(na_hw_outs)
    na_hw_ins = np.concatenate(na_hw_ins)
    na_cp4s = np.concatenate(na_cp4s)
    na_tdi90s = np.concatenate(na_tdi90s)

    k_biases = np.concatenate(k_biases)
    k_sds = np.concatenate(k_sds)
    k_lo_pcts = np.concatenate(k_lo_pcts)
    k_hi_pcts = np.concatenate(k_hi_pcts)
    k_cp03s = np.concatenate(k_cp03s)
    k_cp05s = np.concatenate(k_cp05s)
    k_tdi90s = np.concatenate(k_tdi90s)
    kp_biases = np.concatenate(kp_biases)
    kp_cp03s = np.concatenate(kp_cp03s)

    # Empirical MC sampling half-width of the 2.5th and 97.5th K+ percentiles across 10,000 trials
    k_lo_hw_emp = 0.5 * (np.percentile(k_lo_pcts, 97.5) - np.percentile(k_lo_pcts, 2.5))
    k_hi_hw_emp = 0.5 * (np.percentile(k_hi_pcts, 97.5) - np.percentile(k_hi_pcts, 2.5))
    k_pct_hw_emp = float(max(k_lo_hw_emp, k_hi_hw_emp))

    # Real bootstrap K+ assurance across 2,000 independent simulated studies (200 bootstrap resamples each)
    # using deterministic CRN-friendly seed per n so K+ assurance is low-noise and honest (C1, DEF-ELC-006 fix)
    rng_b = np.random.default_rng(seed + 77777)
    b_trials = 2000
    b_resamp = 200
    b_batch = simulate_3arm_batch(
        rng_b, b_trials, n_patients,
        sigma_bga_na=sigma_bga_na, sigma_lab_na=sigma_lab_na, unit_sd_na=unit_sd_na,
        bga_hem_rate=bga_hem_rate, protein_slope_mode=protein_slope_mode,
        sop_hand_carry_wbc=sop_hand_carry_wbc,
    )["d_k_ser"]
    k_boot_hws = np.empty(b_trials)
    for t in range(b_trials):
        idx = rng_b.integers(0, n_patients, size=(b_resamp, n_patients))
        res = b_batch[t, idx]
        lo_b = np.percentile(res, 2.5, axis=1)
        hi_b = np.percentile(res, 97.5, axis=1)
        hw_lo = 0.5 * (np.percentile(lo_b, 97.5) - np.percentile(lo_b, 2.5))
        hw_hi = 0.5 * (np.percentile(hi_b, 97.5) - np.percentile(hi_b, 2.5))
        k_boot_hws[t] = max(hw_lo, hw_hi)
    k_nonparam_valid = n_patients >= MIN_N_NONPARAM_LOA
    k_assur_raw = float(np.mean(k_boot_hws <= TARGET_K_PCT_HW) * 100.0)
    # Below n = 146, exact nonparametric 2.5th-percentile bounds are undefined (order-statistic boundary artifact).
    # Report 0.0 assurance for valid nonparametric LoA and preserve raw artifact in k_assur_010_raw.
    k_assur_010 = k_assur_raw if k_nonparam_valid else 0.0
    k_boot_hw_mean = float(np.mean(k_boot_hws))

    na_mean = float(np.mean(na_biases))
    na_sd = float(np.mean(na_sds))
    na_hw_out = float(np.mean(na_hw_outs))
    na_hw_in = float(np.mean(na_hw_ins))
    na_assur_040 = float(np.mean(na_hw_outs <= TARGET_NA_HW) * 100.0)

    # Consistent status rule across Python and JS (S3 fix: marginal cutoff 0.55 Na+ / 0.12 K+)
    if na_hw_out <= TARGET_NA_HW and na_assur_040 >= TARGET_ASSURANCE and k_pct_hw_emp <= TARGET_K_PCT_HW and k_assur_010 >= TARGET_ASSURANCE:
        status = "PRECISION MET"
    elif na_hw_out <= 0.55 and k_pct_hw_emp <= 0.120:
        status = "MARGINAL"
    else:
        status = "UNDERPOWERED"

    return {
        "n": n_patients,
        "enrolled_15pct": enrolled_from_evaluable(n_patients),
        "na_loa_ci_hw": round(na_hw_out, 3),
        "na_loa_ci_hw_inner": round(na_hw_in, 3),
        "na_assur_040": round(na_assur_040, 1),
        "na_cp_4": round(float(np.mean(na_cp4s)), 1),
        "na_tdi_90": round(float(np.mean(na_tdi90s)), 2),
        "na_bias": round(na_mean, 2),
        "na_sd": round(na_sd, 2),
        "na_loa_lower": round(na_mean - Z_975 * na_sd, 2),
        "na_loa_upper": round(na_mean + Z_975 * na_sd, 2),
        "k_loa_ci_hw": round(k_pct_hw_emp, 3),
        "k_boot_hw_mean": round(k_boot_hw_mean, 3),
        "k_assur_010": round(k_assur_010, 1),
        "k_assur_010_raw": round(k_assur_raw, 1),
        "k_nonparam_valid": k_nonparam_valid,
        "k_assur_flag": None if k_nonparam_valid else "N/A — order-statistic boundary artifact (n < 146)",
        "k_loa_lower": round(float(np.mean(k_lo_pcts)), 3),
        "k_loa_upper": round(float(np.mean(k_hi_pcts)), 3),
        "k_cp_03": round(float(np.mean(k_cp03s)), 1),
        "k_cp_05": round(float(np.mean(k_cp05s)), 1),
        "k_tdi_90": round(float(np.mean(k_tdi90s)), 2),
        "k_bias": round(float(np.mean(k_biases)), 3),
        "k_sd": round(float(np.mean(k_sds)), 3),
        "kp_cp_03": round(float(np.mean(kp_cp03s)), 1),
        "kp_bias": round(float(np.mean(kp_biases)), 3),
        "status": status,
    }


def evaluate_subgroup_mc(
    key: str,
    label: str,
    analyte: str,
    n_quota: int,
    bench_label: str,
    interp: str,
    seed: int,
    sop_hand_carry_wbc: bool = True,
) -> dict:
    """Evaluate exact minimum-quota strata over 10,000 iterations; omit LoA when n < 146 for K+ (C6)."""
    rng = np.random.default_rng(seed)

    if key == "tier2_delta":
        # S6 FIX: Include 20% near-zero true changes (-1.5 to +1.5) + 80% therapeutic changes (±1.5 to ±6.0)
        shape = (N_ITERATIONS, n_quota)
        tp0 = np.clip(rng.normal(6.2, 1.3, size=shape), 3.2, 9.5)
        tg0 = np.clip(np.exp(rng.normal(5.0, 0.7, size=shape)), 50.0, 2500.0)
        pwf0 = waugh_pwf(tp0, tg0)
        pwf1 = np.clip(pwf0 + rng.uniform(-0.010, 0.010, size=shape), 0.88, 0.97)
        na0 = rng.uniform(120.0, 155.0, size=shape)
        is_small = rng.random(size=shape) < 0.20
        signs = np.where(rng.random(size=shape) < 0.5, 1.0, -1.0)
        delta_true = np.where(is_small, rng.uniform(-1.5, 1.5, size=shape), signs * rng.uniform(1.5, 6.0, size=shape))
        na1 = na0 + delta_true

        unit_na = rng.normal(0.0, UNIT_SD_NA, size=shape)
        bga0 = na0 + CALIB_OFFSET_NA + unit_na + rng.normal(0.0, SIGMA_BGA_NA, size=shape)
        bga1 = na1 + CALIB_OFFSET_NA + unit_na + rng.normal(0.0, SIGMA_BGA_NA, size=shape)
        ser0 = na0 * (pwf0 / PWF_REF) + rng.normal(0.0, SIGMA_LAB_NA, size=shape)
        ser1 = na1 * (pwf1 / PWF_REF) + rng.normal(0.0, SIGMA_LAB_NA, size=shape)

        d_bga = bga1 - bga0
        d_ser = ser1 - ser0
        diff_delta = d_bga - d_ser

        mean_b = float(np.mean(np.mean(diff_delta, axis=1)))
        sd_b = float(np.mean(np.std(diff_delta, axis=1, ddof=1)))
        hw_out, _ = zou2013_mover_hw(sd_b, n_quota)
        cp_2 = float(np.mean(np.abs(diff_delta) <= BENCH_DELTA_NA) * 100.0)

        # 4-Quadrant concordance outside 0.5*(|d_bga| + |d_ser|) <= 2.0
        keep = 0.5 * (np.abs(d_bga) + np.abs(d_ser)) > 2.0
        conc = (d_bga * d_ser > 0) & keep
        n_kept = np.sum(keep, axis=1)
        conc_rates = np.where(n_kept > 0, 100.0 * np.sum(conc, axis=1) / np.maximum(1, n_kept), np.nan)
        conc_mean = float(np.nanmean(conc_rates))
        excl_pct = float(np.mean(~keep) * 100.0)

        return {
            "key": key, "label": label, "analyte": analyte, "n": n_quota,
            "mean_bias": round(mean_b, 2), "sd": round(sd_b, 2),
            "loa_lower": round(mean_b - Z_975 * sd_b, 2), "loa_upper": round(mean_b + Z_975 * sd_b, 2),
            "loa_ci_hw": round(float(hw_out), 2),
            "loa_method": "Zou (2013) MOVER",
            "cp_tea": round(cp_2, 1),
            "concordance_rate": round(conc_mean, 1),
            "excluded_pct": round(excl_pct, 1),
            "tea_label": bench_label, "interpretation": interp,
        }

    # Stratum-specific 3-arm simulation
    stratum_map = {
        "normoproteinemic": "normoproteinemic",
        "hypoproteinemia": "hypoproteinemia",
        "high_solids": "high_solids",
        "bga_vs_plasma_k": None,
        "thrombocytosis": "thrombocytosis",
        "leukocytosis_sop": "leukocytosis",
        "leukocytosis_shear": "leukocytosis",
    }
    b = simulate_3arm_batch(
        rng, N_ITERATIONS, n_quota,
        stratum_override=stratum_map[key],
        sop_hand_carry_wbc=(key != "leukocytosis_shear") and sop_hand_carry_wbc,
    )

    if analyte == "Na+":
        diffs = b["d_na"]
        m = np.mean(diffs, axis=1)
        s = np.std(diffs, axis=1, ddof=1)
        hw_out, _ = zou2013_mover_hw(s, n_quota)
        cp = np.mean(np.abs(diffs) <= BENCH_NA, axis=1) * 100.0
        mean_b = float(np.mean(m))
        sd_b = float(np.mean(s))
        return {
            "key": key, "label": label, "analyte": analyte, "n": n_quota,
            "mean_bias": round(mean_b, 2), "sd": round(sd_b, 2),
            "loa_lower": round(mean_b - Z_975 * sd_b, 2), "loa_upper": round(mean_b + Z_975 * sd_b, 2),
            "loa_ci_hw": round(float(np.mean(hw_out)), 2),
            "loa_method": "Zou (2013) MOVER",
            "cp_tea": round(float(np.mean(cp)), 1),
            "tea_label": bench_label, "interpretation": interp,
        }
    else:
        diffs = b["d_k_ser"] if "Serum" in analyte else b["d_k_pla"]
        m = np.mean(diffs, axis=1)
        s = np.std(diffs, axis=1, ddof=1)
        med = np.median(diffs, axis=1)
        q25 = np.percentile(diffs, 25.0, axis=1)
        q75 = np.percentile(diffs, 75.0, axis=1)
        cp = np.mean(np.abs(diffs) <= BENCH_K_PRIMARY, axis=1) * 100.0

        # C6 FIX: Omit nonparametric percentile LoA when n < 146
        if n_quota < MIN_N_NONPARAM_LOA:
            bias_ci_hw = Z_975 * float(np.mean(s)) / math.sqrt(n_quota)
            return {
                "key": key, "label": label, "analyte": analyte, "n": n_quota,
                "mean_bias": round(float(np.mean(m)), 3),
                "bias_ci_hw": round(bias_ci_hw, 3),
                "median": round(float(np.mean(med)), 3),
                "q25": round(float(np.mean(q25)), 3),
                "q75": round(float(np.mean(q75)), 3),
                "sd": round(float(np.mean(s)), 3),
                "loa_lower": None,
                "loa_upper": None,
                "loa_ci_hw": None,
                "loa_method": "Descriptive only (n < 146; LoA omitted)",
                "cp_tea": round(float(np.mean(cp)), 1),
                "tea_label": bench_label, "interpretation": interp,
            }
        else:
            lo_p = np.percentile(diffs, 2.5, axis=1)
            hi_p = np.percentile(diffs, 97.5, axis=1)
            hw_lo = 0.5 * (np.percentile(lo_p, 97.5) - np.percentile(lo_p, 2.5))
            hw_hi = 0.5 * (np.percentile(hi_p, 97.5) - np.percentile(hi_p, 2.5))
            return {
                "key": key, "label": label, "analyte": analyte, "n": n_quota,
                "mean_bias": round(float(np.mean(m)), 3),
                "sd": round(float(np.mean(s)), 3),
                "loa_lower": round(float(np.mean(lo_p)), 3),
                "loa_upper": round(float(np.mean(hi_p)), 3),
                "loa_ci_hw": round(float(max(hw_lo, hw_hi)), 3),
                "loa_method": "Nonparametric 2.5th–97.5th pct (MC emp. HW)",
                "cp_tea": round(float(np.mean(cp)), 1),
                "tea_label": bench_label, "interpretation": interp,
            }


# ---------------------------------------------------------------------------
# 5. SD-TO-SAMPLE-SIZE RE-ESTIMATION TABLE (C2: BOTH OPTIONS FOR Na+)
# ---------------------------------------------------------------------------
def build_sd_reestimation_table(seed: int) -> list[dict]:
    """
    Exact Zou (2013) MOVER assurance across published ICU Na+ SD range (1.80 to 3.00).
    Provides the Stage-1-to-Stage-2 adaptive lookup table AND conservative upfront Option B.
    """
    rng = np.random.default_rng(seed)
    sd_grid = [
        (1.80, "Lower published ICU bound (well-controlled single-unit)"),
        (2.04, "Baseline simulated cohort (Option A starting point)"),
        (2.27, "Weld et al. (2016/2017) analytical SD 1.74 + PWF spread"),
        (2.50, "Conservative Upfront Design (Option B recommended fixed N)"),
        (2.75, "High-heterogeneity multi-ICU case-mix"),
        (3.00, "Upper published ICU bound (extreme hypoproteinemia/lipid mix)"),
    ]
    rows = []
    for sd_val, desc in sd_grid:
        # Find exact assurance at n=400 and n=520, and minimum n for >= 80% assurance
        def assur_at(n_val: int) -> tuple[float, float]:
            df = n_val - 1
            s_draws = sd_val * np.sqrt(rng.chisquare(df, size=N_ITERATIONS) / df)
            hw_out, _ = zou2013_mover_hw(s_draws, n_val)
            return round(float(np.mean(hw_out <= TARGET_NA_HW) * 100.0), 1), round(float(np.mean(hw_out)), 3)

        a400, hw400 = assur_at(400)
        a520, hw520 = assur_at(520)

        # Search minimum n (in steps of 10) achieving >= 80% assurance for <= 0.40 HW
        n_req = 40
        while n_req <= 1200:
            a_try, _ = assur_at(n_req)
            if a_try >= TARGET_ASSURANCE:
                break
            n_req += 10
        a_req, hw_req = assur_at(n_req)
        rows.append({
            "sd": sd_val,
            "scenario": desc,
            "assur_at_400": a400,
            "hw_at_400": hw400,
            "assur_at_520": a520,
            "hw_at_520": hw520,
            "n_evaluable_80pct": n_req,
            "n_enrolled_15pct": enrolled_from_evaluable(n_req),
            "assur_at_n_req": a_req,
            "hw_at_n_req": hw_req,
        })
    return rows


# ---------------------------------------------------------------------------
# 6. LITERATURE-ANCHORED SENSITIVITY MATRIX (L2, L3, L4, L5)
# ---------------------------------------------------------------------------
def build_sensitivity_matrix(seed: int) -> list[dict]:
    """Run explicit sensitivity checks at n=400 and n=520 for L2, L3, L4, L5."""
    specs = [
        ("baseline", "Baseline Model (SD_analyt 1.37, BGA hem 1.5%, Waugh 1.09, SOP hand-carry)",
         dict(sigma_bga_na=0.90, sigma_lab_na=1.00, unit_sd_na=0.25, bga_hem_rate=0.015, protein_slope_mode="waugh", sop_hand_carry_wbc=True)),
        ("weld_l2", "L2: Weld et al. (2016/2017) Direct-ISE Analytical SD = 1.74",
         dict(sigma_bga_na=1.23, sigma_lab_na=1.23, unit_sd_na=0.25, bga_hem_rate=0.015, protein_slope_mode="waugh", sop_hand_carry_wbc=True)),
        ("hem_l3", "L3: Elevated ED BGA Hemolysis = 12% (PMC9861078, correlated draw)",
         dict(sigma_bga_na=0.90, sigma_lab_na=1.00, unit_sd_na=0.25, bga_hem_rate=0.120, protein_slope_mode="waugh", sop_hand_carry_wbc=True)),
        ("katrangi_l4", "L4: Katrangi et al. (2019) Measured Protein Slope = -1.29 mmol/L per g/dL",
         dict(sigma_bga_na=0.90, sigma_lab_na=1.00, unit_sd_na=0.25, bga_hem_rate=0.015, protein_slope_mode="katrangi", sop_hand_carry_wbc=True)),
        ("pneumatic_l1", "L1/L5: Pneumatic Tube Protocol Violation (60% shear in WBC > 50)",
         dict(sigma_bga_na=0.90, sigma_lab_na=1.00, unit_sd_na=0.25, bga_hem_rate=0.015, protein_slope_mode="waugh", sop_hand_carry_wbc=False)),
    ]
    out = []
    for i, (key, label, kw) in enumerate(specs):
        r400 = evaluate_mc_for_n(400, seed + i * 20000, **kw)
        r520 = evaluate_mc_for_n(520, seed + i * 20000 + 10000, **kw)
        out.append({
            "key": key,
            "label": label,
            "na_sd": r400["na_sd"],
            "na_assur_400": r400["na_assur_040"],
            "na_assur_520": r520["na_assur_040"],
            "k_hw_400": r400["k_loa_ci_hw"],
            "k_assur_400": r400["k_assur_010"],
            "kp_cp_03": r400["kp_cp_03"],
        })
    return out


# ---------------------------------------------------------------------------
# 7. REPRESENTATIVE SYNTHETIC COHORT (S8 FIX: n = 400 Tier 1, n = 78 Tier 2)
# ---------------------------------------------------------------------------
def generate_representative_cohort(seed: int) -> dict:
    rng = np.random.default_rng(seed + 12345)
    b = simulate_3arm_batch(rng, 1, DEFAULT_TIER1_N, sop_hand_carry_wbc=True, return_details=True)

    tier1 = []
    na_a = na_b = na_cd = 0
    k_a = k_b = k_cd = 0
    for i in range(DEFAULT_TIER1_N):
        na_bga = round(float(b["na_bga"][0, i]), 2)
        na_pla = round(float(b["na_pla"][0, i]), 2)
        na_ser = round(float(b["na_ser"][0, i]), 2)
        k_bga = round(float(b["k_bga"][0, i]), 3)
        k_pla = round(float(b["k_pla"][0, i]), 3)
        k_ser = round(float(b["k_ser"][0, i]), 3)

        d_na = round(na_bga - na_ser, 2)
        d_k = round(k_bga - k_ser, 3)
        d_kp = round(k_bga - k_pla, 3)
        d_clot = round(k_ser - k_pla, 3)

        # Zones A (<=2.0 Na / <=0.20 K), B (2.0-4.0 Na / 0.20-0.30 K), C-D (>4.0 Na / >0.30 K)
        if abs(d_na) <= 2.0:
            na_a += 1
        elif abs(d_na) <= BENCH_NA:
            na_b += 1
        else:
            na_cd += 1

        if abs(d_k) <= 0.20:
            k_a += 1
        elif abs(d_k) <= BENCH_K_PRIMARY:
            k_b += 1
        else:
            k_cd += 1

        # Strict > 155 / < 125 for Na+ and < 3.0 / > 6.0 for K+ (M10 aligned!)
        na_raw_cross = ((na_ser < 125.0) != (na_bga < 125.0)) or ((na_ser > 155.0) != (na_bga > 155.0))
        k_raw_cross = ((k_ser < 3.0) != (k_bga < 3.0)) or ((k_ser > 6.0) != (k_bga > 6.0))

        tier1.append({
            "id": i + 1,
            "stratum": STRATA_NAMES[int(b["stratum_idx"][0, i])],
            "ipw_weight": round(float(b["ipw_w"][0, i]), 4),
            "tp": round(float(b["tp"][0, i]), 2),
            "tg": round(float(b["tg"][0, i]), 1),
            "plt": round(float(b["plt"][0, i]), 1),
            "wbc": round(float(b["wbc"][0, i]), 1),
            "glucose": round(float(b["glucose"][0, i]), 1),
            "urea": round(float(b["urea"][0, i]), 1),
            "hct": round(float(b["hct"][0, i]), 1),
            "ph": round(float(b["ph"][0, i]), 3),
            "pwf": round(float(b["pwf"][0, i]), 4),
            "sample_type": "arterial" if bool(b["is_arterial"][0, i]) else "venous",
            "transport_mode": "pneumatic" if bool(b["is_pneumatic"][0, i]) else "hand_carried",
            "analyzer_id": f"BGA-{int(b['analyzer_idx'][0, i])}",
            "anticoagulated": bool(b["anticoagulated"][0, i]),
            "on_time": True,
            "hemolyzed": bool(b["ser_hem"][0, i]),
            "pla_hemolyzed": bool(b["pla_hem"][0, i]),
            "bga_hemolyzed": bool(b["bga_hem"][0, i]),
            "na_bga": na_bga, "na_pla": na_pla, "na_ser": na_ser,
            "na_mean": round(0.5 * (na_bga + na_ser), 2), "na_diff": d_na,
            "k_bga": k_bga, "k_pla": k_pla, "k_ser": k_ser,
            "k_mean": round(0.5 * (k_bga + k_ser), 3), "k_diff": d_k,
            "k_bga_minus_pla": d_kp, "k_ser_minus_pla": d_clot,
            "na_raw_cross": na_raw_cross, "k_raw_cross": k_raw_cross,
        })

    # IPW summary on the representative n=400 cohort (C5)
    ipw_res = compute_ipw_summary(
        b["d_na"][0], b["d_k_ser"][0], b["d_k_pla"][0], b["ipw_w"][0]
    )

    # Tier 2 representative cohort (n = 78) with 20% near-zero changes (S6)
    tier2 = []
    n_kept = 0
    n_conc = 0
    for i in range(TIER2_N):
        tp0 = float(np.clip(rng.normal(6.2, 1.3), 3.2, 9.5))
        tg0 = float(np.clip(math.exp(rng.normal(5.0, 0.7)), 50.0, 2500.0))
        pwf0 = float(waugh_pwf(np.array([tp0]), np.array([tg0]))[0])
        pwf1 = float(np.clip(pwf0 + rng.uniform(-0.010, 0.010), 0.88, 0.97))
        na0 = float(rng.uniform(120.0, 155.0))
        if rng.random() < 0.20:
            delta_true = float(rng.uniform(-1.5, 1.5))
        else:
            delta_true = float((1.0 if rng.random() < 0.5 else -1.0) * rng.uniform(1.5, 6.0))
        na1 = na0 + delta_true
        u_na = float(rng.normal(0.0, UNIT_SD_NA))
        bga0 = na0 + CALIB_OFFSET_NA + u_na + float(rng.normal(0.0, SIGMA_BGA_NA))
        bga1 = na1 + CALIB_OFFSET_NA + u_na + float(rng.normal(0.0, SIGMA_BGA_NA))
        ser0 = na0 * (pwf0 / PWF_REF) + float(rng.normal(0.0, SIGMA_LAB_NA))
        ser1 = na1 * (pwf1 / PWF_REF) + float(rng.normal(0.0, SIGMA_LAB_NA))

        d_bga = round(bga1 - bga0, 2)
        d_ser = round(ser1 - ser0, 2)
        excluded = (0.5 * (abs(d_bga) + abs(d_ser))) <= 2.0
        concordant = (not excluded) and ((d_bga * d_ser) > 0)
        if not excluded:
            n_kept += 1
            if concordant:
                n_conc += 1
        tier2.append({
            "id": i + 1, "delta_bga": d_bga, "delta_ser": d_ser,
            "diff_delta": round(d_bga - d_ser, 2),
            "excluded": excluded, "concordant": concordant,
        })

    cp_lo, cp_hi = clopper_pearson_ci(n_conc, n_kept)

    return {
        "seed": seed,
        "tier1_n": DEFAULT_TIER1_N,
        "tier2_n": TIER2_N,
        "ipw_cohort_summary": ipw_res,
        "na_grid_pct": {
            "A": round(100.0 * na_a / DEFAULT_TIER1_N, 1),
            "B": round(100.0 * na_b / DEFAULT_TIER1_N, 1),
            "CD": round(100.0 * na_cd / DEFAULT_TIER1_N, 1),
        },
        "k_grid_pct": {
            "A": round(100.0 * k_a / DEFAULT_TIER1_N, 1),
            "B": round(100.0 * k_b / DEFAULT_TIER1_N, 1),
            "CD": round(100.0 * k_cd / DEFAULT_TIER1_N, 1),
        },
        "tier2_concordance": {
            "kept": n_kept,
            "concordant": n_conc,
            "rate": round(100.0 * n_conc / max(1, n_kept), 1),
            "ci_lower": cp_lo,
            "ci_upper": cp_hi,
        },
        "tier1": tier1,
        "tier2": tier2,
    }


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = root / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    print(f"Running full {N_ITERATIONS:,}-iteration 3-arm MC across {len(CURVE_SAMPLE_SIZES)} sample sizes...")
    curve_results = {}
    for idx, n_val in enumerate(CURVE_SAMPLE_SIZES):
        res = evaluate_mc_for_n(n_val, SEED + idx * 10000)
        curve_results[n_val] = res
        if n_val in SAMPLE_SIZES:
            print(
                f"  n={n_val:3d} (enr {res['enrolled_15pct']:3d}): "
                f"Na+ HW=±{res['na_loa_ci_hw']:.3f} (assur {res['na_assur_040']:5.1f}%) | "
                f"K+ HW=±{res['k_loa_ci_hw']:.3f} (assur {res['k_assur_010']:5.1f}%) | {res['status']}"
            )

    operating_matrix = [curve_results[n_val] for n_val in SAMPLE_SIZES]
    precision_curve = [
        {
            "n": r["n"],
            "na_loa_ci_hw": r["na_loa_ci_hw"],
            "na_loa_ci_hw_inner": r["na_loa_ci_hw_inner"],
            "k_loa_ci_hw": r["k_loa_ci_hw"],
            "na_assur_040": r["na_assur_040"],
            "k_assur_010": r["k_assur_010"],
            "k_assur_010_raw": r["k_assur_010_raw"],
            "k_nonparam_valid": r["k_nonparam_valid"],
            "k_assur_flag": r["k_assur_flag"],
            "na_cp_4": r["na_cp_4"],
            "k_cp_03": r["k_cp_03"],
            "kp_cp_03": r["kp_cp_03"],
        }
        for n_val in CURVE_SAMPLE_SIZES
        for r in [curve_results[n_val]]
    ]

    # Exact n=350 check for S4 (25% attrition on 471 enrolled)
    r350 = evaluate_mc_for_n(350, SEED + 350000)
    print(f"  Check n=350 (25% attrition on 471): Na+ HW=±{r350['na_loa_ci_hw']:.3f}, assur={r350['na_assur_040']:.1f}%")

    # Table 6.1B: SD-to-Sample-Size Re-Estimation Table (C2: Both Options)
    print("Computing Table 6.1B (SD-to-n re-estimation & Option B upfront sizing)...")
    sd_reestimation = build_sd_reestimation_table(SEED + 600000)
    for r in sd_reestimation:
        print(f"  SD={r['sd']:.2f}: assur@400={r['assur_at_400']:5.1f}%, assur@520={r['assur_at_520']:5.1f}%, req n={r['n_evaluable_80pct']} (enr {r['n_enrolled_15pct']})")

    # Table 6.2: Subgroup Operating Characteristics (C6: omit LoA for n < 146; L1: SOP hand-carry + shear sensitivity)
    print("Computing Table 6.2 subgroups (10,000 iterations each)...")
    subgroup_specs = [
        ("normoproteinemic", "Normoproteinemic Core (TP 5.5–8.5, TG ≤ 500; n=100)", "Na+", 100, "±4.0",
         "Minimal PWF bias; narrowest Na+ LoA"),
        ("hypoproteinemia", "ICU Hypoproteinemia (TP < 5.5 g/dL; n=50)", "Na+", 50, "±4.0",
         "Pseudohypernatremia on iISE (BGA reads lower; negative bias)"),
        ("high_solids", "High-Solids (TP > 8.5 or TG > 500; n=25)", "Na+", 25, "±4.0",
         "Pseudohyponatremia on iISE (BGA reads higher; positive bias)"),
        ("bga_vs_plasma_k", "3-Arm Control: BGA vs. Li-Heparin Plasma K+ (n=400)", "K+ (vs Plasma)", DEFAULT_TIER1_N, "±0.30",
         "Removes clot platelet K+ release; predominantly dISE vs. iISE + hemolysis"),
        ("thrombocytosis", "Thrombocytosis: BGA vs. SST Serum (PLT > 450; n=30)", "K+ (vs Serum)", 30, "±0.30",
         "Descriptive only (n < 146): clot platelet K+ release inflates SST serum"),
        ("leukocytosis_sop", "Fragile Leukocytosis — SOP Hand-Carried (WBC > 50; n=15)", "K+ (vs Plasma)", 15, "±0.30",
         "Descriptive only (n < 146): SOP hand-carry minimizes shear bias"),
        ("leukocytosis_shear", "Sensitivity — Pneumatic-Tube Shear Violation (WBC > 50; n=15)", "K+ (vs Plasma)", 15, "±0.30",
         "Descriptive only (n < 146): pneumatic shear triggers reverse pseudohyperkalemia"),
        ("tier2_delta", "Tier 2 Longitudinal ΔNa+ (4–8h incl. 20% near-zero; n=78)", "ΔNa+", TIER2_N, "±2.0",
         "4-assay noise caps CP(±2.0) (~66%; ~79% even with duplicates); use 4Q trending"),
    ]
    subgroups = []
    for idx, (key, label, analyte, n_q, bench, interp) in enumerate(subgroup_specs):
        res = evaluate_subgroup_mc(key, label, analyte, n_q, bench, interp, SEED + 900000 + idx * 10000)
        subgroups.append(res)
        print(f"  Table 6.2 {key:20s} (n={n_q:3d}): bias={res['mean_bias']}, method={res['loa_method']}, CP={res['cp_tea']}%")

    # Literature-Anchored Sensitivity Matrix (L2, L3, L4, L5)
    print("Computing literature-anchored sensitivity matrix (L2-L5)...")
    sensitivity_matrix = build_sensitivity_matrix(SEED + 1500000)

    # Representative Cohort (n=400 Tier 1, n=78 Tier 2, with IPW)
    scatter = generate_representative_cohort(SEED)

    summary = {
        "meta": {
            "seed": SEED,
            "iterations": N_ITERATIONS,
            "chunks": N_CHUNKS,
            "population": "Adult ICU / ED / Acute Medical-Surgical Wards (>=18 yr)",
            "arms": [
                "BGA Whole Blood (dISE)",
                "Central Lab Li-Heparin Plasma (iISE)",
                "Central Lab Clotted SST Serum (iISE)",
            ],
            "pwf_ref": round(PWF_REF, 4),
            "loa_ci_method_na": "Zou (2013) MOVER approximate outer/inner 95% CI",
            "loa_ci_method_k": "Nonparametric 2.5th–97.5th percentile LoA (MC empirical sampling HW; BCa bootstrap in R SAP)",
            "benchmark_rule": "CLIA 2024 PT Reference Benchmarks (Na+ ±4.0, K+ ±0.30 mmol/L; 87 FR 41194, implemented Jan 1, 2025)",
            "target_na_hw": TARGET_NA_HW,
            "target_k_pct_hw": TARGET_K_PCT_HW,
            "target_assurance": TARGET_ASSURANCE,
            "lambda_na": round(LAMBDA_NA, 4),
            "lambda_k": round(LAMBDA_K, 4),
            "n_350_check": {
                "n": 350,
                "na_loa_ci_hw": r350["na_loa_ci_hw"],
                "na_assur_040": r350["na_assur_040"],
            },
            "ipw_cohort_summary": scatter["ipw_cohort_summary"],
            "defaults": {
                "n": DEFAULT_TIER1_N,
                "conservative_n": CONSERVATIVE_N,
                "hypoproteinemia_pct": 25,
                "bga_noise_mult": 1.0,
                "thrombocytosis_pct": 10,
            },
        },
        "operating_matrix": operating_matrix,
        "sd_reestimation": sd_reestimation,
        "precision_curve": precision_curve,
        "subgroups": subgroups,
        "sensitivity_matrix": sensitivity_matrix,
    }

    (data_dir / "sim_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (data_dir / "sim_scatter.json").write_text(json.dumps(scatter, indent=2) + "\n")
    # C3 FIX: Export exact globals expected by app.js (__GROUND_TRUTH_SUMMARY__ & __GROUND_TRUTH_SCATTER__)
    gt_js = (
        "// Auto-generated by scripts/simulate_electrolytes.py — DO NOT EDIT MANUALLY\n"
        f"window.__GROUND_TRUTH_SUMMARY__ = {json.dumps(summary)};\n"
        f"window.__GROUND_TRUTH_SCATTER__ = {json.dumps(scatter)};\n"
    )
    (data_dir / "sim_ground_truth.js").write_text(gt_js)
    print("Wrote data/sim_summary.json, data/sim_scatter.json, and data/sim_ground_truth.js cleanly.")


if __name__ == "__main__":
    main()
