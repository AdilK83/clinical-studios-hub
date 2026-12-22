# ==============================================================================
# COMPANION REPRODUCIBLE R STATISTICAL ANALYSIS PLAN (SAP) — v2.1 (POST-AUDIT)
# Protocol: Agreement, Effect Modification, and Longitudinal Delta-Concordance
#           Between Point-of-Care Blood Gas (dISE) and Central Lab Serum (iISE)
#           Sodium and Potassium Measurements
# Regulatory: CLIA 2024 Final Rule (87 FR 41194, eff. July 11, 2024)
# Compliance: CLSI EP09c | STARD 2015 | GRRAS
# Packages: mcr, lme4, mgcv, boot, dplyr, jsonlite
# ==============================================================================

suppressPackageStartupMessages({
  library(mcr)      # Homoscedastic Deming, Weighted Deming & Passing-Bablok + CUSUM
  library(lme4)     # Mixed-effects variance components (repeated-measures LoA / DEFF)
  library(mgcv)     # Generalized Additive Models (REML restricted cubic splines)
  library(boot)     # BCa nonparametric bootstrap CIs for LoA, CP, TDI
  library(dplyr)
  library(jsonlite)
})

set.seed(42)

# ------------------------------------------------------------------------------
# 1. CO-PRIMARY ESTIMANDS: BLAND-ALTMAN LoA (EXACT LU 2016 MOVER), CP, TDI_0.90
# ------------------------------------------------------------------------------
compute_agreement_metrics <- function(y_bga, y_ser, delta_tea, R_boot = 2000) {
  d <- y_bga - y_ser
  d <- d[!is.na(d)]
  n <- length(d)
  df <- n - 1
  z975 <- qnorm(0.975)

  mean_bias <- mean(d)
  sd_d <- sd(d)
  loa_lower <- mean_bias - z975 * sd_d
  loa_upper <- mean_bias + z975 * sd_d

  # Exact Lu et al. (2016) MOVER outer & inner 95% CI half-widths for 95% LoA
  t_crit <- qt(0.975, df = df)
  u_mean <- t_crit * sd_d / sqrt(n)
  u_sd_outer <- z975 * sd_d * (sqrt(df / qchisq(0.025, df = df)) - 1)
  u_sd_inner <- z975 * sd_d * (1 - sqrt(df / qchisq(0.975, df = df)))
  loa_ci_hw_outer <- sqrt(u_mean^2 + u_sd_outer^2)
  loa_ci_hw_inner <- sqrt(u_mean^2 + u_sd_inner^2)

  # Coverage Probability CP(delta) and Total Deviation Index TDI_0.90
  cp_delta <- mean(abs(d) <= delta_tea)
  tdi_90 <- as.numeric(quantile(abs(d), probs = 0.90, type = 7))

  # Nonparametric BCa Bootstrap 95% CIs (robust to skewed high-solids / PLT / WBC tails)
  boot_fn <- function(data, idx) {
    di <- data[idx]
    c(
      bias = mean(di),
      q025 = as.numeric(quantile(di, 0.025)),
      q975 = as.numeric(quantile(di, 0.975)),
      cp   = mean(abs(di) <= delta_tea),
      tdi  = as.numeric(quantile(abs(di), 0.90))
    )
  }
  b_out <- boot(data = d, statistic = boot_fn, R = R_boot)

  list(
    n = n,
    mean_bias = mean_bias,
    sd_diff = sd_d,
    loa_parametric = c(lower = loa_lower, upper = loa_upper),
    loa_ci_outer_hw = loa_ci_hw_outer,
    loa_ci_inner_hw = loa_ci_hw_inner,
    loa_outer_bounds = c(lower_outer = loa_lower - loa_ci_hw_outer,
                         upper_outer = loa_upper + loa_ci_hw_outer),
    loa_nonparametric = as.numeric(quantile(d, probs = c(0.025, 0.975))),
    cp_delta = cp_delta,
    tdi_90 = tdi_90,
    boot_object = b_out
  )
}

# ------------------------------------------------------------------------------
# 2. TIER 3 EMPIRICAL VARIANCE RATIO (lambda = var_BGA / var_Serum)
# ------------------------------------------------------------------------------
estimate_tier3_lambda <- function(dup_df) {
  # dup_df columns: specimen_id, bga_rep1, bga_rep2, ser_rep1, ser_rep2
  var_bga <- mean((dup_df$bga_rep1 - dup_df$bga_rep2)^2, na.rm = TRUE) / 2
  var_ser <- mean((dup_df$ser_rep1 - dup_df$ser_rep2)^2, na.rm = TRUE) / 2
  list(
    sigma_bga = sqrt(var_bga),
    sigma_ser = sqrt(var_ser),
    lambda = var_bga / var_ser
  )
}

# ------------------------------------------------------------------------------
# 3. SECONDARY ESTIMAND 1: DEMING & PASSING-BABLOK (OLS BANNED)
# ------------------------------------------------------------------------------
fit_method_comparison_regressions <- function(y_ser, y_bga, error_ratio, constant_cv = FALSE) {
  # Note: mcr::mcreg defines error.ratio = var(X)/var(Y) = var(Serum)/var(BGA) = 1 / lambda.
  # Use homoscedastic "Deming" by default for constant-SD electrolytes; switch to
  # constant-CV "WDeming" ONLY if Tier 3 duplicate residuals confirm proportional variance.
  reg_method <- if (isTRUE(constant_cv)) "WDeming" else "Deming"
  deming_fit <- mcreg(
    x = y_ser,
    y = y_bga,
    method.reg = reg_method,
    error.ratio = 1 / error_ratio,
    method.ci = "jackknife",
    mref.name = "Serum iISE",
    mtest.name = "BGA dISE"
  )

  pb_fit <- mcreg(
    x = y_ser,
    y = y_bga,
    method.reg = "PaBa",
    method.ci = "bootstrap",
    nsamples = 1000,
    mref.name = "Serum iISE",
    mtest.name = "BGA dISE"
  )

  list(deming = deming_fit, passing_bablok = pb_fit)
}

# ------------------------------------------------------------------------------
# 4. SECONDARY ESTIMAND 2: EFFECT MODIFICATION GAM (mgcv) + GLUCOSE CORRECTION
# ------------------------------------------------------------------------------
compute_glucose_corrected_na <- function(na_val, glucose_mgdl, factor = 1.6) {
  # Katz (1973): factor = 1.6 per 100 mg/dL > 100; Hillier (1999) sensitivity: factor = 2.4
  na_val + factor * pmax(0, (glucose_mgdl - 100) / 100)
}

fit_effect_modification_gam <- function(df, analyte = c("Na", "K")) {
  analyte <- match.arg(analyte)
  if (analyte == "Na") {
    full_gam <- gam(
      na_diff ~ s(tp, bs = "cr", k = 5) + s(log(tg), bs = "cr", k = 5) +
        s(glucose, bs = "cr", k = 4) + s(hct, bs = "cr", k = 4) +
        sample_type,
      data = df, method = "REML"
    )
  } else {
    full_gam <- gam(
      k_diff ~ s(plt, bs = "cr", k = 5) + s(tp, bs = "cr", k = 5) +
        s(wbc, bs = "cr", k = 4) + s(ph, bs = "cr", k = 4) +
        sample_type + transport_mode,
      data = df, method = "REML"
    )
  }
  full_gam
}

# ------------------------------------------------------------------------------
# 5. SECONDARY ESTIMAND 3: TIER 2 LONGITUDINAL DELTA 4Q CONCORDANCE (CRITCHLEY)
# ------------------------------------------------------------------------------
compute_tier2_concordance <- function(delta_bga, delta_ser, excl_zone = 1.0) {
  # Critchley et al. (2010) mean-delta exclusion zone: 0.5 * (|dBGA| + |dSer|) <= excl_zone
  keep <- 0.5 * (abs(delta_bga) + abs(delta_ser)) > excl_zone
  concordant <- (delta_bga[keep] > 0 & delta_ser[keep] > 0) |
                (delta_bga[keep] < 0 & delta_ser[keep] < 0)
  d_delta <- delta_bga - delta_ser
  list(
    n_total = length(delta_bga),
    n_outside_exclusion = sum(keep),
    concordance_rate = mean(concordant, na.rm = TRUE),
    delta_bias = mean(d_delta, na.rm = TRUE),
    delta_loa = mean(d_delta) + c(-1.96, 1.96) * sd(d_delta),
    delta_cp_2 = mean(abs(d_delta) <= 2.0, na.rm = TRUE)
  )
}

# ------------------------------------------------------------------------------
# 6. SENSITIVITY ANALYSIS: REPEATED-MEASURES RANDOM-INTERCEPT LoA (ZOU 2013)
# ------------------------------------------------------------------------------
fit_repeated_measures_loa <- function(long_df) {
  # Bland-Altman / Zou (2013) repeated-measures random-intercept difference model.
  # Note: For linked replicate raw measurements (Carstensen 2008 full method-by-item
  # interaction), fit lmer(y ~ method + (1 | patient_id) + (1 | patient_id:method)).
  fit <- lmer(diff ~ 1 + (1 | patient_id), data = long_df, REML = TRUE)
  vc <- as.data.frame(VarCorr(fit))
  sigma_between <- vc$sdcor[vc$grp == "patient_id"]
  sigma_within  <- vc$sdcor[vc$grp == "Residual"]
  total_sd <- sqrt(sigma_between^2 + sigma_within^2)
  bias <- fixef(fit)[["(Intercept)"]]
  icc <- sigma_between^2 / (sigma_between^2 + sigma_within^2)
  list(
    bias = bias,
    total_sd = total_sd,
    loa = bias + c(-1.96, 1.96) * total_sd,
    icc = icc
  )
}

# ------------------------------------------------------------------------------
# 7. DEMO EXECUTION ON LOCKED SYNTHETIC COHORT (data/sim_scatter.json)
# ------------------------------------------------------------------------------
if (sys.nframe() == 0) {
  scatter_path <- file.path("data", "sim_scatter.json")
  if (file.exists(scatter_path)) {
    sim <- fromJSON(scatter_path)
    t1 <- as.data.frame(sim$tier1)
    t2 <- as.data.frame(sim$tier2)

    cat("=== Tier 1 Sodium Agreement (Locked Synthetic Cohort, n =", nrow(t1), ") ===\n")
    na_res <- compute_agreement_metrics(t1$na_bga, t1$na_ser, delta_tea = 4.0, R_boot = 1000)
    print(na_res[c("n", "mean_bias", "sd_diff", "loa_parametric", "loa_ci_outer_hw", "cp_delta", "tdi_90")])

    cat("\n=== Tier 1 Potassium Agreement — CLIA 2024 (±0.30) & Bedside (±0.50) ===\n")
    k_clia <- compute_agreement_metrics(t1$k_bga, t1$k_ser, delta_tea = 0.30, R_boot = 1000)
    k_bed  <- compute_agreement_metrics(t1$k_bga, t1$k_ser, delta_tea = 0.50, R_boot = 1000)
    cat(sprintf("K+ bias=%.3f, SD=%.3f, Lu2016 outer HW=±%.3f, CP(±0.30)=%.1f%%, CP(±0.50)=%.1f%%\n",
                k_bed$mean_bias, k_bed$sd_diff, k_bed$loa_ci_outer_hw, 100 * k_clia$cp_delta, 100 * k_bed$cp_delta))

    cat("\n=== Tier 2 Longitudinal Delta Concordance (Critchley 2010, n =", nrow(t2), ") ===\n")
    t2_res <- compute_tier2_concordance(t2$delta_bga, t2$delta_ser, excl_zone = 1.0)
    print(t2_res)
  } else {
    message("Run scripts/simulate_electrolytes.py first to generate data/sim_scatter.json.")
  }
}
