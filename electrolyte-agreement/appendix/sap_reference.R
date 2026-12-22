# ==============================================================================
# COMPANION REPRODUCIBLE R STATISTICAL ANALYSIS PLAN (SAP)
# Protocol: Adult 3-Arm Paired Agreement, Effect Modification, and Longitudinal
#           Delta-Concordance Between Point-of-Care Blood Gas (dISE), Central
#           Lab Li-Heparin Plasma (iISE), and Central Lab Clotted Serum (iISE)
# Benchmarks: CLIA 2024 PT Benchmarks (Na+ ±4.0, K+ ±0.30 mmol/L; 87 FR 41194)
# Guidelines: CLSI EP09c | CLSI EP07 | GRRAS | ICMR 2017
# Packages: mcr, lme4, mgcv, boot, dplyr, jsonlite
# ==============================================================================

suppressPackageStartupMessages({
  library(mcr)      # Homoscedastic Deming, Weighted Deming & Passing-Bablok
  library(lme4)     # Mixed-effects variance components (repeated-measures LoA / DEFF)
  library(mgcv)     # Generalized Additive Models (REML restricted cubic splines)
  library(boot)     # BCa nonparametric bootstrap CIs for LoA, CP, TDI
  library(dplyr)
  library(jsonlite)
})

set.seed(42)
R_BOOT_DEFAULT <- 2000L

# ------------------------------------------------------------------------------
# 1. CO-PRIMARY ESTIMANDS
#    - Na+: Parametric Bland-Altman 95% LoA with Zou (2013) MOVER asymmetric
#           outer & inner 95% CIs (plus BCa bootstrap sensitivity).
#    - K+:  Nonparametric 2.5th & 97.5th percentile LoA with BCa bootstrap 95% CIs
#           (primary for K+ due to platelet/hemolysis skewness & kurtosis).
#    - Benchmarks: Na+ ±4.0 mmol/L; K+ ±0.30 mmol/L (primary), ±0.50 (secondary).
# ------------------------------------------------------------------------------
safe_bca_ci <- function(boot_obj, index) {
  res <- tryCatch(
    boot.ci(boot_obj, type = "bca", index = index)$bca[4:5],
    error = function(e) boot.ci(boot_obj, type = "perc", index = index)$percent[4:5]
  )
  as.numeric(res)
}

compute_agreement_metrics <- function(y_test, y_comp, bench_delta,
                                      primary_method = c("parametric", "nonparametric"),
                                      R_boot = R_BOOT_DEFAULT) {
  primary_method <- match.arg(primary_method)
  d <- y_test - y_comp
  d <- d[!is.na(d)]
  n <- length(d)
  df <- n - 1
  z975 <- qnorm(0.975)

  mean_bias <- mean(d)
  sd_d <- sd(d)
  loa_lower <- mean_bias - z975 * sd_d
  loa_upper <- mean_bias + z975 * sd_d

  # Zou (2013) MOVER approximate asymmetric outer & inner 95% CI half-widths
  t_crit <- qt(0.975, df = df)
  u_mean <- t_crit * sd_d / sqrt(n)
  u_sd_outer <- z975 * sd_d * (sqrt(df / qchisq(0.025, df = df)) - 1)
  u_sd_inner <- z975 * sd_d * (1 - sqrt(df / qchisq(0.975, df = df)))
  loa_ci_hw_outer <- sqrt(u_mean^2 + u_sd_outer^2)
  loa_ci_hw_inner <- sqrt(u_mean^2 + u_sd_inner^2)

  # Nonparametric percentiles, Coverage Probability CP(delta), TDI_0.90
  pct_loa <- as.numeric(quantile(d, probs = c(0.025, 0.975), type = 7))
  cp_delta <- mean(abs(d) <= bench_delta)
  tdi_90 <- as.numeric(quantile(abs(d), probs = 0.90, type = 7))

  # BCa Bootstrap 95% CIs (R = 2,000 uniformly across protocol and demo)
  boot_fn <- function(data, idx) {
    di <- data[idx]
    c(
      bias = mean(di),
      q025 = as.numeric(quantile(di, 0.025, type = 7)),
      q975 = as.numeric(quantile(di, 0.975, type = 7)),
      cp   = mean(abs(di) <= bench_delta),
      tdi  = as.numeric(quantile(abs(di), 0.90, type = 7))
    )
  }
  b_out <- boot(data = d, statistic = boot_fn, R = R_boot)

  bca_cis <- list(
    bias = safe_bca_ci(b_out, 1),
    q025 = safe_bca_ci(b_out, 2),
    q975 = safe_bca_ci(b_out, 3),
    cp   = safe_bca_ci(b_out, 4),
    tdi  = safe_bca_ci(b_out, 5)
  )

  list(
    primary_method = primary_method,
    n = n,
    mean_bias = mean_bias,
    sd_diff = sd_d,
    loa_parametric = c(lower = loa_lower, upper = loa_upper),
    zou_mover_outer_hw = loa_ci_hw_outer,
    zou_mover_inner_hw = loa_ci_hw_inner,
    loa_outer_bounds = c(lower_outer = loa_lower - loa_ci_hw_outer,
                         upper_outer = loa_upper + loa_ci_hw_outer),
    loa_inner_bounds = c(lower_inner = loa_lower + loa_ci_hw_inner,
                         upper_inner = loa_upper - loa_ci_hw_inner),
    loa_nonparametric = c(q025 = pct_loa[1], q975 = pct_loa[2]),
    cp_delta = cp_delta,
    tdi_90 = tdi_90,
    bca_95ci = bca_cis
  )
}

# ------------------------------------------------------------------------------
# 2. TIER 3 EMPIRICAL VARIANCE RATIO (lambda = var_BGA / var_Lab) + 95% F-CI
# ------------------------------------------------------------------------------
estimate_tier3_lambda <- function(dup_df) {
  # dup_df columns: specimen_id, bga_rep1, bga_rep2, lab_rep1, lab_rep2
  d_bga <- dup_df$bga_rep1 - dup_df$bga_rep2
  d_lab <- dup_df$lab_rep1 - dup_df$lab_rep2
  m_bga <- 0.5 * (dup_df$bga_rep1 + dup_df$bga_rep2)
  m_lab <- 0.5 * (dup_df$lab_rep1 + dup_df$lab_rep2)

  n_bga <- sum(!is.na(d_bga))
  n_lab <- sum(!is.na(d_lab))
  var_bga <- mean(d_bga^2, na.rm = TRUE) / 2
  var_lab <- mean(d_lab^2, na.rm = TRUE) / 2
  lam <- var_bga / var_lab

  # Exact F-distribution 95% CI for ratio of repeatability variances
  f_lo <- qf(0.025, df1 = n_bga, df2 = n_lab)
  f_hi <- qf(0.975, df1 = n_bga, df2 = n_lab)
  lam_ci <- c(lower = lam / f_hi, upper = lam / f_lo)

  # Variance constancy check (Spearman correlation of |rep_diff| vs pair mean)
  const_bga_p <- cor.test(abs(d_bga), m_bga, method = "spearman", exact = FALSE)$p.value
  const_lab_p <- cor.test(abs(d_lab), m_lab, method = "spearman", exact = FALSE)$p.value

  list(
    sigma_bga = sqrt(var_bga),
    sigma_lab = sqrt(var_lab),
    lambda = lam,
    lambda_95ci = lam_ci,
    variance_constancy_p = c(bga = const_bga_p, lab = const_lab_p)
  )
}

# ------------------------------------------------------------------------------
# 3. SECONDARY ESTIMAND 1: DEMING (ACROSS lambda 95% CI) & PASSING-BABLOK + CUSUM
# ------------------------------------------------------------------------------
passing_bablok_cusum <- function(x, y, slope, intercept) {
  # Passing & Bablok (1983) CUSUM test for linearity
  resid <- y - (intercept + slope * x)
  r_pos <- sum(resid > 0, na.rm = TRUE)
  r_neg <- sum(resid < 0, na.rm = TRUE)
  ord <- order(x + y / slope)
  r_ord <- resid[ord]
  scores <- ifelse(r_ord > 0, sqrt(r_neg / max(1, r_pos)),
            ifelse(r_ord < 0, -sqrt(r_pos / max(1, r_neg)), 0))
  cusum_stat <- max(abs(cumsum(scores)))
  h_stat <- cusum_stat / sqrt(max(1, r_pos + r_neg))
  # Approximate Kolmogorov-Smirnov p-value (alpha=0.05 critical value = 1.36)
  list(H_stat = h_stat, linear_at_005 = (h_stat < 1.36))
}

fit_method_comparison_regressions <- function(y_lab, y_bga, lambda_est,
                                              lambda_ci = c(lambda_est * 0.55, lambda_est * 1.85),
                                              constant_cv = FALSE) {
  reg_method <- if (isTRUE(constant_cv)) "WDeming" else "Deming"
  deming_point <- mcreg(
    x = y_lab, y = y_bga, method.reg = reg_method,
    error.ratio = 1 / lambda_est, method.ci = "jackknife",
    mref.name = "Central Lab iISE", mtest.name = "BGA dISE"
  )
  # Sensitivity across lower & upper bounds of Tier 3 lambda 95% CI
  deming_lo <- mcreg(x = y_lab, y = y_bga, method.reg = reg_method, error.ratio = 1 / lambda_ci[1], method.ci = "jackknife")
  deming_hi <- mcreg(x = y_lab, y = y_bga, method.reg = reg_method, error.ratio = 1 / lambda_ci[2], method.ci = "jackknife")

  pb_fit <- mcreg(
    x = y_lab, y = y_bga, method.reg = "PaBa",
    method.ci = "bootstrap", nsamples = 1000,
    mref.name = "Central Lab iISE", mtest.name = "BGA dISE"
  )
  pb_coef <- getCoefficients(pb_fit)
  cusum <- passing_bablok_cusum(y_lab, y_bga, slope = pb_coef["Slope", "EST"], intercept = pb_coef["Intercept", "EST"])

  list(
    deming = deming_point,
    deming_lambda_sensitivity = list(lower = deming_lo, upper = deming_hi),
    passing_bablok = pb_fit,
    cusum_linearity = cusum
  )
}

# ------------------------------------------------------------------------------
# 4. SECONDARY ESTIMAND 2: EFFECT MODIFICATION GAM (mgcv)
#    Raw glucose is retained as a continuous GAM covariate; Katz (1973)/Hillier (1999)
#    correction is logged strictly for bedside tonicity (cancels in dISE - iISE).
# ------------------------------------------------------------------------------
fit_effect_modification_gam <- function(df, analyte = c("Na", "K_serum", "K_plasma")) {
  analyte <- match.arg(analyte)
  df$sample_type <- as.factor(df$sample_type)
  df$transport_mode <- as.factor(df$transport_mode)

  if (analyte == "Na") {
    gam(na_diff ~ s(tp, bs = "cr", k = 5) + s(log(tg), bs = "cr", k = 5) +
          s(glucose, bs = "cr", k = 4) + s(hct, bs = "cr", k = 4) +
          sample_type,
        data = df, method = "REML")
  } else if (analyte == "K_serum") {
    gam(k_diff ~ s(plt, bs = "cr", k = 5) + s(tp, bs = "cr", k = 5) +
          s(wbc, bs = "cr", k = 4) + s(ph, bs = "cr", k = 4) +
          sample_type + transport_mode,
        data = df, method = "REML")
  } else {
    gam(k_bga_minus_pla ~ s(tp, bs = "cr", k = 5) + s(wbc, bs = "cr", k = 4) +
          s(ph, bs = "cr", k = 4) + sample_type + transport_mode,
        data = df, method = "REML")
  }
}

# ------------------------------------------------------------------------------
# 5. SECONDARY ESTIMAND 3: TIER 2 LONGITUDINAL DELTA CONCORDANCE (na.rm = TRUE)
# ------------------------------------------------------------------------------
compute_tier2_concordance <- function(delta_bga, delta_ser, excl_zone = 2.0, bench_delta = 2.0) {
  valid <- !is.na(delta_bga) & !is.na(delta_ser)
  db <- delta_bga[valid]
  ds <- delta_ser[valid]
  keep <- 0.5 * (abs(db) + abs(ds)) > excl_zone
  conc_vec <- (db[keep] > 0 & ds[keep] > 0) | (db[keep] < 0 & ds[keep] < 0)
  n_out <- sum(keep)
  n_conc <- sum(conc_vec)
  conc_ci <- if (n_out > 0) as.numeric(binom.test(n_conc, n_out)$conf.int) else c(NA_real_, NA_real_)

  d_delta <- db - ds
  m_dd <- mean(d_delta, na.rm = TRUE)
  sd_dd <- sd(d_delta, na.rm = TRUE)

  list(
    n_total = length(db),
    n_outside_exclusion = n_out,
    concordance_rate = if (n_out > 0) n_conc / n_out else NA_real_,
    concordance_95ci = conc_ci,
    delta_bias = m_dd,
    delta_sd = sd_dd,
    delta_loa = m_dd + c(-1.96, 1.96) * sd_dd,
    delta_cp_2 = mean(abs(d_delta) <= bench_delta, na.rm = TRUE)
  )
}

# ------------------------------------------------------------------------------
# 6. SECONDARY ESTIMAND 4: RAW ALERT-THRESHOLD CROSS-TABLE + CLOPPER-PEARSON CIs
# ------------------------------------------------------------------------------
compute_action_matrix <- function(y_lab, y_bga, lo_thresh, hi_thresh, bench_a, bench_b, mag_filter) {
  valid <- !is.na(y_lab) & !is.na(y_bga)
  xl <- y_lab[valid]; xb <- y_bga[valid]
  n <- length(xl)
  d <- abs(xb - xl)

  raw_cross <- ((xl < lo_thresh) != (xb < lo_thresh)) | ((xl >= hi_thresh) != (xb >= hi_thresh))
  mag_cross <- raw_cross & (d >= mag_filter)

  zone <- ifelse(raw_cross | d > bench_b, "CD", ifelse(d <= bench_a, "A", "B"))
  zone_counts <- sapply(c("A", "B", "CD"), function(z) sum(zone == z))
  zone_cis <- lapply(zone_counts, function(k) as.numeric(binom.test(k, n)$conf.int))

  # 3x3 raw cross-tabulation (Low / Mid / High)
  cat_lab <- cut(xl, breaks = c(-Inf, lo_thresh, hi_thresh, Inf), labels = c("Low", "Mid", "High"), right = FALSE)
  cat_bga <- cut(xb, breaks = c(-Inf, lo_thresh, hi_thresh, Inf), labels = c("Low", "Mid", "High"), right = FALSE)

  list(
    n = n,
    cross_table = table(Lab = cat_lab, BGA = cat_bga),
    raw_crossings = sum(raw_cross),
    raw_crossing_95ci = as.numeric(binom.test(sum(raw_cross), n)$conf.int),
    mag_filtered_crossings = sum(mag_cross),
    zone_counts = zone_counts,
    zone_pct = 100 * zone_counts / n,
    zone_clopper_pearson_95ci = zone_cis
  )
}

# ------------------------------------------------------------------------------
# 7. SENSITIVITY ANALYSES 1, 2 (REPEATED MEASURES + DEFF), & 3 (ANALYZER/SITE)
# ------------------------------------------------------------------------------
fit_repeated_measures_loa <- function(long_df) {
  # Repeated-measures random-intercept difference model (Zou 2013 / Carstensen 2008 note)
  fit <- lmer(diff ~ 1 + (1 | patient_id), data = long_df, REML = TRUE)
  vc <- as.data.frame(VarCorr(fit))
  sigma_between <- vc$sdcor[vc$grp == "patient_id"]
  sigma_within  <- vc$sdcor[vc$grp == "Residual"]
  total_sd <- sqrt(sigma_between^2 + sigma_within^2)
  bias <- fixef(fit)[["(Intercept)"]]
  icc <- sigma_between^2 / (sigma_between^2 + sigma_within^2)
  m_bar <- mean(table(long_df$patient_id))
  deff <- 1 + (m_bar - 1) * icc
  n_eff <- nrow(long_df) / deff

  # Cluster-adjusted Zou (2013) MOVER outer HW using effective sample size n_eff
  df_eff <- max(2, n_eff - 1)
  z975 <- qnorm(0.975)
  u_mean <- qt(0.975, df = df_eff) * total_sd / sqrt(n_eff)
  u_sd <- z975 * total_sd * (sqrt(df_eff / qchisq(0.025, df = df_eff)) - 1)
  outer_hw <- sqrt(u_mean^2 + u_sd^2)

  list(
    bias = bias, total_sd = total_sd,
    loa = bias + c(-1.96, 1.96) * total_sd,
    loa_ci_outer_hw = outer_hw,
    icc = icc, mean_cluster_size = m_bar, deff = deff, n_eff = n_eff
  )
}

run_sensitivity_analyses <- function(df) {
  # Sensitivity 1: Analytically Clean (no serum or BGA hemolysis) vs Primary ITC
  clean_df <- df %>% filter(!hemolyzed & !bga_hemolyzed)
  sens1_k_clean <- compute_agreement_metrics(clean_df$k_bga, clean_df$k_ser, 0.30, "nonparametric", R_boot = R_BOOT_DEFAULT)

  # 3-Arm Decomposition: BGA - Plasma (method/PWF) vs Serum - Plasma (clotting)
  arm_bga_pla_k <- compute_agreement_metrics(df$k_bga, df$k_pla, 0.30, "nonparametric", R_boot = R_BOOT_DEFAULT)
  arm_ser_pla_k <- compute_agreement_metrics(df$k_ser, df$k_pla, 0.30, "nonparametric", R_boot = R_BOOT_DEFAULT)

  # Sensitivity 3: Arterial vs Venous + Between-Analyzer random-intercept model
  art_df <- df %>% filter(sample_type == "arterial")
  ven_df <- df %>% filter(sample_type == "venous")
  unit_fit_na <- lmer(na_diff ~ sample_type + (1 | analyzer_id), data = df, REML = TRUE)

  list(
    sens1_k_clean_cp03 = sens1_k_clean$cp_delta,
    arm_bga_minus_plasma_k = arm_bga_pla_k[c("mean_bias", "loa_nonparametric", "cp_delta")],
    arm_serum_minus_plasma_k = arm_ser_pla_k[c("mean_bias", "loa_nonparametric", "cp_delta")],
    sens3_arterial_na_bias = mean(art_df$na_diff, na.rm = TRUE),
    sens3_venous_na_bias = mean(ven_df$na_diff, na.rm = TRUE),
    sens3_analyzer_varcomp = as.data.frame(VarCorr(unit_fit_na))
  )
}

# ------------------------------------------------------------------------------
# 8. END-TO-END DEMO EXECUTION ON SYNTHETIC COHORT (data/sim_scatter.json)
# ------------------------------------------------------------------------------
if (sys.nframe() == 0) {
  scatter_path <- file.path("data", "sim_scatter.json")
  if (file.exists(scatter_path)) {
    sim <- fromJSON(scatter_path)
    t1 <- as.data.frame(sim$tier1)
    t2 <- as.data.frame(sim$tier2)

    cat("=== Tier 1 Sodium Agreement (Parametric Zou 2013 MOVER, n =", nrow(t1), ") ===\n")
    na_res <- compute_agreement_metrics(t1$na_bga, t1$na_ser, bench_delta = 4.0, primary_method = "parametric")
    print(na_res[c("n", "mean_bias", "sd_diff", "loa_parametric", "zou_mover_outer_hw", "zou_mover_inner_hw", "cp_delta", "tdi_90")])

    cat("\n=== Tier 1 Potassium Agreement (Nonparametric Percentile Primary, ±0.30 Benchmark) ===\n")
    k_ser_res <- compute_agreement_metrics(t1$k_bga, t1$k_ser, bench_delta = 0.30, primary_method = "nonparametric")
    k_pla_res <- compute_agreement_metrics(t1$k_bga, t1$k_pla, bench_delta = 0.30, primary_method = "nonparametric")
    cat(sprintf("BGA vs SST Serum: bias=%.3f, pct-LoA=[%.3f, %.3f], CP(±0.30)=%.1f%%\n",
                k_ser_res$mean_bias, k_ser_res$loa_nonparametric[1], k_ser_res$loa_nonparametric[2], 100 * k_ser_res$cp_delta))
    cat(sprintf("BGA vs Li-Hep Plasma: bias=%.3f, pct-LoA=[%.3f, %.3f], CP(±0.30)=%.1f%%\n",
                k_pla_res$mean_bias, k_pla_res$loa_nonparametric[1], k_pla_res$loa_nonparametric[2], 100 * k_pla_res$cp_delta))

    cat("\n=== Action-Threshold Cross-Table (Uncensored Raw Crossings) ===\n")
    na_act <- compute_action_matrix(t1$na_ser, t1$na_bga, 120, 155, 4.0, 6.0, 3.0)
    k_act  <- compute_action_matrix(t1$k_ser, t1$k_bga, 3.0, 6.0, 0.30, 0.50, 0.40)
    cat(sprintf("Na+ raw crossings: %d (mag-filtered >=3.0: %d)\n", na_act$raw_crossings, na_act$mag_filtered_crossings))
    cat(sprintf("K+  raw crossings: %d (mag-filtered >=0.40: %d)\n", k_act$raw_crossings, k_act$mag_filtered_crossings))

    cat("\n=== Tier 2 Longitudinal Delta Concordance (excl_zone = 2.0, n =", nrow(t2), ") ===\n")
    t2_res <- compute_tier2_concordance(t2$delta_bga, t2$delta_ser, excl_zone = 2.0)
    print(t2_res)

    cat("\n=== GAM Effect Modification & Sensitivity 1 & 3 ===\n")
    gam_na <- fit_effect_modification_gam(t1, "Na")
    cat(sprintf("Na+ GAM deviance explained: %.1f%%\n", 100 * summary(gam_na)$dev.expl))
    sens <- run_sensitivity_analyses(t1)
    cat(sprintf("Sens 1 Clean K+ CP(±0.30): %.1f%% | Sens 3 Arterial vs Venous Na+ bias: %.2f vs %.2f\n",
                100 * sens$sens1_k_clean_cp03, sens$sens3_arterial_na_bias, sens$sens3_venous_na_bias))
  } else {
    message("Run scripts/simulate_electrolytes.py first to generate data/sim_scatter.json.")
  }
}
