# ==============================================================================
# Electrolyte Agreement Protocol — Reference Statistical Analysis Plan (R)
# ==============================================================================
# Fully aligned 1-to-1 with Module 7 SAP Estimands:
#   - Co-Primary: Na+ Zou (2013) MOVER asymmetric outer/inner 95% CIs;
#                 K+ Nonparametric 2.5th/97.5th percentile LoA + BCa bootstrap (R=2000)
#                 with n >= 146 guard (descriptive median/IQR/bias CI for n < 146)
#                 + IPW Consecutive Case-Mix Reweighted LoA & Kish n_eff
#   - Secondary 1: 3-Arm Decomposition (Mean-bias partition + 3-arm lme4 variance model)
#   - Secondary 2: Deming (across Tier 3 lambda 95% F-CI) + Passing-Bablok + CUSUM (x + slope*y)
#   - Secondary 3: REML GAM (mgcv::gam) with full SAP covariate set for Na+ and K+
#   - Secondary 4: Tier 2 Longitudinal Delta-Na+ (4Q concordance, excl_zone = 2.0, Clopper-Pearson)
#   - Secondary 5: Raw 3x3 Alert-Threshold Cross-Table (Na+ <125 / >155; K+ <3.0 / >6.0)
#   - Sensitivities 1-3: Analytically Clean (all 3 tubes + on_time), Repeated-Measures lme4+DEFF,
#                        Arterial/Venous + Analyzer Random-Intercept Model
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(boot)
  library(mgcv)
  library(lme4)
  library(jsonlite)
})

R_BOOT_DEFAULT <- 2000L
MIN_N_NONPARAM_LOA <- 146L

# ------------------------------------------------------------------------------
# 1. CO-PRIMARY ESTIMAND: ZOU (2013) MOVER (Na+) & NONPARAMETRIC BCa (K+)
# ------------------------------------------------------------------------------
zou2013_mover_loa <- function(diffs, conf = 0.95) {
  d <- diffs[!is.na(diffs)]
  n <- length(d)
  stopifnot(n >= 10)
  m <- mean(d)
  s <- sd(d)
  df <- n - 1
  alpha <- 1 - conf
  z <- qnorm(1 - alpha / 2)

  c_lo <- qchisq(alpha / 2, df)
  c_hi <- qchisq(1 - alpha / 2, df)
  se_mean <- s / sqrt(n)
  s_hi <- s * sqrt(df / c_lo)
  s_lo <- s * sqrt(df / c_hi)

  outer_hw <- sqrt((z * se_mean)^2 + (z * (s_hi - s))^2)
  inner_hw <- sqrt((z * se_mean)^2 + (z * (s - s_lo))^2)

  loa_lo <- m - z * s
  loa_hi <- m + z * s

  list(
    n = n, mean_bias = m, sd = s,
    loa_lower = loa_lo, loa_upper = loa_hi,
    loa_lower_ci = c(loa_lo - outer_hw, loa_lo + inner_hw),
    loa_upper_ci = c(loa_hi - inner_hw, loa_hi + outer_hw),
    outer_hw = outer_hw, inner_hw = inner_hw
  )
}

compute_agreement_metrics <- function(x_bga, x_ref, bench, method = c("mover", "nonparametric"), R_boot = R_BOOT_DEFAULT) {
  method <- match.arg(method)
  ok <- !is.na(x_bga) & !is.na(x_ref)
  d <- x_bga[ok] - x_ref[ok]
  n <- length(d)

  cp_val <- mean(abs(d) <= bench) * 100
  tdi_90 <- as.numeric(quantile(abs(d), 0.90, names = FALSE))

  if (method == "mover") {
    res <- zou2013_mover_loa(d)
    res$cp_pct <- cp_val
    res$tdi_90 <- tdi_90
    res$method <- "Zou (2013) MOVER"
    return(res)
  }

  # C6 FIX: Exact two-sided 95% nonparametric bound on 2.5th percentile requires n >= 146
  if (n < MIN_N_NONPARAM_LOA) {
    se_m <- sd(d) / sqrt(n)
    t_crit <- qt(0.975, df = n - 1)
    return(list(
      n = n,
      method = "Descriptive only (n < 146; nonparametric LoA omitted)",
      mean_bias = mean(d),
      bias_ci = c(mean(d) - t_crit * se_m, mean(d) + t_crit * se_m),
      median = median(d),
      iqr = as.numeric(quantile(d, c(0.25, 0.75), names = FALSE)),
      range = range(d),
      loa_lower = NA_real_, loa_upper = NA_real_,
      loa_lower_ci = c(NA_real_, NA_real_), loa_upper_ci = c(NA_real_, NA_real_),
      cp_pct = cp_val, tdi_90 = tdi_90
    ))
  }

  # Nonparametric 2.5th & 97.5th percentile LoA with BCa bootstrap 95% CIs (R = 2,000)
  q_est <- as.numeric(quantile(d, c(0.025, 0.975), names = FALSE))
  boot_fn <- function(data, idx) as.numeric(quantile(data[idx], c(0.025, 0.975), names = FALSE))
  b_obj <- boot(d, boot_fn, R = R_boot)
  ci_lo <- tryCatch(boot.ci(b_obj, type = "bca", index = 1)$bca[4:5], error = function(e) boot.ci(b_obj, type = "perc", index = 1)$percent[4:5])
  ci_hi <- tryCatch(boot.ci(b_obj, type = "bca", index = 2)$bca[4:5], error = function(e) boot.ci(b_obj, type = "perc", index = 2)$percent[4:5])

  list(
    n = n, method = "Nonparametric 2.5th-97.5th pct (BCa bootstrap)",
    mean_bias = mean(d), sd = sd(d),
    loa_lower = q_est[1], loa_upper = q_est[2],
    loa_lower_ci = ci_lo, loa_upper_ci = ci_hi,
    outer_hw = max(diff(ci_lo) / 2, diff(ci_hi) / 2),
    cp_pct = cp_val, tdi_90 = tdi_90
  )
}

# C5 FIX: IPW Consecutive Case-Mix Reweighted LoA + Kish Effective Sample Size
weighted_quantile_r <- function(x, w, probs) {
  ord <- order(x)
  x <- x[ord]; w <- w[ord]
  cum <- (cumsum(w) - 0.5 * w) / sum(w)
  approx(cum, x, xout = probs, rule = 2)$y
}

compute_ipw_agreement <- function(x_bga, x_ref, weights, bench, method = c("mover", "nonparametric"), R_boot = R_BOOT_DEFAULT) {
  method <- match.arg(method)
  ok <- !is.na(x_bga) & !is.na(x_ref) & !is.na(weights) & weights > 0
  d <- x_bga[ok] - x_ref[ok]
  w <- weights[ok]
  n_raw <- length(d)
  n_eff <- (sum(w)^2) / sum(w^2)
  deff <- n_raw / n_eff
  wn <- w / sum(w)

  w_mean <- sum(wn * d)
  w_sd <- sqrt(sum(wn * (d - w_mean)^2) * (n_eff / max(1, n_eff - 1)))
  w_cp <- sum(wn[abs(d) <= bench]) * 100

  if (method == "mover") {
    # Zou MOVER scaled to Kish effective sample size n_eff
    df_eff <- max(2, round(n_eff) - 1)
    z <- qnorm(0.975)
    c_lo <- qchisq(0.025, df_eff)
    c_hi <- qchisq(0.975, df_eff)
    outer_hw <- sqrt((z * w_sd / sqrt(n_eff))^2 + (z * w_sd * (sqrt(df_eff / c_lo) - 1))^2)
    inner_hw <- sqrt((z * w_sd / sqrt(n_eff))^2 + (z * w_sd * (1 - sqrt(df_eff / c_hi)))^2)
    return(list(
      n_raw = n_raw, n_eff = n_eff, ipw_deff = deff,
      mean_bias = w_mean, sd = w_sd,
      loa_lower = w_mean - z * w_sd, loa_upper = w_mean + z * w_sd,
      outer_hw = outer_hw, inner_hw = inner_hw, cp_pct = w_cp
    ))
  }

  # Weighted nonparametric 2.5th/97.5th percentile LoA + weighted BCa bootstrap
  dat <- data.frame(d = d, w = w)
  q_est <- weighted_quantile_r(d, w, c(0.025, 0.975))
  w_boot_fn <- function(data, idx) weighted_quantile_r(data$d[idx], data$w[idx], c(0.025, 0.975))
  b_obj <- boot(dat, w_boot_fn, R = R_boot)
  ci_lo <- tryCatch(boot.ci(b_obj, type = "bca", index = 1)$bca[4:5], error = function(e) boot.ci(b_obj, type = "perc", index = 1)$percent[4:5])
  ci_hi <- tryCatch(boot.ci(b_obj, type = "bca", index = 2)$bca[4:5], error = function(e) boot.ci(b_obj, type = "perc", index = 2)$percent[4:5])

  list(
    n_raw = n_raw, n_eff = n_eff, ipw_deff = deff,
    mean_bias = w_mean, sd = w_sd,
    loa_lower = q_est[1], loa_upper = q_est[2],
    loa_lower_ci = ci_lo, loa_upper_ci = ci_hi,
    outer_hw = max(diff(ci_lo) / 2, diff(ci_hi) / 2),
    cp_pct = w_cp
  )
}

# ------------------------------------------------------------------------------
# 2. SECONDARY ESTIMAND 1: 3-ARM DECOMPOSITION (MEAN BIAS + VARIANCE-COMPONENT MODEL)
# ------------------------------------------------------------------------------
# S7 FIX: Partitions MEAN BIAS (additive) and fits a 3-arm random-effects model
# instead of summing non-orthogonal contrast variances that share plasma.
run_three_arm_k_decomposition <- function(df, R_boot = R_BOOT_DEFAULT) {
  arm_bga_pla <- compute_agreement_metrics(df$k_bga, df$k_pla, 0.30, "nonparametric", R_boot = R_boot)
  arm_ser_pla <- compute_agreement_metrics(df$k_ser, df$k_pla, 0.30, "nonparametric", R_boot = R_boot)
  arm_bga_ser <- compute_agreement_metrics(df$k_bga, df$k_ser, 0.30, "nonparametric", R_boot = R_boot)

  # Additive mean-bias decomposition: (BGA - Serum) = (BGA - Plasma) - (Serum - Plasma)
  mean_total <- mean(df$k_bga - df$k_ser, na.rm = TRUE)
  mean_method <- mean(df$k_bga - df$k_pla, na.rm = TRUE)
  mean_clot <- mean(df$k_ser - df$k_pla, na.rm = TRUE)

  # 3-arm linear mixed model for variance decomposition (patient random intercept + arm fixed effect)
  long_k <- data.frame(
    id = rep(df$id, 3),
    arm = factor(rep(c("BGA_dISE", "LiHep_Plasma_iISE", "SST_Serum_iISE"), each = nrow(df))),
    k_val = c(df$k_bga, df$k_pla, df$k_ser)
  )
  vc_fit <- lmer(k_val ~ arm + (1 | id), data = long_k, REML = TRUE)

  list(
    bga_vs_plasma = arm_bga_pla,
    serum_vs_plasma = arm_ser_pla,
    bga_vs_serum = arm_bga_ser,
    mean_bias_partition = c(
      total_bga_minus_ser = mean_total,
      method_bga_minus_pla = mean_method,
      clotting_ser_minus_pla = mean_clot
    ),
    variance_component_model = summary(vc_fit)
  )
}

# ------------------------------------------------------------------------------
# 3. SECONDARY ESTIMAND 2: DEMING (ACROSS TIER 3 LAMBDA 95% F-CI) & PASSING-BABLOK + CUSUM
# ------------------------------------------------------------------------------
estimate_tier3_lambda <- function(bga_rep1, bga_rep2, lab_rep1, lab_rep2) {
  d_bga <- bga_rep1 - bga_rep2
  d_lab <- lab_rep1 - lab_rep2
  ok <- !is.na(d_bga) & !is.na(d_lab)
  n <- sum(ok)
  var_bga <- sum(d_bga[ok]^2) / (2 * n)
  var_lab <- sum(d_lab[ok]^2) / (2 * n)
  lam <- var_bga / var_lab
  # Exact F-distribution 95% CI for variance ratio lambda
  ci_lo <- lam / qf(0.975, df1 = n, df2 = n)
  ci_hi <- lam / qf(0.025, df1 = n, df2 = n)
  # Variance constancy check (Spearman correlation of |rep diff| vs mean)
  constancy_bga <- suppressWarnings(cor.test(abs(d_bga[ok]), 0.5 * (bga_rep1[ok] + bga_rep2[ok]), method = "spearman"))
  list(lambda = lam, ci_95 = c(ci_lo, ci_hi), sd_bga = sqrt(var_bga), sd_lab = sqrt(var_lab), constancy_p = constancy_bga$p.value)
}

passing_bablok_cusum <- function(x, y, intercept, slope) {
  # M9 FIX: Correct projection along fitted line is x + slope * y (Passing & Bablok 1983)
  ord <- order(x + slope * y)
  r <- y[ord] - (intercept + slope * x[ord])
  pos <- sum(r > 0)
  neg <- sum(r < 0)
  if (pos == 0 || neg == 0) return(list(H = NA_real_, p_approx = NA_real_))
  scores <- ifelse(r > 0, sqrt(neg / pos), ifelse(r < 0, -sqrt(pos / neg), 0))
  cs <- cumsum(scores)
  H <- max(abs(cs)) / sqrt(pos + neg)
  # Asymptotic Kolmogorov-Smirnov critical value at alpha = 0.05 is 1.36
  list(H = H, linear_pass_05 = (H < 1.36))
}

run_method_regressions <- function(x_ref, y_bga, lambda_est, lambda_ci) {
  if (!requireNamespace("mcr", quietly = TRUE)) {
    stop("Install 'mcr' package to execute Deming and Passing-Bablok regressions.")
  }
  dem_mid <- mcr::mcreg(x_ref, y_bga, method.reg = "Deming", error.ratio = lambda_est)
  dem_lo  <- mcr::mcreg(x_ref, y_bga, method.reg = "Deming", error.ratio = lambda_ci[1])
  dem_hi  <- mcr::mcreg(x_ref, y_bga, method.reg = "Deming", error.ratio = lambda_ci[2])
  pb_fit  <- mcr::mcreg(x_ref, y_bga, method.reg = "PaBa")
  pb_coef <- mcr::getCoefficients(pb_fit)
  cusum   <- passing_bablok_cusum(x_ref, y_bga, pb_coef["Intercept", "EST"], pb_coef["Slope", "EST"])
  list(deming_point = dem_mid, deming_lam_lo = dem_lo, deming_lam_hi = dem_hi, passing_bablok = pb_fit, cusum = cusum)
}

# ------------------------------------------------------------------------------
# 4. SECONDARY ESTIMAND 3: REML GAM EFFECT MODIFICATION (FULL SAP COVARIATE SET)
# ------------------------------------------------------------------------------
# S12 FIX: Aligns Na+ and K+ GAM formulas 1-to-1 with Module 7 SAP
fit_effect_modification_gam <- function(df, analyte = c("Na", "K_serum", "K_plasma")) {
  analyte <- match.arg(analyte)
  df$sample_type <- as.factor(df$sample_type)
  df$transport_mode <- as.factor(df$transport_mode)

  if (analyte == "Na") {
    gam(na_diff ~ s(tp, bs = "cr", k = 5) + s(log(tg), bs = "cr", k = 5) +
          s(glucose, bs = "cr", k = 4) + s(hct, bs = "cr", k = 4) +
          s(plt, bs = "cr", k = 4) + s(wbc, bs = "cr", k = 4) +
          s(ph, bs = "cr", k = 4) + sample_type + transport_mode,
        data = df, method = "REML")
  } else if (analyte == "K_serum") {
    gam(k_diff ~ s(plt, bs = "cr", k = 5) + s(tp, bs = "cr", k = 5) +
          s(log(tg), bs = "cr", k = 4) + s(glucose, bs = "cr", k = 4) +
          s(hct, bs = "cr", k = 4) + s(wbc, bs = "cr", k = 4) +
          s(ph, bs = "cr", k = 4) + sample_type + transport_mode,
        data = df, method = "REML")
  } else {
    gam(k_bga_minus_pla ~ s(plt, bs = "cr", k = 4) + s(tp, bs = "cr", k = 5) +
          s(log(tg), bs = "cr", k = 4) + s(glucose, bs = "cr", k = 4) +
          s(hct, bs = "cr", k = 4) + s(wbc, bs = "cr", k = 4) +
          s(ph, bs = "cr", k = 4) + sample_type + transport_mode,
        data = df, method = "REML")
  }
}

# ------------------------------------------------------------------------------
# 5. SECONDARY ESTIMAND 4: TIER 2 LONGITUDINAL DELTA-Na+ (4Q CONCORDANCE)
# ------------------------------------------------------------------------------
analyze_tier2_trending <- function(delta_bga, delta_ser, excl_zone = 2.0) {
  ok <- !is.na(delta_bga) & !is.na(delta_ser)
  db <- delta_bga[ok]; ds <- delta_ser[ok]
  diff_delta <- db - ds
  loa <- zou2013_mover_loa(diff_delta)
  cp_2 <- mean(abs(diff_delta) <= 2.0, na.rm = TRUE) * 100

  keep <- 0.5 * (abs(db) + abs(ds)) > excl_zone
  n_kept <- sum(keep)
  n_conc <- sum((db[keep] * ds[keep]) > 0)
  bt <- binom.test(n_conc, n_kept)

  list(
    n_total = length(db), n_kept = n_kept, n_excluded = sum(!keep),
    concordance_pct = 100 * n_conc / max(1, n_kept),
    concordance_ci_95 = 100 * as.numeric(bt$conf.int),
    pass_lower_bound_90 = (100 * bt$conf.int[1] >= 90.0),
    delta_loa = loa, cp_2_pct = cp_2
  )
}

# ------------------------------------------------------------------------------
# 6. SECONDARY ESTIMAND 5: RAW 3x3 ALERT-THRESHOLD CROSS-TABLE + CLOPPER-PEARSON
# ------------------------------------------------------------------------------
# M10 FIX: Strict > 155 for upper Na+ alert (aligned with protocol and Python)
analyze_alert_crossings <- function(x_lab, x_bga, lo_thresh, hi_thresh, mag_filter = 0.0) {
  ok <- !is.na(x_lab) & !is.na(x_bga)
  xl <- x_lab[ok]; xb <- x_bga[ok]
  cat_lab <- cut(xl, breaks = c(-Inf, lo_thresh, hi_thresh, Inf), labels = c("Low", "Normal", "High"), right = TRUE)
  # Ensure strict < lo_thresh and > hi_thresh:
  cat_lab <- factor(ifelse(xl < lo_thresh, "Low", ifelse(xl > hi_thresh, "High", "Normal")), levels = c("Low", "Normal", "High"))
  cat_bga <- factor(ifelse(xb < lo_thresh, "Low", ifelse(xb > hi_thresh, "High", "Normal")), levels = c("Low", "Normal", "High"))
  tab3x3 <- table(Central_Lab = cat_lab, BGA = cat_bga)

  raw_cross <- (cat_lab != cat_bga)
  filt_cross <- raw_cross & (abs(xb - xl) >= mag_filter)
  bt_raw <- binom.test(sum(raw_cross), length(xl))
  bt_filt <- binom.test(sum(filt_cross), length(xl))

  list(
    table_3x3 = tab3x3,
    n_raw_cross = sum(raw_cross), raw_pct = 100 * mean(raw_cross), raw_ci_95 = 100 * as.numeric(bt_raw$conf.int),
    n_filt_cross = sum(filt_cross), filt_pct = 100 * mean(filt_cross), filt_ci_95 = 100 * as.numeric(bt_filt$conf.int)
  )
}

# ------------------------------------------------------------------------------
# 7. SENSITIVITY ANALYSES 1-3 (S11 FIXED: ALL 3 TUBES + ON-TIME)
# ------------------------------------------------------------------------------
run_repeated_measures_loa <- function(patient_id, diffs) {
  fit <- lmer(diffs ~ 1 + (1 | patient_id), REML = TRUE)
  vc <- as.data.frame(VarCorr(fit))
  var_b <- vc$vcov[vc$grp == "patient_id"]
  var_w <- vc$vcov[vc$grp == "Residual"]
  sd_tot <- sqrt(var_b + var_w)
  icc <- var_b / (var_b + var_w)
  m_bar <- length(diffs) / length(unique(patient_id))
  deff <- 1 + (m_bar - 1) * icc
  n_eff <- length(diffs) / deff
  df_eff <- max(2, round(n_eff) - 1)
  z <- qnorm(0.975)
  outer_hw <- sqrt((z * sd_tot / sqrt(n_eff))^2 + (z * sd_tot * (sqrt(df_eff / qchisq(0.025, df_eff)) - 1))^2)
  list(bias = as.numeric(fixef(fit)[1]), sd_total = sd_tot, icc = icc, deff = deff, n_eff = n_eff, outer_hw = outer_hw)
}

run_sensitivity_analyses <- function(df, R_boot = R_BOOT_DEFAULT) {
  # S11 FIX: Exclude hemolysis on ALL THREE tubes (serum, plasma, BGA) AND on-time criterion
  clean_df <- df %>% filter(!hemolyzed & !pla_hemolyzed & !bga_hemolyzed & on_time)
  sens1_k_clean <- compute_agreement_metrics(clean_df$k_bga, clean_df$k_ser, 0.30, "nonparametric", R_boot = R_boot)
  sens1_kp_clean <- compute_agreement_metrics(clean_df$k_bga, clean_df$k_pla, 0.30, "nonparametric", R_boot = R_boot)

  # Sensitivity 3: Arterial vs Venous + Between-Analyzer random-intercept model
  df$sample_type <- as.factor(df$sample_type)
  df$analyzer_id <- as.factor(df$analyzer_id)
  sens3_na <- lmer(na_diff ~ sample_type + (1 | analyzer_id), data = df, REML = TRUE)
  sens3_k  <- lmer(k_diff  ~ sample_type + (1 | analyzer_id), data = df, REML = TRUE)

  list(
    n_clean = nrow(clean_df),
    sens1_k_clean_serum = sens1_k_clean,
    sens1_k_clean_plasma = sens1_kp_clean,
    sens3_na_analyzer = summary(sens3_na),
    sens3_k_analyzer = summary(sens3_k)
  )
}

# ------------------------------------------------------------------------------
# 8. DEMO RUNNER ON GENERATED SYNTHETIC COHORT (data/sim_scatter.json)
# ------------------------------------------------------------------------------
if (sys.nframe() == 0) {
  sc <- fromJSON("data/sim_scatter.json")
  t1 <- as.data.frame(sc$tier1)
  t2 <- as.data.frame(sc$tier2)
  cat("=== Co-Primary Unweighted ===\n")
  print(compute_agreement_metrics(t1$na_bga, t1$na_ser, 4.0, "mover"))
  print(compute_agreement_metrics(t1$k_bga, t1$k_ser, 0.30, "nonparametric", R_boot = 500L))
  cat("=== Co-Primary IPW Consecutive Case-Mix ===\n")
  print(compute_ipw_agreement(t1$na_bga, t1$na_ser, t1$ipw_weight, 4.0, "mover"))
  print(compute_ipw_agreement(t1$k_bga, t1$k_ser, t1$ipw_weight, 0.30, "nonparametric", R_boot = 500L))
  cat("=== Secondary 4: Tier 2 4Q Trending ===\n")
  print(analyze_tier2_trending(t2$delta_bga, t2$delta_ser, excl_zone = 2.0))
  cat("=== Secondary 5: Na+ Alert Crossings (<125 / >155) ===\n")
  print(analyze_alert_crossings(t1$na_ser, t1$na_bga, 125.0, 155.0, mag_filter = 2.0))
}
