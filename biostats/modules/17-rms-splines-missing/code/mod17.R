#!/usr/bin/env Rscript
# Module 17: Regression Modeling Strategy, Splines & Missing Data
# Reads frozen DGP CSVs:
#   - ../../shared/dgp/mod17_rms_missing.csv
#   - ../../shared/dgp/mod17_missing.csv
# and writes outputs/out_r.json for cross-engine parity verification.

suppressPackageStartupMessages({
  library(jsonlite)
})

# Resolve paths relative to script location or working directory
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) > 0) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
  mod_dir <- normalizePath(file.path(script_dir, ".."))
} else {
  mod_dir <- normalizePath(".")
}

csv_complete <- file.path(mod_dir, "..", "..", "shared", "dgp", "mod17_rms_missing.csv")
csv_missing  <- file.path(mod_dir, "..", "..", "shared", "dgp", "mod17_missing.csv")
out_path     <- file.path(mod_dir, "outputs", "out_r.json")

expit <- function(x) 1.0 / (1.0 + exp(-x))

pos_cube <- function(u) ifelse(u > 0, u^3, 0.0)

# Harrell 4-knot Restricted Cubic Spline basis (norm = 2 scaling)
rcs4_basis <- function(x, knots) {
  t1 <- knots[1]; t2 <- knots[2]; t3 <- knots[3]; t4 <- knots[4]
  scale <- (t4 - t1)^2
  s1 <- x
  s2 <- (pos_cube(x - t1) -
           pos_cube(x - t3) * (t4 - t1) / (t4 - t3) +
           pos_cube(x - t4) * (t3 - t1) / (t4 - t3)) / scale
  s3 <- (pos_cube(x - t2) -
           pos_cube(x - t3) * (t4 - t2) / (t4 - t3) +
           pos_cube(x - t4) * (t3 - t2) / (t4 - t3)) / scale
  cbind(s1 = s1, s2 = s2, s3 = s3)
}

# Exact AUROC / Harrell C-index via rank-sum
c_index <- function(y, scores) {
  r <- rank(scores, ties.method = "average")
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2.0) / (n1 * n0)
}

# Exact Rubin's Rules + Barnard-Rubin df + FMI
rubin_combine <- function(q_vec, u_vec, df_com) {
  m <- length(q_vec)
  q_bar <- mean(q_vec)
  W <- mean(u_vec)
  B <- sum((q_vec - q_bar)^2) / (m - 1)
  T_var <- W + (1 + 1 / m) * B
  se <- sqrt(T_var)
  r <- ((1 + 1 / m) * B) / W
  lam <- ((1 + 1 / m) * B) / T_var
  nu_old <- if (r > 1e-12) (m - 1) * (1 + 1 / r)^2 else 1e9
  nu_obs <- ((df_com + 1) / (df_com + 3)) * df_com * (1 - lam)
  nu_br <- 1 / (1 / nu_old + 1 / nu_obs)
  fmi <- (r + 2 / (nu_br + 3)) / (r + 1)
  list(q_bar = q_bar, W = W, B = B, T = T_var, se = se, r = r, nu_br = nu_br, fmi = fmi)
}

df <- read.csv(csv_complete, stringsAsFactors = FALSE)
mdf <- read.csv(csv_missing, stringsAsFactors = FALSE)
n <- nrow(df)
events <- sum(df$Y)

# 1. Harrell 4-knot RCS knots for potassium (5th, 35th, 65th, 95th)
knots <- as.numeric(quantile(df$potassium, probs = c(0.05, 0.35, 0.65, 0.95), type = 7))
sp <- rcs4_basis(df$potassium, knots)
df$s1 <- sp[, "s1"]
df$s2 <- sp[, "s2"]
df$s3 <- sp[, "s3"]
df$egfr10 <- df$egfr / 10.0
df$k_hi <- as.integer(df$potassium > 5.0)

mdf$s1 <- df$s1
mdf$s2 <- df$s2
mdf$s3 <- df$s3

# Fit 3 models: Dichotomized, Linear, 4-Knot RCS
fit_dich <- glm(Y ~ k_hi + egfr10 + age + bmi + sbp + log_crp + diabetes + treatment,
                data = df, family = binomial())
fit_lin  <- glm(Y ~ potassium + egfr10 + age + bmi + sbp + log_crp + diabetes + treatment,
                data = df, family = binomial())
fit_rcs  <- glm(Y ~ s1 + s2 + s3 + egfr10 + age + bmi + sbp + log_crp + diabetes + treatment,
                data = df, family = binomial())

p_dich <- fitted(fit_dich)
p_lin  <- fitted(fit_lin)
p_rcs  <- fitted(fit_rcs)

ll_dich <- as.numeric(logLik(fit_dich))
ll_lin  <- as.numeric(logLik(fit_lin))
ll_rcs  <- as.numeric(logLik(fit_rcs))

brier_dich <- mean((df$Y - p_dich)^2)
brier_lin  <- mean((df$Y - p_lin)^2)
brier_rcs  <- mean((df$Y - p_rcs)^2)

c_dich <- c_index(df$Y, p_dich)
c_lin  <- c_index(df$Y, p_lin)
c_rcs  <- c_index(df$Y, p_rcs)

lrt_nonlin <- 2.0 * (ll_rcs - ll_lin)
p_nonlin   <- exp(-0.5 * lrt_nonlin)

# Reference patient predictions at K in {3.0, 4.2, 5.5}
ref_df <- data.frame(
  potassium = c(3.0, 4.2, 5.5),
  k_hi      = as.integer(c(3.0, 4.2, 5.5) > 5.0),
  egfr10    = mean(df$egfr) / 10.0,
  age       = mean(df$age),
  bmi       = mean(df$bmi),
  sbp       = mean(df$sbp),
  log_crp   = mean(df$log_crp),
  diabetes  = 0,
  treatment = 0
)
ref_sp <- rcs4_basis(ref_df$potassium, knots)
ref_df$s1 <- ref_sp[, "s1"]
ref_df$s2 <- ref_sp[, "s2"]
ref_df$s3 <- ref_sp[, "s3"]

pred_dich <- as.numeric(predict(fit_dich, newdata = ref_df, type = "response"))
pred_lin  <- as.numeric(predict(fit_lin,  newdata = ref_df, type = "response"))
pred_rcs  <- as.numeric(predict(fit_rcs,  newdata = ref_df, type = "response"))

# 2. Optimism-corrected Bootstrap Internal Validation (B = 200)
set.seed(2026)
B_boot <- 200
opt_c_vec <- numeric(B_boot)
opt_brier_vec <- numeric(B_boot)
cal_slope_vec <- numeric(B_boot)

for (b in seq_len(B_boot)) {
  idx <- sample.int(n, n, replace = TRUE)
  dfb <- df[idx, ]
  fb <- suppressWarnings(
    glm(Y ~ s1 + s2 + s3 + egfr10 + age + bmi + sbp + log_crp + diabetes + treatment,
        data = dfb, family = binomial())
  )
  pb <- fitted(fb)
  c_boot <- c_index(dfb$Y, pb)
  brier_boot <- mean((dfb$Y - pb)^2)

  eta_orig <- as.numeric(predict(fb, newdata = df, type = "link"))
  p_orig <- expit(eta_orig)
  c_orig <- c_index(df$Y, p_orig)
  brier_orig <- mean((df$Y - p_orig)^2)

  f_cal <- suppressWarnings(glm(df$Y ~ eta_orig, family = binomial()))
  opt_c_vec[b] <- c_boot - c_orig
  opt_brier_vec[b] <- brier_orig - brier_boot
  cal_slope_vec[b] <- as.numeric(coef(f_cal)[2])
}

opt_c <- mean(opt_c_vec)
opt_brier <- mean(opt_brier_vec)
c_rcs_corrected <- c_rcs - opt_c
brier_rcs_corrected <- brier_rcs + opt_brier
cal_slope_shrinkage <- mean(cal_slope_vec)

# 3. Missing Data Comparisons (Oracle, Complete Case, Single Mean Imputation, MI m = 10)
oracle_mean_egfr <- mean(mdf$egfr)
oracle_se_mean_egfr <- sd(mdf$egfr) / sqrt(n)
oracle_beta_egfr10 <- as.numeric(coef(fit_rcs)["egfr10"])
oracle_se_egfr10   <- as.numeric(summary(fit_rcs)$coefficients["egfr10", "Std. Error"])

eval_cc_and_single <- function(col_name) {
  vals <- mdf[[col_name]]
  obs_mask <- !is.na(vals)
  n_cc <- sum(obs_mask)
  cc_vals <- vals[obs_mask]
  cc_mean <- mean(cc_vals)
  cc_se_mean <- sd(cc_vals) / sqrt(n_cc)

  d_cc <- mdf[obs_mask, ]
  d_cc$egfr10 <- cc_vals / 10.0
  f_cc <- glm(Y ~ s1 + s2 + s3 + egfr10 + age + bmi + sbp + log_crp + diabetes + treatment,
              data = d_cc, family = binomial())

  d_si <- mdf
  si_vals <- ifelse(is.na(vals), cc_mean, vals)
  si_mean <- mean(si_vals)
  si_se_mean <- sd(si_vals) / sqrt(n)
  d_si$egfr10 <- si_vals / 10.0
  f_si <- glm(Y ~ s1 + s2 + s3 + egfr10 + age + bmi + sbp + log_crp + diabetes + treatment,
              data = d_si, family = binomial())

  list(
    miss_rate  = 1.0 - n_cc / n,
    cc_mean    = cc_mean,
    cc_se_mean = cc_se_mean,
    cc_beta    = as.numeric(coef(f_cc)["egfr10"]),
    cc_se_beta = as.numeric(summary(f_cc)$coefficients["egfr10", "Std. Error"]),
    si_mean    = si_mean,
    si_se_mean = si_se_mean,
    si_beta    = as.numeric(coef(f_si)["egfr10"]),
    si_se_beta = as.numeric(summary(f_si)$coefficients["egfr10", "Std. Error"])
  )
}

run_mi_normal <- function(col_name, m = 10, seed = 2026, delta_shift = 0.0) {
  set.seed(seed)
  vals <- mdf[[col_name]]
  obs_idx <- which(!is.na(vals))
  mis_idx <- which(is.na(vals))

  Z <- model.matrix(~ age + bmi + s1 + s2 + s3 + sbp + log_crp + diabetes + treatment + Y, data = mdf)
  Z_obs <- Z[obs_idx, , drop = FALSE]
  x_obs <- vals[obs_idx]

  fit_imp <- lm.fit(Z_obs, x_obs)
  theta_hat <- fit_imp$coefficients
  rss <- sum(fit_imp$residuals^2)
  df_imp <- length(obs_idx) - ncol(Z)
  xtx_inv <- solve(crossprod(Z_obs))
  L <- t(chol(xtx_inv)) # lower-triangular L such that L %*% t(L) = xtx_inv

  mean_q <- numeric(m); mean_u <- numeric(m)
  beta_q <- numeric(m); beta_u <- numeric(m)

  for (d in seq_len(m)) {
    g <- rchisq(1, df = df_imp)
    sigma2_star <- rss / g
    sigma_star <- sqrt(sigma2_star)
    theta_star <- theta_hat + sigma_star * as.numeric(L %*% rnorm(ncol(Z)))

    egfr_comp <- vals
    egfr_comp[mis_idx] <- as.numeric(Z[mis_idx, , drop = FALSE] %*% theta_star) +
      sigma_star * rnorm(length(mis_idx)) + delta_shift

    mean_q[d] <- mean(egfr_comp)
    mean_u[d] <- var(egfr_comp) / n

    d_imp <- mdf
    d_imp$egfr10 <- egfr_comp / 10.0
    f_d <- glm(Y ~ s1 + s2 + s3 + egfr10 + age + bmi + sbp + log_crp + diabetes + treatment,
               data = d_imp, family = binomial())
    beta_q[d] <- as.numeric(coef(f_d)["egfr10"])
    beta_u[d] <- as.numeric(summary(f_d)$coefficients["egfr10", "Std. Error"])^2
  }

  list(
    mean = rubin_combine(mean_q, mean_u, df_com = n - 1),
    beta_egfr10 = rubin_combine(beta_q, beta_u, df_com = n - 11)
  )
}

mcar_base <- eval_cc_and_single("egfr_mcar")
mar_base  <- eval_cc_and_single("egfr_mar")
mnar_base <- eval_cc_and_single("egfr_mnar")

mi_mcar <- run_mi_normal("egfr_mcar", m = 10, seed = 2026)
mi_mar  <- run_mi_normal("egfr_mar",  m = 10, seed = 2027)
mi_mnar <- run_mi_normal("egfr_mnar", m = 10, seed = 2028)
mi_mnar_tip15 <- run_mi_normal("egfr_mnar", m = 10, seed = 2028, delta_shift = 15.0)

out <- list(
  n = n,
  events = events,
  event_rate = round(events / n, 6),
  epv_rcs = round(events / 10.0, 4),
  fisher_info_median_dich = round(2.0 / pi, 6),
  knot1 = round(knots[1], 6),
  knot2 = round(knots[2], 6),
  knot3 = round(knots[3], 6),
  knot4 = round(knots[4], 6),
  # Dichotomized
  dich_ll = round(ll_dich, 6),
  dich_aic = round(AIC(fit_dich), 6),
  dich_brier = round(brier_dich, 6),
  dich_c_index = round(c_dich, 6),
  dich_beta_k_hi = round(as.numeric(coef(fit_dich)["k_hi"]), 6),
  dich_pred_k30 = round(pred_dich[1], 6),
  dich_pred_k42 = round(pred_dich[2], 6),
  dich_pred_k55 = round(pred_dich[3], 6),
  # Linear
  lin_ll = round(ll_lin, 6),
  lin_aic = round(AIC(fit_lin), 6),
  lin_brier = round(brier_lin, 6),
  lin_c_index = round(c_lin, 6),
  lin_beta_k = round(as.numeric(coef(fit_lin)["potassium"]), 6),
  lin_pred_k30 = round(pred_lin[1], 6),
  lin_pred_k42 = round(pred_lin[2], 6),
  lin_pred_k55 = round(pred_lin[3], 6),
  # 4-Knot RCS
  rcs_ll = round(ll_rcs, 6),
  rcs_aic = round(AIC(fit_rcs), 6),
  rcs_brier = round(brier_rcs, 6),
  rcs_c_index = round(c_rcs, 6),
  rcs_lrt_nonlin = round(lrt_nonlin, 6),
  rcs_p_nonlin = round(p_nonlin, 10),
  rcs_pred_k30 = round(pred_rcs[1], 6),
  rcs_pred_k42 = round(pred_rcs[2], 6),
  rcs_pred_k55 = round(pred_rcs[3], 6),
  # Bootstrap optimism-corrected
  boot_opt_c = round(opt_c, 6),
  boot_c_corrected = round(c_rcs_corrected, 6),
  boot_opt_brier = round(opt_brier, 6),
  boot_brier_corrected = round(brier_rcs_corrected, 6),
  boot_cal_slope = round(cal_slope_shrinkage, 6),
  # Oracle
  oracle_mean_egfr = round(oracle_mean_egfr, 6),
  oracle_se_mean_egfr = round(oracle_se_mean_egfr, 6),
  oracle_beta_egfr10 = round(oracle_beta_egfr10, 6),
  oracle_se_egfr10 = round(oracle_se_egfr10, 6),
  # Missingness rates
  miss_rate_mcar = round(mcar_base$miss_rate, 6),
  miss_rate_mar = round(mar_base$miss_rate, 6),
  miss_rate_mnar = round(mnar_base$miss_rate, 6),
  # MCAR base
  cc_mcar_mean = round(mcar_base$cc_mean, 6),
  cc_mcar_se_mean = round(mcar_base$cc_se_mean, 6),
  cc_mcar_beta = round(mcar_base$cc_beta, 6),
  cc_mcar_se_beta = round(mcar_base$cc_se_beta, 6),
  si_mcar_mean = round(mcar_base$si_mean, 6),
  si_mcar_se_mean = round(mcar_base$si_se_mean, 6),
  si_mcar_beta = round(mcar_base$si_beta, 6),
  si_mcar_se_beta = round(mcar_base$si_se_beta, 6),
  # MAR base
  cc_mar_mean = round(mar_base$cc_mean, 6),
  cc_mar_se_mean = round(mar_base$cc_se_mean, 6),
  cc_mar_beta = round(mar_base$cc_beta, 6),
  cc_mar_se_beta = round(mar_base$cc_se_beta, 6),
  si_mar_mean = round(mar_base$si_mean, 6),
  si_mar_se_mean = round(mar_base$si_se_mean, 6),
  si_mar_beta = round(mar_base$si_beta, 6),
  si_mar_se_beta = round(mar_base$si_se_beta, 6),
  # MNAR base
  cc_mnar_mean = round(mnar_base$cc_mean, 6),
  cc_mnar_se_mean = round(mnar_base$cc_se_mean, 6),
  cc_mnar_beta = round(mnar_base$cc_beta, 6),
  cc_mnar_se_beta = round(mnar_base$cc_se_beta, 6),
  si_mnar_mean = round(mnar_base$si_mean, 6),
  si_mnar_se_mean = round(mnar_base$si_se_mean, 6),
  si_mnar_beta = round(mnar_base$si_beta, 6),
  si_mnar_se_beta = round(mnar_base$si_se_beta, 6),
  # MI m=10
  mi_mcar_mean = round(mi_mcar$mean$q_bar, 6),
  mi_mcar_se_mean = round(mi_mcar$mean$se, 6),
  mi_mcar_fmi_mean = round(mi_mcar$mean$fmi, 6),
  mi_mcar_beta = round(mi_mcar$beta_egfr10$q_bar, 6),
  mi_mcar_se_beta = round(mi_mcar$beta_egfr10$se, 6),
  mi_mcar_W_beta = round(mi_mcar$beta_egfr10$W, 6),
  mi_mcar_B_beta = round(mi_mcar$beta_egfr10$B, 6),
  mi_mcar_T_beta = round(mi_mcar$beta_egfr10$T, 6),
  mi_mcar_fmi_beta = round(mi_mcar$beta_egfr10$fmi, 6),
  mi_mar_mean = round(mi_mar$mean$q_bar, 6),
  mi_mar_se_mean = round(mi_mar$mean$se, 6),
  mi_mar_fmi_mean = round(mi_mar$mean$fmi, 6),
  mi_mar_beta = round(mi_mar$beta_egfr10$q_bar, 6),
  mi_mar_se_beta = round(mi_mar$beta_egfr10$se, 6),
  mi_mar_W_beta = round(mi_mar$beta_egfr10$W, 6),
  mi_mar_B_beta = round(mi_mar$beta_egfr10$B, 6),
  mi_mar_T_beta = round(mi_mar$beta_egfr10$T, 6),
  mi_mar_fmi_beta = round(mi_mar$beta_egfr10$fmi, 6),
  mi_mnar_mean = round(mi_mnar$mean$q_bar, 6),
  mi_mnar_se_mean = round(mi_mnar$mean$se, 6),
  mi_mnar_beta = round(mi_mnar$beta_egfr10$q_bar, 6),
  mi_mnar_se_beta = round(mi_mnar$beta_egfr10$se, 6),
  mi_mnar_tip15_mean = round(mi_mnar_tip15$mean$q_bar, 6),
  mi_mnar_tip15_beta = round(mi_mnar_tip15$beta_egfr10$q_bar, 6)
)

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE, digits = 10)
cat(sprintf("Wrote %s (%d metrics)\n", out_path, length(out)))
