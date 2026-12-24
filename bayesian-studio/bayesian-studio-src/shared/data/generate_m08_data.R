#!/usr/bin/env Rscript
# Deterministic Seed-2026 Dataset Generator for Bayesian Studio Module 08:
# Interactions, Nonlinearity & Causal Clarity
# Outputs: bayesian-studio-src/shared/data/bayes_m08_dags_splines.csv

set.seed(2026)

# =============================================================================
# Cohort 1: Four-Junction Causal Cohort (n = 500)
# True total causal effect of X on Y:
#   beta_X_total = 0.40 (direct) + 0.75 * 0.80 (indirect via M) = 1.00
# =============================================================================
n_dag <- 500
Z <- rnorm(n_dag, mean = 0, sd = 1)                                # Confounder (baseline SOFA severity)
P <- rnorm(n_dag, mean = 0, sd = 1)                                # Precision variable (baseline albumin/reserve)
X <- 0.80 * Z + rnorm(n_dag, mean = 0, sd = 0.80)                  # Exposure (early protocol intensity)
M <- 0.75 * X + rnorm(n_dag, mean = 0, sd = 0.60)                  # Mediator (24h lactate clearance)
Y <- 0.40 * X + 0.80 * M - 1.20 * Z + 1.10 * P + rnorm(n_dag, 0, 0.80)  # 7-day organ recovery score
C <- 1.10 * X + 1.10 * Y + rnorm(n_dag, mean = 0, sd = 0.50)       # Collider (ICU care-escalation index)

df_dag <- data.frame(
  cohort     = "dag_junctions",
  patient_id = seq_len(n_dag),
  X          = round(X, 4),
  Y          = round(Y, 4),
  Z          = round(Z, 4),
  M          = round(M, 4),
  C          = round(C, 4),
  P          = round(P, 4),
  A          = NA_integer_,
  S          = NA_real_,
  B_null     = NA_real_,
  Y_int      = NA_real_,
  K_mEq      = NA_real_,
  Y_risk     = NA_real_,
  true_risk  = NA_real_,
  stringsAsFactors = FALSE
)

# =============================================================================
# Cohort 2: Interaction Trial Cohort (n = 240)
# Treatment A (0/1) x Baseline Severity S (true interaction = +1.25)
# Null-Interaction Control Biomarker B_null (true interaction = 0.00)
# =============================================================================
n_int  <- 240
A      <- sample(c(rep(0L, n_int / 2), rep(1L, n_int / 2)))
S      <- rnorm(n_int, mean = 0, sd = 1)
B_null <- rnorm(n_int, mean = 0, sd = 1)
Y_int  <- 2.00 + 0.80 * A - 1.10 * S + 1.25 * (A * S) + rnorm(n_int, 0, 1.65)

df_int <- data.frame(
  cohort     = "interaction_trial",
  patient_id = seq_len(n_int),
  X          = NA_real_,
  Y          = NA_real_,
  Z          = NA_real_,
  M          = NA_real_,
  C          = NA_real_,
  P          = NA_real_,
  A          = A,
  S          = round(S, 4),
  B_null     = round(B_null, 4),
  Y_int      = round(Y_int, 4),
  K_mEq      = NA_real_,
  Y_risk     = NA_real_,
  true_risk  = NA_real_,
  stringsAsFactors = FALSE
)

# =============================================================================
# Cohort 3: Nonlinear Dose-Response Cohort (n = 200)
# Serum Potassium (K_mEq, 2.8 to 6.4 mEq/L) vs 30-day Mortality Risk Score (Y_risk)
# J-shaped curve with physiologic nadir around 4.15 mEq/L
# =============================================================================
n_spl     <- 200
K_mEq     <- sort(runif(n_spl, min = 2.8, max = 6.4))
true_risk <- 1.40 + 0.72 * (K_mEq - 4.15)^2 + 0.24 * pmax(K_mEq - 4.15, 0)^3
Y_risk    <- true_risk + rnorm(n_spl, mean = 0, sd = 0.65)

df_spl <- data.frame(
  cohort     = "nonlinear_spline",
  patient_id = seq_len(n_spl),
  X          = NA_real_,
  Y          = NA_real_,
  Z          = NA_real_,
  M          = NA_real_,
  C          = NA_real_,
  P          = NA_real_,
  A          = NA_integer_,
  S          = NA_real_,
  B_null     = NA_real_,
  Y_int      = NA_real_,
  K_mEq      = round(K_mEq, 4),
  Y_risk     = round(Y_risk, 4),
  true_risk  = round(true_risk, 4),
  stringsAsFactors = FALSE
)

df_all <- rbind(df_dag, df_int, df_spl)
out_path <- "bayesian-studio-src/shared/data/bayes_m08_dags_splines.csv"
write.csv(df_all, out_path, row.names = FALSE, na = "")
cat(sprintf("Wrote %d rows to %s\n", nrow(df_all), out_path))

# =============================================================================
# Verification Checks (Exact Bayesian Normal-Linear Posterior)
# =============================================================================
bayes_lm <- function(y, X_mat, prior_sd = 2.5) {
  n <- nrow(X_mat); p <- ncol(X_mat)
  fit <- lm.fit(X_mat, y)
  resid <- fit$residuals
  sigma2 <- sum(resid^2) / (n - p)
  r2 <- 1 - sum(resid^2) / sum((y - mean(y))^2)
  rmse <- sqrt(mean(resid^2))
  P0 <- diag(c(1 / 100, rep(1 / (prior_sd^2), p - 1)), nrow = p)
  prec <- crossprod(X_mat) / sigma2 + P0
  cov_mat <- solve(prec)
  post_mean <- as.numeric(cov_mat %*% (crossprod(X_mat, y) / sigma2))
  post_sd <- sqrt(diag(cov_mat))
  list(mean = post_mean, sd = post_sd, sigma2 = sigma2, r2 = r2, rmse = rmse, cov = cov_mat)
}

cat("\n--- Cohort 1: DAG Junctions (True beta_X = 1.00) ---\n")
configs <- list(
  "Unadjusted (X only)"                      = c("X"),
  "Adjust Z (Confounder) [Correct]"          = c("X", "Z"),
  "Adjust Z + P (Confounder + Precision)"    = c("X", "Z", "P"),
  "Adjust Z + M (Mediator Overadjustment)"   = c("X", "Z", "M"),
  "Adjust Z + C (Collider Bias)"             = c("X", "Z", "C"),
  "Adjust All (Z + M + C + P)"               = c("X", "Z", "M", "C", "P")
)
for (nm in names(configs)) {
  cols <- configs[[nm]]
  Xm <- cbind(1, as.matrix(df_dag[, cols, drop = FALSE]))
  res <- bayes_lm(df_dag$Y, Xm)
  lo <- res$mean[2] - 1.96 * res$sd[2]
  hi <- res$mean[2] + 1.96 * res$sd[2]
  cat(sprintf("%-42s | beta_X = %+.3f (SD %.3f) 95%% CrI [%+.3f, %+.3f] | R2=%.3f RMSE=%.3f\n",
              nm, res$mean[2], res$sd[2], lo, hi, res$r2, res$rmse))
}

cat("\n--- Cohort 2: Interaction Trial (n = 240) ---\n")
Xm_s <- cbind(1, df_int$A, df_int$S, df_int$A * df_int$S)
res_s_flat <- bayes_lm(df_int$Y_int, Xm_s, prior_sd = 10.0)
res_s_reg  <- bayes_lm(df_int$Y_int, Xm_s, prior_sd = 0.5)
cat(sprintf("True A:S (flat prior SD=10):  beta_A=%+.3f, beta_AS=%+.3f (SD %.3f)\n",
            res_s_flat$mean[2], res_s_flat$mean[4], res_s_flat$sd[4]))
cat(sprintf("True A:S (reg  prior SD=0.5): beta_A=%+.3f, beta_AS=%+.3f (SD %.3f)\n",
            res_s_reg$mean[2], res_s_reg$mean[4], res_s_reg$sd[4]))

Xm_n <- cbind(1, df_int$A, df_int$B_null, df_int$A * df_int$B_null)
res_n_flat <- bayes_lm(df_int$Y_int, Xm_n, prior_sd = 10.0)
res_n_reg  <- bayes_lm(df_int$Y_int, Xm_n, prior_sd = 0.5)
cat(sprintf("Null A:B_null (flat SD=10):   beta_AB=%+.3f (SD %.3f)\n",
            res_n_flat$mean[4], res_n_flat$sd[4]))
cat(sprintf("Null A:B_null (reg  SD=0.5):  beta_AB=%+.3f (SD %.3f)\n",
            res_n_reg$mean[4], res_n_reg$sd[4]))

# Exact G-computation ATE (S_draws = 2000)
set.seed(2026)
L <- chol(res_s_reg$cov)
Z_draw <- matrix(rnorm(2000 * 4), nrow = 2000, ncol = 4)
beta_draws <- sweep(Z_draw %*% L, 2, res_s_reg$mean, "+")
ate_draws <- beta_draws[, 2] + beta_draws[, 4] * mean(df_int$S)
cat(sprintf("G-comp ATE (reg SD=0.5): mean=%+.3f, 95%% CrI [%+.3f, %+.3f], P(ATE>0)=%.4f\n",
            mean(ate_draws), quantile(ate_draws, 0.025), quantile(ate_draws, 0.975), mean(ate_draws > 0)))

# Also check with weakly informative interaction prior SD = 1.0
res_s_w1 <- bayes_lm(df_int$Y_int, Xm_s, prior_sd = 1.0)
L1 <- chol(res_s_w1$cov)
beta_draws1 <- sweep(Z_draw %*% L1, 2, res_s_w1$mean, "+")
ate_draws1 <- beta_draws1[, 2] + beta_draws1[, 4] * mean(df_int$S)
cat(sprintf("G-comp ATE (reg SD=1.0): mean=%+.3f, 95%% CrI [%+.3f, %+.3f], P(ATE>0)=%.4f\n",
            mean(ate_draws1), quantile(ate_draws1, 0.025), quantile(ate_draws1, 0.975), mean(ate_draws1 > 0)))

cat("\n--- Cohort 3: Nonlinear Spline (n = 200) ---\n")
Xm_lin <- cbind(1, df_spl$K_mEq)
res_lin <- bayes_lm(df_spl$Y_risk, Xm_lin)
cat(sprintf("Linear fit: slope=%+.3f, R2=%.3f, RMSE=%.3f\n",
            res_lin$mean[2], res_lin$r2, res_lin$rmse))

# Cubic B-spline basis (5 basis functions on [2.8, 6.4] with interior knot at 4.6)
bspline_basis <- function(x, knots, degree = 3) {
  # Cox-de Boor recursion
  m <- length(knots) - degree - 1
  B <- matrix(0, nrow = length(x), ncol = m)
  for (i in seq_len(m)) {
    B[, i] <- as.numeric(x >= knots[i] & x < knots[i + 1])
  }
  B[x == knots[length(knots)], m] <- 1
  for (d in seq_len(degree)) {
    m_new <- length(knots) - d - 1
    B_new <- matrix(0, nrow = length(x), ncol = m_new)
    for (i in seq_len(m_new)) {
      den1 <- knots[i + d] - knots[i]
      den2 <- knots[i + d + 1] - knots[i + 1]
      t1 <- if (den1 > 0) ((x - knots[i]) / den1) * B[, i] else 0
      t2 <- if (den2 > 0) ((knots[i + d + 1] - x) / den2) * B[, i + 1] else 0
      B_new[, i] <- t1 + t2
    }
    B <- B_new
  }
  B
}

knots5 <- c(2.8, 2.8, 2.8, 2.8, 4.6, 6.4, 6.4, 6.4, 6.4)
B5 <- bspline_basis(df_spl$K_mEq, knots5, degree = 3)
# First-order RW difference matrix D (4 x 5)
D1 <- diff(diag(5))
for (tau in c(0.1, 0.5, 1.5, 5.0)) {
  # Model: y = alpha + B5 %*% w, alpha ~ N(0, 10^2), D1 %*% w ~ N(0, tau^2 I) + tiny ridge 1e-3 on w
  Xm_sp <- cbind(1, B5)
  P_sp <- matrix(0, 6, 6)
  P_sp[1, 1] <- 1 / 100
  P_sp[2:6, 2:6] <- crossprod(D1) / (tau^2) + diag(1e-3, 5)
  sigma2 <- 0.65^2
  prec <- crossprod(Xm_sp) / sigma2 + P_sp
  w_hat <- as.numeric(solve(prec, crossprod(Xm_sp, df_spl$Y_risk) / sigma2))
  yhat <- as.numeric(Xm_sp %*% w_hat)
  rmse_sp <- sqrt(mean((df_spl$Y_risk - yhat)^2))
  r2_sp <- 1 - sum((df_spl$Y_risk - yhat)^2) / sum((df_spl$Y_risk - mean(df_spl$Y_risk))^2)
  cat(sprintf("Cubic B-spline (K=5, tau_w=%.1f): R2=%.3f, RMSE=%.3f, w=%s\n",
              tau, r2_sp, rmse_sp, paste(sprintf("%+.2f", w_hat[-1]), collapse = ", ")))
}

# Print exact sufficient statistics for JS embedding (Cohort 1: 1, X, Z, M, C, P, Y)
cat("\n--- Cohort 1 Exact Gram Matrix (for JS verification) ---\n")
M_all <- cbind(1, df_dag$X, df_dag$Z, df_dag$M, df_dag$C, df_dag$P, df_dag$Y)
G <- crossprod(M_all)
cat("G = [\n")
for (i in 1:7) {
  cat("  [", paste(sprintf("%.6f", G[i, ]), collapse = ", "), "]", ifelse(i < 7, ",", ""), "\n", sep = "")
}
cat("];\n")
