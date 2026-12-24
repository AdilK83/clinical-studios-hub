#!/usr/bin/env Rscript
# Deterministic seed-2026 reference dataset generator for Module 07:
# Posterior Predictive Checks — Auditing Where the Model Breaks Reality
#
# Generates three clinical datasets (n = 150 each) paired with 50 posterior
# predictive replicates (y_rep) from both a Naive (mis-specified) Bayesian model
# and an Expanded (fixed) Bayesian model.
#
# Output: bayesian-studio-src/shared/data/bayes_m07_ppc.csv

set.seed(2026)

n <- 150L
R <- 50L

# Helper: Normal-Inverse-Gamma conjugate posterior draws for y ~ Normal(mu, sigma^2)
draw_normal_posterior <- function(y, n_draws) {
  n_y <- length(y)
  ybar <- mean(y)
  sse <- sum((y - ybar)^2)
  # Weakly informative / Jeffreys-like conjugate posterior:
  # sigma^2 | y ~ Inv-Gamma((n-1)/2, sse/2)
  # mu | sigma^2, y ~ Normal(ybar, sigma^2 / n)
  sigma2 <- 1 / rgamma(n_draws, shape = (n_y - 1) / 2, rate = sse / 2)
  sigma <- sqrt(sigma2)
  mu <- rnorm(n_draws, mean = ybar, sd = sigma / sqrt(n_y))
  list(mu = mu, sigma = sigma)
}

# ==============================================================================
# SCENARIO 1: Skewed Hospital Length of Stay (LOS, days; strictly >= 1 day)
# DGP: 1 + LogNormal(meanlog = 1.05, sdlog = 1.02) -> heavy right tail, min >= 1
# Naive Model: Normal(mu, sigma) -> matches mean, predicts ~18% negative days!
# Fixed Model: Shifted Log-Normal: log(y - 0.95) ~ Normal(mu_log, sigma_log)
# ==============================================================================
los_obs <- round(1.0 + rlnorm(n, meanlog = 1.05, sdlog = 1.02), 2)

# Naive Normal posterior + 50 y_rep datasets
los_naive_post <- draw_normal_posterior(los_obs, R)
los_naive_rep <- sapply(seq_len(R), function(s) {
  round(rnorm(n, mean = los_naive_post$mu[s], sd = los_naive_post$sigma[s]), 2)
})

# Fixed Shifted Log-Normal posterior + 50 y_rep datasets (shift = 0.95 keeps y_rep >= 1.0)
los_shift <- 0.95
los_log_post <- draw_normal_posterior(log(los_obs - los_shift), R)
los_fixed_rep <- sapply(seq_len(R), function(s) {
  round(los_shift + exp(rnorm(n, mean = los_log_post$mu[s], sd = los_log_post$sigma[s])), 2)
})

# ==============================================================================
# SCENARIO 2: Zero-Inflated / Overdispersed Event Counts (Annual Exacerbations)
# DGP: 38% structural zeros + 62% Negative Binomial(mu = 3.6, size = 1.5)
# Naive Model: Poisson(lambda) with Gamma(1, 0.5) prior -> misses zero spike & tail
# Fixed Model: Hurdle Negative Binomial (Beta posterior for p_zero + Laplace/grid
#              posterior for zero-truncated NB on positive counts)
# ==============================================================================
is_struct_zero <- rbinom(n, size = 1, prob = 0.38)
nb_raw <- rnbinom(n, mu = 3.6, size = 1.5)
zi_obs <- ifelse(is_struct_zero == 1L, 0L, nb_raw)

# Naive Poisson posterior: lambda | y ~ Gamma(1 + sum(y), 0.5 + n)
zi_lambda_post <- rgamma(R, shape = 1 + sum(zi_obs), rate = 0.5 + n)
zi_naive_rep <- sapply(seq_len(R), function(s) {
  rpois(n, lambda = zi_lambda_post[s])
})

# Fixed Hurdle-NB posterior:
# 1) Zero probability pi0 | y ~ Beta(1 + n_zero, 1 + n_pos)
n_zero <- sum(zi_obs == 0L)
n_pos <- sum(zi_obs > 0L)
y_pos <- zi_obs[zi_obs > 0L]
pi0_post <- rbeta(R, shape1 = 1 + n_zero, shape2 = 1 + n_pos)

# 2) Zero-truncated Negative Binomial log-posterior over (log_mu, log_phi)
ztnb_loglik <- function(par) {
  mu <- exp(par[1])
  phi <- exp(par[2])
  if (mu < 0.05 || mu > 50 || phi < 0.05 || phi > 50) return(-1e9)
  p0 <- dnbinom(0, mu = mu, size = phi)
  if (p0 >= 1 - 1e-12) return(-1e9)
  ll <- sum(dnbinom(y_pos, mu = mu, size = phi, log = TRUE) - log(1 - p0))
  # Weakly informative Normal priors on log(mu) ~ N(1, 1.5^2), log(phi) ~ N(0.5, 1.5^2)
  lp <- dnorm(par[1], 1.0, 1.5, log = TRUE) + dnorm(par[2], 0.5, 1.5, log = TRUE)
  ll + lp
}

opt_ztnb <- optim(c(log(3.5), log(1.5)), ztnb_loglik, control = list(fnscale = -1), hessian = TRUE)
cov_ztnb <- solve(-opt_ztnb$hessian)
L_ztnb <- t(chol(cov_ztnb))

# Sample R posterior draws from Laplace approximation and simulate zero-truncated NB
r_ztnb <- function(m, mu, phi) {
  out <- integer(m)
  filled <- 0L
  while (filled < m) {
    cand <- rnbinom(max(20L, (m - filled) * 3L), mu = mu, size = phi)
    cand <- cand[cand > 0L]
    take <- min(length(cand), m - filled)
    if (take > 0L) {
      out[(filled + 1L):(filled + take)] <- cand[seq_len(take)]
      filled <- filled + take
    }
  }
  out
}

zi_fixed_rep <- sapply(seq_len(R), function(s) {
  z_draw <- opt_ztnb$par + as.numeric(L_ztnb %*% rnorm(2))
  mu_s <- exp(z_draw[1])
  phi_s <- exp(z_draw[2])
  zeros_s <- rbinom(n, size = 1, prob = pi0_post[s])
  n_p <- sum(zeros_s == 0L)
  res <- integer(n)
  if (n_p > 0L) {
    res[zeros_s == 0L] <- r_ztnb(n_p, mu = mu_s, phi = phi_s)
  }
  res
})

# ==============================================================================
# SCENARIO 3: Heavy-Tailed Clinical Biomarker (Serum Ferritin / Biomarker Index)
# DGP: 96% Normal core N(50, 6^2) + 4% (6 patients) extreme clinical outliers
#      at 5–7 SD out (4 high spikes, 2 low spikes)
# Naive Model: Normal(mu, sigma) -> inflates sigma wildly to chase outliers
# Fixed Model: Robust Student-t(nu, mu, sigma_scale) via Laplace posterior
# ==============================================================================
n_out <- 6L # exactly 4% of 150
core_vals <- rnorm(n - n_out, mean = 50, sd = 6)
# 4 upper outliers (+5.3 to +6.8 SD) and 2 lower outliers (-5.2 to -5.9 SD)
outlier_z <- c(5.3, 5.8, 6.3, 6.8, -5.2, -5.9)
outlier_vals <- 50 + outlier_z * 6
bio_obs <- round(sample(c(core_vals, outlier_vals)), 2)

# Naive Normal posterior + 50 y_rep datasets
bio_naive_post <- draw_normal_posterior(bio_obs, R)
bio_naive_rep <- sapply(seq_len(R), function(s) {
  round(rnorm(n, mean = bio_naive_post$mu[s], sd = bio_naive_post$sigma[s]), 2)
})

# Fixed Student-t posterior over (mu, log_sigma, log_nu_minus_2)
# Parameterize nu = 2 + exp(eta) so nu > 2 (finite variance)
t_logpost <- function(par) {
  mu <- par[1]
  sigma <- exp(par[2])
  nu <- 2.0 + exp(par[3])
  if (sigma < 0.2 || sigma > 100 || nu > 80) return(-1e9)
  ll <- sum(dt((bio_obs - mu) / sigma, df = nu, log = TRUE) - log(sigma))
  # Weakly informative priors: mu ~ N(50, 20^2), log(sigma) ~ N(log(8), 1^2),
  # Gamma(2, 0.2) prior on nu (Juarez & Steel 2010) + Jacobian exp(par[3])
  lp <- dnorm(mu, 50, 20, log = TRUE) +
        dnorm(par[2], log(8), 1.0, log = TRUE) +
        dgamma(nu, shape = 2, rate = 0.2, log = TRUE) + par[3]
  ll + lp
}

opt_t <- optim(c(50, log(6), log(2)), t_logpost, control = list(fnscale = -1), hessian = TRUE)
cov_t <- solve(-opt_t$hessian)
L_t <- t(chol(cov_t))

bio_fixed_rep <- sapply(seq_len(R), function(s) {
  p_draw <- opt_t$par + as.numeric(L_t %*% rnorm(3))
  mu_s <- p_draw[1]
  sig_s <- exp(p_draw[2])
  nu_s <- 2.0 + exp(p_draw[3])
  round(mu_s + sig_s * rt(n, df = nu_s), 2)
})

# ==============================================================================
# Combine into Tidy Wide Data Frame (450 rows x 103 columns)
# ==============================================================================
make_scenario_df <- function(scenario_name, y_obs, naive_mat, fixed_mat) {
  df <- data.frame(
    scenario = rep(scenario_name, length(y_obs)),
    obs_id = seq_along(y_obs),
    y_obs = y_obs,
    stringsAsFactors = FALSE
  )
  colnames(naive_mat) <- sprintf("naive_rep_%02d", seq_len(ncol(naive_mat)))
  colnames(fixed_mat) <- sprintf("fixed_rep_%02d", seq_len(ncol(fixed_mat)))
  cbind(df, as.data.frame(naive_mat), as.data.frame(fixed_mat))
}

full_df <- rbind(
  make_scenario_df("skewed_los", los_obs, los_naive_rep, los_fixed_rep),
  make_scenario_df("zero_inflated_counts", zi_obs, zi_naive_rep, zi_fixed_rep),
  make_scenario_df("heavy_tail_biomarker", bio_obs, bio_naive_rep, bio_fixed_rep)
)

out_path <- "bayesian-studio-src/shared/data/bayes_m07_ppc.csv"
write.csv(full_df, out_path, row.names = FALSE)
cat(sprintf("Wrote %d rows x %d cols to %s\n\n", nrow(full_df), ncol(full_df), out_path))

# ==============================================================================
# Diagnostic Summary Audit (Exact numbers for Module 07 prose & verification)
# ==============================================================================
audit_scenario <- function(label, y_obs, naive_mat, fixed_mat) {
  cat(sprintf("=== %s (n = %d) ===\n", label, length(y_obs)))
  fns <- list(
    mean = mean,
    sd = sd,
    min = min,
    max = max,
    prop_zero = function(x) mean(x == 0),
    prop_neg = function(x) mean(x < 0),
    iqr = IQR
  )
  for (nm in names(fns)) {
    f <- fns[[nm]]
    t_obs <- f(y_obs)
    t_naive <- apply(naive_mat, 2, f)
    t_fixed <- apply(fixed_mat, 2, f)
    pb_naive <- mean(t_naive >= t_obs)
    pb_fixed <- mean(t_fixed >= t_obs)
    cat(sprintf("  %-10s | Obs = %7.3f | Naive mean = %7.3f (p_B = %.3f) | Fixed mean = %7.3f (p_B = %.3f)\n",
                nm, t_obs, mean(t_naive), pb_naive, mean(t_fixed), pb_fixed))
  }
  cat("\n")
}

audit_scenario("1. Skewed LOS (Normal vs. Log-Normal)", los_obs, los_naive_rep, los_fixed_rep)
audit_scenario("2. Zero-Inflated Counts (Poisson vs. Hurdle-NB)", zi_obs, zi_naive_rep, zi_fixed_rep)
audit_scenario("3. Heavy-Tailed Biomarker (Normal vs. Student-t)", bio_obs, bio_naive_rep, bio_fixed_rep)

cat(sprintf("Hurdle-NB MAP: pi0 = %.3f, mu_pos = %.3f, phi = %.3f\n",
            mean(zi_obs == 0), exp(opt_ztnb$par[1]), exp(opt_ztnb$par[2])))
cat(sprintf("Student-t MAP: mu = %.3f, sigma_scale = %.3f, nu = %.3f (Naive SD = %.3f)\n",
            opt_t$par[1], exp(opt_t$par[2]), 2 + exp(opt_t$par[3]), sd(bio_obs)))
