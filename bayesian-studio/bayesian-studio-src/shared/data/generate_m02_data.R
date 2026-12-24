#!/usr/bin/env Rscript
# Deterministic seed-2026 reference dataset generator for Module 02:
# The Tug-of-War — Conjugate Priors, Grid Approximation & Data Dominance

set.seed(2026)

# 1. Binomial clinical response counts (fixed target proportion 0.65 across n = 2, 10, 50, 200)
binom_n <- c(2L, 10L, 50L, 200L)
binom_target <- 0.65
binom_k <- as.integer(floor(binom_n * binom_target + 0.5)) # standard half-up rounding: 1, 7, 33, 130

binom_df <- data.frame(
  family = "beta_binomial",
  scenario_id = paste0("binom_n", binom_n),
  clinical_context = "Targeted therapy 12-week clinical response",
  sample_size_or_exposure = as.numeric(binom_n),
  exposure_unit = "patients",
  observed_count_or_sum = as.numeric(binom_k),
  observed_mean_or_rate = round(binom_k / binom_n, 4),
  known_sd = NA_real_,
  sample_sd = NA_real_,
  reference_param = binom_target,
  seed = 2026L,
  stringsAsFactors = FALSE
)

# 2. Poisson hospital ward CLABSI counts across person_days = 100, 500, 2000
# Rate expressed per 1,000 central-line days (CDC/NHSN standard); true rate = 4.0 per 1,000 line-days
pois_days <- c(100, 500, 2000)
pois_true_rate_per_1000 <- 4.0
pois_events <- rpois(length(pois_days), lambda = pois_true_rate_per_1000 * (pois_days / 1000))

pois_df <- data.frame(
  family = "gamma_poisson",
  scenario_id = paste0("clabsi_d", pois_days),
  clinical_context = "ICU ward CLABSI surveillance (rate per 1,000 line-days)",
  sample_size_or_exposure = pois_days,
  exposure_unit = "person_days",
  observed_count_or_sum = as.numeric(pois_events),
  observed_mean_or_rate = round(pois_events / (pois_days / 1000), 4),
  known_sd = NA_real_,
  sample_sd = NA_real_,
  reference_param = pois_true_rate_per_1000,
  seed = 2026L,
  stringsAsFactors = FALSE
)

# 3. Continuous biomarker (SBP reduction in mmHg) across n = 5, 25, 120
# True mean = 12.0 mmHg, known population SD = 10.0 mmHg
norm_n <- c(5L, 25L, 120L)
norm_true_mu <- 12.0
norm_known_sd <- 10.0

norm_rows <- lapply(norm_n, function(n_i) {
  y <- rnorm(n_i, mean = norm_true_mu, sd = norm_known_sd)
  data.frame(
    family = "normal_normal",
    scenario_id = paste0("sbp_n", n_i),
    clinical_context = "Antihypertensive 8-week SBP reduction (mmHg)",
    sample_size_or_exposure = as.numeric(n_i),
    exposure_unit = "patients",
    observed_count_or_sum = round(sum(y), 4),
    observed_mean_or_rate = round(mean(y), 4),
    known_sd = norm_known_sd,
    sample_sd = round(sd(y), 4),
    reference_param = norm_true_mu,
    seed = 2026L,
    stringsAsFactors = FALSE
  )
})
norm_df <- do.call(rbind, norm_rows)

tidy_df <- rbind(binom_df, pois_df, norm_df)

out_path <- "bayesian-studio-src/shared/data/bayes_m02_tugofwar.csv"
write.csv(tidy_df, out_path, row.names = FALSE)
cat("Wrote", nrow(tidy_df), "rows to", out_path, "\n\n")
print(tidy_df, row.names = FALSE)
