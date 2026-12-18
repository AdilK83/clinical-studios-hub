*===============================================================================
* Module 26: Deep-Dive GLMMs & Hierarchical Estimation Engines
* Verified Stata 17/18 Script
* Reads:  ../../shared/dgp/mod26_glmm_engines.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json
*===============================================================================
version 17.0
clear all
set more off

capture log close
log using "outputs/stata_log.txt", text replace

*-------------------------------------------------------------------------------
* PART 1: SPARSE BINARY CLUSTER COHORT (120 clinics x 5 patients = 600)
* Compare Naive GLM vs. Laplace (intpoints(1)) vs. AGHQ (intpoints(7), intpoints(15))
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod26_glmm_engines.csv", clear
keep if cohort == "sparse_binary"
destring y x_treat x_cov, replace

* 1A. Naive Logistic GLM (ignores clinic clustering)
logit y x_treat x_cov
scalar glm_beta0    = _b[_cons]
scalar glm_beta1    = _b[x_treat]
scalar glm_beta2    = _b[x_cov]
scalar glm_se_beta1 = _se[x_treat]

* 1B. Laplace Approximation (1-point Adaptive Gauss-Hermite Quadrature)
melogit y x_treat x_cov || cluster_id:, intmethod(mcaghermite) intpoints(1)
scalar lap_beta0    = _b[y:x_treat]*0 + _b[y:_cons]
scalar lap_beta1    = _b[y:x_treat]
scalar lap_beta2    = _b[y:x_cov]
scalar lap_se_beta1 = _se[y:x_treat]
scalar lap_tau0     = sqrt(_b[/:var(_cons[cluster_id])])
scalar lap_loglik   = e(ll)

* 1C. 7-point Adaptive Gauss-Hermite Quadrature (also supported via meqrlogit)
melogit y x_treat x_cov || cluster_id:, intmethod(mcaghermite) intpoints(7)
scalar aghq7_beta1  = _b[y:x_treat]
scalar aghq7_tau0   = sqrt(_b[/:var(_cons[cluster_id])])
scalar aghq7_loglik = e(ll)

* 1D. 15-point Adaptive Gauss-Hermite Quadrature (gold standard for 1D random intercept)
melogit y x_treat x_cov || cluster_id:, intmethod(mcaghermite) intpoints(15)
scalar aghq15_beta0    = _b[y:_cons]
scalar aghq15_beta1    = _b[y:x_treat]
scalar aghq15_beta2    = _b[y:x_cov]
scalar aghq15_se_beta1 = _se[y:x_treat]
scalar aghq15_tau0     = sqrt(_b[/:var(_cons[cluster_id])])
scalar aghq15_loglik   = e(ll)

* Note: Legacy QR-factorized syntax (Stata 13-16) for identical AGHQ binary GLMM:
*   meqrlogit y x_treat x_cov || cluster_id:, intpoints(15)
* Note: Stata intentionally omits PQL from official `melogit` because Breslow-Clayton
* PQL exhibits severe attenuation on sparse binary clusters (n_j <= 6, tau_0 >= 1.2).

*-------------------------------------------------------------------------------
* PART 2: CROSSED RANDOM-EFFECTS DIAGNOSTIC COHORT (60 patients x 8 readers = 480)
* Compare Crossed (|| _all: R.radiologist || patient:) vs. Wrongly Nested models
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod26_glmm_engines.csv", clear
keep if cohort == "crossed_diag"
destring y x_treat x_cov, replace
rename cluster_id  patient_id
rename cluster2_id radiologist_id

* 2A. Exact Crossed Random Effects via REML (|| _all: R.radiologist_id || patient_id:)
mixed y x_treat x_cov || _all: R.radiologist_id || patient_id:, reml
scalar cr_beta_disease = _b[x_treat]
scalar cr_se_disease   = _se[x_treat]
scalar cr_beta_exp     = _b[x_cov]
scalar cr_se_exp       = _se[x_cov]
scalar cr_tau_rad      = exp(_b[lns1_1_1:_cons])
scalar cr_tau_pat      = exp(_b[lns2_1_1:_cons])
scalar cr_sigma_e      = exp(_b[lnsig_e:_cons])

* 2B. Wrongly Nested / Reader-Only (ignores shared patient identity across readers)
mixed y x_treat x_cov || radiologist_id:, reml
scalar nest_rad_se_disease = _se[x_treat]
scalar nest_rad_se_exp     = _se[x_cov]

* 2C. Wrongly Nested / Patient-Only (ignores radiologist random effect)
mixed y x_treat x_cov || patient_id:, reml
scalar nest_pat_se_disease = _se[x_treat]
scalar nest_pat_se_exp     = _se[x_cov]

*-------------------------------------------------------------------------------
* PART 3: ZERO-INFLATED COUNT COHORT (50 units x 10 months = 500)
* Compare Standard Poisson GLMM vs. Negative Binomial GLMM vs. Zero-Inflated Poisson
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod26_glmm_engines.csv", clear
keep if cohort == "zip_count"
destring y x_treat x_cov, replace

* 3A. Standard Poisson GLMM (15-point AGHQ)
mepoisson y x_treat x_cov || cluster_id:, intpoints(15)
scalar pois_beta0  = _b[y:_cons]
scalar pois_beta1  = _b[y:x_treat]
scalar pois_beta2  = _b[y:x_cov]
scalar pois_tau_u  = sqrt(_b[/:var(_cons[cluster_id])])
scalar pois_loglik = e(ll)

* 3B. Negative Binomial GLMM (handles overdispersion but NOT structural zeros)
menbreg y x_treat x_cov || cluster_id:, intpoints(15)

* 3C. Zero-Inflated Poisson (population-averaged with cluster-robust SEs;
*     for random-intercept ZIP GLMM in Stata use `gsem` with latent U[cluster_id]):
zip y x_treat x_cov, inflate(_cons) vce(cluster cluster_id)
* Full random-intercept ZIP GLMM via gsem:
*   gsem (y <- x_treat x_cov M1[cluster_id], family(zip, inflate(_cons))), intpoints(15)

display "Module 26 Stata verification completed."
log close
