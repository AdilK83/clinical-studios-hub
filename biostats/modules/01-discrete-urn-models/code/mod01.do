* ==============================================================================
* Module 01: Discrete & Urn Probability Models (Stata 17/18 Verification Script)
* Reads:  ../../shared/dgp/mod01_discrete_trials.csv
* Writes: outputs/out_stata.json
*         outputs/stata_figs/mod01_binom_vs_bb.svg
*         outputs/stata_figs/mod01_poisson_clabsi.svg
* ==============================================================================
version 17.0
clear all
set more off

* Run from modules/01-discrete-urn-models/
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod01_discrete_trials.csv", clear
count
scalar M = r(N)

* --- Design Parameters ---
scalar n_bin    = 20
scalar p_bin    = 0.35
scalar p_geom   = 0.30
scalar N_hyp    = 50
scalar K_hyp    = 12
scalar k_draw   = 10
scalar lam_pois = 2.4
scalar alpha_bb = 3.5
scalar beta_bb  = 6.5
scalar z975     = invnormal(0.975)

* --- 1. Bernoulli (first patient seroconversion) ---
quietly summarize bernoulli_first
scalar bern_emp_mean  = r(mean)
scalar bern_emp_var   = r(Var)
scalar bern_theo_mean = p_bin
scalar bern_theo_var  = p_bin * (1 - p_bin)

* --- 2. Binomial (seroconversion, n=20, p=0.35) ---
quietly summarize binom_seroconv
scalar binom_emp_mean   = r(mean)
scalar binom_emp_var    = r(Var)
scalar binom_theo_mean  = n_bin * p_bin
scalar binom_theo_var   = n_bin * p_bin * (1 - p_bin)
scalar binom_disp_ratio = binom_emp_var / binom_theo_var
scalar binom_p_ge_10_theo = binomialtail(n_bin, 10, p_bin)

quietly summarize binom_seroconv if binom_seroconv >= 10
scalar binom_p_ge_10_emp = r(N) / M

gen double p_hat_bin = binom_seroconv / n_bin
gen double se_bin    = sqrt(p_hat_bin * (1 - p_hat_bin) / n_bin)
gen byte   cov_bin   = (p_hat_bin - z975 * se_bin <= p_bin) & (p_hat_bin + z975 * se_bin >= p_bin)
quietly summarize cov_bin
scalar binom_wald_cov_95 = r(mean)

* Exact two-sided binomial test across pooled trials (M * n_bin = 10,000)
quietly summarize binom_seroconv
local total_k = r(sum)
local total_n = M * n_bin
bitesti `total_n' `total_k' 0.35
scalar binom_exact_test_pval = r(p)

* --- 3. Geometric (1-indexed ICU days until first negative blood culture) ---
quietly summarize geom_icu_days
scalar geom_emp_mean  = r(mean)
scalar geom_emp_var   = r(Var)
scalar geom_theo_mean = 1 / p_geom
scalar geom_theo_var  = (1 - p_geom) / (p_geom^2)
scalar geom_p_gt_5_theo = (1 - p_geom)^5
quietly count if geom_icu_days > 5
scalar geom_p_gt_5_emp = r(N) / M
scalar geom_mle_p      = 1 / geom_emp_mean

* --- 4. Hypergeometric (k=10 from N=50 with K=12 defective) ---
quietly summarize hypergeom_defective
scalar hyper_emp_mean = r(mean)
scalar hyper_emp_var  = r(Var)
scalar p_hyp          = K_hyp / N_hyp
scalar hyper_fpc      = (N_hyp - k_draw) / (N_hyp - 1)
scalar hyper_theo_mean = k_draw * p_hyp
scalar hyper_naive_binom_var = k_draw * p_hyp * (1 - p_hyp)
scalar hyper_theo_var  = hyper_naive_binom_var * hyper_fpc
scalar hyper_p_ge_5_theo = 1 - hypergeometric(N_hyp, K_hyp, k_draw, 4)
scalar hyper_p_ge_5_binom_approx = binomialtail(k_draw, 5, p_hyp)
quietly count if hypergeom_defective >= 5
scalar hyper_p_ge_5_emp = r(N) / M

* --- 5. Poisson (daily CLABSI arrivals, lambda=2.4) ---
quietly summarize poisson_clabsi
scalar pois_emp_mean   = r(mean)
scalar pois_emp_var    = r(Var)
scalar pois_theo_mean  = lam_pois
scalar pois_theo_var   = lam_pois
scalar pois_disp_index = pois_emp_var / pois_emp_mean
scalar pois_p_ge_6_theo = poissontail(lam_pois, 6)
quietly count if poisson_clabsi >= 6
scalar pois_p_ge_6_emp = r(N) / M
scalar pois_rate_se    = sqrt(pois_emp_mean / M)

* Intercept-only Poisson GLM verification
poisson poisson_clabsi, irr

* --- 6. Beta-Binomial (hospital heterogeneity: alpha=3.5, beta=6.5, n=20) ---
quietly summarize bb_seroconv
scalar bb_emp_mean = r(mean)
scalar bb_emp_var  = r(Var)
scalar bb_theo_mean = n_bin * alpha_bb / (alpha_bb + beta_bb)
scalar bb_theo_icc  = 1 / (alpha_bb + beta_bb + 1)
scalar bb_theo_vif  = 1 + (n_bin - 1) * bb_theo_icc
scalar bb_theo_var  = binom_theo_var * bb_theo_vif
scalar bb_emp_vif   = bb_emp_var / binom_theo_var

* Exact Beta-Binomial upper tail P(Y >= 12)
scalar bb_p_ge_12_theo = 0
forvalues k = 12/20 {
    scalar bb_p_ge_12_theo = bb_p_ge_12_theo + ///
        exp(lnfactorial(n_bin) - lnfactorial(`k') - lnfactorial(n_bin - `k') + ///
            lngamma(`k' + alpha_bb) + lngamma(n_bin - `k' + beta_bb) - lngamma(n_bin + alpha_bb + beta_bb) - ///
            (lngamma(alpha_bb) + lngamma(beta_bb) - lngamma(alpha_bb + beta_bb)))
}
scalar bb_p_ge_12_binom_naive = binomialtail(n_bin, 12, p_bin)
quietly count if bb_seroconv >= 12
scalar bb_p_ge_12_emp = r(N) / M

gen double p_hat_bb = bb_seroconv / n_bin
gen double se_bb    = sqrt(p_hat_bb * (1 - p_hat_bb) / n_bin)
gen byte   cov_bb   = (p_hat_bb - z975 * se_bb <= p_bin) & (p_hat_bb + z975 * se_bb >= p_bin)
quietly summarize cov_bb
scalar bb_naive_wald_cov_95 = r(mean)

scalar p_pool_bb = bb_emp_mean / n_bin
gen double pearson_term = ((bb_seroconv - n_bin * p_pool_bb)^2) / (n_bin * p_pool_bb * (1 - p_pool_bb))
quietly summarize pearson_term
scalar bb_pearson_disp_phi = r(sum) / (M - 1)

* --- Export Okabe-Ito White-Background SVG Figures ---
twoway (histogram binom_seroconv, discrete fraction fcolor("0 114 178%50") lcolor("0 114 178")) ///
       (histogram bb_seroconv, discrete fraction fcolor("213 94 0%45") lcolor("213 94 0")), ///
       graphregion(color(white)) plotregion(color(white)) ///
       title("Binomial vs. Beta-Binomial Seroconversion (n = 20, mean = 7.0)") ///
       xtitle("Seroconversions per 20-patient hospital cohort") ytitle("Empirical Probability") ///
       legend(order(1 "Binomial (p = 0.35)" 2 "Beta-Binomial (a = 3.5, b = 6.5)") region(lcolor(none)))
graph export "outputs/stata_figs/mod01_binom_vs_bb.svg", replace

twoway (histogram poisson_clabsi, discrete fraction fcolor("0 158 115%55") lcolor("0 158 115")), ///
       graphregion(color(white)) plotregion(color(white)) ///
       title("Daily ICU CLABSI Arrivals (Poisson, lambda = 2.4)") ///
       xtitle("Daily CLABSI Count") ytitle("Empirical Probability")
graph export "outputs/stata_figs/mod01_poisson_clabsi.svg", replace

* --- Write Parity JSON ---
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "n_cohorts": "' %9.0f (M) "," _n
file write fh `"  "bern_emp_mean": "' %12.6f (bern_emp_mean) "," _n
file write fh `"  "bern_emp_var": "' %12.6f (bern_emp_var) "," _n
file write fh `"  "bern_theo_mean": "' %12.6f (bern_theo_mean) "," _n
file write fh `"  "bern_theo_var": "' %12.6f (bern_theo_var) "," _n
file write fh `"  "binom_emp_mean": "' %12.6f (binom_emp_mean) "," _n
file write fh `"  "binom_emp_var": "' %12.6f (binom_emp_var) "," _n
file write fh `"  "binom_theo_mean": "' %12.6f (binom_theo_mean) "," _n
file write fh `"  "binom_theo_var": "' %12.6f (binom_theo_var) "," _n
file write fh `"  "binom_disp_ratio": "' %12.6f (binom_disp_ratio) "," _n
file write fh `"  "binom_p_ge_10_theo": "' %12.6f (binom_p_ge_10_theo) "," _n
file write fh `"  "binom_p_ge_10_emp": "' %12.6f (binom_p_ge_10_emp) "," _n
file write fh `"  "binom_wald_cov_95": "' %12.6f (binom_wald_cov_95) "," _n
file write fh `"  "binom_exact_test_pval": "' %12.6f (binom_exact_test_pval) "," _n
file write fh `"  "geom_emp_mean": "' %12.6f (geom_emp_mean) "," _n
file write fh `"  "geom_emp_var": "' %12.6f (geom_emp_var) "," _n
file write fh `"  "geom_theo_mean": "' %12.6f (geom_theo_mean) "," _n
file write fh `"  "geom_theo_var": "' %12.6f (geom_theo_var) "," _n
file write fh `"  "geom_p_gt_5_theo": "' %12.6f (geom_p_gt_5_theo) "," _n
file write fh `"  "geom_p_gt_5_emp": "' %12.6f (geom_p_gt_5_emp) "," _n
file write fh `"  "geom_mle_p": "' %12.6f (geom_mle_p) "," _n
file write fh `"  "hyper_emp_mean": "' %12.6f (hyper_emp_mean) "," _n
file write fh `"  "hyper_emp_var": "' %12.6f (hyper_emp_var) "," _n
file write fh `"  "hyper_theo_mean": "' %12.6f (hyper_theo_mean) "," _n
file write fh `"  "hyper_theo_var": "' %12.6f (hyper_theo_var) "," _n
file write fh `"  "hyper_fpc": "' %12.6f (hyper_fpc) "," _n
file write fh `"  "hyper_naive_binom_var": "' %12.6f (hyper_naive_binom_var) "," _n
file write fh `"  "hyper_p_ge_5_theo": "' %12.6f (hyper_p_ge_5_theo) "," _n
file write fh `"  "hyper_p_ge_5_binom_approx": "' %12.6f (hyper_p_ge_5_binom_approx) "," _n
file write fh `"  "hyper_p_ge_5_emp": "' %12.6f (hyper_p_ge_5_emp) "," _n
file write fh `"  "pois_emp_mean": "' %12.6f (pois_emp_mean) "," _n
file write fh `"  "pois_emp_var": "' %12.6f (pois_emp_var) "," _n
file write fh `"  "pois_theo_mean": "' %12.6f (pois_theo_mean) "," _n
file write fh `"  "pois_theo_var": "' %12.6f (pois_theo_var) "," _n
file write fh `"  "pois_disp_index": "' %12.6f (pois_disp_index) "," _n
file write fh `"  "pois_p_ge_6_theo": "' %12.6f (pois_p_ge_6_theo) "," _n
file write fh `"  "pois_p_ge_6_emp": "' %12.6f (pois_p_ge_6_emp) "," _n
file write fh `"  "pois_rate_se": "' %12.6f (pois_rate_se) "," _n
file write fh `"  "bb_emp_mean": "' %12.6f (bb_emp_mean) "," _n
file write fh `"  "bb_emp_var": "' %12.6f (bb_emp_var) "," _n
file write fh `"  "bb_theo_mean": "' %12.6f (bb_theo_mean) "," _n
file write fh `"  "bb_theo_var": "' %12.6f (bb_theo_var) "," _n
file write fh `"  "bb_theo_icc": "' %12.6f (bb_theo_icc) "," _n
file write fh `"  "bb_theo_vif": "' %12.6f (bb_theo_vif) "," _n
file write fh `"  "bb_emp_vif": "' %12.6f (bb_emp_vif) "," _n
file write fh `"  "bb_p_ge_12_theo": "' %12.6f (bb_p_ge_12_theo) "," _n
file write fh `"  "bb_p_ge_12_binom_naive": "' %12.6f (bb_p_ge_12_binom_naive) "," _n
file write fh `"  "bb_p_ge_12_emp": "' %12.6f (bb_p_ge_12_emp) "," _n
file write fh `"  "bb_naive_wald_cov_95": "' %12.6f (bb_naive_wald_cov_95) "," _n
file write fh `"  "bb_pearson_disp_phi": "' %12.6f (bb_pearson_disp_phi) _n
file write fh "}" _n
file close fh

log close
