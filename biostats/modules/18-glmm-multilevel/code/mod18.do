* ==============================================================================
* Module 18: Generalized Linear Mixed Models (GLMMs) & Multilevel Variance
* Stata 17/18 Verification Script using `mixed`, `melogit`, and `xtgee`
* Reads frozen DGP CSV: ../../shared/dgp/mod18_glmm.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
* ==============================================================================

version 17.0
clear all
set more off

capture mkdir outputs
capture mkdir outputs/stata_figs
capture log close _all
log using "outputs/stata_log.txt", text replace

import delimited using "../../shared/dgp/mod18_glmm.csv", clear

* ------------------------------------------------------------------------------
* 1. Continuous Linear Mixed Models (REML & ML) via `mixed`
* ------------------------------------------------------------------------------
* 1a. Null Random-Intercept LMM (REML) -> ICC & Design Effect
mixed y_cont || hospital_id:, reml
estat icc
scalar lmm_null_intercept = _b[_cons]
scalar lmm_null_tau0      = exp(_b[lns1_1_1:_cons])
scalar lmm_null_sigma     = exp(_b[lnsig_e:_cons])
scalar lmm_null_icc       = (lmm_null_tau0^2) / (lmm_null_tau0^2 + lmm_null_sigma^2)
scalar lmm_null_deff      = 1 + (30 - 1) * lmm_null_icc

* 1b. Null Random-Intercept LMM (ML) -> Demonstrates downward ML variance bias
mixed y_cont || hospital_id:, mle
scalar lmm_null_tau0_ml   = exp(_b[lns1_1_1:_cons])

* 1c. Random-Intercept-Only LMM (REML & ML)
mixed y_cont treat x_acuity || hospital_id:, reml
scalar lmm_ri_beta_treat  = _b[treat]
scalar lmm_ri_se_treat    = _se[treat]
scalar lmm_ri_t_treat     = lmm_ri_beta_treat / lmm_ri_se_treat
scalar lmm_ri_tau0        = exp(_b[lns1_1_1:_cons])
scalar lmm_ri_sigma       = exp(_b[lnsig_e:_cons])
scalar lmm_ri_icc         = (lmm_ri_tau0^2) / (lmm_ri_tau0^2 + lmm_ri_sigma^2)
scalar lmm_ri_deff        = 1 + (30 - 1) * lmm_ri_icc
scalar lmm_ri_reml_ll     = e(ll)

mixed y_cont treat x_acuity || hospital_id:, mle
scalar ll_ml_ri = e(ll)

* 1d. Maximal Random-Intercept + Random-Slope LMM (REML & ML)
mixed y_cont treat x_acuity || hospital_id: treat, cov(unstructured) reml
scalar lmm_rs_beta_treat  = _b[treat]
scalar lmm_rs_se_treat    = _se[treat]
scalar lmm_rs_t_treat     = lmm_rs_beta_treat / lmm_rs_se_treat
scalar lmm_rs_tau1        = exp(_b[lns1_1_1:_cons])
scalar lmm_rs_tau0        = exp(_b[lns1_1_2:_cons])
scalar lmm_rs_rho01       = tanh(_b[atr1_1_1_2:_cons])
scalar lmm_rs_sigma       = exp(_b[lnsig_e:_cons])
scalar lmm_rs_reml_ll     = e(ll)

mixed y_cont treat x_acuity || hospital_id: treat, cov(unstructured) mle
scalar ll_ml_rs     = e(ll)
scalar lmm_lrt_stat = 2 * (ll_ml_rs - ll_ml_ri)

* 1e. Mundlak Within-Between Contextual Decomposition
mixed y_cont treat x_within x_hosp_mean || hospital_id: treat, cov(unstructured) reml
scalar ctx_beta_within    = _b[x_within]
scalar ctx_se_within      = _se[x_within]
scalar ctx_beta_between   = _b[x_hosp_mean]
scalar ctx_se_between     = _se[x_hosp_mean]
scalar ctx_diff_contextual = ctx_beta_between - ctx_beta_within

* ------------------------------------------------------------------------------
* 2. Binary Logistic GLMM (`melogit`) vs. Population-Averaged GEE (`xtgee`)
* ------------------------------------------------------------------------------
* 2a. Exact Adaptive Gauss-Hermite Quadrature (intpoints(15))
melogit y_bin treat x_acuity || hospital_id:, intmethod(mvaghermite) intpoints(15)
scalar glmm_beta_treat    = _b[treat]
scalar glmm_se_treat      = _se[treat]
scalar glmm_or_treat      = exp(glmm_beta_treat)
scalar glmm_beta_x        = _b[x_acuity]
scalar glmm_tau0          = sqrt(_b[/:var(_cons[hospital_id])])
scalar glmm_icc_latent    = (glmm_tau0^2) / (glmm_tau0^2 + (_pi^2)/3)
scalar glmm_deff_latent   = 1 + (30 - 1) * glmm_icc_latent

* 2b. Quadrature Sensitivity: Laplace (intmethod(laplace)), 7 pts, 25 pts
melogit y_bin treat x_acuity || hospital_id:, intmethod(laplace)
scalar glmm_laplace_beta_treat = _b[treat]
scalar glmm_laplace_tau0       = sqrt(_b[/:var(_cons[hospital_id])])

melogit y_bin treat x_acuity || hospital_id:, intmethod(mvaghermite) intpoints(7)
scalar glmm_aghq7_beta_treat   = _b[treat]
scalar glmm_aghq7_tau0         = sqrt(_b[/:var(_cons[hospital_id])])

melogit y_bin treat x_acuity || hospital_id:, intmethod(mvaghermite) intpoints(25)
scalar glmm_aghq25_beta_treat  = _b[treat]
scalar glmm_aghq25_tau0        = sqrt(_b[/:var(_cons[hospital_id])])

* 2c. Population-Averaged Logistic GEE (Exchangeable, Liang-Zeger Sandwich SE)
xtset hospital_id
xtgee y_bin treat x_acuity, family(binomial) link(logit) corr(exchangeable) vce(robust)
scalar gee_beta_treat = _b[treat]
scalar gee_se_treat   = _se[treat]
scalar gee_or_treat   = exp(gee_beta_treat)

* 2d. Naive Patient-Level Logistic Regression (Break It)
logit y_bin treat x_acuity
scalar naive_glm_beta_treat = _b[treat]
scalar naive_glm_se_treat   = _se[treat]
scalar naive_glm_or_treat   = exp(naive_glm_beta_treat)

* 2e. Zeger-Liang-Albert (1988) Attenuation Verification
scalar zla_c            = 16 * sqrt(3) / (15 * _pi)
scalar zla_atten_factor = sqrt(1 + (zla_c * glmm_tau0)^2)
scalar zla_pred_beta_m  = glmm_beta_treat / zla_atten_factor
scalar zla_pred_or_m    = exp(zla_pred_beta_m)
scalar zla_abs_err_beta = abs(zla_pred_beta_m - gee_beta_treat)

* ------------------------------------------------------------------------------
* 3. Balanced Longitudinal Repeat-Measures Subset (200 patients x 5 visits)
* ------------------------------------------------------------------------------
preserve
keep if in_long_sub == 1
reshape long y_v, i(patient_id) j(visit)
gen time = visit - 1
gen treat_time = treat * time
xtset patient_id time

xtgee y_v treat time treat_time x_acuity, family(gaussian) link(identity) corr(independent) vce(robust)
scalar long_ind_beta_tt = _b[treat_time]
scalar long_ind_se_tt   = _se[treat_time]

xtgee y_v treat time treat_time x_acuity, family(gaussian) link(identity) corr(exchangeable) vce(robust)
scalar long_exch_beta_tt = _b[treat_time]
scalar long_exch_se_tt   = _se[treat_time]

xtgee y_v treat time treat_time x_acuity, family(gaussian) link(identity) corr(ar 1) vce(robust)
scalar long_ar1_beta_tt = _b[treat_time]
scalar long_ar1_se_tt   = _se[treat_time]
restore

* ------------------------------------------------------------------------------
* 4. Diagnostic SVG Export (Hospital BLUP Shrinkage Caterpillar Plot)
* ------------------------------------------------------------------------------
mixed y_cont || hospital_id:, reml
predict u0_blup, reffects
predict u0_se, reses
preserve
collapse (first) u0_blup u0_se, by(hospital_id)
sort u0_blup
gen rank = _n
gen u0_lo = u0_blup - 1.96 * u0_se
gen u0_hi = u0_blup + 1.96 * u0_se
twoway (rcap u0_lo u0_hi rank, lcolor("0 114 178")) ///
       (scatter u0_blup rank, mcolor("213 94 0") msize(small)), ///
       yline(0, lpattern(dash) lcolor(gs8)) ///
       xtitle("Hospital Rank (Ordered by BLUP Intercept)") ///
       ytitle("Predicted Random Intercept u0_j (95% CI)") ///
       title("Hospital-Level Random Intercepts (BLUP Caterpillar)") ///
       legend(off) graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod18_blup_caterpillar.svg", replace
restore

* ------------------------------------------------------------------------------
* 5. Export JSON Metrics for check_parity.py
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "lmm_null_icc": "'       %9.6f (lmm_null_icc) "," _n
file write fh `"  "lmm_null_deff": "'      %9.6f (lmm_null_deff) "," _n
file write fh `"  "lmm_ri_beta_treat": "'  %9.6f (lmm_ri_beta_treat) "," _n
file write fh `"  "lmm_ri_se_treat": "'    %9.6f (lmm_ri_se_treat) "," _n
file write fh `"  "lmm_rs_beta_treat": "'  %9.6f (lmm_rs_beta_treat) "," _n
file write fh `"  "lmm_rs_se_treat": "'    %9.6f (lmm_rs_se_treat) "," _n
file write fh `"  "lmm_rs_tau0": "'        %9.6f (lmm_rs_tau0) "," _n
file write fh `"  "lmm_rs_tau1": "'        %9.6f (lmm_rs_tau1) "," _n
file write fh `"  "lmm_rs_rho01": "'       %9.6f (lmm_rs_rho01) "," _n
file write fh `"  "lmm_lrt_stat": "'       %9.6f (lmm_lrt_stat) "," _n
file write fh `"  "ctx_beta_within": "'    %9.6f (ctx_beta_within) "," _n
file write fh `"  "ctx_beta_between": "'   %9.6f (ctx_beta_between) "," _n
file write fh `"  "glmm_beta_treat": "'    %9.6f (glmm_beta_treat) "," _n
file write fh `"  "glmm_or_treat": "'      %9.6f (glmm_or_treat) "," _n
file write fh `"  "glmm_tau0": "'          %9.6f (glmm_tau0) "," _n
file write fh `"  "gee_beta_treat": "'     %9.6f (gee_beta_treat) "," _n
file write fh `"  "gee_or_treat": "'       %9.6f (gee_or_treat) "," _n
file write fh `"  "zla_pred_beta_m": "'    %9.6f (zla_pred_beta_m) "," _n
file write fh `"  "zla_pred_or_m": "'      %9.6f (zla_pred_or_m) "," _n
file write fh `"  "long_exch_beta_tt": "'  %9.6f (long_exch_beta_tt) "," _n
file write fh `"  "long_ar1_beta_tt": "'   %9.6f (long_ar1_beta_tt) _n
file write fh "}" _n
file close fh

log close
