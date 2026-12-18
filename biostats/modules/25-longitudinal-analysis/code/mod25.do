* ==============================================================================
* Module 25: Longitudinal Data Analysis & Repeated Measures
* Standalone Stata 17/18 Verification Script
* Reads:  ../../shared/dgp/mod25_longitudinal.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
* ==============================================================================

version 17.0
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"

capture log close
log using "outputs/stata_log.txt", text replace

* 1. Load Long Dataset & Audit Wide vs. Long Reshape
import delimited using "../../shared/dgp/mod25_longitudinal.csv", clear varnames(1)
count
local n_obs_total = r(N)

* Audit missingness by visit and arm
tab visit treat if !missing(y_obs)
tab treat completer if visit == 5, row

* Demonstrate Long -> Wide -> Long reshape round-trip
preserve
keep patient_id treat visit y_obs
reshape wide y_obs, i(patient_id treat) j(visit)
describe
* Empirical lag correlations across uneven visit spacing (0, 1, 2, 4, 8, 12 weeks)
pwcorr y_obs0 y_obs1 y_obs2 y_obs3 y_obs4 y_obs5
reshape long y_obs, i(patient_id treat) j(visit)
restore

* 2. Marginal GLS / MMRM Covariance Comparison (Maximum Likelihood)
*    Mean model: y_obs ~ i.visit##i.treat
preserve
keep if !missing(y_obs)
count
local n_obs_valid = r(N)

* 2A. Independent
mixed y_obs i.visit##i.treat, mle
estimates store m_ind
local ind_ll = e(ll)
lincom 1.treat + 5.visit#1.treat
local ind_diff12 = r(estimate)
local ind_se12   = r(se)

* 2B. Compound Symmetry (Exchangeable)
mixed y_obs i.visit##i.treat || patient_id:, noconstant ///
    residuals(exchangeable, t(visit)) mle
estimates store m_cs
local cs_ll = e(ll)
lincom 1.treat + 5.visit#1.treat
local cs_diff12 = r(estimate)
local cs_se12   = r(se)

* 2C. Discrete-Index AR(1) (treats 0, 1, 2, 4, 8, 12 as equally spaced)
mixed y_obs i.visit##i.treat || patient_id:, noconstant ///
    residuals(ar 1, t(visit)) mle
estimates store m_ar1
local ar1_ll = e(ll)
lincom 1.treat + 5.visit#1.treat
local ar1_diff12 = r(estimate)
local ar1_se12   = r(se)

* 2D. Continuous-Time Exponential (actual weeks 0, 1, 2, 4, 8, 12)
mixed y_obs i.visit##i.treat || patient_id:, noconstant ///
    residuals(exponential, t(week)) mle
estimates store m_spexp
local spexp_ll = e(ll)
lincom 1.treat + 5.visit#1.treat
local spexp_diff12 = r(estimate)
local spexp_se12   = r(se)

* 2E. Toeplitz (5 banded lag correlations)
mixed y_obs i.visit##i.treat || patient_id:, noconstant ///
    residuals(toeplitz 5, t(visit)) mle
estimates store m_toep
local toep_ll = e(ll)
lincom 1.treat + 5.visit#1.treat
local toep_diff12 = r(estimate)
local toep_se12   = r(se)

* 2F. Unstructured (UN, 21 covariance parameters)
mixed y_obs i.visit##i.treat || patient_id:, noconstant ///
    residuals(unstructured, t(visit)) mle
estimates store m_un
local un_ll = e(ll)
lincom 1.treat + 5.visit#1.treat
local un_diff12 = r(estimate)
local un_se12   = r(se)

estimates stats m_ind m_cs m_ar1 m_spexp m_toep m_un

* 3. GEE: Naive Model-Based SE vs. Huber-White Sandwich SE
xtset patient_id visit

* 3A. Pooled time-invariant treatment effect: y_obs ~ treat + i.visit
xtgee y_obs i.treat i.visit, family(gaussian) link(identity) corr(independent)
local gee_pool_ind_beta = _b[1.treat]
local gee_pool_ind_se_naive = _se[1.treat]

xtgee y_obs i.treat i.visit, family(gaussian) link(identity) corr(independent) vce(robust)
local gee_pool_ind_se_robust = _se[1.treat]

xtgee y_obs i.treat i.visit, family(gaussian) link(identity) corr(exchangeable) vce(robust)
local gee_pool_exch_beta = _b[1.treat]
local gee_pool_exch_se_robust = _se[1.treat]

xtgee y_obs i.treat i.visit, family(gaussian) link(identity) corr(ar 1) vce(robust)
local gee_pool_ar1_beta = _b[1.treat]
local gee_pool_ar1_se_robust = _se[1.treat]

* 3B. Response-profile GEE: y_obs ~ i.visit##i.treat
xtgee y_obs i.visit##i.treat, family(gaussian) link(identity) corr(independent) vce(robust)
lincom 1.treat + 5.visit#1.treat
local gee_prof_ind_diff12 = r(estimate)
local gee_prof_ind_se_robust = r(se)

xtgee y_obs i.visit##i.treat, family(gaussian) link(identity) corr(ar 1) vce(robust)
lincom 1.treat + 5.visit#1.treat
local gee_prof_ar1_diff12 = r(estimate)
local gee_prof_ar1_se_robust = r(se)
restore

* 4. Missing-Data Week-12 Comparison: Oracle vs. Complete-Case vs. LOCF vs. MMRM
preserve
keep if visit == 5
ttest y_full, by(treat) unequal
local oracle_diff12 = r(mu_2) - r(mu_1)
local oracle_se12   = r(se)

ttest y_obs, by(treat) unequal
local cc_diff12 = r(mu_2) - r(mu_1)
local cc_se12   = r(se)

ttest y_locf, by(treat) unequal
local locf_diff12 = r(mu_2) - r(mu_1)
local locf_se12   = r(se)
restore

* 5. Export Summary Trajectory Plot (Okabe-Ito Palette)
preserve
collapse (mean) mean_full=y_full mean_obs=y_obs mean_locf=y_locf, by(treat week)
twoway ///
    (connected mean_full week if treat==0, lcolor("0 114 178") mcolor("0 114 178") lpattern(dash)) ///
    (connected mean_full week if treat==1, lcolor("213 94 0") mcolor("213 94 0") lpattern(dash)) ///
    (connected mean_locf week if treat==0, lcolor("0 114 178") mcolor("0 114 178") lpattern(solid)) ///
    (connected mean_locf week if treat==1, lcolor("213 94 0") mcolor("213 94 0") lpattern(solid)), ///
    legend(order(1 "Control (True)" 2 "Treated (True)" 3 "Control (LOCF)" 4 "Treated (LOCF)") rows(2)) ///
    xtitle("Week") ytitle("Mean DAS28-CRP Score") ///
    title("True vs. LOCF Longitudinal Trajectories (mod25_longitudinal.csv)") ///
    graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod25_trajectories.svg", replace
restore

* 6. Write Parity JSON (out_stata.json)
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "n_obs_total": `n_obs_total',"' _n
file write fh `"  "n_obs_valid": `n_obs_valid',"' _n
file write fh `"  "ind_ll": "' %12.6f (`ind_ll') "," _n
file write fh `"  "ind_diff12": "' %12.6f (`ind_diff12') "," _n
file write fh `"  "cs_ll": "' %12.6f (`cs_ll') "," _n
file write fh `"  "cs_diff12": "' %12.6f (`cs_diff12') "," _n
file write fh `"  "ar1_ll": "' %12.6f (`ar1_ll') "," _n
file write fh `"  "ar1_diff12": "' %12.6f (`ar1_diff12') "," _n
file write fh `"  "spexp_ll": "' %12.6f (`spexp_ll') "," _n
file write fh `"  "spexp_diff12": "' %12.6f (`spexp_diff12') "," _n
file write fh `"  "toep_ll": "' %12.6f (`toep_ll') "," _n
file write fh `"  "toep_diff12": "' %12.6f (`toep_diff12') "," _n
file write fh `"  "un_ll": "' %12.6f (`un_ll') "," _n
file write fh `"  "un_diff12": "' %12.6f (`un_diff12') "," _n
file write fh `"  "un_se12": "' %12.6f (`un_se12') "," _n
file write fh `"  "gee_pool_ind_beta": "' %12.6f (`gee_pool_ind_beta') "," _n
file write fh `"  "gee_pool_ind_se_naive": "' %12.6f (`gee_pool_ind_se_naive') "," _n
file write fh `"  "gee_pool_ind_se_robust": "' %12.6f (`gee_pool_ind_se_robust') "," _n
file write fh `"  "oracle_diff12": "' %12.6f (`oracle_diff12') "," _n
file write fh `"  "cc_diff12": "' %12.6f (`cc_diff12') "," _n
file write fh `"  "locf_diff12": "' %12.6f (`locf_diff12') _n
file write fh "}" _n
file close fh

log close
