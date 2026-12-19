* ==============================================================================
* Module 44 Stata 17/18 Verification Script
* Sampling Theory, Survey Weights, Cluster RCTs & Stepped-Wedge Mechanics
* Reads frozen CSVs from ../../shared/dgp/ and writes outputs/out_stata.json
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* PART 1: Complex Multi-Stage Health Survey (n = 1200, 4 strata, 24 PSUs)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod44_sampling_cluster.csv", clear

* Unweighted mean
quietly mean sbp
scalar surv_unw_mean = _b[sbp]
scalar surv_unw_se   = _se[sbp]

* Frequency weights (treats sum(pw) as independent sample size)
quietly regress sbp [fweight=pw]
scalar surv_w_mean = _b[_cons]
scalar surv_fw_se  = _se[_cons]

* Analytic / precision weights (WLS — matches R lm(..., weights = pw))
quietly regress sbp [aweight=pw]
scalar surv_aw_se  = _se[_cons]

* Probability weights + Taylor linearization with strata and PSU
svyset psu [pweight=pw], strata(stratum)
svy: mean sbp
scalar surv_pw_taylor_se = _se[sbp]
estat effects

* Stratified Delete-1 PSU Jackknife
svy jackknife: mean sbp
scalar surv_pw_jk_se = _se[sbp]

* Unstratified PSU-clustered Taylor SE (to quantify stratification gain < 1)
svyset psu [pweight=pw]
quietly svy: mean sbp
scalar surv_pw_unstrat_se = _se[sbp]

* Restore full stratified PSU design for regression and domain analysis
svyset psu [pweight=pw], strata(stratum)

* Weighted regression: sbp ~ age_z
quietly regress sbp age_z
scalar reg_unw_slope = _b[age_z]
scalar reg_unw_se    = _se[age_z]

quietly regress sbp age_z [fweight=pw]
scalar reg_w_slope = _b[age_z]
scalar reg_fw_se   = _se[age_z]

quietly regress sbp age_z [aweight=pw]
scalar reg_aw_se   = _se[age_z]

svy: regress sbp age_z
scalar reg_pw_taylor_se = _se[age_z]

svy jackknife: regress sbp age_z
scalar reg_pw_jk_se = _se[age_z]

* Subpopulation (domain) estimation — never drop non-domain rows before svy
svy, subpop(diabetic): mean sbp
scalar dom_diab_mean       = _b[sbp]
scalar dom_diab_se_correct = _se[sbp]

* ------------------------------------------------------------------------------
* PART 2: Cluster-Randomized Hospital Trial (K = 24, n = 1100, ICC = 0.08)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod44_cluster_rct.csv", clear

* Naive patient-level OLS (broken Type I error)
regress y_score trt
scalar crct_naive_est = _b[trt]
scalar crct_naive_se  = _se[trt]
scalar crct_naive_p   = 2 * ttail(e(df_r), abs(_b[trt] / _se[trt]))

* Linear Mixed Model with REML and Satterthwaite small-cluster df correction
mixed y_score trt || hospital_id:, reml dfmethod(satterthwaite)
scalar crct_lmm_est = _b[trt]
scalar crct_lmm_se  = _se[trt]
estat icc

* Cluster-level summary t-test (robust even at small K)
preserve
collapse (mean) y_bar=y_score (first) trt, by(hospital_id)
ttest y_bar, by(trt)
scalar crct_csum_est = r(mu_2) - r(mu_1)
scalar crct_csum_se  = r(se)
scalar crct_csum_p   = r(p)
restore

* ------------------------------------------------------------------------------
* PART 3: Stepped-Wedge Cluster RCT (18 wards, 6 periods, n = 1080)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod44_stepped_wedge.csv", clear

* Naive before-after analysis (severely biased by secular calendar trend)
regress sepsis_score intervention
scalar sw_naive_est = _b[intervention]
scalar sw_naive_se  = _se[intervention]
scalar sw_naive_t   = _b[intervention] / _se[intervention]
scalar sw_naive_p   = 2 * ttail(e(df_r), abs(sw_naive_t))

* Hussey-Hughes time-adjusted mixed model
mixed sepsis_score intervention i.period || ward_id:, reml dfmethod(satterthwaite)
scalar sw_hh_est = _b[intervention]
scalar sw_hh_se  = _se[intervention]

* Hooper-Girling nested-exchangeable check (ward + ward:period random effects)
egen ward_period = group(ward_id period)
mixed sepsis_score intervention i.period || ward_id: || ward_period:, reml
scalar sw_hg_est = _b[intervention]
scalar sw_hg_se  = _se[intervention]

* ------------------------------------------------------------------------------
* Write JSON parity summary
* ------------------------------------------------------------------------------
file open jf using "outputs/out_stata.json", write replace
file write jf "{" _n
file write jf `"  "surv_unw_mean": "'      %12.6f (surv_unw_mean)      "," _n
file write jf `"  "surv_unw_se": "'        %12.6f (surv_unw_se)        "," _n
file write jf `"  "surv_w_mean": "'        %12.6f (surv_w_mean)        "," _n
file write jf `"  "surv_fw_se": "'         %12.6f (surv_fw_se)         "," _n
file write jf `"  "surv_aw_se": "'         %12.6f (surv_aw_se)         "," _n
file write jf `"  "surv_pw_taylor_se": "'  %12.6f (surv_pw_taylor_se)  "," _n
file write jf `"  "surv_pw_jk_se": "'      %12.6f (surv_pw_jk_se)      "," _n
file write jf `"  "reg_w_slope": "'        %12.6f (reg_w_slope)        "," _n
file write jf `"  "reg_fw_se": "'          %12.6f (reg_fw_se)          "," _n
file write jf `"  "reg_aw_se": "'          %12.6f (reg_aw_se)          "," _n
file write jf `"  "reg_pw_taylor_se": "'   %12.6f (reg_pw_taylor_se)   "," _n
file write jf `"  "dom_diab_mean": "'      %12.6f (dom_diab_mean)      "," _n
file write jf `"  "dom_diab_se_correct": "' %12.6f (dom_diab_se_correct) "," _n
file write jf `"  "crct_naive_est": "'     %12.6f (crct_naive_est)     "," _n
file write jf `"  "crct_naive_se": "'      %12.6f (crct_naive_se)      "," _n
file write jf `"  "crct_csum_est": "'      %12.6f (crct_csum_est)      "," _n
file write jf `"  "crct_csum_se": "'       %12.6f (crct_csum_se)       "," _n
file write jf `"  "crct_lmm_est": "'       %12.6f (crct_lmm_est)       "," _n
file write jf `"  "crct_lmm_se": "'        %12.6f (crct_lmm_se)        "," _n
file write jf `"  "sw_naive_est": "'       %12.6f (sw_naive_est)       "," _n
file write jf `"  "sw_naive_se": "'        %12.6f (sw_naive_se)        "," _n
file write jf `"  "sw_hh_est": "'          %12.6f (sw_hh_est)          "," _n
file write jf `"  "sw_hh_se": "'           %12.6f (sw_hh_se)           "," _n
file write jf `"  "sw_hg_est": "'          %12.6f (sw_hg_est)          "," _n
file write jf `"  "sw_hg_se": "'           %12.6f (sw_hg_se)           _n
file write jf "}" _n
file close jf

log close
exit, clear
