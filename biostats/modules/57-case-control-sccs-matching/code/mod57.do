* ==============================================================================
* Module 57: Case-Control Variants, Self-Controlled Designs & Matching Taxonomy
* Standalone Stata 17/18 verification script
* Run from: modules/57-case-control-sccs-matching/
*   stata-mp -b do code/mod57.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Dynamic Cohort: Cumulative CC, Incidence-Density, Case-Base, NCC, Case-Cohort
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod57_cc_sccs_matching.csv", clear

* Full-cohort RR, IRR, and Cox PH HR
cs event exposure
ir event exposure time_days
stset time_days, failure(event)
stcox exposure

* Cumulative (Traditional) Case-Control OR (overestimates RR at 20.7% incidence)
preserve
keep if event == 1 | cum_ctrl == 1
cc event exposure
restore

* Case-Base (Case-Cohort) OR (directly estimates full-cohort RR)
preserve
expand 2 if event == 1 & in_subcohort == 1, gen(is_base_copy)
gen byte cb_case = (event == 1 & is_base_copy == 0)
keep if cb_case == 1 | in_subcohort == 1
cc cb_case exposure
restore

* Case-Cohort Weighted Cox (Barlow inverse-sampling weighting)
preserve
keep if event == 1 | in_subcohort == 1
gen double enter_t = cond(in_subcohort == 1, 0, time_days - 0.0001)
gen double barlow_w = cond(in_subcohort == 1, 4.0, 1.0)
stset time_days [pweight=barlow_w], enter(enter_t) failure(event) id(id)
stcox exposure, vce(robust)
restore

* Nested Case-Control (1:4 risk-set matched conditional logistic regression)
import delimited "../../shared/dgp/mod57_ncc_1to4.csv", clear
clogit case_status exposure, group(risk_set_id) or

* ------------------------------------------------------------------------------
* 2. Self-Controlled Case Series (SCCS) via Conditional Fixed-Effects Poisson
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod57_sccs.csv", clear
gen double log_days = ln(days)

* Clean SCCS (time-invariant U cancels identically within patient_id)
xtpoisson events_clean is_risk age_band, fe i(patient_id) offset(log_days) irr

* Event-dependent exposure delay WITHOUT pre-exposure buffer (biased upward)
xtpoisson events_delayed is_risk age_band, fe i(patient_id) offset(log_days) irr

* Event-dependent exposure delay WITH pre-exposure buffer Days -14 to -1 (rescued)
xtpoisson events_delayed is_risk is_pre_exp age_band, fe i(patient_id) offset(log_days) irr

* ------------------------------------------------------------------------------
* 3. Matched Case-Control (Pearce 2016 Selection Bias & Overmatching)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod57_matched_cc.csv", clear

* 1:1 Matched Subset: Broken unconditional vs Adjusted for C vs Conditional Logistic
preserve
keep if in_1to1 == 1
logit case_status exposure, or
logit case_status exposure confounder_c, or
clogit case_status exposure, group(stratum_id) or
cc case_status exposure, by(stratum_id)
restore

* 1:2 Matched Full Dataset: Broken unconditional vs Adjusted vs clogit vs Overmatching
logit case_status exposure, or
logit case_status exposure confounder_c, or
clogit case_status exposure, group(stratum_id) or
clogit case_status exposure intermediate_m, group(stratum_id) or
clogit case_status exposure proxy_z, group(stratum_id) or

* ------------------------------------------------------------------------------
* 4. Observational Matching Taxonomy (PS, Caliper, Mahalanobis, Balance)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod57_obs_matching.csv", clear

* Naive unadjusted difference (Simpson's reversal)
ttest y_obs, by(treat)

* Propensity score matching (1:1 and 1:2 with Abadie-Imbens robust SE)
teffects psmatch (y_obs) (treat age_std sex ckd_stage crp_std comorb_idx prior_hosp, logit), atet
tebalance summarize

* Mahalanobis nearest-neighbor matching (Abadie-Imbens bias-corrected SE)
teffects nnmatch (y_obs age_std sex ckd_stage crp_std comorb_idx prior_hosp) (treat), ///
    atet metric(mahalanobis) nneighbor(1)
tebalance summarize

log close
