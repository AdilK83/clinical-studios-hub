* ==============================================================================
* Module 46: Universal Study Design Architecture, Target-Trial Thinking & Failure-Node Mapping
* Standalone Stata 17/18 Verification Script
* Run from modules/46-study-design-failure-nodes/:
*     stata-mp -b do code/mod46.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. IMMORTAL-TIME BIAS COHORT (n = 1200, true HR = 1.00)
* ------------------------------------------------------------------------------
di as txt _n "=== 1. IMMORTAL-TIME BIAS COHORT ==="
import delimited "../../shared/dgp/mod46_immortal_time.csv", clear varnames(1)

* 1a. Naive time-fixed Cox (Breslow ties)
stset t_event, failure(event==1) id(id)
stcox ever_treated, breslow
scalar hr_naive = exp(_b[ever_treated])

* 1b. Excluding immortal person-time (drop [0, t_init) from treated without reclassifying)
gen double t_excl = cond(ever_treated==1, t_event - t_init, t_event)
stset t_excl, failure(event==1) id(id)
stcox ever_treated, breslow
scalar hr_excl = exp(_b[ever_treated])

* 1c. Counting-process time-dependent Cox via stsplit
stset t_event, failure(event==1) id(id)
stsplit post_trt, after(t_init) at(0)
gen byte trt_td = (ever_treated==1 & post_trt==0)
stcox trt_td, breslow
scalar hr_td = exp(_b[trt_td])

* 1d. Landmark analysis at t_L = 7 days
import delimited "../../shared/dgp/mod46_immortal_time.csv", clear varnames(1)
keep if t_event > 7
gen byte trt_lm7 = (ever_treated==1 & t_init <= 7)
gen double t_lm7 = t_event - 7
stset t_lm7, failure(event==1) id(id)
stcox trt_lm7, breslow
scalar hr_lm7 = exp(_b[trt_lm7])

* 1e. Landmark analysis at t_L = 14 days
import delimited "../../shared/dgp/mod46_immortal_time.csv", clear varnames(1)
keep if t_event > 14
gen byte trt_lm14 = (ever_treated==1 & t_init <= 14)
gen double t_lm14 = t_event - 14
stset t_lm14, failure(event==1) id(id)
stcox trt_lm14, breslow
scalar hr_lm14 = exp(_b[trt_lm14])

* ------------------------------------------------------------------------------
* 2. PREVALENT-USER & DEPLETION-OF-SUSCEPTIBLES COHORT (n = 1000)
* ------------------------------------------------------------------------------
di as txt _n "=== 2. PREVALENT-USER & DEPLETION-OF-SUSCEPTIBLES COHORT ==="
import delimited "../../shared/dgp/mod46_prevalent_user.csv", clear varnames(1)

* Pooled (incident + prevalent)
stset t_event, failure(event==1) id(id)
stcox trt, breslow
scalar pu_hr_pooled = exp(_b[trt])

* New-user incident only (overall)
stcox trt if is_prevalent==0, breslow
scalar pu_hr_new = exp(_b[trt])

* Prevalent-only
stcox trt if is_prevalent==1, breslow
scalar pu_hr_prev = exp(_b[trt])

* New-user Early window (0-30d)
preserve
keep if is_prevalent==0
gen double t_early = min(t_event, 30)
gen byte ev_early = (t_event <= 30 & event==1)
stset t_early, failure(ev_early==1) id(id)
stcox trt, breslow
scalar pu_hr_new_early = exp(_b[trt])
restore

* New-user Late window (>30d)
preserve
keep if is_prevalent==0 & t_event > 30
gen double t_late = t_event - 30
stset t_late, failure(event==1) id(id)
stcox trt, breslow
scalar pu_hr_new_late = exp(_b[trt])
restore

* ------------------------------------------------------------------------------
* 3. BERKSON'S COLLIDER & PROTOPATHIC BIAS COHORT (n = 1500)
* ------------------------------------------------------------------------------
di as txt _n "=== 3. BERKSON'S COLLIDER & PROTOPATHIC BIAS COHORT ==="
import delimited "../../shared/dgp/mod46_berkson_protopathic.csv", clear varnames(1)

* Berkson's collider: full population vs hospitalized (H = 1)
cc risk_z risk_x, woolf
logit risk_z risk_x, or
cc risk_z risk_x if hospitalized==1, woolf
logit risk_z risk_x if hospitalized==1, or

* Protopathic lag-period sensitivity (0d, 7d, 30d)
cc case_diag exp_lag0, woolf
cc case_diag exp_lag7, woolf
cc case_diag exp_lag30, woolf

di as txt _n "=== SUMMARY SCALARS ==="
di "IT Naive HR       = " %8.4f hr_naive
di "IT Excl-IT HR     = " %8.4f hr_excl
di "IT Time-Dep HR    = " %8.4f hr_td
di "IT Landmark 7d HR = " %8.4f hr_lm7
di "IT Landmark 14d HR= " %8.4f hr_lm14
di "PU Pooled HR      = " %8.4f pu_hr_pooled
di "PU New-User HR    = " %8.4f pu_hr_new
di "PU Prevalent HR   = " %8.4f pu_hr_prev
di "PU Early 0-30d HR = " %8.4f pu_hr_new_early
di "PU Late >30d HR   = " %8.4f pu_hr_new_late
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "46-study-design-failure-nodes","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
