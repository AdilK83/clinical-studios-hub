* ==============================================================================
* Module 60: Competing Risks, Recurrent Events & Multi-State Illness-Death Models
* Standalone Stata 17/18 Verification Script
* Reads frozen: ../../shared/dgp/mod60_competing_multistate.csv
* Run from:     modules/60-competing-risks-recurrent-multistate/
*   stata-mp -b do code/mod60.do
* ==============================================================================
version 17.0
clear all
set more off
capture mkdir outputs
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Competing Risks Cohort (n = 800): Aalen-Johansen CIF vs. 1 - KM,
*    Cause-Specific Cox (stcox) vs. Fine-Gray Subdistribution Hazard (stcrreg)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod60_competing_multistate.csv", clear varnames(1)
keep if cohort == "competing_risks"
destring id trt time status, replace

display as text "=== 1. COMPETING RISKS COHORT (n = 800) ==="
tabulate status trt

* Naive 1 - KM for Event 1 (censoring Event 2)
stset time, failure(status == 1)
sts list, at(12 24 36) by(trt) failure

* Cause-Specific Cox for Event 1 (Breslow ties)
stcox trt, breslow
scalar cr_csh1_hr = exp(_b[trt])
scalar cr_csh1_se = _se[trt]

* Cause-Specific Cox for Event 2 (Breslow ties)
stset time, failure(status == 2)
stcox trt, breslow
scalar cr_csh2_hr = exp(_b[trt])
scalar cr_csh2_se = _se[trt]

* Fine-Gray Subdistribution Hazard for Event 1 (Event 2 as competing event)
stset time, failure(status == 1)
stcrreg trt, compete(status == 2)
scalar cr_fg1_shr = exp(_b[trt])
scalar cr_fg1_se  = _se[trt]

* Nonparametric Aalen-Johansen CIF via stcompet (if installed from SSC)
capture which stcompet
if _rc == 0 {
    stcompet cif1 = ci, compet1(2) by(trt)
    summarize cif1 if trt == 0 & time <= 36
    summarize cif1 if trt == 1 & time <= 36
}
else {
    display as text "Note: install stcompet (ssc install stcompet) for nonparametric CIF tabulation."
}

* ------------------------------------------------------------------------------
* 2. Recurrent Hospitalizations Cohort (n = 500): Time-to-First-Event,
*    Andersen-Gill (naive vs. robust cluster SE), PWP Gap-Time, Negative Binomial
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod60_competing_multistate.csv", clear varnames(1)
keep if cohort == "recurrent_events"
destring id trt event_num t_start t_stop event, replace
gen double gap = t_stop - t_start

display as text "=== 2. RECURRENT EVENTS COHORT (n = 500) ==="

* Andersen-Gill counting process (exit(time .) keeps patient at risk after events)
stset t_stop, id(id) time0(t_start) failure(event == 1) exit(time .)

* Naive model-based SE (breaks under frailty overdispersion)
stcox trt, breslow nohr
scalar rec_ag_hr = exp(_b[trt])
scalar rec_ag_se_naive = _se[trt]

* Robust cluster-sandwich SE (LWYY marginal rate)
stcox trt, breslow vce(cluster id) nohr
scalar rec_ag_se_robust = _se[trt]

* PWP Gap-Time (stratified by event order, robust cluster SE)
stset gap, failure(event == 1)
stcox trt, strata(event_num) breslow vce(cluster id) nohr
scalar rec_pwpgt_hr = exp(_b[trt])
scalar rec_pwpgt_se = _se[trt]

* Patient-level Time-to-First-Event & Negative Binomial with log(follow_up) offset
preserve
    bysort id (event_num): gen byte is_first = (_n == 1)
    bysort id: egen int total_events = total(event)
    bysort id: egen double follow_up = max(t_stop)
    keep if is_first
    gen double log_fu = ln(follow_up)

    stset t_stop, failure(event == 1)
    stcox trt, breslow
    scalar rec_ttfe_hr = exp(_b[trt])
    scalar rec_ttfe_se = _se[trt]

    nbreg total_events trt, offset(log_fu) irr
    scalar rec_nb_rr = exp(_b[trt])
    scalar rec_nb_se = _se[trt]
restore

* ------------------------------------------------------------------------------
* 3. 3-State Illness-Death Cohort (n = 600): Transition-Specific Hazards
*    and Multi-State Setup (msset / stcox)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod60_competing_multistate.csv", clear varnames(1)
keep if cohort == "illness_death"
destring id trt t_01 d_01 t_02 d_02 t_12 d_12 censor_time, replace

display as text "=== 3. 3-STATE ILLNESS-DEATH COHORT (n = 600) ==="
gen double t_exit0 = cond(d_01 == 1, t_01, cond(d_02 == 1, t_02, censor_time))

* Transition 0 -> 1 (Stable -> Relapse / ICU)
stset t_exit0, failure(d_01 == 1)
stcox trt, breslow
scalar ms_hr_01 = exp(_b[trt])

* Transition 0 -> 2 (Stable -> Direct Death)
stset t_exit0, failure(d_02 == 1)
stcox trt, breslow
scalar ms_hr_02 = exp(_b[trt])

* Transition 1 -> 2 (Relapse / ICU -> Death, clock-forward)
preserve
    keep if d_01 == 1
    gen double stop12 = cond(d_12 == 1, t_12, censor_time)
    stset stop12, time0(t_01) failure(d_12 == 1)
    stcox trt, breslow
    scalar ms_hr_12 = exp(_b[trt])
restore

* Optional: Stata multistate package (ssc install multistate) for Aalen-Johansen
capture which msset
if _rc == 0 {
    display as text "multistate package detected: ready for msset + predictms Aalen-Johansen."
}

display as text "=== SUMMARY SCALARS ==="
display "CSH1 HR = " cr_csh1_hr " | CSH2 HR = " cr_csh2_hr " | Fine-Gray sHR1 = " cr_fg1_shr
display "AG HR = " rec_ag_hr " | Naive SE = " rec_ag_se_naive " | Robust SE = " rec_ag_se_robust
display "PWP-GT HR = " rec_pwpgt_hr " | NB RR = " rec_nb_rr
display "MS HR 0->1 = " ms_hr_01 " | 0->2 = " ms_hr_02 " | 1->2 = " ms_hr_12

log close
