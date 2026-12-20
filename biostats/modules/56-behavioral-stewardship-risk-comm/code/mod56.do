* ==============================================================================
* Module 56: Behavioral Decision Making, Diagnostic Stewardship & Bedside Communication
* Standalone Stata 17/18 Verification Script
* Run from: modules/56-behavioral-stewardship-risk-comm/
*   stata-mp -b do code/mod56.do
* ==============================================================================

version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod56_stewardship_comm.csv", clear varnames(1)

* ------------------------------------------------------------------------------
* 1. Exact 1,000-Patient Natural-Frequency & Cascade Harm Verification
* ------------------------------------------------------------------------------
preserve
keep if record_type == "natural_freq_bench" & framing_or_strategy == "Natural_Frequency"

gen double tp_v         = n_cohort * prevalence * sensitivity
gen double fn_v         = n_cohort * prevalence * (1 - sensitivity)
gen double fp_v         = n_cohort * (1 - prevalence) * (1 - specificity)
gen double tn_v         = n_cohort * (1 - prevalence) * specificity
gen double ppv_v        = tp_v / (tp_v + fp_v)
gen double npv_v        = tn_v / (tn_v + fn_v)
gen double fp_per_tp_v  = fp_v / tp_v
gen double exp_work_v   = fp_v * p_cascade
gen double exp_harm_v   = fp_v * p_cascade * p_complication
gen double harms_tp_v   = exp_harm_v / tp_v
gen double nnh_casc_v   = n_cohort / exp_harm_v

di _newline "=== 1. Natural-Frequency & Cascade Benchmarks (N = 1,000; Se = 0.95, Sp = 0.95) ==="
list prevalence tp_v fp_v ppv_v fp_per_tp_v exp_work_v exp_harm_v harms_tp_v nnh_casc_v, ///
    noobs abbreviate(14)
restore

* ------------------------------------------------------------------------------
* 2. Domain-Specific Real-World Overtesting Cascade Profiles
* ------------------------------------------------------------------------------
preserve
keep if record_type == "cascade_profile"
di _newline "=== 2. Domain-Specific Low-Value Testing Cascades (N = 1,000) ==="
list domain prevalence sensitivity specificity ppv fp_per_tp expected_workups ///
    expected_harms harms_per_tp downstream_cost_usd, noobs abbreviate(16)
restore

* ------------------------------------------------------------------------------
* 3. RRR vs. ARR vs. NNT Framing Table (Constant RRR = 25%)
* ------------------------------------------------------------------------------
preserve
keep if record_type == "rrr_arr_nnt"
gen double arr_v = baseline_risk * rrr
gen double nnt_v = 1 / arr_v
di _newline "=== 3. Framing Equivalence vs. Scale Distortion (RRR = 0.25) ==="
list baseline_risk rrr arr_v nnt_v, noobs abbreviate(14)
restore

* ------------------------------------------------------------------------------
* 4. CDS Alert-Fatigue Simulation (500 EHR Alerts)
* ------------------------------------------------------------------------------
preserve
keep if record_type == "cds_alert"

di _newline "=== 4A. Override Rate & Net Clinical Value by CDS Strategy ==="
collapse (count) n_alerts=overridden ///
         (mean) emp_ppv=true_signal override_rate=overridden ///
                approp_rate=appropriate_action unnec_rate=unnecessary_cascade ///
         (sum) total_cost_usd=downstream_cost_usd, by(framing_or_strategy ppv_alert)
gen double approp_per_100 = 100 * approp_rate
gen double unnec_per_100  = 100 * unnec_rate
gen double net_val_100    = approp_per_100 - unnec_per_100
sort ppv_alert
list framing_or_strategy n_alerts ppv_alert emp_ppv override_rate ///
    approp_per_100 unnec_per_100 net_val_100 total_cost_usd, noobs abbreviate(16)
restore

preserve
keep if record_type == "cds_alert"
di _newline "=== 4B. Linear Override Decay on Alert PPV (OLS) ==="
regress overridden ppv_alert
restore

* ------------------------------------------------------------------------------
* 5. Stage 6 Peer-Review Audit Scenario (12% PPV, 91% Override, 100 Alerts)
* ------------------------------------------------------------------------------
di _newline "=== 5. Stage 6 Audit Lab (12% Alert PPV, 91% Override Rate) ==="
di "True alerts per 100 fired:          " %6.2f (100 * 0.12)
di "False alerts per 100 fired:         " %6.2f (100 * (1 - 0.12))
di "Appropriate actions per 100 fired:  " %6.2f (100 * 0.12 * (1 - 0.91))
di "Missed true alerts per 100 fired:   " %6.2f (100 * 0.12 * 0.91)
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "56-behavioral-stewardship-risk-comm","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
