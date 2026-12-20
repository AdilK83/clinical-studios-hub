* ==============================================================================
* Module 55: Implementation Science, Workflow Integration & Post-Deployment Governance
* Standalone Stata 17/18 Verification Script
* Reads frozen dataset: ../../shared/dgp/mod55_ward_spc.csv
* Verifies: exact p-chart limits, XmR moving-range limits, Mata Tabular CUSUM,
*           and Phase 1 vs. Phase 2 RE-AIM operational KPIs.
* Run from modules/55-implementation-spc-governance/:
*     stata-mp -b do code/mod55.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod55_ward_spc.csv", clear
sort week

* --- 1. Phase 1 (Weeks 1-25) In-Control Baselines for p-Chart ---
quietly summarize n_tests if week <= 25
scalar n_tests_p1 = r(sum)
quietly summarize n_positive if week <= 25
scalar p_bar_pos_p1 = r(sum) / n_tests_p1
quietly summarize n_invalid if week <= 25
scalar p_bar_inv_p1 = r(sum) / n_tests_p1

quietly summarize n_tests if week >= 26
scalar n_tests_p2 = r(sum)
quietly summarize n_positive if week >= 26
scalar p_bar_pos_p2 = r(sum) / n_tests_p2

gen double p_hat   = n_positive / n_tests
gen double se_pos  = sqrt(p_bar_pos_p1 * (1 - p_bar_pos_p1) / n_tests)
gen double ucl_pos = p_bar_pos_p1 + 3 * se_pos
gen double lcl_pos = max(0, p_bar_pos_p1 - 3 * se_pos)
gen byte   alarm_shewhart_pos = (p_hat > ucl_pos)

gen double inv_hat = n_invalid / n_tests
gen double se_inv  = sqrt(p_bar_inv_p1 * (1 - p_bar_inv_p1) / n_tests)
gen double ucl_inv = p_bar_inv_p1 + 3 * se_inv
gen byte   alarm_shewhart_inv = (inv_hat > ucl_inv)

* --- 2. XmR (Individuals & Moving Range) Chart for Median TAT ---
quietly summarize median_tat_hours if week <= 25
scalar tat_mean_p1 = r(mean)

gen double mr_tat = abs(median_tat_hours - median_tat_hours[_n-1]) if _n > 1
quietly summarize mr_tat if week >= 2 & week <= 25
scalar tat_mr_bar_p1 = r(mean)
scalar tat_sigma_est = tat_mr_bar_p1 / 1.128
scalar tat_ucl_xmr   = tat_mean_p1 + 2.66 * tat_mr_bar_p1
scalar tat_lcl_xmr   = max(0, tat_mean_p1 - 2.66 * tat_mr_bar_p1)
scalar tat_mr_ucl    = 3.267 * tat_mr_bar_p1
gen byte   alarm_tat_xmr = (median_tat_hours > tat_ucl_xmr)

* --- 3. Mata Tabular CUSUM (k = 0.5 sigma, h = 4.0 / 4.5 / 5.0) ---
gen double z_pos = (p_hat - p_bar_pos_p1) / se_pos
gen double cusum_s_plus = .

mata:
    z = st_data(., "z_pos")
    n = rows(z)
    s = J(n, 1, 0)
    k = 0.5
    for (i = 1; i <= n; i++) {
        prev = (i == 1 ? 0 : s[i - 1])
        val  = prev + z[i] - k
        s[i] = (val > 0 ? val : 0)
    }
    st_store(., "cusum_s_plus", s)
    st_numscalar("cusum_max_s_plus", max(s))
end

gen byte alarm_cusum_h45 = (cusum_s_plus > 4.5)

* --- 4. RE-AIM Operational KPIs (Phase 1 vs. Phase 2) ---
quietly summarize n_eligible if week <= 25
scalar reaim_reach_p1 = n_tests_p1 / r(sum)
quietly summarize n_eligible if week >= 26
scalar reaim_reach_p2 = n_tests_p2 / r(sum)

gen double adoption_rate = n_clinicians_adopting / n_clinicians_total
gen double fidelity_rate = guideline_adherence_pct / 100
gen double eff_rate      = clinical_effectiveness_pct / 100

quietly summarize adoption_rate if week <= 25
scalar reaim_adoption_p1 = r(mean)
quietly summarize adoption_rate if week >= 26
scalar reaim_adoption_p2 = r(mean)

quietly summarize fidelity_rate if week <= 25
scalar reaim_fidelity_p1 = r(mean)
quietly summarize fidelity_rate if week >= 26
scalar reaim_fidelity_p2 = r(mean)

quietly summarize eff_rate if week <= 25
scalar reaim_eff_p1 = r(mean)
quietly summarize eff_rate if week >= 26
scalar reaim_eff_p2 = r(mean)

scalar reaim_cascade_p1 = reaim_reach_p1 * reaim_adoption_p1 * reaim_fidelity_p1 * reaim_eff_p1
scalar reaim_cascade_p2 = reaim_reach_p2 * reaim_adoption_p2 * reaim_fidelity_p2 * reaim_eff_p2

display "=== Module 55 SPC & RE-AIM Verification ==="
display "Phase 1 Positivity p_bar : " %9.6f p_bar_pos_p1
display "Phase 2 Positivity p_bar : " %9.6f p_bar_pos_p2
display "Phase 1 TAT Mean (h)     : " %9.6f tat_mean_p1
display "Phase 1 TAT MR_bar (h)   : " %9.6f tat_mr_bar_p1
display "TAT XmR UCL (h)          : " %9.6f tat_ucl_xmr
display "CUSUM Max S+             : " %9.6f cusum_max_s_plus
display "RE-AIM Cascade Phase 1   : " %9.6f reaim_cascade_p1
display "RE-AIM Cascade Phase 2   : " %9.6f reaim_cascade_p2

list week p_hat ucl_pos cusum_s_plus if alarm_shewhart_pos == 1 | (week >= 26 & week <= 33), clean
list week median_tat_hours inv_hat ucl_inv if alarm_tat_xmr == 1, clean
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "55-implementation-spc-governance","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
