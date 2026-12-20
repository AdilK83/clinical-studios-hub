* ==============================================================================
* Module 52 Stata 17/18 Verification Script
* Clinical Decision Analysis, Utility Elicitation & Threshold Modeling
* Run from modules/52-decision-analysis-thresholds/:
*     stata-mp -b do code/mod52.do
* ==============================================================================
version 17.0
clear all
set more off

capture log close
log using "outputs/stata_log.txt", text replace

display "=== Module 52: Pauker-Kassirer Thresholds, Expected Utility & Tornado ==="

* 1. Load frozen DGP dataset
import delimited "../../shared/dgp/mod52_decision_thresholds.csv", clear varnames(1)

* 2. Verify exact closed-form threshold algebra & expected utility fold-back
preserve
keep if row_type == "archetype"

gen double chk_eu_none  = p_pretest * u_d1_t0 + (1 - p_pretest) * u_d0_t0
gen double chk_eu_all   = p_pretest * u_d1_t1 + (1 - p_pretest) * u_d0_t1
gen double chk_eu_test  = p_pretest * (se * u_d1_t1 + (1 - se) * u_d1_t0) ///
                        + (1 - p_pretest) * ((1 - sp) * u_d0_t1 + sp * u_d0_t0) ///
                        - test_harm_t
gen double chk_eu_perf  = p_pretest * u_d1_t1 + (1 - p_pretest) * u_d0_t0

gen double reg_none     = chk_eu_perf - chk_eu_none
gen double reg_test     = chk_eu_perf - chk_eu_test
gen double reg_all      = chk_eu_perf - chk_eu_all

gen double chk_ptreat   = harm_h / (benefit_b + harm_h)
gen double chk_ttest    = ((1 - sp) * harm_h + test_harm_t) / (se * benefit_b + (1 - sp) * harm_h)
gen double chk_ttreat   = (sp * harm_h - test_harm_t) / ((1 - se) * benefit_b + sp * harm_h)
gen double t_collapse   = (benefit_b * harm_h / (benefit_b + harm_h)) * (se + sp - 1)

list archetype_id chk_ptreat chk_ttest chk_ttreat t_collapse, noobs clean
list archetype_id chk_eu_none chk_eu_test chk_eu_all reg_test, noobs clean

* Extract PE/CTPA baseline scalars for Mata Tornado & Break-It verification
quietly summarize p_pretest   if archetype_id == "pe_ctpa"
scalar pe_p = r(mean)
quietly summarize se          if archetype_id == "pe_ctpa"
scalar pe_se = r(mean)
quietly summarize sp          if archetype_id == "pe_ctpa"
scalar pe_sp = r(mean)
quietly summarize benefit_b   if archetype_id == "pe_ctpa"
scalar pe_B = r(mean)
quietly summarize harm_h      if archetype_id == "pe_ctpa"
scalar pe_H = r(mean)
quietly summarize test_harm_t if archetype_id == "pe_ctpa"
scalar pe_T = r(mean)
restore

* 3. Verify 2-way sensitivity grid counts
preserve
keep if row_type == "grid_2way"
tabulate optimal_strategy
tabulate test_window_collapsed
restore

* 4. Mata verification of 1-Way Tornado (+/-20%) and Break-It Scenarios
mata:
void mod52_tornado_and_breakit() {
    p  = st_numscalar("pe_p")
    se = st_numscalar("pe_se")
    sp = st_numscalar("pe_sp")
    B  = st_numscalar("pe_B")
    H  = st_numscalar("pe_H")
    Th = st_numscalar("pe_T")

    // Baseline Delta = EU(Test) - EU(Treat All)
    base_d = (1 - p) * sp * H - p * (1 - se) * B - Th

    // Parameter names and +/-20% ranges (probabilities clamped at 1.0)
    names = ("se", "sp", "B", "H", "T_harm", "p")'
    swings = J(6, 1, .)

    // se
    lo = max((0, se * 0.8)); hi = min((1, se * 1.2))
    swings[1] = abs(((1-p)*sp*H - p*(1-hi)*B - Th) - ((1-p)*sp*H - p*(1-lo)*B - Th))
    // sp
    lo = max((0, sp * 0.8)); hi = min((1, sp * 1.2))
    swings[2] = abs(((1-p)*hi*H - p*(1-se)*B - Th) - ((1-p)*lo*H - p*(1-se)*B - Th))
    // B
    lo = B * 0.8; hi = B * 1.2
    swings[3] = abs(((1-p)*sp*H - p*(1-se)*hi - Th) - ((1-p)*sp*H - p*(1-se)*lo - Th))
    // H
    lo = H * 0.8; hi = H * 1.2
    swings[4] = abs(((1-p)*sp*hi - p*(1-se)*B - Th) - ((1-p)*sp*lo - p*(1-se)*B - Th))
    // T_harm
    lo = Th * 0.8; hi = Th * 1.2
    swings[5] = abs(((1-p)*sp*H - p*(1-se)*B - hi) - ((1-p)*sp*H - p*(1-se)*B - lo))
    // p
    lo = max((0, p * 0.8)); hi = min((1, p * 1.2))
    swings[6] = abs(((1-hi)*sp*H - hi*(1-se)*B - Th) - ((1-lo)*sp*H - lo*(1-se)*B - Th))

    printf("\nBaseline Delta EU(Test - Treat All) = %9.6f\n", base_d)
    ord = order(swings, -1)
    printf("1-Way Tornado Ranking (+/-20%%):\n")
    for (i = 1; i <= 6; i++) {
        idx = ord[i]
        printf("  %d. %-8s swing = %9.6f\n", i, names[idx], swings[idx])
    }

    // Break-It 1: T_harm = 0.045 (> collapse 0.0408)
    Th_hi = 0.045
    t_test_b1  = ((1 - sp) * H + Th_hi) / (se * B + (1 - sp) * H)
    t_treat_b1 = (sp * H - Th_hi) / ((1 - se) * B + sp * H)
    printf("\nBreak-It 1 (T_harm=0.045): T_test=%9.6f, T_treat=%9.6f, Collapsed=%g\n",
           t_test_b1, t_treat_b1, (t_test_b1 >= t_treat_b1))

    // Break-It 2: Sepsis H doubled (0.04 -> 0.08) at p = 0.25
    H2 = 0.08; B2 = 0.50; se2 = 0.85; sp2 = 0.80; Th2 = 0.008; p2 = 0.25
    t_test_b2  = ((1 - sp2) * H2 + Th2) / (se2 * B2 + (1 - sp2) * H2)
    t_treat_b2 = (sp2 * H2 - Th2) / ((1 - se2) * B2 + sp2 * H2)
    d_b2       = (1 - p2) * sp2 * H2 - p2 * (1 - se2) * B2 - Th2
    printf("Break-It 2 (Sepsis H=0.08): T_test=%9.6f, T_treat=%9.6f, Delta(Test-All)=%9.6f\n",
           t_test_b2, t_treat_b2, d_b2)
}
mod52_tornado_and_breakit()
end

* 5. Verify utility elicitation comparison table
import delimited "../../shared/dgp/mod52_utility_elicitation.csv", clear varnames(1)
summarize u_sg u_tto u_vas gap_sg_minus_vas
list state_id u_sg u_tto u_vas p_treat_only_sg p_treat_only_tto p_treat_only_vas, noobs clean
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "52-decision-analysis-thresholds","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
