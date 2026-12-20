* ==============================================================================
* Module 54: From Diagnostic Accuracy to Clinical Utility: Test-Treatment Pathways
* Standalone Stata 17/18 Verification Script
* Run from modules/54-diagnostic-utility-pathways/:
*     stata-mp -b do code/mod54.do
* ==============================================================================

version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* 1. Load Frozen Pathway Dataset (n = 1200, seed 2026)
import delimited "../../shared/dgp/mod54_test_treatment.csv", clear varnames(1)
count
scalar n_total = r(N)

quietly summarize true_disease
scalar prevalence = r(mean)
quietly count if true_disease == 1
scalar n_diseased = r(N)
quietly count if true_disease == 0
scalar n_nondiseased = r(N)

* 2. Level 2 Analytical Accuracy vs. Level 4 Effective Bedside Accuracy
quietly summarize poc_lab_pos if true_disease == 1
scalar poc_se_anal = r(mean)
quietly summarize poc_lab_pos if true_disease == 0
scalar poc_sp_anal = 1 - r(mean)

quietly summarize ref_lab_pos if true_disease == 1
scalar ref_se_anal = r(mean)
quietly summarize ref_lab_pos if true_disease == 0
scalar ref_sp_anal = 1 - r(mean)

quietly summarize poc_test_directed_timely if true_disease == 1
scalar poc_se_td = r(mean)
quietly summarize ref_test_directed_timely if true_disease == 1
scalar ref_se_td = r(mean)

quietly summarize poc_treated_timely if true_disease == 1
scalar poc_se_bed = r(mean)
quietly summarize poc_treated_any if true_disease == 0
scalar poc_sp_bed = 1 - r(mean)

quietly summarize ref_treated_timely if true_disease == 1
scalar ref_se_bed = r(mean)
quietly summarize ref_treated_any if true_disease == 0
scalar ref_sp_bed = 1 - r(mean)

display "=== LEVEL 2 ANALYTICAL VS LEVEL 4 BEDSIDE ACCURACY ==="
display "POC Analytical: Se=" %6.4f poc_se_anal " Sp=" %6.4f poc_sp_anal " | Test-Directed Se=" %6.4f poc_se_td " | Bedside Se=" %6.4f poc_se_bed " Sp=" %6.4f poc_sp_bed
display "REF Analytical: Se=" %6.4f ref_se_anal " Sp=" %6.4f ref_sp_anal " | Test-Directed Se=" %6.4f ref_se_td " | Bedside Se=" %6.4f ref_se_bed " Sp=" %6.4f ref_sp_bed

* 3. Level 5 Clinical Outcomes
quietly summarize poc_adverse
scalar poc_adv = r(mean)
quietly summarize ref_adverse
scalar ref_adv = r(mean)
display "=== LEVEL 5 COMPOSITE ADVERSE EVENT RATE ==="
display "POC Adverse=" %6.4f poc_adv " | REF Adverse=" %6.4f ref_adv " | RD(REF-POC)=" %7.4f (ref_adv - poc_adv)

* 4. Diagnostic Net Benefit with Explicit Test Harm H_T
quietly count if true_disease == 1 & poc_treated_timely == 1
scalar poc_tp_rate = r(N) / n_total
quietly count if true_disease == 0 & poc_treated_any == 1
scalar poc_fp_rate = r(N) / n_total

quietly count if true_disease == 1 & ref_treated_timely == 1
scalar ref_tp_rate = r(N) / n_total
quietly count if true_disease == 0 & ref_treated_any == 1
scalar ref_fp_rate = r(N) / n_total

scalar odds20 = 0.20 / 0.80
scalar nb_all_20  = prevalence - (1 - prevalence) * odds20
scalar nb_poc_20  = poc_tp_rate - poc_fp_rate * odds20 - 0.005
scalar nb_ref_20  = ref_tp_rate - ref_fp_rate * odds20 - 0.020

display "=== DIAGNOSTIC NET BENEFIT AT p_t = 0.20 ==="
display "Treat All=" %7.4f nb_all_20 " | POC (H_T=0.005)=" %7.4f nb_poc_20 " | REF (H_T=0.020)=" %7.4f nb_ref_20

* 5. Discordant-Pair RCT Sample-Size Scaling (Bossuyt et al. 2000)
quietly summarize pathway_discordant
scalar p_disc_path = r(mean)
quietly summarize analytical_discordant
scalar p_disc_anal = r(mean)

scalar z_a = invnormal(0.975)
scalar z_b = invnormal(0.80)
scalar n_rand_disc = 4 * ((z_a + z_b)^2) * (0.40^2) / (0.12^2)
scalar n_screen_path = n_rand_disc / p_disc_path
scalar n_full_path   = n_rand_disc / (p_disc_path^2)
scalar eff_gain_path = 1 / p_disc_path

display "=== DISCORDANT-PAIR RCT SAMPLE-SIZE SCALING ==="
display "Pathway Discordance=" %6.4f p_disc_path " | Efficiency Gain=" %5.2f eff_gain_path "x"
display "Randomized Discordant N=" %6.1f n_rand_disc " | Screened N=" %7.1f n_screen_path " | Full 2-Arm RCT N=" %7.1f n_full_path
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "54-diagnostic-utility-pathways","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
