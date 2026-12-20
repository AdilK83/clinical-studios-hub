* ==============================================================================
* Module 50: Protocol-to-Dataset Engineering, Missingness & Pre-Specified SAPs
* Standalone Stata 17/18 Verification Script
*
* Run from modules/50-data-hygiene-estimands-sap/:
*     stata-mp -b do code/mod50.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod50_dirty_vs_clean.csv", ///
    stringcols(_all) clear

* ------------------------------------------------------------------------------
* 1. Pre-Analysis Forensic Data Audit (Duplicates, Sentinels, Units, Dates)
* ------------------------------------------------------------------------------
display "=== 1. FORENSIC AUDIT ==="
count
local n_raw_rows = r(N)

duplicates report patient_id
duplicates tag patient_id, gen(dup_tag)
quietly count if dup_tag > 0
display "Rows belonging to duplicated patient IDs: " r(N)

* Deduplicate keeping first enrollment row (asserting unique key afterward)
duplicates drop patient_id, force
isid patient_id
count
assert r(N) == 300

* Inspect string contamination & numeric conversion on creat_dirty
destring creat_dirty, gen(creat_num) force
quietly count if missing(creat_num)
display "Non-numeric string rows in creat_dirty (ND/Lost/Trace): " r(N)

quietly count if inlist(creat_num, 999, -9)
display "Sentinel-coded rows (999 or -9) in creat_dirty: " r(N)

quietly count if !missing(creat_num) & !inlist(creat_num, 999, -9) & creat_num > 15
display "Unit-outlier rows (umol/L mixed into mg/dL, > 15): " r(N)

* Convert clean numeric variables for audit & regression
destring arm enroll_month age_clean baseline_severity creat_clean_mgdl ///
    biomarker_clean day14_outcome_true day14_outcome_with_lot_shift ///
    assay_pos_lot_shift miss_mcar miss_mar miss_mnar day14_obs_mar ///
    day14_obs_mnar day14_dirty_999 date_inverted_flag ///
    ice_death_before_d14 ice_rescue_switch ice_toxicity_discont, replace

* Formal codebook & assertion gate on clean columns
codebook arm baseline_severity creat_clean_mgdl day14_obs_mnar, compact
assert inrange(age_clean, 18, 90)
assert inrange(creat_clean_mgdl, 0.3, 15.0)
assert inlist(arm, 0, 1)

* Date inversion check (clean ISO-8601 dates)
gen double admit_dt = date(admit_date_clean, "YMD")
gen double disch_dt = date(discharge_date_clean, "YMD")
assert disch_dt >= admit_dt
quietly count if date_inverted_flag == 1
display "Flagged date inversions in raw dirty spreadsheet: " r(N)

* ------------------------------------------------------------------------------
* 2. Silent Devastation of 999 Sentinel & Left-Censored "<0.5" Coercion
* ------------------------------------------------------------------------------
display "=== 2. SENTINEL 999 & LEFT-CENSORING AUDIT ==="
summarize creat_clean_mgdl creat_num
summarize creat_num if !inlist(creat_num, 999, -9)

* True Day-14 ANCOVA vs. Sentinel 999 left as numeric
regress day14_outcome_true i.arm baseline_severity
regress day14_dirty_999 i.arm baseline_severity

* Left-censored biomarker "<0.5" comparison
gen byte bio_below_lod = (biomarker_dirty == "<0.5")
gen double bio_num = real(biomarker_dirty)
gen byte bio_assayed = (bio_below_lod == 1 | !missing(bio_num))
gen double bio_zero = cond(bio_below_lod == 1, 0, bio_num) if bio_assayed
gen double bio_lod_half = cond(bio_below_lod == 1, 0.25, bio_num) if bio_assayed
gen double bio_lod_sqrt2 = cond(bio_below_lod == 1, 0.5/sqrt(2), bio_num) if bio_assayed

summarize biomarker_clean bio_num bio_zero bio_lod_half bio_lod_sqrt2 if bio_assayed
ameans biomarker_clean bio_num bio_lod_half bio_lod_sqrt2 if bio_assayed

* ------------------------------------------------------------------------------
* 3. Missingness Audit, Complete-Case, Multiple Imputation & MNAR Tipping Point
* ------------------------------------------------------------------------------
display "=== 3. MISSINGNESS AUDIT & MI / TIPPING POINT ==="
misstable summarize day14_obs_mar day14_obs_mnar
misstable patterns day14_obs_mar day14_obs_mnar
tabulate arm miss_mnar, row chi2

* Complete-Case Analysis (CCA)
regress day14_obs_mnar i.arm baseline_severity

* Standard Stata Multiple Imputation (MAR, m = 20 chained regression)
* Note: Exact analytical Rubin variance & tipping-point delta sweep are verified
* in R/Python; standard stochastic Stata `mi impute regress` syntax shown below:
preserve
    mi set mlong
    mi register imputed day14_obs_mnar
    mi register regular arm baseline_severity age_clean creat_clean_mgdl
    mi impute regress day14_obs_mnar arm baseline_severity age_clean creat_clean_mgdl, ///
        add(20) rseed(2026)
    mi estimate: regress day14_obs_mnar i.arm baseline_severity

    * MNAR Delta-Adjustment Tipping Point (shift active-arm imputed values by +delta)
    foreach d in -2.0 0.0 1.0 1.63 2.0 {
        capture drop y_delta
        gen double y_delta = day14_obs_mnar
        replace y_delta = day14_obs_mnar + `d' if _mi_m > 0 & miss_mnar == 1 & arm == 1
        display "--- MNAR Delta = `d' (active-arm dropouts shifted by `d') ---"
        mi estimate: regress y_delta i.arm baseline_severity
    }
restore

* ------------------------------------------------------------------------------
* 4. Reagent Lot / Batch Drift Detection (Month 1-5 Lot_A vs Month 6-12 Lot_B)
* ------------------------------------------------------------------------------
display "=== 4. REAGENT LOT DRIFT & FAKE SECULAR TREND ==="
gen byte is_lot_b = (reagent_lot == "Lot_B")
regress day14_outcome_with_lot_shift i.is_lot_b
tabulate is_lot_b assay_pos_lot_shift, row chi2

* Fake secular trend vanishes once reagent lot indicator is included
regress day14_outcome_with_lot_shift enroll_month
regress day14_outcome_with_lot_shift enroll_month i.is_lot_b

* ------------------------------------------------------------------------------
* 5. ICH E9(R1) Intercurrent-Event Estimand Comparison
* ------------------------------------------------------------------------------
display "=== 5. ICH E9(R1) INTERCURRENT EVENTS ==="
tabulate arm ice_status, row
gen double y_composite = cond(ice_death_before_d14 == 1 | ice_rescue_switch == 1, 16.0, day14_outcome_true)
regress y_composite i.arm baseline_severity
regress day14_outcome_true i.arm baseline_severity ///
    if ice_death_before_d14 == 0 & ice_rescue_switch == 0 & ice_toxicity_discont == 0
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "50-data-hygiene-estimands-sap","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
