* ==============================================================================
* Module 58: Crossover, Factorial (2x2) & Paired-Organ / Split-Body Designs
* Standalone Stata 17/18 Verification Script
* Run from: modules/58-crossover-factorial-paired-organ/
*   stata-mp -b do code/mod58.do
* ==============================================================================
clear all
set more off
capture log close
cap mkdir outputs
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. AB/BA Two-Period Crossover Trial (n = 80 patients, 160 observations)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod58_crossover_factorial.csv", clear varnames(1)
keep if dataset == "crossover"
destring patient_id period trt y_no_carry y_carry, replace

gen seq_num = cond(sequence == "AB", 1, 2)
label define seq_lbl 1 "AB" 2 "BA"
label values seq_num seq_lbl

* Standard AB/BA crossover ANOVA via pkcross (no carryover vs 1.8-unit carryover)
pkcross y_no_carry, id(patient_id) sequence(seq_num) period(period) treatment(trt)
pkcross y_carry,    id(patient_id) sequence(seq_num) period(period) treatment(trt)

* Explicit Hills-Armitage period-adjusted estimator & carryover test
preserve
    keep patient_id seq_num period y_no_carry y_carry
    reshape wide y_no_carry y_carry, i(patient_id seq_num) j(period)
    gen u0 = y_no_carry1 - y_no_carry2
    gen s0 = y_no_carry1 + y_no_carry2
    gen d_paired = cond(seq_num == 1, y_no_carry1 - y_no_carry2, y_no_carry2 - y_no_carry1)

    * Within-patient paired t-test (ignoring period)
    ttest d_paired == 0

    * Hills-Armitage treatment effect = 0.5 * (mean(u0|AB) - mean(u0|BA))
    regress u0 i.seq_num
    lincom -0.5 * 2.seq_num

    * Carryover test (no carryover vs 1.8-unit carryover)
    ttest s0, by(seq_num)
    gen s18 = y_carry1 + y_carry2
    ttest s18, by(seq_num)

    * Period-1-only parallel comparison
    ttest y_no_carry1, by(seq_num)
restore

* ------------------------------------------------------------------------------
* 2. 2x2 Factorial RCT (n = 400, 100 per cell: Additive vs Antagonistic)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod58_crossover_factorial.csv", clear varnames(1)
keep if dataset == "factorial"
destring patient_id arm_a arm_b y_additive y_antagonistic, replace

* Outcome A: Additive (Zero Interaction)
regress y_additive i.arm_a i.arm_b
regress y_additive i.arm_a##i.arm_b
lincom 1.arm_a + 1.arm_b + 1.arm_a#1.arm_b

* Outcome B: Antagonistic Interaction (gamma = -3.6)
regress y_antagonistic i.arm_a i.arm_b
regress y_antagonistic i.arm_a##i.arm_b
lincom 1.arm_a + 1.arm_b + 1.arm_a#1.arm_b

* ------------------------------------------------------------------------------
* 3. Paired-Organ / Split-Body Cohort (120 patients, 200 organs)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod58_crossover_factorial.csv", clear varnames(1)
keep if dataset == "paired_organ"
destring patient_id bilateral trt_organ y_organ, replace

* Naive organ-level two-sample t-test (ignores clustering; artificially narrow SE)
ttest y_organ, by(trt_organ)

* Single-organ subset (discards second organ of bilateral patients; n = 120)
preserve
    bysort patient_id (organ_side): keep if _n == 1
    ttest y_organ, by(trt_organ)
restore

* Patient-clustered random-intercept LMM (REML) handling mixed bilateral + unilateral
mixed y_organ i.trt_organ || patient_id:, reml
estat icc

* Patient-clustered Exchangeable GEE with Liang-Zeger robust sandwich SE
xtset patient_id
xtgee y_organ i.trt_organ, family(gaussian) link(identity) corr(exchangeable) vce(robust)

log close
