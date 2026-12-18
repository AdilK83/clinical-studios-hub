* ==============================================================================
* Module 38: Diagnostic Accuracy & Clinical Prediction Model Validation
* Stata 17/18 Verification Script
* Reads ../../shared/dgp/mod38_*.csv and writes outputs/out_stata.json
* Uses: roctab, diagt / logit LR math, pmsampsize formula checks, pmcalplot
*       logic, dca net-benefit equations, and leave-one-hospital-out IECV.
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Continuous Diagnostic Biomarker Cohort (n = 1500)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod38_diag_biomarker.csv", clear

* Exact AUROC (Mann-Whitney / trapezoidal equivalence)
roctab disease biomarker
scalar bio_auroc_mw = r(area)

* Optimal Youden's J cutoff via roctab detail
roctab disease biomarker, detail
* Verify binary operating characteristics at Youden cutoff (c = 11.6828 ng/L)
gen byte test_pos = (biomarker >= 11.6828)
* If SSC `diagt` is installed: diagt disease test_pos
quietly count if disease == 1 & test_pos == 1
scalar tp_y = r(N)
quietly count if disease == 1 & test_pos == 0
scalar fn_y = r(N)
quietly count if disease == 0 & test_pos == 0
scalar tn_y = r(N)
quietly count if disease == 0 & test_pos == 1
scalar fp_y = r(N)

scalar bio_se_youden = tp_y / (tp_y + fn_y)
scalar bio_sp_youden = tn_y / (tn_y + fp_y)
scalar bio_lr_pos    = bio_se_youden / (1 - bio_sp_youden)
scalar bio_lr_neg    = (1 - bio_se_youden) / bio_sp_youden

* Prevalence-shift PPV & NPV across 30%, 10%, 2%, 0.5%
foreach p_lbl in 30 10 02 005 {
    if "`p_lbl'" == "30"  local pi = 0.30
    if "`p_lbl'" == "10"  local pi = 0.10
    if "`p_lbl'" == "02"  local pi = 0.02
    if "`p_lbl'" == "005" local pi = 0.005
    scalar bio_ppv_`p_lbl' = (`pi' * bio_se_youden) / (`pi' * bio_se_youden + (1 - `pi') * (1 - bio_sp_youden))
    scalar bio_npv_`p_lbl' = ((1 - `pi') * bio_sp_youden) / ((1 - `pi') * bio_sp_youden + `pi' * (1 - bio_se_youden))
}

* Exact 4-Band Interval Likelihood Ratios (<6, [6,12), [12,20), >=20 ng/L)
gen byte band = 1 if biomarker < 6
replace  band = 2 if biomarker >= 6  & biomarker < 12
replace  band = 3 if biomarker >= 12 & biomarker < 20
replace  band = 4 if biomarker >= 20

quietly count if disease == 1
scalar n_dis_tot = r(N)
quietly count if disease == 0
scalar n_non_tot = r(N)

forvalues b = 1/4 {
    quietly count if band == `b' & disease == 1
    local c1 = r(N)
    quietly count if band == `b' & disease == 0
    local c0 = r(N)
    scalar ilr_b`b' = (`c1' / n_dis_tot) / (`c0' / n_non_tot)
    di as text "Band `b' Interval LR = " as result %8.4f ilr_b`b'
}

* Break-It 1: Screening biomarker at 1% prevalence
roctab disease biomarker_screen
scalar bi1_auroc = r(area)

* ------------------------------------------------------------------------------
* 2. Diagnostic Meta-Analysis (12 Studies, Bivariate RE / HSROC)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod38_diag_meta.csv", clear

gen double logit_se = logit(tp / (tp + fn))
gen double logit_sp = logit(tn / (tn + fp))
gen double v_se     = 1/tp + 1/fn
gen double v_sp     = 1/tn + 1/fp

correlate logit_se logit_sp
scalar meta_rho_emp = r(rho)

* If SSC `metandi` or `midas` is installed:
*   metandi tp fp fn tn
*   midas tp fp fn tn, bfor(dss) sroc(both)
* Exact Bivariate Normal RE ML via Mata or `mvmeta` (SSC)

* ------------------------------------------------------------------------------
* 3. Riley et al. (2019/2020) Sample Size Criteria (`pmsampsize` formula check)
* ------------------------------------------------------------------------------
* If SSC `pmsampsize` is installed:
*   pmsampsize, type(b) cstatistic(0.80) parameters(15) prevalence(0.10)
* Closed-form check given R^2_CS = 0.111493, p = 15, phi = 0.10:
scalar p_cand    = 15
scalar phi_prev  = 0.10
scalar r2_cs     = 0.111493
scalar r2_cs_max = 1 - exp(2 * (phi_prev*ln(phi_prev) + (1 - phi_prev)*ln(1 - phi_prev)))
scalar S_target  = 0.90
scalar riley_n1  = ceil(p_cand / ((S_target - 1) * ln(1 - r2_cs / S_target)))
scalar s_opt     = r2_cs / (r2_cs + 0.05 * r2_cs_max)
scalar riley_n2  = ceil(p_cand / ((s_opt - 1) * ln(1 - r2_cs / s_opt)))
scalar riley_n3  = ceil((1.96 / 0.05)^2 * phi_prev * (1 - phi_prev))
scalar riley_n_dev = max(riley_n1, riley_n2, riley_n3)
di as text "Riley n_dev = " as result riley_n_dev " (n1=" riley_n1 ", n2=" riley_n2 ", n3=" riley_n3 ")"

* ------------------------------------------------------------------------------
* 4. Multi-Center External Validation, Calibration, DCA & IECV (4 Hospitals)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod38_diag_validation.csv", clear

* Fit development model on Hospitals 1-3 (n = 900)
logit outcome age_z sbp_z lactate_log sofa_score comorb if cohort == "development", nolog
predict double lp_dev, xb
gen double p_orig = invlogit(lp_dev)

* External validation on Hospital 4 (n = 300)
roctab outcome lp_dev if cohort == "external"
scalar ext_auroc = r(area)

* Calibration-in-the-Large (CITL): logit(outcome) = alpha + offset(lp)
logit outcome if cohort == "external", offset(lp_dev) nolog
scalar ext_citl = _b[_cons]

* Logistic recalibration (Calibration Slope + Intercept): logit(outcome) = a + b*lp
logit outcome lp_dev if cohort == "external", nolog
scalar ext_cal_int   = _b[_cons]
scalar ext_cal_slope = _b[lp_dev]

* Optional SSC calibration plot:
*   pmcalplot p_orig outcome if cohort == "external", ci

* Recalibrated predicted probabilities
gen double p_int = invlogit(lp_dev + ext_citl)
gen double p_log = invlogit(ext_cal_int + ext_cal_slope * lp_dev)

* Brier Score & Scaled Brier (IPA)
quietly summarize outcome if cohort == "external"
scalar ext_prev = r(mean)
scalar brier_null = ext_prev * (1 - ext_prev)

foreach m in orig int log {
    gen double sq_`m' = (outcome - p_`m')^2 if cohort == "external"
    quietly summarize sq_`m' if cohort == "external"
    scalar ext_brier_`m' = r(mean)
    scalar ext_ipa_`m'   = 1 - ext_brier_`m' / brier_null
}

* Decision Curve Analysis (DCA) Net Benefit at p_t = 0.10, 0.20, 0.30, 0.40
* (Equivalent to SSC `dca outcome p_orig p_int p_log if cohort == "external", xstop(0.50)`)
foreach lbl in 10 20 30 40 {
    local pt = `lbl' / 100
    local w  = `pt' / (1 - `pt')
    scalar dca_all_`lbl' = ext_prev - (1 - ext_prev) * `w'
    foreach m in orig int log {
        quietly count if cohort == "external"
        local n_e = r(N)
        quietly count if cohort == "external" & outcome == 1 & p_`m' >= `pt'
        local tp_d = r(N)
        quietly count if cohort == "external" & outcome == 0 & p_`m' >= `pt'
        local fp_d = r(N)
        scalar dca_`m'_`lbl' = (`tp_d' / `n_e') - (`fp_d' / `n_e') * `w'
    }
}

* Internal-External Cross-Validation (IECV: Leave-One-Hospital-Out)
forvalues h = 1/4 {
    quietly logit outcome age_z sbp_z lactate_log sofa_score comorb if hospital_id != `h', nolog
    capture drop lp_iecv
    predict double lp_iecv, xb
    quietly roctab outcome lp_iecv if hospital_id == `h'
    scalar iecv_auroc_h`h' = r(area)
    quietly logit outcome if hospital_id == `h', offset(lp_iecv) nolog
    scalar iecv_citl_h`h' = _b[_cons]
    quietly logit outcome lp_iecv if hospital_id == `h', nolog
    scalar iecv_slope_h`h' = _b[lp_iecv]
    di as text "IECV Hospital `h': AUROC=" %6.4f iecv_auroc_h`h' ///
       "  CITL=" %7.4f iecv_citl_h`h' "  Slope=" %6.4f iecv_slope_h`h'
}

log close
