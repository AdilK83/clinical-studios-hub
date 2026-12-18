* ==============================================================================
* Module 17: Regression Modeling Strategy, Splines & Missing Data
* Standalone Stata 17/18 + Mata Verification Script
* Reads frozen DGP CSVs:
*   ../../shared/dgp/mod17_rms_missing.csv
*   ../../shared/dgp/mod17_missing.csv
* Uses: mkspline, cubic | logit | mi impute regress | mi estimate
* Writes:
*   outputs/stata_log.txt
*   outputs/out_stata.json
*   outputs/stata_figs/mod17_rcs_potassium.svg
* ==============================================================================

version 17.0
clear all
set more off
set seed 2026

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Load complete frozen dataset & construct 4-knot Harrell RCS (mkspline, cubic)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod17_rms_missing.csv", clear varnames(1)

quietly count
local N = r(N)
quietly count if y == 1
local EVENTS = r(N)
local EVRATE = `EVENTS' / `N'

gen double egfr10 = egfr / 10.0
gen byte k_hi = (potassium > 5.0)

* Compute 5th, 35th, 65th, 95th percentiles matching R type=7
_pctile potassium, percentiles(5 35 65 95)
local t1 = r(r1)
local t2 = r(r2)
local t3 = r(r3)
local t4 = r(r4)

* Harrell 4-knot Restricted Cubic Spline via mkspline, cubic
mkspline k_rcs = potassium, cubic knots(`t1' `t2' `t3' `t4')

* ------------------------------------------------------------------------------
* 2. Fit & compare Dichotomized (K > 5.0), Linear, and 4-Knot RCS models
* ------------------------------------------------------------------------------
logit y k_hi egfr10 age bmi sbp log_crp diabetes treatment
local dich_ll = e(ll)
local dich_aic = -2 * e(ll) + 2 * e(rank)
local dich_beta_k_hi = _b[k_hi]
predict double p_dich, pr
gen double brier_d = (y - p_dich)^2
quietly summarize brier_d, meanonly
local dich_brier = r(mean)
quietly roctab y p_dich
local dich_c = r(area)

logit y potassium egfr10 age bmi sbp log_crp diabetes treatment
local lin_ll = e(ll)
local lin_aic = -2 * e(ll) + 2 * e(rank)
local lin_beta_k = _b[potassium]
predict double p_lin, pr
gen double brier_l = (y - p_lin)^2
quietly summarize brier_l, meanonly
local lin_brier = r(mean)
quietly roctab y p_lin
local lin_c = r(area)

logit y k_rcs1 k_rcs2 k_rcs3 egfr10 age bmi sbp log_crp diabetes treatment
local rcs_ll = e(ll)
local rcs_aic = -2 * e(ll) + 2 * e(rank)
local oracle_beta_egfr10 = _b[egfr10]
local oracle_se_egfr10   = _se[egfr10]
predict double p_rcs, pr
gen double brier_r = (y - p_rcs)^2
quietly summarize brier_r, meanonly
local rcs_brier = r(mean)
quietly roctab y p_rcs
local rcs_c = r(area)

* Nonlinearity chunk test (LRT: RCS vs Linear, df = 2)
local rcs_lrt_nonlin = 2 * (`rcs_ll' - `lin_ll')
local rcs_p_nonlin   = chi2tail(2, `rcs_lrt_nonlin')

* Save high-contrast Okabe-Ito RCS curve SVG
twoway (lowess y potassium, bwidth(0.45) lcolor("213 94 0") lpattern(dash) lwidth(medthick)) ///
       (line p_rcs potassium, sort lcolor("0 114 178") lwidth(thick)), ///
       graphregion(color(white)) plotregion(color(white)) ///
       xtitle("Serum Potassium (mEq/L)") ytitle("Predicted 30-Day Mortality Probability") ///
       title("4-Knot Restricted Cubic Spline vs. Local Mortality Trend") ///
       legend(order(1 "Observed Lowess" 2 "4-Knot RCS (mkspline, cubic)") region(lcolor(none)))
graph export "outputs/stata_figs/mod17_rcs_potassium.svg", replace

* ------------------------------------------------------------------------------
* 3. Optimism-Corrected Bootstrap Internal Validation (B = 200)
* ------------------------------------------------------------------------------
tempname posth
tempfile bootres
postfile `posth' double(opt_c opt_brier cal_slope) using `bootres', replace

preserve
forvalues b = 1/200 {
    restore, preserve
    bsample
    quietly logit y k_rcs1 k_rcs2 k_rcs3 egfr10 age bmi sbp log_crp diabetes treatment
    predict double pb, pr
    quietly roctab y pb
    local c_boot = r(area)
    gen double brb = (y - pb)^2
    quietly summarize brb, meanonly
    local br_boot = r(mean)

    * Evaluate bootstrap model on original cohort
    matrix bhat = e(b)
    restore, preserve
    matrix score double eta_orig = bhat
    gen double p_orig = invlogit(eta_orig)
    quietly roctab y p_orig
    local c_orig = r(area)
    gen double bro = (y - p_orig)^2
    quietly summarize bro, meanonly
    local br_orig = r(mean)
    quietly logit y eta_orig
    local cslope = _b[eta_orig]

    post `posth' (`=`c_boot' - `c_orig'') (`=`br_orig' - `br_boot'') (`cslope')
}
restore
postclose `posth'

preserve
use `bootres', clear
quietly summarize opt_c, meanonly
local boot_opt_c = r(mean)
quietly summarize opt_brier, meanonly
local boot_opt_brier = r(mean)
quietly summarize cal_slope, meanonly
local boot_cal_slope = r(mean)
restore

local boot_c_corr = `rcs_c' - `boot_opt_c'
local boot_br_corr = `rcs_brier' + `boot_opt_brier'

* ------------------------------------------------------------------------------
* 4. Multiple Imputation (m = 10) via mi impute regress & mi estimate (Rubin's Rules)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod17_missing.csv", clear varnames(1)
mkspline k_rcs = potassium, cubic knots(`t1' `t2' `t3' `t4')

quietly summarize egfr
local oracle_mean_egfr = r(mean)
local oracle_se_mean_egfr = r(sd) / sqrt(r(N))

* Helper routine for MCAR, MAR, MNAR
foreach mech in mcar mar mnar {
    preserve
    quietly summarize egfr_`mech'
    local cc_`mech'_mean = r(mean)
    local cc_`mech'_se_mean = r(sd) / sqrt(r(N))

    gen double egfr10_cc = egfr_`mech' / 10.0
    quietly logit y k_rcs1 k_rcs2 k_rcs3 egfr10_cc age bmi sbp log_crp diabetes treatment
    local cc_`mech'_beta = _b[egfr10_cc]
    local cc_`mech'_se_beta = _se[egfr10_cc]

    * Single Mean Imputation
    gen double egfr_si = cond(missing(egfr_`mech'), `cc_`mech'_mean', egfr_`mech')
    quietly summarize egfr_si
    local si_`mech'_mean = r(mean)
    local si_`mech'_se_mean = r(sd) / sqrt(r(N))
    gen double egfr10_si = egfr_si / 10.0
    quietly logit y k_rcs1 k_rcs2 k_rcs3 egfr10_si age bmi sbp log_crp diabetes treatment
    local si_`mech'_beta = _b[egfr10_si]
    local si_`mech'_se_beta = _se[egfr10_si]

    * Multiple Imputation (m = 10, congenial normal linear regression including Y & RCS(K))
    mi set flong
    mi register imputed egfr_`mech'
    mi impute regress egfr_`mech' age bmi k_rcs1 k_rcs2 k_rcs3 sbp log_crp diabetes treatment y, add(10) rseed(2026)

    mi estimate: mean egfr_`mech'
    matrix b_m = e(b_mi)
    matrix V_m = e(V_mi)
    matrix fmi_m = e(fmi_mi)
    local mi_`mech'_mean = b_m[1,1]
    local mi_`mech'_se_mean = sqrt(V_m[1,1])
    local mi_`mech'_fmi_mean = fmi_m[1,1]

    mi passive: gen double egfr10_mi = egfr_`mech' / 10.0
    mi estimate: logit y k_rcs1 k_rcs2 k_rcs3 egfr10_mi age bmi sbp log_crp diabetes treatment
    matrix b_b = e(b_mi)
    matrix V_b = e(V_mi)
    matrix W_b = e(W_mi)
    matrix B_b = e(B_mi)
    matrix fmi_b = e(fmi_mi)
    local idx_eg = colnumb(b_b, "egfr10_mi")
    local mi_`mech'_beta = b_b[1,`idx_eg']
    local mi_`mech'_se_beta = sqrt(V_b[`idx_eg',`idx_eg'])
    local mi_`mech'_W_beta = W_b[`idx_eg',`idx_eg']
    local mi_`mech'_B_beta = B_b[`idx_eg',`idx_eg']
    local mi_`mech'_T_beta = V_b[`idx_eg',`idx_eg']
    local mi_`mech'_fmi_beta = fmi_b[1,`idx_eg']
    restore
}

* ------------------------------------------------------------------------------
* 5. Export JSON parity artifact via file write
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "n": `N',"' _n
file write fh `"  "events": `EVENTS',"' _n
file write fh `"  "event_rate": `=round(`EVRATE', 1e-6)',"' _n
file write fh `"  "knot1": `=round(`t1', 1e-6)',"' _n
file write fh `"  "knot2": `=round(`t2', 1e-6)',"' _n
file write fh `"  "knot3": `=round(`t3', 1e-6)',"' _n
file write fh `"  "knot4": `=round(`t4', 1e-6)',"' _n
file write fh `"  "dich_ll": `=round(`dich_ll', 1e-6)',"' _n
file write fh `"  "dich_aic": `=round(`dich_aic', 1e-6)',"' _n
file write fh `"  "dich_brier": `=round(`dich_brier', 1e-6)',"' _n
file write fh `"  "dich_c_index": `=round(`dich_c', 1e-6)',"' _n
file write fh `"  "lin_ll": `=round(`lin_ll', 1e-6)',"' _n
file write fh `"  "lin_aic": `=round(`lin_aic', 1e-6)',"' _n
file write fh `"  "lin_brier": `=round(`lin_brier', 1e-6)',"' _n
file write fh `"  "lin_c_index": `=round(`lin_c', 1e-6)',"' _n
file write fh `"  "rcs_ll": `=round(`rcs_ll', 1e-6)',"' _n
file write fh `"  "rcs_aic": `=round(`rcs_aic', 1e-6)',"' _n
file write fh `"  "rcs_brier": `=round(`rcs_brier', 1e-6)',"' _n
file write fh `"  "rcs_c_index": `=round(`rcs_c', 1e-6)',"' _n
file write fh `"  "rcs_lrt_nonlin": `=round(`rcs_lrt_nonlin', 1e-6)',"' _n
file write fh `"  "boot_opt_c": `=round(`boot_opt_c', 1e-6)',"' _n
file write fh `"  "boot_c_corrected": `=round(`boot_c_corr', 1e-6)',"' _n
file write fh `"  "boot_cal_slope": `=round(`boot_cal_slope', 1e-6)',"' _n
file write fh `"  "mi_mar_mean": `=round(`mi_mar_mean', 1e-6)',"' _n
file write fh `"  "mi_mar_se_mean": `=round(`mi_mar_se_mean', 1e-6)',"' _n
file write fh `"  "mi_mar_beta": `=round(`mi_mar_beta', 1e-6)',"' _n
file write fh `"  "mi_mar_se_beta": `=round(`mi_mar_se_beta', 1e-6)'"' _n
file write fh "}" _n
file close fh

display as result "Module 17 Stata verification completed successfully."
log close
