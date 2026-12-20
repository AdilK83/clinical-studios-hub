* ==============================================================================
* Module 43 Stata 17/18 Engine:
* Measurement Agreement, Reliability, Correlation Traps & Reverse-Time Diagnostics
* Run from modules/43-agreement-icc-kappa-correlation/:
*     stata-mp -b do code/mod43.do
* ==============================================================================

version 17.0
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Method-Comparison: Pearson r, Lin's CCC, Bland-Altman, OLS, Deming, PB
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod43_agreement_bbr.csv", clear

quietly summarize ref_assay
local mx = r(mean)
local sxx = r(Var)
local n_mc = r(N)

quietly summarize poc_assay
local my = r(mean)
local syy = r(Var)

quietly correlate ref_assay poc_assay, covariance
local sxy = r(cov_12)
quietly correlate ref_assay poc_assay
local mc_pearson_r = r(rho)

local mc_lin_ccc = (2 * `sxy') / (`sxx' + `syy' + (`mx' - `my')^2)
local mc_lin_cb = `mc_lin_ccc' / `mc_pearson_r'

gen double d = poc_assay - ref_assay
gen double m = 0.5 * (poc_assay + ref_assay)
quietly summarize d
local ba_bias = r(mean)
local ba_sd = r(sd)
local ba_loa_low = `ba_bias' - 1.96 * `ba_sd'
local ba_loa_high = `ba_bias' + 1.96 * `ba_sd'
local t_crit = invttail(`n_mc' - 1, 0.025)
local ba_loa_se = `ba_sd' * sqrt(3 / `n_mc')

* Proportional bias regression: d ~ m
regress d m
local ba_prop_slope = _b[m]
local ba_prop_intercept = _b[_cons]

* OLS regression: poc_assay ~ ref_assay
regress poc_assay ref_assay
local ols_slope = _b[ref_assay]
local ols_intercept = _b[_cons]

quietly summarize x_true
local ols_lambda = r(Var) / (r(Var) + 11^2)

* Closed-form Deming regression (delta = 0.35) & Passing-Bablok in Mata
mata:
    x = st_data(., "ref_assay")
    y = st_data(., "poc_assay")
    n = rows(x)
    sxx = variance(x)
    syy = variance(y)
    sxy = quadvariance((x, y))[1, 2]
    delta = 0.35
    dv = syy - delta * sxx
    b_dem = (dv + sqrt(dv^2 + 4 * delta * sxy^2)) / (2 * sxy)
    a_dem = mean(y) - b_dem * mean(x)
    st_numscalar("deming_slope", b_dem)
    st_numscalar("deming_intercept", a_dem)

    // Passing-Bablok (1983) shifted median of pairwise slopes
    slopes = J(n * (n - 1) / 2, 1, .)
    idx = 0
    for (i = 1; i <= n - 1; i++) {
        for (j = i + 1; j <= n; j++) {
            dx = x[j] - x[i]
            if (dx != 0) {
                s = (y[j] - y[i]) / dx
                if (abs(s + 1) >= 1e-12) {
                    idx = idx + 1
                    slopes[idx] = s
                }
            }
        }
    }
    slopes = sort(slopes[1::idx], 1)
    k_neg = sum(slopes :< -1)
    ms = rows(slopes)
    if (mod(ms, 2) == 1) {
        b_pb = slopes[(ms + 1) / 2 + k_neg]
    } else {
        b_pb = 0.5 * (slopes[ms / 2 + k_neg] + slopes[ms / 2 + 1 + k_neg])
    }
    a_pb = mm_median(y :- b_pb * x)
    st_numscalar("pb_slope", b_pb)
    st_numscalar("pb_intercept", a_pb)
end

display "Method Comparison: r=" %6.4f `mc_pearson_r' " CCC=" %6.4f `mc_lin_ccc' ///
        " Bias=" %6.2f `ba_bias' " LoA=[" %6.2f `ba_loa_low' ", " %6.2f `ba_loa_high' "]"
display "Slopes: OLS=" %6.4f `ols_slope' " Deming=" %6.4f scalar(deming_slope) ///
        " Passing-Bablok=" %6.4f scalar(pb_slope) " Lambda=" %6.4f `ols_lambda'

* ------------------------------------------------------------------------------
* 2. Kappa Paradox, Weighted Kappa & Gwet's AC1
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod43_kappa_paradox.csv", clear

foreach scen in Balanced_50pct Rare_5pct {
    preserve
    keep if scenario == "`scen'"
    display "=== Scenario: `scen' ==="
    kap rater_a rater_b
    local k_cohen = r(kappa)
    local po = r(prop_o)
    local pe = r(prop_e)

    quietly count if rater_a == 1
    local pa = r(N) / _N
    quietly count if rater_b == 1
    local pb = r(N) / _N
    local pbar = 0.5 * (`pa' + `pb')
    local eg = 2 * `pbar' * (1 - `pbar')
    local ac1 = (`po' - `eg') / (1 - `eg')
    local pabak = 2 * `po' - 1

    display "Po=" %6.4f `po' " Pe=" %6.4f `pe' " Cohen=" %6.4f `k_cohen' ///
            " PABAK=" %6.4f `pabak' " Gwet_AC1=" %6.4f `ac1'

    * Weighted Kappa (linear & quadratic) on 4-level ordinal score
    kap ordinal_a ordinal_b, wgt(w)
    kap ordinal_a ordinal_b, wgt(w2)
    restore
}

* ------------------------------------------------------------------------------
* 3. Six Shrout-Fleiss / McGraw-Wong ICCs via Stata's official `icc`
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod43_icc_raters.csv", clear
reshape long rater_, i(patient_id) j(rater)
rename rater_ score

* One-way random: ICC(1,1) and ICC(1,k)
icc score patient_id
local icc_1_1 = r(icc_i)
local icc_1_k = r(icc_avg)

* Two-way random, Absolute Agreement: ICC(2,1) and ICC(2,k)
icc score patient_id rater, random absolute
local icc_2_1 = r(icc_i)
local icc_2_k = r(icc_avg)

* Two-way mixed, Consistency: ICC(3,1) and ICC(3,k)
icc score patient_id rater, mixed consistency
local icc_3_1 = r(icc_i)
local icc_3_k = r(icc_avg)

display "ICC(1,1)=" %6.4f `icc_1_1' " ICC(2,1)=" %6.4f `icc_2_1' " ICC(3,1)=" %6.4f `icc_3_1'
display "ICC(1,k)=" %6.4f `icc_1_k' " ICC(2,k)=" %6.4f `icc_2_k' " ICC(3,k)=" %6.4f `icc_3_k'

* ------------------------------------------------------------------------------
* 4. Range Restriction & Correlation Attenuation
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod43_range_restriction.csv", clear
foreach c in Wide_Clinic Narrow_Clinic {
    display "=== Clinic: `c' ==="
    correlate x_biomarker y_outcome if clinic == "`c'"
    regress y_outcome x_biomarker if clinic == "`c'"
}

* ------------------------------------------------------------------------------
* 5. Spectrum-Bias Diagnostic Cohort (Harrell BBR Ch. 19)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod43_spectrum_bbr.csv", clear
gen byte test_pos = (biomarker_x >= 0.5)

foreach h in Mild_Community Tertiary_Hospital {
    display "=== Hospital: `h' ==="
    quietly summarize test_pos if hospital == "`h'" & disease_d == 1
    local se = r(mean)
    quietly summarize test_pos if hospital == "`h'" & disease_d == 0
    local sp = 1 - r(mean)
    display "Sensitivity=" %6.4f `se' " Specificity=" %6.4f `sp'
}

* 3-knot restricted cubic spline basis at 10th, 50th, 90th pooled percentiles
_pctile biomarker_x, p(10 50 90)
local k1 = r(r1)
local k2 = r(r2)
local k3 = r(r3)
gen double rcs_x = (max(0, biomarker_x - `k1')^3 ///
    - ((`k3' - `k1') / (`k3' - `k2')) * max(0, biomarker_x - `k2')^3 ///
    + ((`k2' - `k1') / (`k3' - `k2')) * max(0, biomarker_x - `k3')^3) / ((`k3' - `k1')^2)

logit disease_d biomarker_x rcs_x if hospital == "Mild_Community"
predict double lp_ext, xb
predict double p_ext, pr

* External calibration on Tertiary_Hospital: CITL (offset) and Calibration Slope
logit disease_d if hospital == "Tertiary_Hospital", offset(lp_ext)
logit disease_d lp_ext if hospital == "Tertiary_Hospital"
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "43-agreement-icc-kappa-correlation","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
