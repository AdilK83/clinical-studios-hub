* ==============================================================================
* Module 16: Clinical Trial Architecture, Baseline Adjustment & Sequential Testing
* Standalone Stata 17/18 Verification Script
* Reads:  ../../shared/dgp/mod16_trial_design.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
* Usage:  Run from modules/16-trial-design-sequential/ via:
*           stata-mp -b do code/mod16.do
* ==============================================================================
version 17.0
clear all
set more off

capture mkdir outputs
capture mkdir outputs/stata_figs
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod16_trial_design.csv", clear varnames(1)

* ------------------------------------------------------------------------------
* 1. Parallel-Group RCT: Post-Score vs. Change-Score vs. ANCOVA & RTM
* ------------------------------------------------------------------------------
preserve
keep if cohort == "parallel_rct"
destring treat y0 y1, replace

gen double delta = y1 - y0
quietly count
local rct_n = r(N)
quietly count if treat == 1
local rct_n_treat = r(N)
quietly count if treat == 0
local rct_n_ctrl = r(N)

quietly summarize y0 if treat == 1
local y0_m1 = r(mean)
local y0_v1 = r(Var)
quietly summarize y0 if treat == 0
local y0_m0 = r(mean)
local y0_v0 = r(Var)
local rct_y0_diff = `y0_m1' - `y0_m0'
local rct_y0_smd  = `rct_y0_diff' / sqrt(0.5 * (`y0_v1' + `y0_v0'))

quietly ttest y0, by(treat)
local rct_y0_t_pval = r(p)

quietly correlate y0 y1 if treat == 0
local rct_corr_ctrl = r(rho)

quietly regress y0 treat
predict double r_y0, residuals
quietly regress y1 treat
predict double r_y1, residuals
quietly correlate r_y0 r_y1
local rct_corr_pooled = r(rho)

* Estimator 1: Post-score
regress y1 treat
local post_est   = _b[treat]
local post_se    = _se[treat]
local post_t     = _b[treat] / _se[treat]
local tc_post    = invttail(e(df_r), 0.025)
local post_ci_lo = `post_est' - `tc_post' * `post_se'
local post_ci_hi = `post_est' + `tc_post' * `post_se'

* Estimator 2: Change-score
regress delta treat
local change_est   = _b[treat]
local change_se    = _se[treat]
local change_t     = _b[treat] / _se[treat]
local tc_ch        = invttail(e(df_r), 0.025)
local change_ci_lo = `change_est' - `tc_ch' * `change_se'
local change_ci_hi = `change_est' + `tc_ch' * `change_se'

* Estimator 3: ANCOVA (Pre-specified baseline adjustment)
regress y1 treat y0
local ancova_est     = _b[treat]
local ancova_se      = _se[treat]
local ancova_t       = _b[treat] / _se[treat]
local ancova_beta_y0 = _b[y0]
local tc_anc         = invttail(e(df_r), 0.025)
local ancova_ci_lo   = `ancova_est' - `tc_anc' * `ancova_se'
local ancova_ci_hi   = `ancova_est' + `tc_anc' * `ancova_se'

local rel_var_ancova_vs_post   = (`ancova_se' / `post_se')^2
local rel_var_ancova_vs_change = (`ancova_se' / `change_se')^2
local rel_var_change_vs_post   = (`change_se' / `post_se')^2

* Regression to the Mean in screened controls (y0 >= 160, treat == 0)
quietly summarize y0 if treat == 0 & y0 >= 160
local rtm_n_screened = r(N)
local rtm_y0_mean    = r(mean)
quietly summarize y1 if treat == 0 & y0 >= 160
local rtm_y1_mean    = r(mean)
quietly summarize delta if treat == 0 & y0 >= 160
local rtm_mean_shift = r(mean)

* Diagnostic scatter: ANCOVA parallel slopes on clean white background
twoway (scatter y1 y0 if treat == 0, mcolor("0 114 178%55") msymbol(Oh)) ///
       (scatter y1 y0 if treat == 1, mcolor("213 94 0%55") msymbol(O))   ///
       (lfit y1 y0 if treat == 0, lcolor("0 114 178") lwidth(medthick))  ///
       (lfit y1 y0 if treat == 1, lcolor("213 94 0") lwidth(medthick)),  ///
       graphregion(color(white)) plotregion(color(white))                ///
       xtitle("Baseline SBP y0 (mmHg)") ytitle("Follow-Up SBP y1 (mmHg)") ///
       title("Parallel RCT: Baseline vs. Follow-Up SBP (ANCOVA)")        ///
       legend(order(1 "Control (A=0)" 2 "Treated (A=1)") region(lcolor(none)))
graph export "outputs/stata_figs/mod16_ancova.svg", replace
restore

* ------------------------------------------------------------------------------
* 2. NNT Instability Across Baseline Risks (Senn's Critique)
* ------------------------------------------------------------------------------
local rr_est    = 0.75
local se_log_rr = 0.10
local z975      = invnormal(0.975)
local rr_ci_lo  = exp(ln(`rr_est') - `z975' * `se_log_rr')
local rr_ci_hi  = exp(ln(`rr_est') + `z975' * `se_log_rr')

foreach tag in 05 20 40 {
    local p0 = 0.`tag'
    local arr_`tag'   = `p0' * (1 - `rr_est')
    local nnt_`tag'   = 1 / `arr_`tag''
    local nntlo_`tag' = 1 / (`p0' * (1 - `rr_ci_lo'))
    local nnthi_`tag' = 1 / (`p0' * (1 - `rr_ci_hi'))
}

* ------------------------------------------------------------------------------
* 3. 2x2 Crossover Trial Cohort (n = 80): regress, pkcross note & mixed model
* ------------------------------------------------------------------------------
preserve
keep if cohort == "crossover_2x2"
destring y_p1 y_p2, replace
gen byte is_ab = (seq == "AB")
gen double d = y_p1 - y_p2
gen double s = y_p1 + y_p2
quietly count
local xo_n = r(N)

* Hills-Armitage / Grizzle within-subject crossover estimator
regress d is_ab
local xo_tau_est = 0.5 * _b[is_ab]
local xo_tau_se  = 0.5 * _se[is_ab]

quietly summarize d if is_ab == 1
local d_ab_m = r(mean)
quietly summarize d if is_ab == 0
local d_ba_m = r(mean)
local xo_period_est = -0.5 * (`d_ab_m' + `d_ba_m')
local xo_period_se  = `xo_tau_se'

* Grizzle between-subject carryover test on subject totals s = y_p1 + y_p2
regress s is_ab
local xo_carry_est  = _b[is_ab]
local xo_carry_se   = _se[is_ab]
local xo_carry_t    = _b[is_ab] / _se[is_ab]
local xo_carry_pval = 2 * ttail(e(df_r), abs(`xo_carry_t'))

* Period-1-only parallel estimator (unbiased under carryover, higher variance)
regress y_p1 is_ab
local xo_p1_est = _b[is_ab]
local xo_p1_se  = _se[is_ab]

* Equivalent long-format mixed model (and pkcross syntax verification)
reshape long y_p, i(subject_id) j(period)
gen byte treat_xo = (seq == "AB" & period == 1) | (seq == "BA" & period == 2)
gen byte seq_num  = cond(seq == "AB", 1, 2)
* Standard 2x2 crossover mixed-effects model (ignoring carryover, matches Hills-Armitage):
mixed y_p i.treat_xo i.period || subject_id:, reml
* Native Stata crossover ANOVA command (Stata 17/18):
* pkcross y_p, sequence(seq_num) period(period) treatment(treat_xo) id(subject_id)
restore

* ------------------------------------------------------------------------------
* 4. Group-Sequential Null Stream (M = 1000, K = 5) & Stata 18 gsbounds syntax
* ------------------------------------------------------------------------------
preserve
keep if cohort == "seq_null"
destring z_look1 z_look2 z_look3 z_look4 z_look5, replace
quietly count
local seq_m_trials = r(N)

* Stata 18 native group-sequential boundary verification (syntax check):
* gsbounds, efficacy(obfleming) nlooks(5) alpha(0.05)
* gsbounds, efficacy(pocock)    nlooks(5) alpha(0.05)

gen byte hit_u1 = abs(z_look1) > `z975'
gen byte hit_u2 = hit_u1 | (abs(z_look2) > `z975')
gen byte hit_u3 = hit_u2 | (abs(z_look3) > `z975')
gen byte hit_u4 = hit_u3 | (abs(z_look4) > `z975')
gen byte hit_u5 = hit_u4 | (abs(z_look5) > `z975')

forvalues k = 1/5 {
    quietly summarize hit_u`k'
    local seq_cum_u`k' = r(mean)
}
local seq_alpha_unadj = `seq_cum_u5'

gen byte hit_poc = (abs(z_look1) > 2.4132) | (abs(z_look2) > 2.4132) | ///
                   (abs(z_look3) > 2.4132) | (abs(z_look4) > 2.4132) | ///
                   (abs(z_look5) > 2.4132)
quietly summarize hit_poc
local seq_alpha_pocock = r(mean)

gen byte hit_obf = (abs(z_look1) > 2.0401*sqrt(5/1)) | ///
                   (abs(z_look2) > 2.0401*sqrt(5/2)) | ///
                   (abs(z_look3) > 2.0401*sqrt(5/3)) | ///
                   (abs(z_look4) > 2.0401*sqrt(5/4)) | ///
                   (abs(z_look5) > 2.0401*sqrt(5/5))
quietly summarize hit_obf
local seq_alpha_obf = r(mean)
restore

* ------------------------------------------------------------------------------
* 5. Write Parity JSON (outputs/out_stata.json)
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "rct_n": `rct_n',"' _n
file write fh `"  "rct_n_treat": `rct_n_treat',"' _n
file write fh `"  "rct_n_ctrl": `rct_n_ctrl',"' _n
file write fh `"  "rct_y0_mean_treat": "' %12.6f (`y0_m1') "," _n
file write fh `"  "rct_y0_mean_ctrl": "'  %12.6f (`y0_m0') "," _n
file write fh `"  "rct_y0_diff": "'       %12.6f (`rct_y0_diff') "," _n
file write fh `"  "rct_y0_smd": "'        %12.6f (`rct_y0_smd') "," _n
file write fh `"  "rct_y0_t_pval": "'     %12.6f (`rct_y0_t_pval') "," _n
file write fh `"  "rct_corr_y0_y1_ctrl": "'   %12.6f (`rct_corr_ctrl') "," _n
file write fh `"  "rct_corr_y0_y1_pooled": "' %12.6f (`rct_corr_pooled') "," _n
file write fh `"  "post_est": "'          %12.6f (`post_est') "," _n
file write fh `"  "post_se": "'           %12.6f (`post_se') "," _n
file write fh `"  "post_ci_lo": "'        %12.6f (`post_ci_lo') "," _n
file write fh `"  "post_ci_hi": "'        %12.6f (`post_ci_hi') "," _n
file write fh `"  "post_t": "'            %12.6f (`post_t') "," _n
file write fh `"  "change_est": "'        %12.6f (`change_est') "," _n
file write fh `"  "change_se": "'         %12.6f (`change_se') "," _n
file write fh `"  "change_ci_lo": "'      %12.6f (`change_ci_lo') "," _n
file write fh `"  "change_ci_hi": "'      %12.6f (`change_ci_hi') "," _n
file write fh `"  "change_t": "'          %12.6f (`change_t') "," _n
file write fh `"  "ancova_est": "'        %12.6f (`ancova_est') "," _n
file write fh `"  "ancova_se": "'         %12.6f (`ancova_se') "," _n
file write fh `"  "ancova_ci_lo": "'      %12.6f (`ancova_ci_lo') "," _n
file write fh `"  "ancova_ci_hi": "'      %12.6f (`ancova_ci_hi') "," _n
file write fh `"  "ancova_t": "'          %12.6f (`ancova_t') "," _n
file write fh `"  "ancova_beta_y0": "'    %12.6f (`ancova_beta_y0') "," _n
file write fh `"  "rel_var_ancova_vs_post": "'   %12.6f (`rel_var_ancova_vs_post') "," _n
file write fh `"  "rel_var_ancova_vs_change": "' %12.6f (`rel_var_ancova_vs_change') "," _n
file write fh `"  "rel_var_change_vs_post": "'   %12.6f (`rel_var_change_vs_post') "," _n
file write fh `"  "rtm_n_screened": `rtm_n_screened',"' _n
file write fh `"  "rtm_y0_mean": "'       %12.6f (`rtm_y0_mean') "," _n
file write fh `"  "rtm_y1_mean": "'       %12.6f (`rtm_y1_mean') "," _n
file write fh `"  "rtm_mean_shift": "'    %12.6f (`rtm_mean_shift') "," _n
file write fh `"  "nnt_rr_est": "'        %12.6f (`rr_est') "," _n
file write fh `"  "nnt_rr_ci_lo": "'      %12.6f (`rr_ci_lo') "," _n
file write fh `"  "nnt_rr_ci_hi": "'      %12.6f (`rr_ci_hi') "," _n
file write fh `"  "nnt_arr_p05": "'       %12.6f (`arr_05') "," _n
file write fh `"  "nnt_est_p05": "'       %12.6f (`nnt_05') "," _n
file write fh `"  "nnt_ci_lo_p05": "'     %12.6f (`nntlo_05') "," _n
file write fh `"  "nnt_ci_hi_p05": "'     %12.6f (`nnthi_05') "," _n
file write fh `"  "nnt_arr_p20": "'       %12.6f (`arr_20') "," _n
file write fh `"  "nnt_est_p20": "'       %12.6f (`nnt_20') "," _n
file write fh `"  "nnt_ci_lo_p20": "'     %12.6f (`nntlo_20') "," _n
file write fh `"  "nnt_ci_hi_p20": "'     %12.6f (`nnthi_20') "," _n
file write fh `"  "nnt_arr_p40": "'       %12.6f (`arr_40') "," _n
file write fh `"  "nnt_est_p40": "'       %12.6f (`nnt_40') "," _n
file write fh `"  "nnt_ci_lo_p40": "'     %12.6f (`nntlo_40') "," _n
file write fh `"  "nnt_ci_hi_p40": "'     %12.6f (`nnthi_40') "," _n
file write fh `"  "xo_n": `xo_n',"' _n
file write fh `"  "xo_tau_est": "'        %12.6f (`xo_tau_est') "," _n
file write fh `"  "xo_tau_se": "'         %12.6f (`xo_tau_se') "," _n
file write fh `"  "xo_period_est": "'     %12.6f (`xo_period_est') "," _n
file write fh `"  "xo_period_se": "'      %12.6f (`xo_period_se') "," _n
file write fh `"  "xo_carry_est": "'      %12.6f (`xo_carry_est') "," _n
file write fh `"  "xo_carry_se": "'       %12.6f (`xo_carry_se') "," _n
file write fh `"  "xo_carry_t": "'        %12.6f (`xo_carry_t') "," _n
file write fh `"  "xo_carry_pval": "'     %12.6f (`xo_carry_pval') "," _n
file write fh `"  "xo_p1_est": "'         %12.6f (`xo_p1_est') "," _n
file write fh `"  "xo_p1_se": "'          %12.6f (`xo_p1_se') "," _n
file write fh `"  "seq_m_trials": `seq_m_trials',"' _n
file write fh `"  "seq_cum_unadj_k1": "'  %12.6f (`seq_cum_u1') "," _n
file write fh `"  "seq_cum_unadj_k2": "'  %12.6f (`seq_cum_u2') "," _n
file write fh `"  "seq_cum_unadj_k3": "'  %12.6f (`seq_cum_u3') "," _n
file write fh `"  "seq_cum_unadj_k4": "'  %12.6f (`seq_cum_u4') "," _n
file write fh `"  "seq_cum_unadj_k5": "'  %12.6f (`seq_cum_u5') "," _n
file write fh `"  "seq_alpha_unadj": "'   %12.6f (`seq_alpha_unadj') "," _n
file write fh `"  "seq_alpha_pocock": "'  %12.6f (`seq_alpha_pocock') "," _n
file write fh `"  "seq_alpha_obf": "'     %12.6f (`seq_alpha_obf') _n
file write fh "}" _n
file close fh

log close
