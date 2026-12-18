* ==============================================================================
* Module 06: P-Value Functions, S-Value Functions & Compatibility Curves (Stata)
* Standalone Stata 17+ verification script
* Run from modules/06-pvalue-svalue-functions/:
*     stata-mp -b do code/mod06.do
* ==============================================================================
version 17.0
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod06_compatibility.csv", clear

* ------------------------------------------------------------------------------
* 1. Primary Two-Arm RCT: log(RR) Compatibility Curve & S-Value Function
* ------------------------------------------------------------------------------
quietly count
local n_total = r(N)
quietly count if arm == 1
local n1 = r(N)
quietly count if arm == 0
local n0 = r(N)
quietly summarize mace_event if arm == 1
local e1 = r(sum)
local r1 = r(mean)
quietly summarize mace_event if arm == 0
local e0 = r(sum)
local r0 = r(mean)

local rr_hat     = `r1' / `r0'
local log_rr_hat = ln(`rr_hat')
local se_log_rr  = sqrt((1 - `r1') / `e1' + (1 - `r0') / `e0')

local z_null = `log_rr_hat' / `se_log_rr'
local p_null = 2 * normal(-abs(`z_null'))
local s_null = -ln(`p_null') / ln(2)

local z90 = invnormal(0.95)
local z95 = invnormal(0.975)
local z99 = invnormal(0.995)

local ci90_log_lo = `log_rr_hat' - `z90' * `se_log_rr'
local ci90_log_hi = `log_rr_hat' + `z90' * `se_log_rr'
local ci95_log_lo = `log_rr_hat' - `z95' * `se_log_rr'
local ci95_log_hi = `log_rr_hat' + `z95' * `se_log_rr'
local ci99_log_lo = `log_rr_hat' - `z99' * `se_log_rr'
local ci99_log_hi = `log_rr_hat' + `z99' * `se_log_rr'

* Cross-check with Stata's cs command
cs mace_event arm

* Key compatibility curve evaluations
local p_theta_neg050 = 2 * normal(-abs((`log_rr_hat' - (-0.50)) / `se_log_rr'))
local s_theta_neg050 = -ln(`p_theta_neg050') / ln(2)
local p_theta_neg022 = 2 * normal(-abs((`log_rr_hat' - (-0.22)) / `se_log_rr'))
local s_theta_neg022 = -ln(`p_theta_neg022') / ln(2)
local p_theta_pos025 = 2 * normal(-abs((`log_rr_hat' - 0.25) / `se_log_rr'))
local s_theta_pos025 = -ln(`p_theta_pos025') / ln(2)
local p_theta_pos050 = 2 * normal(-abs((`log_rr_hat' - 0.50) / `se_log_rr'))
local s_theta_pos050 = -ln(`p_theta_pos050') / ln(2)

* Primary RCT TOST against log-RR ROPE [-0.25, +0.25]
local rct_tost_p_lo = 1 - normal((`log_rr_hat' - (-0.25)) / `se_log_rr')
local rct_tost_p_hi = normal((`log_rr_hat' - 0.25) / `se_log_rr')
local rct_tost_p    = max(`rct_tost_p_lo', `rct_tost_p_hi')
local rct_tost_s    = -ln(`rct_tost_p') / ln(2)

* ------------------------------------------------------------------------------
* 2. Secondary Equivalence Trial: 12-Week SBP Change (Welch TOST, [-2.5, +2.5])
* ------------------------------------------------------------------------------
ttest eq_sbp_change, by(eq_arm) unequal

quietly summarize eq_sbp_change if eq_arm == 1
local eq_n1 = r(N)
local eq_mean1 = r(mean)
local eq_sd1 = r(sd)
quietly summarize eq_sbp_change if eq_arm == 0
local eq_n0 = r(N)
local eq_mean0 = r(mean)
local eq_sd0 = r(sd)

local eq_diff = `eq_mean1' - `eq_mean0'
local v1 = (`eq_sd1'^2) / `eq_n1'
local v0 = (`eq_sd0'^2) / `eq_n0'
local eq_se_welch = sqrt(`v1' + `v0')
local eq_df_welch = (`v1' + `v0')^2 / ((`v1'^2)/(`eq_n1' - 1) + (`v0'^2)/(`eq_n0' - 1))

local eq_t_null = `eq_diff' / `eq_se_welch'
local eq_p_null = 2 * ttail(`eq_df_welch', abs(`eq_t_null'))
local eq_s_null = -ln(`eq_p_null') / ln(2)

local t90 = invttail(`eq_df_welch', 0.05)
local t95 = invttail(`eq_df_welch', 0.025)
local t99 = invttail(`eq_df_welch', 0.005)

local eq_ci90_lo = `eq_diff' - `t90' * `eq_se_welch'
local eq_ci90_hi = `eq_diff' + `t90' * `eq_se_welch'
local eq_ci95_lo = `eq_diff' - `t95' * `eq_se_welch'
local eq_ci95_hi = `eq_diff' + `t95' * `eq_se_welch'
local eq_ci99_lo = `eq_diff' - `t99' * `eq_se_welch'
local eq_ci99_hi = `eq_diff' + `t99' * `eq_se_welch'

local eq_tost_t_lo = (`eq_diff' - (-2.5)) / `eq_se_welch'
local eq_tost_p_lo = ttail(`eq_df_welch', `eq_tost_t_lo')
local eq_tost_t_hi = (`eq_diff' - 2.5) / `eq_se_welch'
local eq_tost_p_hi = 1 - ttail(`eq_df_welch', `eq_tost_t_hi')
local eq_tost_p    = max(`eq_tost_p_lo', `eq_tost_p_hi')
local eq_tost_s    = -ln(`eq_tost_p') / ln(2)

* ------------------------------------------------------------------------------
* 3. Break-It Comparison & Compatibility Curve Grid SVG
* ------------------------------------------------------------------------------
local est_small = -0.50
local se_small  = 0.25291
local est_large = -0.10
local se_large  = 0.05146

local break_small_p = 2 * normal(-abs(`est_small' / `se_small'))
local break_small_s = -ln(`break_small_p') / ln(2)
local break_small_ci95_width = 2 * `z95' * `se_small'

local break_large_p = 2 * normal(-abs(`est_large' / `se_large'))
local break_large_s = -ln(`break_large_p') / ln(2)
local break_large_ci95_width = 2 * `z95' * `se_large'

local break_diff_se = sqrt(`se_small'^2 + `se_large'^2)
local break_diff_p  = 2 * normal(-abs((`est_small' - `est_large') / `break_diff_se'))
local break_diff_s  = -ln(`break_diff_p') / ln(2)

* Build 401-point compatibility grid in memory for SVG export and grid metrics
preserve
clear
set obs 401
gen double theta = -1.0 + (_n - 1) * (1.6 / 400)
gen double p_val = 2 * normal(-abs((`log_rr_hat' - theta) / `se_log_rr'))
gen double s_val = -ln(p_val) / ln(2)

quietly summarize p_val
local grid_max_p = r(max)
quietly summarize s_val
local grid_min_s = r(min)
quietly summarize theta if p_val >= 0.05
local grid_ci95_span = r(max) - r(min)

twoway (line p_val theta, lcolor("0 114 178") lwidth(medthick)), ///
    yline(0.05, lpattern(dash) lcolor("213 94 0")) ///
    xline(0, lpattern(dot) lcolor(gs6)) ///
    title("Primary Trial P-Value Compatibility Curve (log-RR)") ///
    xtitle("Hypothesized log(RR)") ytitle("Two-Sided P-Value p(theta)") ///
    graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod06_compatibility_curve.svg", replace
restore

* ------------------------------------------------------------------------------
* 4. Write Parity-Checked JSON (outputs/out_stata.json)
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "n_total": `n_total',"' _n
file write fh `"  "n1": `n1',"' _n
file write fh `"  "n0": `n0',"' _n
file write fh `"  "e1": `e1',"' _n
file write fh `"  "e0": `e0',"' _n
file write fh `"  "r1": "' %9.6f (`r1') "," _n
file write fh `"  "r0": "' %9.6f (`r0') "," _n
file write fh `"  "rr_hat": "' %9.6f (`rr_hat') "," _n
file write fh `"  "log_rr_hat": "' %9.6f (`log_rr_hat') "," _n
file write fh `"  "se_log_rr": "' %9.6f (`se_log_rr') "," _n
file write fh `"  "z_null": "' %9.6f (`z_null') "," _n
file write fh `"  "p_null": "' %9.6f (`p_null') "," _n
file write fh `"  "s_null": "' %9.6f (`s_null') "," _n
file write fh `"  "ci90_log_lo": "' %9.6f (`ci90_log_lo') "," _n
file write fh `"  "ci90_log_hi": "' %9.6f (`ci90_log_hi') "," _n
file write fh `"  "ci90_rr_lo": "' %9.6f (exp(`ci90_log_lo')) "," _n
file write fh `"  "ci90_rr_hi": "' %9.6f (exp(`ci90_log_hi')) "," _n
file write fh `"  "ci95_log_lo": "' %9.6f (`ci95_log_lo') "," _n
file write fh `"  "ci95_log_hi": "' %9.6f (`ci95_log_hi') "," _n
file write fh `"  "ci95_rr_lo": "' %9.6f (exp(`ci95_log_lo')) "," _n
file write fh `"  "ci95_rr_hi": "' %9.6f (exp(`ci95_log_hi')) "," _n
file write fh `"  "ci99_log_lo": "' %9.6f (`ci99_log_lo') "," _n
file write fh `"  "ci99_log_hi": "' %9.6f (`ci99_log_hi') "," _n
file write fh `"  "ci99_rr_lo": "' %9.6f (exp(`ci99_log_lo')) "," _n
file write fh `"  "ci99_rr_hi": "' %9.6f (exp(`ci99_log_hi')) "," _n
file write fh `"  "p_theta_neg050": "' %9.6f (`p_theta_neg050') "," _n
file write fh `"  "s_theta_neg050": "' %9.6f (`s_theta_neg050') "," _n
file write fh `"  "p_theta_neg022": "' %9.6f (`p_theta_neg022') "," _n
file write fh `"  "s_theta_neg022": "' %9.6f (`s_theta_neg022') "," _n
file write fh `"  "p_theta_pos025": "' %9.6f (`p_theta_pos025') "," _n
file write fh `"  "s_theta_pos025": "' %9.6f (`s_theta_pos025') "," _n
file write fh `"  "p_theta_pos050": "' %9.6f (`p_theta_pos050') "," _n
file write fh `"  "s_theta_pos050": "' %9.6f (`s_theta_pos050') "," _n
file write fh `"  "grid_max_p": "' %9.6f (`grid_max_p') "," _n
file write fh `"  "grid_min_s": "' %9.6f (`grid_min_s') "," _n
file write fh `"  "grid_ci95_span": "' %9.6f (`grid_ci95_span') "," _n
file write fh `"  "rct_tost_p_lo": "' %9.6f (`rct_tost_p_lo') "," _n
file write fh `"  "rct_tost_p_hi": "' %9.6f (`rct_tost_p_hi') "," _n
file write fh `"  "rct_tost_p": "' %9.6f (`rct_tost_p') "," _n
file write fh `"  "rct_tost_s": "' %9.6f (`rct_tost_s') "," _n
file write fh `"  "eq_n1": `eq_n1',"' _n
file write fh `"  "eq_n0": `eq_n0',"' _n
file write fh `"  "eq_mean1": "' %9.6f (`eq_mean1') "," _n
file write fh `"  "eq_mean0": "' %9.6f (`eq_mean0') "," _n
file write fh `"  "eq_sd1": "' %9.6f (`eq_sd1') "," _n
file write fh `"  "eq_sd0": "' %9.6f (`eq_sd0') "," _n
file write fh `"  "eq_diff": "' %9.6f (`eq_diff') "," _n
file write fh `"  "eq_se_welch": "' %9.6f (`eq_se_welch') "," _n
file write fh `"  "eq_df_welch": "' %9.6f (`eq_df_welch') "," _n
file write fh `"  "eq_t_null": "' %9.6f (`eq_t_null') "," _n
file write fh `"  "eq_p_null": "' %9.6f (`eq_p_null') "," _n
file write fh `"  "eq_s_null": "' %9.6f (`eq_s_null') "," _n
file write fh `"  "eq_ci90_lo": "' %9.6f (`eq_ci90_lo') "," _n
file write fh `"  "eq_ci90_hi": "' %9.6f (`eq_ci90_hi') "," _n
file write fh `"  "eq_ci95_lo": "' %9.6f (`eq_ci95_lo') "," _n
file write fh `"  "eq_ci95_hi": "' %9.6f (`eq_ci95_hi') "," _n
file write fh `"  "eq_ci99_lo": "' %9.6f (`eq_ci99_lo') "," _n
file write fh `"  "eq_ci99_hi": "' %9.6f (`eq_ci99_hi') "," _n
file write fh `"  "eq_tost_t_lo": "' %9.6f (`eq_tost_t_lo') "," _n
file write fh `"  "eq_tost_p_lo": "' %9.6f (`eq_tost_p_lo') "," _n
file write fh `"  "eq_tost_t_hi": "' %9.6f (`eq_tost_t_hi') "," _n
file write fh `"  "eq_tost_p_hi": "' %9.6f (`eq_tost_p_hi') "," _n
file write fh `"  "eq_tost_p": "' %9.6f (`eq_tost_p') "," _n
file write fh `"  "eq_tost_s": "' %9.6f (`eq_tost_s') "," _n
file write fh `"  "break_small_p": "' %9.6f (`break_small_p') "," _n
file write fh `"  "break_small_s": "' %9.6f (`break_small_s') "," _n
file write fh `"  "break_small_ci95_width": "' %9.6f (`break_small_ci95_width') "," _n
file write fh `"  "break_large_p": "' %9.6f (`break_large_p') "," _n
file write fh `"  "break_large_s": "' %9.6f (`break_large_s') "," _n
file write fh `"  "break_large_ci95_width": "' %9.6f (`break_large_ci95_width') "," _n
file write fh `"  "break_diff_p": "' %9.6f (`break_diff_p') "," _n
file write fh `"  "break_diff_s": "' %9.6f (`break_diff_s') _n
file write fh "}" _n
file close fh

log close
