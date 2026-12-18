*===============================================================================
* Module 15: Epidemiologic Study Design, Measurement Error & Interaction
* Standalone Stata 17/18 + Mata Verification Script
* Reads:  ../../shared/dgp/mod15_epi_design.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json
*===============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod15_epi_design.csv", clear

local SE_KNOWN = 0.78
local SP_KNOWN = 0.88

quietly count
scalar n_total = r(N)
quietly count if d == 1
scalar n_cases = r(N)
quietly summarize t_event
scalar total_py = r(sum)
scalar cum_inc_overall = n_cases / n_total

*-------------------------------------------------------------------------------
* 1. Cohort Rate Ratio (ir), Cumulative Incidence Ratio (cs), & Odds Ratio
*-------------------------------------------------------------------------------
display _n "=== 1. COHORT EPITAB: IR (Rate Ratio) & CS (Risk Ratio / OR) ==="
ir d e_true t_event
scalar cohort_irr_crude = r(irr)

ir d e_true t_event, by(c)
scalar cohort_irr_mh = r(irr)

cs d e_true, or
scalar cohort_rr_crude = r(rr)
scalar cohort_or_crude = r(or)

*-------------------------------------------------------------------------------
* 2. Case-Control Subsets via epitab (cc & mhodds)
*-------------------------------------------------------------------------------
display _n "=== 2A. INCIDENCE-DENSITY CASE-CONTROL (4:1 RISK-SET SAMPLING) ==="
preserve
  * Build long case-control table with frequency weights (cases w=1, controls w=cc_id_ctrl_w)
  tempfile cc_cases cc_ctrls
  keep if d == 1
  gen byte case_ind = 1
  gen long w = 1
  keep case_ind e_true c w
  save `cc_cases', replace
restore
preserve
  keep if cc_id_ctrl_w > 0
  gen byte case_ind = 0
  gen long w = cc_id_ctrl_w
  keep case_ind e_true c w
  append using `cc_cases'
  cc case_ind e_true [fw=w]
  scalar cc_id_or_crude = r(or)
  cc case_ind e_true [fw=w], by(c)
  scalar cc_id_or_mh = r(or)
  mhodds case_ind e_true [fw=w], by(c)
restore

display _n "=== 2B. CUMULATIVE-INCIDENCE CASE-CONTROL (4:1 NON-CASE SAMPLING) ==="
preserve
  keep if d == 1 | cc_cum_ctrl == 1
  cc d e_true
  scalar cc_cum_or_crude = r(or)
  cc d e_true, by(c)
  scalar cc_cum_or_mh = r(or)
restore

display _n "=== 2C. C-MATCHED INCIDENCE-DENSITY CASE-CONTROL (MATCHING PARADOX) ==="
preserve
  tempfile m_cases
  keep if d == 1
  gen byte case_ind = 1
  gen long w = 1
  keep case_ind e_true c w
  save `m_cases', replace
restore
preserve
  keep if cc_match_ctrl_w > 0
  gen byte case_ind = 0
  gen long w = cc_match_ctrl_w
  keep case_ind e_true c w
  append using `m_cases'
  cc case_ind e_true [fw=w]
  scalar cc_match_or_crude = r(or)
  cc case_ind e_true [fw=w], by(c)
  scalar cc_match_or_mh = r(or)
  mhodds case_ind e_true [fw=w], by(c)
restore
scalar cc_match_bias_pct = 100 * (cc_match_or_crude - cc_match_or_mh) / cc_match_or_mh

*-------------------------------------------------------------------------------
* 3. Non-Differential Misclassification & Rogan-Gladen Matrix Inversion
*-------------------------------------------------------------------------------
display _n "=== 3. MISCLASSIFICATION & ROGAN-GLADEN MATRIX INVERSION ==="
quietly summarize e_true
scalar prev_e_true = r(mean)
quietly summarize e_obs
scalar prev_e_obs = r(mean)
scalar prev_e_rg = (prev_e_obs + `SP_KNOWN' - 1) / (`SE_KNOWN' + `SP_KNOWN' - 1)

cs d e_obs, or
scalar obs_rr_naive = r(rr)
scalar obs_or_naive = r(or)

quietly count if d == 1 & e_obs == 1
scalar a_obs = r(N)
quietly count if d == 1 & e_obs == 0
scalar b_obs = r(N)
quietly count if d == 0 & e_obs == 1
scalar c_obs = r(N)
quietly count if d == 0 & e_obs == 0
scalar d_obs = r(N)

scalar det_m = `SE_KNOWN' + `SP_KNOWN' - 1
scalar rg_a_adj = (`SP_KNOWN' * a_obs - (1 - `SP_KNOWN') * b_obs) / det_m
scalar rg_b_adj = (-(1 - `SE_KNOWN') * a_obs + `SE_KNOWN' * b_obs) / det_m
scalar rg_c_adj = (`SP_KNOWN' * c_obs - (1 - `SP_KNOWN') * d_obs) / det_m
scalar rg_d_adj = (-(1 - `SE_KNOWN') * c_obs + `SE_KNOWN' * d_obs) / det_m

scalar rg_rr_adj = (rg_a_adj / (rg_a_adj + rg_c_adj)) / (rg_b_adj / (rg_b_adj + rg_d_adj))
scalar rg_or_adj = (rg_a_adj * rg_d_adj) / (rg_b_adj * rg_c_adj)

*-------------------------------------------------------------------------------
* 4. Break-It: Differential Recall Bias from True Null (RR = 1.0)
*-------------------------------------------------------------------------------
scalar p_e_null = 0.35
scalar n_case_e1 = n_total * cum_inc_overall * p_e_null
scalar n_case_e0 = n_total * cum_inc_overall * (1 - p_e_null)
scalar n_ctrl_e1 = n_total * (1 - cum_inc_overall) * p_e_null
scalar n_ctrl_e0 = n_total * (1 - cum_inc_overall) * (1 - p_e_null)

scalar a_diff = 0.92 * n_case_e1 + 0.06 * n_case_e0
scalar b_diff = 0.08 * n_case_e1 + 0.94 * n_case_e0
scalar c_diff = 0.40 * n_ctrl_e1 + 0.06 * n_ctrl_e0
scalar d_diff = 0.60 * n_ctrl_e1 + 0.94 * n_ctrl_e0

scalar diff_misclass_rr_spurious = (a_diff / (a_diff + c_diff)) / (b_diff / (b_diff + d_diff))
scalar diff_misclass_or_spurious = (a_diff * d_diff) / (b_diff * c_diff)

*-------------------------------------------------------------------------------
* 5. Additive & Multiplicative Interaction via Log-Binomial GLM + nlcom
*-------------------------------------------------------------------------------
display _n "=== 5. INTERACTION: LOG-BINOMIAL GLM & NLCOM (RERI, AP, S, MULT) ==="
gen byte g10 = (e1 == 1 & e2 == 0)
gen byte g01 = (e1 == 0 & e2 == 1)
gen byte g11 = (e1 == 1 & e2 == 1)

glm d_int g10 g01 g11, family(binomial) link(log)

scalar p00 = exp(_b[_cons])
scalar p10 = exp(_b[_cons] + _b[g10])
scalar p01 = exp(_b[_cons] + _b[g01])
scalar p11 = exp(_b[_cons] + _b[g11])
scalar rr10 = exp(_b[g10])
scalar rr01 = exp(_b[g01])
scalar rr11 = exp(_b[g11])

* RERI with Delta-Method SE
nlcom (reri: exp(_b[g11]) - exp(_b[g10]) - exp(_b[g01]) + 1), post
* Reload model for subsequent nlcom calls
quietly glm d_int g10 g01 g11, family(binomial) link(log)

nlcom (reri: exp(_b[g11]) - exp(_b[g10]) - exp(_b[g01]) + 1)
matrix b_reri = r(b)
matrix V_reri = r(V)
scalar reri = b_reri[1,1]
scalar reri_se = sqrt(V_reri[1,1])
scalar reri_ci_lo = reri - invnormal(0.975) * reri_se
scalar reri_ci_hi = reri + invnormal(0.975) * reri_se

* Attributable Proportion (AP)
nlcom (ap: (exp(_b[g11]) - exp(_b[g10]) - exp(_b[g01]) + 1) / exp(_b[g11]))
matrix b_ap = r(b)
matrix V_ap = r(V)
scalar ap = b_ap[1,1]
scalar ap_se = sqrt(V_ap[1,1])
scalar ap_ci_lo = ap - invnormal(0.975) * ap_se
scalar ap_ci_hi = ap + invnormal(0.975) * ap_se

* Synergy Index (S) on log scale for CI
nlcom (log_s: ln((exp(_b[g11]) - 1) / ((exp(_b[g10]) - 1) + (exp(_b[g01]) - 1))))
matrix b_ls = r(b)
matrix V_ls = r(V)
scalar synergy_s = exp(b_ls[1,1])
scalar synergy_log_se = sqrt(V_ls[1,1])
scalar synergy_s_se = synergy_s * synergy_log_se
scalar synergy_ci_lo = exp(b_ls[1,1] - invnormal(0.975) * synergy_log_se)
scalar synergy_ci_hi = exp(b_ls[1,1] + invnormal(0.975) * synergy_log_se)

* Multiplicative Interaction Ratio
nlcom (log_mult: _b[g11] - _b[g10] - _b[g01])
matrix b_lm = r(b)
matrix V_lm = r(V)
scalar mult_ratio = exp(b_lm[1,1])
scalar mult_log_se = sqrt(V_lm[1,1])
scalar mult_p_val = 2 * normal(-abs(b_lm[1,1] / mult_log_se))

*-------------------------------------------------------------------------------
* 6. Export Parity JSON (outputs/out_stata.json)
*-------------------------------------------------------------------------------
file open jf using "outputs/out_stata.json", write replace
file write jf "{" _n
file write jf `"  "n_total": "' %9.0f (n_total) "," _n
file write jf `"  "n_cases": "' %9.0f (n_cases) "," _n
file write jf `"  "cum_inc_overall": "' %12.6f (cum_inc_overall) "," _n
file write jf `"  "total_py": "' %12.4f (total_py) "," _n
file write jf `"  "cohort_irr_crude": "' %12.6f (cohort_irr_crude) "," _n
file write jf `"  "cohort_rr_crude": "' %12.6f (cohort_rr_crude) "," _n
file write jf `"  "cohort_or_crude": "' %12.6f (cohort_or_crude) "," _n
file write jf `"  "cohort_irr_mh": "' %12.6f (cohort_irr_mh) "," _n
file write jf `"  "cc_id_or_crude": "' %12.6f (cc_id_or_crude) "," _n
file write jf `"  "cc_id_or_mh": "' %12.6f (cc_id_or_mh) "," _n
file write jf `"  "cc_cum_or_crude": "' %12.6f (cc_cum_or_crude) "," _n
file write jf `"  "cc_cum_or_mh": "' %12.6f (cc_cum_or_mh) "," _n
file write jf `"  "cc_match_or_crude": "' %12.6f (cc_match_or_crude) "," _n
file write jf `"  "cc_match_or_mh": "' %12.6f (cc_match_or_mh) "," _n
file write jf `"  "cc_match_bias_pct": "' %12.4f (cc_match_bias_pct) "," _n
file write jf `"  "prev_e_true": "' %12.6f (prev_e_true) "," _n
file write jf `"  "prev_e_obs": "' %12.6f (prev_e_obs) "," _n
file write jf `"  "prev_e_rg": "' %12.6f (prev_e_rg) "," _n
file write jf `"  "obs_rr_naive": "' %12.6f (obs_rr_naive) "," _n
file write jf `"  "obs_or_naive": "' %12.6f (obs_or_naive) "," _n
file write jf `"  "rg_a_adj": "' %12.4f (rg_a_adj) "," _n
file write jf `"  "rg_b_adj": "' %12.4f (rg_b_adj) "," _n
file write jf `"  "rg_c_adj": "' %12.4f (rg_c_adj) "," _n
file write jf `"  "rg_d_adj": "' %12.4f (rg_d_adj) "," _n
file write jf `"  "rg_rr_adj": "' %12.6f (rg_rr_adj) "," _n
file write jf `"  "rg_or_adj": "' %12.6f (rg_or_adj) "," _n
file write jf `"  "diff_misclass_rr_spurious": "' %12.6f (diff_misclass_rr_spurious) "," _n
file write jf `"  "diff_misclass_or_spurious": "' %12.6f (diff_misclass_or_spurious) "," _n
file write jf `"  "p00": "' %12.6f (p00) "," _n
file write jf `"  "p10": "' %12.6f (p10) "," _n
file write jf `"  "p01": "' %12.6f (p01) "," _n
file write jf `"  "p11": "' %12.6f (p11) "," _n
file write jf `"  "rr10": "' %12.6f (rr10) "," _n
file write jf `"  "rr01": "' %12.6f (rr01) "," _n
file write jf `"  "rr11": "' %12.6f (rr11) "," _n
file write jf `"  "reri": "' %12.6f (reri) "," _n
file write jf `"  "reri_se": "' %12.6f (reri_se) "," _n
file write jf `"  "reri_ci_lo": "' %12.6f (reri_ci_lo) "," _n
file write jf `"  "reri_ci_hi": "' %12.6f (reri_ci_hi) "," _n
file write jf `"  "ap": "' %12.6f (ap) "," _n
file write jf `"  "ap_se": "' %12.6f (ap_se) "," _n
file write jf `"  "ap_ci_lo": "' %12.6f (ap_ci_lo) "," _n
file write jf `"  "ap_ci_hi": "' %12.6f (ap_ci_hi) "," _n
file write jf `"  "synergy_s": "' %12.6f (synergy_s) "," _n
file write jf `"  "synergy_s_se": "' %12.6f (synergy_s_se) "," _n
file write jf `"  "synergy_ci_lo": "' %12.6f (synergy_ci_lo) "," _n
file write jf `"  "synergy_ci_hi": "' %12.6f (synergy_ci_hi) "," _n
file write jf `"  "mult_ratio": "' %12.6f (mult_ratio) "," _n
file write jf `"  "mult_log_se": "' %12.6f (mult_log_se) "," _n
file write jf `"  "mult_p_val": "' %12.6f (mult_p_val) _n
file write jf "}" _n
file close jf

log close
