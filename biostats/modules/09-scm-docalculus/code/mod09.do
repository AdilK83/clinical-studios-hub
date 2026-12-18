* ==============================================================================
* Module 09: Structural Causal Models, Do-Calculus & Identification
* Standalone Stata 17/18 Verification Script
* Run from modules/09-scm-docalculus/:
*     stata-mp -b do code/mod09.do
* ==============================================================================

clear all
set more off
capture log close
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod09_causal_dags.csv", clear
local n_obs = _N

* --- DAG A: Confounding (Fork) + Negative Control ---
regress y_conf x_conf
local dagA_naive_ate = _b[x_conf]
local dagA_naive_se  = _se[x_conf]

regress y_conf x_conf c_conf
local dagA_adj_ols_ate = _b[x_conf]
local dagA_adj_ols_se  = _se[x_conf]

* Regression Adjustment (back-door standardization)
teffects ra (y_conf c_conf) (x_conf), ate
matrix b_ra = e(b)
local dagA_ra_ate = b_ra[1,1]

* Inverse Probability Weighting (Hajek / normalized IPW)
teffects ipw (y_conf) (x_conf c_conf, logit), ate
matrix b_ipw = e(b)
local dagA_ipw_ate = b_ipw[1,1]

* Propensity score overlap diagnostics
quietly logit x_conf c_conf
predict double ps_hat, pr
quietly summarize ps_hat
local dagA_ps_min = r(min)
local dagA_ps_max = r(max)

* Negative control outcome falsification
quietly regress y_neg_ctrl x_conf
local dagA_neg_ctrl_naive = _b[x_conf]
quietly regress y_neg_ctrl x_conf c_conf
local dagA_neg_ctrl_adj = _b[x_conf]

* --- DAG B: Mediation (Chain + Direct) ---
regress y_med x_med
local dagB_proper_total_ate = _b[x_med]
local dagB_proper_total_se  = _se[x_med]

regress y_med x_med m_med
local dagB_overadj_med_ate = _b[x_med]
local dagB_overadj_med_se  = _se[x_med]
local b_m_on_y = _b[m_med]

quietly regress m_med x_med
local dagB_indirect_est = _b[x_med] * `b_m_on_y'

* --- DAG C: Collider / ICU Obesity Paradox ---
quietly summarize h_icu
local dagC_icu_share = r(mean)

regress y_coll x_coll
local dagC_proper_unadj_ate = _b[x_coll]
local dagC_proper_unadj_se  = _se[x_coll]

regress y_coll x_coll if h_icu == 1
local dagC_icu_restricted_ate = _b[x_coll]
local dagC_icu_restricted_se  = _se[x_coll]

regress y_coll x_coll h_icu
local dagC_adj_collider_ate = _b[x_coll]
local dagC_adj_collider_se  = _se[x_coll]

quietly correlate x_coll u_frailty
local dagC_corr_xu_all = r(rho)
quietly correlate x_coll u_frailty if h_icu == 1
local dagC_corr_xu_icu = r(rho)

* --- DAG D1: M-Bias (Pre-Treatment Collider) ---
regress y_mbias x_mbias
local dagD1_proper_unadj_ate = _b[x_mbias]
local dagD1_proper_unadj_se  = _se[x_mbias]

regress y_mbias x_mbias m_node
local dagD1_wrong_mbias_ate = _b[x_mbias]
local dagD1_wrong_mbias_se  = _se[x_mbias]

quietly correlate u1_mbias u2_mbias
local dagD1_corr_u1u2_all = r(rho)

* --- DAG D2: Front-Door Criterion ---
regress y_fd x_fd
local dagD2_naive_ate = _b[x_fd]
local dagD2_naive_se  = _se[x_fd]

regress z_fd x_fd
local dagD2_fd_stage1_alpha = _b[x_fd]

regress y_fd z_fd x_fd
local dagD2_fd_stage2_beta = _b[z_fd]
local dagD2_frontdoor_ate = `dagD2_fd_stage1_alpha' * `dagD2_fd_stage2_beta'

* --- Export Parity JSON (outputs/out_stata.json) ---
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "n": `n_obs',"' _n
file write `fh' `"  "dagA_true_ate": -2.000000,"' _n
file write `fh' `"  "dagA_naive_ate": "' %9.6f (`dagA_naive_ate') `","' _n
file write `fh' `"  "dagA_naive_se": "' %9.6f (`dagA_naive_se') `","' _n
file write `fh' `"  "dagA_adj_ols_ate": "' %9.6f (`dagA_adj_ols_ate') `","' _n
file write `fh' `"  "dagA_adj_ols_se": "' %9.6f (`dagA_adj_ols_se') `","' _n
file write `fh' `"  "dagA_ra_ate": "' %9.6f (`dagA_ra_ate') `","' _n
file write `fh' `"  "dagA_ipw_ate": "' %9.6f (`dagA_ipw_ate') `","' _n
file write `fh' `"  "dagA_ps_min": "' %9.6f (`dagA_ps_min') `","' _n
file write `fh' `"  "dagA_ps_max": "' %9.6f (`dagA_ps_max') `","' _n
file write `fh' `"  "dagA_neg_ctrl_naive": "' %9.6f (`dagA_neg_ctrl_naive') `","' _n
file write `fh' `"  "dagA_neg_ctrl_adj": "' %9.6f (`dagA_neg_ctrl_adj') `","' _n
file write `fh' `"  "dagB_true_total_ate": 3.500000,"' _n
file write `fh' `"  "dagB_true_direct_ate": 0.800000,"' _n
file write `fh' `"  "dagB_proper_total_ate": "' %9.6f (`dagB_proper_total_ate') `","' _n
file write `fh' `"  "dagB_proper_total_se": "' %9.6f (`dagB_proper_total_se') `","' _n
file write `fh' `"  "dagB_overadj_med_ate": "' %9.6f (`dagB_overadj_med_ate') `","' _n
file write `fh' `"  "dagB_overadj_med_se": "' %9.6f (`dagB_overadj_med_se') `","' _n
file write `fh' `"  "dagB_indirect_est": "' %9.6f (`dagB_indirect_est') `","' _n
file write `fh' `"  "dagC_true_ate": 0.500000,"' _n
file write `fh' `"  "dagC_icu_share": "' %9.6f (`dagC_icu_share') `","' _n
file write `fh' `"  "dagC_proper_unadj_ate": "' %9.6f (`dagC_proper_unadj_ate') `","' _n
file write `fh' `"  "dagC_proper_unadj_se": "' %9.6f (`dagC_proper_unadj_se') `","' _n
file write `fh' `"  "dagC_icu_restricted_ate": "' %9.6f (`dagC_icu_restricted_ate') `","' _n
file write `fh' `"  "dagC_icu_restricted_se": "' %9.6f (`dagC_icu_restricted_se') `","' _n
file write `fh' `"  "dagC_adj_collider_ate": "' %9.6f (`dagC_adj_collider_ate') `","' _n
file write `fh' `"  "dagC_adj_collider_se": "' %9.6f (`dagC_adj_collider_se') `","' _n
file write `fh' `"  "dagC_corr_xu_all": "' %9.6f (`dagC_corr_xu_all') `","' _n
file write `fh' `"  "dagC_corr_xu_icu": "' %9.6f (`dagC_corr_xu_icu') `","' _n
file write `fh' `"  "dagD1_true_ate": -1.500000,"' _n
file write `fh' `"  "dagD1_proper_unadj_ate": "' %9.6f (`dagD1_proper_unadj_ate') `","' _n
file write `fh' `"  "dagD1_proper_unadj_se": "' %9.6f (`dagD1_proper_unadj_se') `","' _n
file write `fh' `"  "dagD1_wrong_mbias_ate": "' %9.6f (`dagD1_wrong_mbias_ate') `","' _n
file write `fh' `"  "dagD1_wrong_mbias_se": "' %9.6f (`dagD1_wrong_mbias_se') `","' _n
file write `fh' `"  "dagD1_corr_u1u2_all": "' %9.6f (`dagD1_corr_u1u2_all') `","' _n
file write `fh' `"  "dagD2_true_ate": 2.500000,"' _n
file write `fh' `"  "dagD2_naive_ate": "' %9.6f (`dagD2_naive_ate') `","' _n
file write `fh' `"  "dagD2_naive_se": "' %9.6f (`dagD2_naive_se') `","' _n
file write `fh' `"  "dagD2_fd_stage1_alpha": "' %9.6f (`dagD2_fd_stage1_alpha') `","' _n
file write `fh' `"  "dagD2_fd_stage2_beta": "' %9.6f (`dagD2_fd_stage2_beta') `","' _n
file write `fh' `"  "dagD2_frontdoor_ate": "' %9.6f (`dagD2_frontdoor_ate') _n
file write `fh' "}" _n
file close `fh'

* --- Propensity Score Overlap Figure (Okabe-Ito Palette) ---
twoway (kdensity ps_hat if x_conf == 1, lcolor("0 114 178") lwidth(medthick)) ///
       (kdensity ps_hat if x_conf == 0, lcolor("213 94 0") lwidth(medthick) lpattern(dash)), ///
       graphregion(color(white)) plotregion(color(white)) ///
       legend(order(1 "Treated (X = 1)" 2 "Untreated (X = 0)") region(lcolor(none))) ///
       xtitle("Estimated Propensity Score P(X = 1 | C)") ytitle("Density") ///
       title("DAG A: Propensity Score Positivity Overlap (n = 2500)")
graph export "outputs/stata_figs/mod09_ps_overlap.svg", replace

log close
