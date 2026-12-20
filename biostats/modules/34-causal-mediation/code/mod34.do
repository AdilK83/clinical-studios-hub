*===============================================================================
* Module 34: Causal Mediation Analysis & Path-Specific Effects
* Standalone Stata 17/18 Verification Script
* Reads:  ../../shared/dgp/mod34_mediation.csv (n = 2500, seed 2026)
* Run from modules/34-causal-mediation/:  stata-mp -b do code/mod34.do
*===============================================================================
version 17.0
clear all
set more off

cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "34-causal-mediation","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'

cap log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod34_mediation.csv", clear varnames(1)
summarize age egfr_base dm_years a m y_cont y_bin l_bp_dip m_with_l y_with_l

*===============================================================================
* 1. WORLD 1 (CONTINUOUS): Naive Baron-Kenny vs. VanderWeele Four-Way Decomposition
*===============================================================================
* 1a. Native Stata 18 `mediate` (executed automatically if Stata >= 18)
if c(stata_version) >= 18 {
    di as txt _n "--- Stata 18 Native `mediate` (Linear Outcome & Mediator, A*M Interaction) ---"
    mediate (y_cont age egfr_base dm_years) (m age egfr_base dm_years) (a)
    estat proportion
    estat pnde
    estat tnie
}

* 1b. Transparent Stata 17/18 Regression + `nlcom` Four-Way Decomposition (Exact Parity)
* Mediator model: M ~ A + C
quietly regress m a age egfr_base dm_years
scalar beta0 = _b[_cons]
scalar beta1 = _b[a]
scalar sig_m = e(rmse)

* Compute marginal E[M(0) | C] averaged over empirical C
tempvar mu0_hat
quietly gen double `mu0_hat' = _b[_cons] + _b[age]*age + _b[egfr_base]*egfr_base + _b[dm_years]*dm_years
quietly summarize `mu0_hat', meanonly
scalar mu0_bar = r(mean)

* Naive Total Effect & Naive Baron-Kenny (omitting A * M interaction)
quietly regress y_cont a age egfr_base dm_years
scalar bk_te_total = _b[a]

quietly regress y_cont a m age egfr_base dm_years
scalar bk_nde      = _b[a]
scalar bk_theta2   = _b[m]
scalar bk_nie_prod = bk_theta2 * beta1
scalar bk_nie_diff = bk_te_total - bk_nde
scalar bk_pm       = bk_nie_prod / bk_te_total

* Exact VanderWeele Outcome Model with Exposure-Mediator Interaction (A * M)
gen double am = a * m
regress y_cont a m am age egfr_base dm_years
scalar th1 = _b[a]
scalar th2 = _b[m]
scalar th3 = _b[am]
scalar sig_y = e(rmse)

* Exact Four-Way Decomposition at reference m* = 0 (with delta-method nlcom SEs)
scalar vw_cde_m0     = th1
scalar vw_int_ref_m0 = th3 * mu0_bar
scalar vw_int_med    = th3 * beta1
scalar vw_pie        = th2 * beta1
scalar vw_te_4way    = vw_cde_m0 + vw_int_ref_m0 + vw_int_med + vw_pie
scalar vw_pnde       = vw_cde_m0 + vw_int_ref_m0
scalar vw_tnie       = vw_pie + vw_int_med
scalar vw_pm_tnie    = vw_tnie / vw_te_4way

* Simultaneous estimation (suest / gsem) for joint delta-method CIs via nlcom
gsem (m <- a age egfr_base dm_years) ///
     (y_cont <- a m am age egfr_base dm_years), vce(robust)
nlcom (CDE_m0:   _b[y_cont:a]) ///
      (INT_ref:  _b[y_cont:am] * `=scalar(mu0_bar)') ///
      (INT_med:  _b[y_cont:am] * _b[m:a]) ///
      (PIE:      _b[y_cont:m]  * _b[m:a]) ///
      (PNDE:     _b[y_cont:a]  + _b[y_cont:am] * `=scalar(mu0_bar)') ///
      (TNIE:     (_b[y_cont:m] + _b[y_cont:am]) * _b[m:a]) ///
      (TE_4way:  _b[y_cont:a]  + _b[y_cont:am] * `=scalar(mu0_bar)' + (_b[y_cont:m] + _b[y_cont:am]) * _b[m:a])

di as txt _n "=== World 1 Continuous Summary ==="
di as res "Naive BK:    NDE = " %7.4f bk_nde " | NIE(prod) = " %7.4f bk_nie_prod " | TE = " %7.4f bk_te_total " | PM = " %6.2f 100*bk_pm "%"
di as res "Four-Way:    CDE(0) = " %7.4f vw_cde_m0 " + INT_ref = " %7.4f vw_int_ref_m0 " + INT_med = " %7.4f vw_int_med " + PIE = " %7.4f vw_pie " = TE " %7.4f vw_te_4way
di as res "Natural:     PNDE = " %7.4f vw_pnde " | TNIE = " %7.4f vw_tnie " | PM(TNIE/TE) = " %6.2f 100*vw_pm_tnie "%"

*===============================================================================
* 2. WORLD 1 (NON-RARE BINARY): Logistic Non-Collapsibility vs. G-Computation
*===============================================================================
quietly logit y_bin a age egfr_base dm_years
scalar bin_bk_tot = _b[a]
quietly logit y_bin a m age egfr_base dm_years
scalar bin_bk_nde  = _b[a]
scalar bin_bk_prod = _b[m] * beta1
scalar bin_bk_diff = bin_bk_tot - bin_bk_nde

di as txt _n "=== World 1 Non-Rare Binary Outcome (Non-Collapsibility Check) ==="
di as res "Naive Logistic log-OR: Product = " %7.4f bin_bk_prod " vs Difference = " %7.4f bin_bk_diff " (gap = " %7.4f abs(bin_bk_prod - bin_bk_diff) ")"

* Exact interaction logistic model + margins CDE(m=0)
logit y_bin i.a c.m i.a#c.m age egfr_base dm_years
margins r.a, at(m = 0)

*===============================================================================
* 3. WORLD 2 (POST-TREATMENT CONFOUNDER L): Naive Conditioning vs. G-Formula & IPW
*===============================================================================
* Confounder model: L ~ A + C
quietly regress l_bp_dip a age egfr_base dm_years
scalar lam1 = _b[a]
predict double l_hat_obs, xb
gen double l_hat_a0 = _b[_cons] + _b[age]*age + _b[egfr_base]*egfr_base + _b[dm_years]*dm_years
gen double l_hat_a1 = l_hat_a0 + _b[a]

* Marginal mediator model: M_with_L ~ A + C (for interventional G(a* | C))
quietly regress m_with_l a age egfr_base dm_years
gen double ml_hat_a0 = _b[_cons] + _b[age]*age + _b[egfr_base]*egfr_base + _b[dm_years]*dm_years
gen double ml_hat_a1 = ml_hat_a0 + _b[a]

* Full outcome model: Y_with_L ~ A + M_with_L + A*M_with_L + L_bp_dip + C
gen double a_ml = a * m_with_l
regress y_with_l a m_with_l a_ml l_bp_dip age egfr_base dm_years
scalar w2_naive_condL = _b[a]
scalar w2_thetaL      = _b[l_bp_dip]

* Mediational g-computation for CDE(0), Interventional IDE, and IIE
gen double c_part = _b[_cons] + _b[age]*age + _b[egfr_base]*egfr_base + _b[dm_years]*dm_years
gen double y1_m0  = c_part + _b[a] + _b[l_bp_dip]*l_hat_a1
gen double y0_m0  = c_part + _b[l_bp_dip]*l_hat_a0
gen double y1_g1  = c_part + _b[a] + (_b[m_with_l] + _b[a_ml])*ml_hat_a1 + _b[l_bp_dip]*l_hat_a1
gen double y1_g0  = c_part + _b[a] + (_b[m_with_l] + _b[a_ml])*ml_hat_a0 + _b[l_bp_dip]*l_hat_a1
gen double y0_g0  = c_part + _b[m_with_l]*ml_hat_a0 + _b[l_bp_dip]*l_hat_a0

quietly summarize y1_m0, meanonly
scalar ey1_m0 = r(mean)
quietly summarize y0_m0, meanonly
scalar ey0_m0 = r(mean)
quietly summarize y1_g1, meanonly
scalar ey1_g1 = r(mean)
quietly summarize y1_g0, meanonly
scalar ey1_g0 = r(mean)
quietly summarize y0_g0, meanonly
scalar ey0_g0 = r(mean)

scalar w2_gcomp_cde0 = ey1_m0 - ey0_m0
scalar w2_gcomp_ide  = ey1_g0 - ey0_g0
scalar w2_gcomp_iie  = ey1_g1 - ey1_g0

* Sequential g-estimation (Vansteelandt 2009) verification
gen double y_tilde = y_with_l - (_b[m_with_l]*m_with_l + _b[a_ml]*a_ml)
quietly regress y_tilde a age egfr_base dm_years
scalar w2_seqg_cde0 = _b[a]

* Naive omission of L
quietly regress y_with_l a m_with_l a_ml age egfr_base dm_years
scalar w2_naive_omitL = _b[a]

* C-stabilized IPW MSM for CDE(0)
quietly summarize a, meanonly
scalar pa_marg = r(mean)
quietly logit a age egfr_base dm_years
predict double ps_a, pr
gen double sw_a = cond(a == 1, pa_marg / ps_a, (1 - pa_marg) / (1 - ps_a))

quietly regress m_with_l a age egfr_base dm_years
predict double mu_mn, xb
scalar sd_mn = e(rmse)
quietly regress m_with_l a l_bp_dip age egfr_base dm_years
predict double mu_md, xb
scalar sd_md = e(rmse)
gen double sw_m = normalden(m_with_l, mu_mn, sd_mn) / max(normalden(m_with_l, mu_md, sd_md), 1e-12)
gen double sw_raw = sw_a * sw_m
_pctile sw_raw, p(1 99)
gen double sw_trim = min(max(sw_raw, r(r1)), r(r2))
quietly regress y_with_l a m_with_l a_ml age egfr_base dm_years [pw = sw_trim]
scalar w2_ipw_cde0 = _b[a]

di as txt _n "=== World 2 Post-Treatment Confounder L Summary ==="
di as res "Naive cond-L CDE(0) = " %7.4f w2_naive_condL " | Naive omit-L CDE(0) = " %7.4f w2_naive_omitL
di as res "G-comp CDE(0)       = " %7.4f w2_gcomp_cde0  " | Seq g-est CDE(0)    = " %7.4f w2_seqg_cde0 " | IPW MSM CDE(0) = " %7.4f w2_ipw_cde0
di as res "Interventional: IDE = " %7.4f w2_gcomp_ide   " | IIE = " %7.4f w2_gcomp_iie " | TE = " %7.4f (w2_gcomp_ide + w2_gcomp_iie)

*===============================================================================
* 4. WORLD 3 (UNMEASURED U) & VanderWeele-Chiba-Hoornweg Sensitivity Analysis
*===============================================================================
quietly regress m_conf_u a age egfr_base dm_years
scalar b1_u = _b[a]
scalar sig_mu = e(rmse)
quietly regress y_conf_u a m_conf_u age egfr_base dm_years
scalar w3_naive_nde = _b[a]
scalar w3_naive_nie = _b[m_conf_u] * b1_u

quietly regress y_conf_u a m_conf_u u_latent age egfr_base dm_years
scalar w3_oracle_nde = _b[a]
quietly regress m_conf_u a u_latent age egfr_base dm_years
scalar b1_u_or = _b[a]
quietly regress y_conf_u a m_conf_u u_latent age egfr_base dm_years
scalar w3_oracle_nie = _b[m_conf_u] * b1_u_or

scalar w3_sens_bias = (1.35 * 0.75 * b1_u) / (sig_mu^2)
scalar w3_sens_nie  = w3_naive_nie - w3_sens_bias
scalar w1_gd_null   = vw_tnie * (sig_m^2) / beta1

di as txt _n "=== World 3 Unmeasured U & Sensitivity Summary ==="
di as res "Naive (omits U): NDE = " %7.4f w3_naive_nde  " | Spurious NIE = " %7.4f w3_naive_nie
di as res "Oracle (with U): NDE = " %7.4f w3_oracle_nde " | True NIE     = " %7.4f w3_oracle_nie
di as res "VanderWeele-Chiba Bias-Corrected NIE (gamma=1.35, delta=0.75) = " %7.4f w3_sens_nie
di as res "World 1 Nullifying Product gamma*delta required to erase TNIE = " %7.4f w1_gd_null

*===============================================================================
* 5. Verification SVG Figure (Okabe-Ito Palette, Clean White Background)
*===============================================================================
preserve
clear
set obs 4
gen byte order = _n
gen str12 comp = ""
gen double val = .
replace comp = "CDE(0)"  in 1
replace comp = "INT_ref" in 2
replace comp = "INT_med" in 3
replace comp = "PIE"     in 4
replace val  = scalar(vw_cde_m0)     in 1
replace val  = scalar(vw_int_ref_m0) in 2
replace val  = scalar(vw_int_med)    in 3
replace val  = scalar(vw_pie)        in 4

graph bar (asis) val, over(comp, sort(order)) ///
    bar(1, color("0 114 178")) ///
    ytitle("eGFR Slope Effect (mL/min/1.73m^2/yr)") ///
    title("VanderWeele Four-Way Decomposition (Module 34)") ///
    graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod34_fourway.svg", replace
restore

log close
exit, clear
