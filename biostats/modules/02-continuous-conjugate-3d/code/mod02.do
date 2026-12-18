* ==============================================================================
* Module 02: Continuous, Conjugate & Survival Distributions (+ 3D Surfaces)
* Standalone Stata 17/18 Verification Script
* Reads:  ../../shared/dgp/mod02_continuous_trials.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
* Run from modules/02-continuous-conjugate-3d/:
*     stata-mp -b do code/mod02.do
* ==============================================================================

version 17.0
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"

capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod02_continuous_trials.csv", clear
count
local M = r(N)

* ------------------------------------------------------------------------------
* 1. Exponential (time-to-extubation, rate = 0.25 / hr)
* ------------------------------------------------------------------------------
quietly summarize exp_extubation, detail
local exp_emp_mean   = r(mean)
local exp_emp_median = r(p50)
local exp_emp_var    = r(Var)
local exp_mle_rate   = 1 / `exp_emp_mean'

quietly count if exp_extubation > 4
local n_gt4 = r(N)
local exp_surv_gt_4_emp = `n_gt4' / `M'
quietly count if exp_extubation > 8
local exp_memless_cond = r(N) / `n_gt4'

* Parametric survival check via stset / streg (exponential)
gen byte event_all = 1
stset exp_extubation, failure(event_all)
streg, distribution(exponential) nohr

* ------------------------------------------------------------------------------
* 2. Gamma (k = 4 sequential stages, rate = 0.50)
* ------------------------------------------------------------------------------
quietly summarize gamma_multistage, detail
local gamma_emp_mean   = r(mean)
local gamma_emp_median = r(p50)
local gamma_emp_var    = r(Var)
local gamma_mom_shape  = (`gamma_emp_mean'^2) / `gamma_emp_var'
local gamma_mom_rate   = `gamma_emp_mean' / `gamma_emp_var'
quietly count if gamma_multistage > 12
local gamma_p_gt_12_emp = r(N) / `M'

* ------------------------------------------------------------------------------
* 3. Gamma-Poisson / Negative Binomial (mu = 3.0, r = 2.0 => alpha = 1/r = 0.5)
* ------------------------------------------------------------------------------
quietly summarize nb_latent_rate
local nb_latent_emp_mean = r(mean)
local nb_latent_emp_var  = r(Var)

quietly summarize nb_adverse_events
local nb_emp_mean = r(mean)
local nb_emp_var  = r(Var)
local nb_disp_emp = `nb_emp_var' / `nb_emp_mean'
local nb_mom_r    = (`nb_emp_mean'^2) / (`nb_emp_var' - `nb_emp_mean')
local nb_mom_alpha = (`nb_emp_var' - `nb_emp_mean') / (`nb_emp_mean'^2)
quietly count if nb_adverse_events >= 8
local nb_p_ge_8_emp = r(N) / `M'

* Stata nbreg parameterizes overdispersion as alpha = 1/r (NB2: Var = mu + alpha*mu^2)
nbreg nb_adverse_events, irr
poisson nb_adverse_events, irr

* ------------------------------------------------------------------------------
* 4. Log-Normal (mu = 1.2, sigma = 0.8)
* ------------------------------------------------------------------------------
gen double log_crp = ln(lognorm_crp)
quietly summarize lognorm_crp, detail
local ln_emp_mean   = r(mean)
local ln_emp_median = r(p50)
local ln_emp_var    = r(Var)
quietly summarize log_crp
local ln_mle_mu     = r(mean)
local ln_emp_gm     = exp(`ln_mle_mu')
local ln_mle_sigma  = sqrt(r(Var) * (`M' - 1) / `M')
quietly count if lognorm_crp > 10
local ln_p_gt_10_emp = r(N) / `M'

* ------------------------------------------------------------------------------
* 5. Beta (alpha = 4.0, beta = 2.0) + Conjugate Update (k = 17, n = 20)
* ------------------------------------------------------------------------------
quietly summarize beta_sensitivity, detail
local beta_emp_mean   = r(mean)
local beta_emp_median = r(p50)
local beta_emp_var    = r(Var)
local common_m        = (`beta_emp_mean' * (1 - `beta_emp_mean') / `beta_emp_var') - 1
local beta_mom_alpha  = `beta_emp_mean' * `common_m'
local beta_mom_beta   = (1 - `beta_emp_mean') * `common_m'

* ------------------------------------------------------------------------------
* 6A. Weibull Wear-Out (k = 1.8, lambda = 5.0) via streg
*     Note: Stata PH form uses p = k and h(t) = p * exp(_cons) * t^(p-1)
*           so scale lambda = exp(-_cons / p).
*     In AFT form (option `time`), lambda = exp(_cons).
* ------------------------------------------------------------------------------
quietly summarize weibull_wearout, detail
local wb_wear_emp_mean   = r(mean)
local wb_wear_emp_median = r(p50)
local wb_wear_emp_var    = r(Var)
quietly count if weibull_wearout > 8
local wb_wear_s_gt_8_emp = r(N) / `M'

stset weibull_wearout, failure(event_all)
streg, distribution(weibull) time
local wb_wear_mle_k      = exp(_b[/ln_p])
local wb_wear_mle_lambda = exp(_b[_cons])

* ------------------------------------------------------------------------------
* 6B. Weibull Early-Mortality (k = 0.7, lambda = 5.0) via streg
* ------------------------------------------------------------------------------
quietly summarize weibull_infant, detail
local wb_inf_emp_mean   = r(mean)
local wb_inf_emp_median = r(p50)
local wb_inf_emp_var    = r(Var)
quietly count if weibull_infant < 1
local wb_inf_f_lt_1_emp = r(N) / `M'

stset weibull_infant, failure(event_all)
streg, distribution(weibull) time
local wb_inf_mle_k      = exp(_b[/ln_p])
local wb_inf_mle_lambda = exp(_b[_cons])

* ------------------------------------------------------------------------------
* Okabe-Ito High-Contrast White SVG Figures
* ------------------------------------------------------------------------------
twoway (histogram lognorm_crp if lognorm_crp <= 35, width(1.5) density ///
        fcolor("0 114 178%55") lcolor("26 32 44")), ///
       xline(`ln_emp_median', lcolor("0 158 115") lwidth(medthick) lpattern(dash)) ///
       xline(`ln_emp_mean', lcolor("213 94 0") lwidth(medthick) lpattern(solid)) ///
       graphregion(color(white)) plotregion(color(white)) ///
       title("Log-Normal CRP: Arithmetic Mean vs. Median", color(black)) ///
       xtitle("CRP (mg/L)") ytitle("Density")
graph export "outputs/stata_figs/mod02_lognormal_crp.svg", replace

twoway (histogram nb_adverse_events, discrete width(1) fraction ///
        fcolor("213 94 0%60") lcolor("26 32 44")), ///
       xline(8, lcolor("204 121 167") lwidth(medthick) lpattern(dash)) ///
       graphregion(color(white)) plotregion(color(white)) ///
       title("Gamma-Poisson / NegBin Adverse Events (mu = 3, r = 2)", color(black)) ///
       xtitle("Monthly Adverse Events") ytitle("Empirical Probability")
graph export "outputs/stata_figs/mod02_negbin_ae.svg", replace

* ------------------------------------------------------------------------------
* Write Parity JSON (outputs/out_stata.json)
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write text replace
file write fh "{" _n
file write fh `"  "n_obs": `M',"' _n
file write fh `"  "exp_emp_mean": "' %12.6f (`exp_emp_mean') "," _n
file write fh `"  "exp_emp_median": "' %12.6f (`exp_emp_median') "," _n
file write fh `"  "exp_emp_var": "' %12.6f (`exp_emp_var') "," _n
file write fh `"  "exp_mle_rate": "' %12.6f (`exp_mle_rate') "," _n
file write fh `"  "exp_surv_gt_4_emp": "' %12.6f (`exp_surv_gt_4_emp') "," _n
file write fh `"  "exp_memless_cond_gt_8_given_4_emp": "' %12.6f (`exp_memless_cond') "," _n
file write fh `"  "gamma_emp_mean": "' %12.6f (`gamma_emp_mean') "," _n
file write fh `"  "gamma_emp_median": "' %12.6f (`gamma_emp_median') "," _n
file write fh `"  "gamma_emp_var": "' %12.6f (`gamma_emp_var') "," _n
file write fh `"  "gamma_mom_shape": "' %12.6f (`gamma_mom_shape') "," _n
file write fh `"  "gamma_mom_rate": "' %12.6f (`gamma_mom_rate') "," _n
file write fh `"  "gamma_p_gt_12_emp": "' %12.6f (`gamma_p_gt_12_emp') "," _n
file write fh `"  "nb_latent_emp_mean": "' %12.6f (`nb_latent_emp_mean') "," _n
file write fh `"  "nb_latent_emp_var": "' %12.6f (`nb_latent_emp_var') "," _n
file write fh `"  "nb_emp_mean": "' %12.6f (`nb_emp_mean') "," _n
file write fh `"  "nb_emp_var": "' %12.6f (`nb_emp_var') "," _n
file write fh `"  "nb_disp_index_emp": "' %12.6f (`nb_disp_emp') "," _n
file write fh `"  "nb_mom_r": "' %12.6f (`nb_mom_r') "," _n
file write fh `"  "nb_mom_alpha": "' %12.6f (`nb_mom_alpha') "," _n
file write fh `"  "nb_p_ge_8_emp": "' %12.6f (`nb_p_ge_8_emp') "," _n
file write fh `"  "ln_emp_mean": "' %12.6f (`ln_emp_mean') "," _n
file write fh `"  "ln_emp_median": "' %12.6f (`ln_emp_median') "," _n
file write fh `"  "ln_emp_geom_mean": "' %12.6f (`ln_emp_gm') "," _n
file write fh `"  "ln_emp_var": "' %12.6f (`ln_emp_var') "," _n
file write fh `"  "ln_mle_mu": "' %12.6f (`ln_mle_mu') "," _n
file write fh `"  "ln_mle_sigma": "' %12.6f (`ln_mle_sigma') "," _n
file write fh `"  "ln_p_gt_10_emp": "' %12.6f (`ln_p_gt_10_emp') "," _n
file write fh `"  "beta_emp_mean": "' %12.6f (`beta_emp_mean') "," _n
file write fh `"  "beta_emp_median": "' %12.6f (`beta_emp_median') "," _n
file write fh `"  "beta_emp_var": "' %12.6f (`beta_emp_var') "," _n
file write fh `"  "beta_mom_alpha": "' %12.6f (`beta_mom_alpha') "," _n
file write fh `"  "beta_mom_beta": "' %12.6f (`beta_mom_beta') "," _n
file write fh `"  "wb_wear_emp_mean": "' %12.6f (`wb_wear_emp_mean') "," _n
file write fh `"  "wb_wear_emp_median": "' %12.6f (`wb_wear_emp_median') "," _n
file write fh `"  "wb_wear_emp_var": "' %12.6f (`wb_wear_emp_var') "," _n
file write fh `"  "wb_wear_mle_k": "' %12.6f (`wb_wear_mle_k') "," _n
file write fh `"  "wb_wear_mle_lambda": "' %12.6f (`wb_wear_mle_lambda') "," _n
file write fh `"  "wb_wear_s_gt_8_emp": "' %12.6f (`wb_wear_s_gt_8_emp') "," _n
file write fh `"  "wb_inf_emp_mean": "' %12.6f (`wb_inf_emp_mean') "," _n
file write fh `"  "wb_inf_emp_median": "' %12.6f (`wb_inf_emp_median') "," _n
file write fh `"  "wb_inf_emp_var": "' %12.6f (`wb_inf_emp_var') "," _n
file write fh `"  "wb_inf_mle_k": "' %12.6f (`wb_inf_mle_k') "," _n
file write fh `"  "wb_inf_mle_lambda": "' %12.6f (`wb_inf_mle_lambda') "," _n
file write fh `"  "wb_inf_f_lt_1_emp": "' %12.6f (`wb_inf_f_lt_1_emp') _n
file write fh "}" _n
file close fh

log close
