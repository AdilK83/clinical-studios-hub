* ==============================================================================
* Module 24: Applied & Advanced Survival Analysis — Stata 17/18 Verification
* Reads frozen DGP CSV (../../shared/dgp/mod24_advanced_survival.csv)
* Produces: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
* Run from modules/24-advanced-survival/:
*     stata-mp -b do code/mod24.do
* ==============================================================================

version 17.0
clear all
set more off
capture mkdir "outputs"
capture mkdir "outputs/stata_figs"
capture log close
log using "outputs/stata_log.txt", text replace

local csvpath "../../shared/dgp/mod24_advanced_survival.csv"

* ------------------------------------------------------------------------------
* COHORT 1: AFT vs. PH Comparison + Royston-Parmar Note + Landmarking (n = 600)
* ------------------------------------------------------------------------------
import delimited using "`csvpath'", clear stringcols(1)
keep if cohort == "aft_ph"
destring arm x_sev t_exit event bm_0 bm_6 bm_12, replace force

stset t_exit, failure(event==1)

* 1A. Cox PH + Schoenfeld Non-Proportionality Test
stcox arm x_sev, breslow nohr
scalar cox_beta_arm = _b[arm]
scalar cox_hr_arm   = exp(_b[arm])
scalar cox_se_arm   = _se[arm]
estat phtest, detail

* 1B. Weibull AFT vs. Weibull PH (verifying beta_PH = -k * beta_AFT)
streg arm x_sev, dist(weibull) time
scalar weib_aft_beta_arm = _b[arm]
scalar weib_aft_tr_arm   = exp(_b[arm])
scalar weib_aft_se_arm   = _se[arm]
scalar weib_shape_k      = exp(_b[/ln_p])
scalar weib_loglik       = e(ll)

streg arm x_sev, dist(weibull) nohr
scalar weib_ph_direct_beta_arm = _b[arm]
scalar weib_ph_beta_arm        = -weib_shape_k * weib_aft_beta_arm
scalar weib_conversion_diff    = abs(weib_ph_direct_beta_arm - weib_ph_beta_arm)
display as result "Weibull exact conversion diff |beta_PH - (-k*beta_AFT)| = " weib_conversion_diff

* 1C. Log-Normal AFT & Log-Logistic AFT
streg arm x_sev, dist(lognormal) time
scalar lnorm_aft_beta_arm = _b[arm]
scalar lnorm_aft_tr_arm   = exp(_b[arm])
scalar lnorm_loglik       = e(ll)

streg arm x_sev, dist(loglogistic) time
scalar llog_aft_beta_arm = _b[arm]
scalar llog_aft_tr_arm   = exp(_b[arm])
scalar llog_aft_se_arm   = _se[arm]
scalar llog_shape_gamma  = 1 / exp(_b[/ln_gam])
scalar llog_loglik       = e(ll)

* Plot parametric survival comparison
stcurve, survival at1(arm=0 x_sev=0) at2(arm=1 x_sev=0) ///
    title("Module 24: Log-Logistic AFT Survival by Arm") ///
    ytitle("Survival Probability S(t)") xtitle("Follow-up Time (Months)") ///
    scheme(s1color)
graph export "outputs/stata_figs/mod24_aft_survival.svg", replace

* 1D. Royston-Parmar Flexible Parametric Model (user-written SSC package `stpm2`)
* Install once via: ssc install stpm2
* Exact syntax on log-cumulative-hazard scale with df(3) restricted cubic spline in ln(t):
*     stpm2 arm x_sev, scale(hazard) df(3) eform
*     predict h0_rp, hazard zeros
capture which stpm2
if _rc == 0 {
    stpm2 arm x_sev, scale(hazard) df(3)
    scalar rp_df3_loglik   = e(ll)
    scalar rp_df3_beta_arm = _b[xb:arm]
    scalar rp_df3_hr_arm   = exp(_b[xb:arm])
}
else {
    display as text "Note: `stpm2` not installed (run `ssc install stpm2` to fit Royston-Parmar spline)."
}

* 1E. Dynamic Landmarking at t_L = 6 and t_L = 12 (horizon w = 12 months)
preserve
keep if t_exit > 6
gen double t_rem6 = min(t_exit - 6, 12)
gen byte ev_rem6  = (event == 1 & (t_exit - 6) <= 12)
stset t_rem6, failure(ev_rem6==1)
stcox arm bm_6, breslow nohr
scalar lm6_cox_beta_arm = _b[arm]
scalar lm6_cox_beta_bm6 = _b[bm_6]
scalar lm6_cox_hr_bm6   = exp(_b[bm_6])
restore

preserve
keep if t_exit > 12
gen double t_rem12 = min(t_exit - 12, 12)
gen byte ev_rem12  = (event == 1 & (t_exit - 12) <= 12)
stset t_rem12, failure(ev_rem12==1)
stcox arm bm_12, breslow nohr
scalar lm12_cox_beta_arm  = _b[arm]
scalar lm12_cox_beta_bm12 = _b[bm_12]
scalar lm12_cox_hr_bm12   = exp(_b[bm_12])
restore

* ------------------------------------------------------------------------------
* COHORT 2: Left-Truncated / Delayed-Entry Referral Cohort (n = 400)
* ------------------------------------------------------------------------------
import delimited using "`csvpath'", clear stringcols(1)
keep if cohort == "left_trunc"
destring arm x_sev t_entry t_exit event, replace force

* Proper delayed-entry counting-process declaration: enter(t_entry)
stset t_exit, failure(event==1) enter(time t_entry)
stcox arm x_sev, breslow nohr
scalar lt_proper_cox_beta_arm = _b[arm]
scalar lt_proper_cox_hr_arm   = exp(_b[arm])
scalar lt_proper_cox_se_arm   = _se[arm]

streg arm x_sev, dist(weibull) nohr
scalar lt_proper_weib_beta_ph = _b[arm]
scalar lt_proper_weib_hr      = exp(_b[arm])
scalar lt_proper_weib_k       = exp(_b[/ln_p])

* Naive (WRONG): ignoring t_entry
stset t_exit, failure(event==1)
stcox arm x_sev, breslow nohr
scalar lt_naive_cox_beta_arm = _b[arm]
scalar lt_naive_cox_hr_arm   = exp(_b[arm])

streg arm x_sev, dist(weibull) nohr
scalar lt_naive_weib_beta_ph = _b[arm]
scalar lt_naive_weib_hr      = exp(_b[arm])
scalar lt_naive_weib_k       = exp(_b[/ln_p])

* ------------------------------------------------------------------------------
* COHORT 3: Interval-Censored Screening Cohort (n = 350)
* ------------------------------------------------------------------------------
import delimited using "`csvpath'", clear stringcols(1)
keep if cohort == "interval_cens"
destring arm x_sev t_left t_right event, replace force

* Exact Weibull interval-censored likelihood via native Stata 17+ `stintreg`
* Left-censored observations have t_left == 0 -> recode 0 to missing (.) for stintreg
gen double L_ic = cond(t_left <= 0, ., t_left)
gen double R_ic = t_right
stintreg arm x_sev, interval(L_ic R_ic) distribution(weibull) time
scalar ic_exact_beta_arm = _b[arm]
scalar ic_exact_tr_arm   = exp(_b[arm])
scalar ic_exact_se_arm   = _se[arm]
scalar ic_exact_shape_k  = exp(_b[/ln_p])
scalar ic_exact_loglik   = e(ll)

* Naive midpoint imputation
gen double t_mid = cond(event == 1, 0.5 * (t_left + t_right), t_left)
stset t_mid, failure(event==1)
streg arm x_sev, dist(weibull) time
scalar ic_mid_beta_arm = _b[arm]
scalar ic_mid_tr_arm   = exp(_b[arm])
scalar ic_mid_se_arm   = _se[arm]

* Naive right-endpoint imputation (treating scan date as exact progression time)
gen double t_rend = cond(event == 1, t_right, t_left)
stset t_rend, failure(event==1)
streg arm x_sev, dist(weibull) time
scalar ic_right_beta_arm = _b[arm]
scalar ic_right_tr_arm   = exp(_b[arm])
scalar ic_right_se_arm   = _se[arm]
scalar ic_right_shape_k  = exp(_b[/ln_p])

* ------------------------------------------------------------------------------
* COHORT 4: Clustered Shared Gamma Frailty Cohort (40 hospitals x 20 = 800)
* ------------------------------------------------------------------------------
import delimited using "`csvpath'", clear stringcols(1)
keep if cohort == "frailty"
destring hosp_id arm x_sev t_exit event, replace force

stset t_exit, failure(event==1)

* Naive marginal Weibull PH ignoring hospital clustering
streg arm x_sev, dist(weibull) nohr
scalar fr_naive_beta_ph = _b[arm]
scalar fr_naive_hr      = exp(_b[arm])
scalar fr_naive_se      = _se[arm]
scalar fr_naive_shape_k = exp(_b[/ln_p])
scalar fr_naive_loglik  = e(ll)

* Exact shared Gamma frailty Weibull PH
streg arm x_sev, dist(weibull) frailty(gamma) shared(hosp_id) nohr
scalar fr_gamma_beta_ph = _b[arm]
scalar fr_gamma_hr      = exp(_b[arm])
scalar fr_gamma_se      = _se[arm]
scalar fr_gamma_shape_k = exp(_b[/ln_p])
scalar fr_gamma_theta   = exp(_b[/ln_the])
scalar fr_gamma_loglik  = e(ll)
scalar fr_lrt_chisq     = 2 * (fr_gamma_loglik - fr_naive_loglik)

* Export marginal vs conditional hazard plot
stcurve, hazard unconditional at(arm=0 x_sev=0) ///
    title("Module 24: Shared Gamma Frailty — Marginal Hazard Attenuation") ///
    ytitle("Marginal Population Hazard h_marg(t)") xtitle("Follow-up Time (Months)") ///
    scheme(s1color)
graph export "outputs/stata_figs/mod24_frailty_hazard.svg", replace

* ------------------------------------------------------------------------------
* Write parity-checked JSON outputs/out_stata.json
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "cox_beta_arm": "'            %12.8f (cox_beta_arm) "," _n
file write fh `"  "cox_hr_arm": "'              %12.8f (cox_hr_arm) "," _n
file write fh `"  "cox_se_arm": "'              %12.8f (cox_se_arm) "," _n
file write fh `"  "weib_aft_beta_arm": "'       %12.8f (weib_aft_beta_arm) "," _n
file write fh `"  "weib_aft_tr_arm": "'         %12.8f (weib_aft_tr_arm) "," _n
file write fh `"  "weib_shape_k": "'            %12.8f (weib_shape_k) "," _n
file write fh `"  "weib_ph_beta_arm": "'        %12.8f (weib_ph_beta_arm) "," _n
file write fh `"  "weib_ph_direct_beta_arm": "' %12.8f (weib_ph_direct_beta_arm) "," _n
file write fh `"  "weib_conversion_diff": "'    %12.10f (weib_conversion_diff) "," _n
file write fh `"  "weib_loglik": "'             %12.6f (weib_loglik) "," _n
file write fh `"  "lnorm_aft_beta_arm": "'      %12.8f (lnorm_aft_beta_arm) "," _n
file write fh `"  "lnorm_loglik": "'            %12.6f (lnorm_loglik) "," _n
file write fh `"  "llog_aft_beta_arm": "'       %12.8f (llog_aft_beta_arm) "," _n
file write fh `"  "llog_aft_tr_arm": "'         %12.8f (llog_aft_tr_arm) "," _n
file write fh `"  "llog_shape_gamma": "'        %12.8f (llog_shape_gamma) "," _n
file write fh `"  "llog_loglik": "'             %12.6f (llog_loglik) "," _n
file write fh `"  "lm6_cox_beta_bm6": "'        %12.8f (lm6_cox_beta_bm6) "," _n
file write fh `"  "lm12_cox_beta_bm12": "'      %12.8f (lm12_cox_beta_bm12) "," _n
file write fh `"  "lt_proper_cox_hr_arm": "'    %12.8f (lt_proper_cox_hr_arm) "," _n
file write fh `"  "lt_naive_cox_hr_arm": "'     %12.8f (lt_naive_cox_hr_arm) "," _n
file write fh `"  "lt_proper_weib_hr": "'       %12.8f (lt_proper_weib_hr) "," _n
file write fh `"  "lt_naive_weib_hr": "'        %12.8f (lt_naive_weib_hr) "," _n
file write fh `"  "ic_exact_beta_arm": "'       %12.8f (ic_exact_beta_arm) "," _n
file write fh `"  "ic_exact_tr_arm": "'         %12.8f (ic_exact_tr_arm) "," _n
file write fh `"  "ic_exact_shape_k": "'        %12.8f (ic_exact_shape_k) "," _n
file write fh `"  "ic_exact_loglik": "'         %12.6f (ic_exact_loglik) "," _n
file write fh `"  "ic_mid_beta_arm": "'         %12.8f (ic_mid_beta_arm) "," _n
file write fh `"  "ic_right_beta_arm": "'       %12.8f (ic_right_beta_arm) "," _n
file write fh `"  "fr_naive_beta_ph": "'        %12.8f (fr_naive_beta_ph) "," _n
file write fh `"  "fr_naive_shape_k": "'        %12.8f (fr_naive_shape_k) "," _n
file write fh `"  "fr_gamma_beta_ph": "'        %12.8f (fr_gamma_beta_ph) "," _n
file write fh `"  "fr_gamma_hr": "'             %12.8f (fr_gamma_hr) "," _n
file write fh `"  "fr_gamma_shape_k": "'        %12.8f (fr_gamma_shape_k) "," _n
file write fh `"  "fr_gamma_theta": "'          %12.8f (fr_gamma_theta) "," _n
file write fh `"  "fr_gamma_loglik": "'         %12.6f (fr_gamma_loglik) "," _n
file write fh `"  "fr_lrt_chisq": "'            %12.6f (fr_lrt_chisq) _n
file write fh "}" _n
file close fh

log close
exit, clear
