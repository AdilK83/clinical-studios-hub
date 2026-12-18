* ==============================================================================
* Module 08: Power, Precision & Type M/S Error Planning (Stata 17/18 Script)
* Reads:  ../../shared/dgp/mod08_power_typems.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
* Run from modules/08-power-precision-typems/: stata-mp -b do code/mod08.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

* 1. Analytical two-sample power via native Stata `power twomeans`
power twomeans 0 0.25, sd(1) n1(28) n2(28) alpha(0.05)
scalar an_p15_power_t = r(power)

power twomeans 0 0.25, sd(1) n1(40) n2(40) alpha(0.05)
scalar an_under_power_t = r(power)

power twomeans 0 0.25, sd(1) n1(252) n2(252) alpha(0.05)
scalar an_adeq_power_t = r(power)

power twomeans 0 0.25, sd(1) n1(20) n2(20) alpha(0.05)
scalar an_pilot_power_t = r(power)

* 2. Analytical Normal-model Gelman-Carlin Type M & Type S
scalar delta = 0.25
scalar zc = invnormal(0.975)
scalar zb = invnormal(0.80)

foreach tag in p15 pilot under adeq {
    if "`tag'" == "p15"   local nn = 28
    if "`tag'" == "pilot" local nn = 20
    if "`tag'" == "under" local nn = 40
    if "`tag'" == "adeq"  local nn = 252
    scalar se_`tag' = sqrt(2 / `nn')
    scalar lam_`tag' = delta / se_`tag'
    scalar p_hi = 1 - normal(zc - lam_`tag')
    scalar p_lo = normal(-zc - lam_`tag')
    scalar an_`tag'_power_z = p_hi + p_lo
    scalar an_`tag'_type_s = p_lo / an_`tag'_power_z
    scalar num_m = (1 - normal(zc - lam_`tag') - normal(-zc - lam_`tag')) ///
        + (normalden(zc - lam_`tag') + normalden(-zc - lam_`tag')) / lam_`tag'
    scalar an_`tag'_type_m = num_m / an_`tag'_power_z
}

* 3. Precision-based sample sizes (target 95% CI widths)
scalar n_prec_cont = ceil(2 * zc^2 * 1^2 / 0.125^2)
scalar n_prec_rd   = ceil(zc^2 * (0.25*0.75 + 0.35*0.65) / 0.05^2)
scalar d_prec_hr   = ceil(4 * zc^2 / 0.20^2)

* 4. Empirical verification on frozen 2000-trial CSV
import delimited "../../shared/dgp/mod08_power_typems.csv", clear
scalar m_trials = _N

foreach tag in pilot under adeq {
    if "`tag'" == "pilot" local df_t = 38
    if "`tag'" == "under" local df_t = 78
    if "`tag'" == "adeq"  local df_t = 502
    scalar tc = invttail(`df_t', 0.025)

    quietly summarize sig_`tag'
    scalar emp_`tag'_power = r(mean)

    quietly summarize est_`tag'
    scalar emp_`tag'_mean_all = r(mean)

    quietly summarize est_`tag' if sig_`tag' == 1
    scalar emp_`tag'_mean_sig = r(mean)

    gen byte _sign_err = (est_`tag' < 0) if sig_`tag' == 1
    quietly summarize _sign_err
    scalar emp_`tag'_type_s = r(mean)
    drop _sign_err

    gen double _exag = abs(est_`tag') / delta if sig_`tag' == 1
    quietly summarize _exag
    scalar emp_`tag'_type_m = r(mean)
    drop _exag

    gen double _ci_w = 2 * tc * se_`tag'
    quietly summarize _ci_w
    scalar emp_`tag'_ci_width = r(mean)
    drop _ci_w

    gen byte _cov = (est_`tag' - tc * se_`tag' <= delta & est_`tag' + tc * se_`tag' >= delta)
    quietly summarize _cov
    scalar emp_`tag'_ci_cov = r(mean)
    drop _cov
}

* 5. Break-It: Pilot-to-Phase-III winner's curse
gen double n_planned = ceil(2 * (zc + zb)^2 / (est_pilot^2)) if sig_pilot == 1 & est_pilot > 0
quietly summarize n_planned, detail
scalar pilot_break_n_median = r(p50)

* 6. Optional standalone Monte Carlo demonstration via `simulate` (seed 2026)
capture program drop sim_rct_under
program define sim_rct_under, rclass
    drop _all
    set obs 80
    gen byte arm = (_n > 40)
    gen double y = rnormal(0.25 * arm, 1)
    ttest y, by(arm)
    return scalar est = r(mu_2) - r(mu_1)
    return scalar pval = r(p)
end
* To run live Monte Carlo inside Stata:
* simulate est=r(est) pval=r(pval), reps(500) seed(2026): sim_rct_under

* 7. Okabe-Ito comparison histogram (Significant Underpowered vs Adequate)
twoway ///
    (histogram est_under if sig_under == 1, color("213 94 0%55") width(0.05) density) ///
    (histogram est_adeq  if sig_adeq  == 1, color("0 114 178%55") width(0.05) density), ///
    xline(0.25, lcolor("0 158 115") lpattern(dash) lwidth(medthick)) ///
    legend(order(1 "Underpowered (n=40/arm, p<0.05)" 2 "Adequate (n=252/arm, p<0.05)") pos(12) ring(0) cols(1)) ///
    title("Winner's Curse: Significant Effect Estimates vs. True Effect (delta = 0.25)") ///
    xtitle("Observed Mean Difference (SD units)") ytitle("Density") ///
    graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod08_winners_curse.svg", replace

* 8. Write parity JSON
tempname fh
file open `fh' using "outputs/out_stata.json", write replace
file write `fh' "{" _n
file write `fh' `"  "m_trials": "' %12.8f (m_trials) "," _n
file write `fh' `"  "an_p15_power_t": "' %12.8f (an_p15_power_t) "," _n
file write `fh' `"  "an_p15_power_z": "' %12.8f (an_p15_power_z) "," _n
file write `fh' `"  "an_p15_type_s": "' %12.8f (an_p15_type_s) "," _n
file write `fh' `"  "an_p15_type_m": "' %12.8f (an_p15_type_m) "," _n
file write `fh' `"  "an_pilot_power_t": "' %12.8f (an_pilot_power_t) "," _n
file write `fh' `"  "an_pilot_power_z": "' %12.8f (an_pilot_power_z) "," _n
file write `fh' `"  "an_pilot_type_s": "' %12.8f (an_pilot_type_s) "," _n
file write `fh' `"  "an_pilot_type_m": "' %12.8f (an_pilot_type_m) "," _n
file write `fh' `"  "an_under_power_t": "' %12.8f (an_under_power_t) "," _n
file write `fh' `"  "an_under_power_z": "' %12.8f (an_under_power_z) "," _n
file write `fh' `"  "an_under_type_s": "' %12.8f (an_under_type_s) "," _n
file write `fh' `"  "an_under_type_m": "' %12.8f (an_under_type_m) "," _n
file write `fh' `"  "an_adeq_power_t": "' %12.8f (an_adeq_power_t) "," _n
file write `fh' `"  "an_adeq_power_z": "' %12.8f (an_adeq_power_z) "," _n
file write `fh' `"  "an_adeq_type_s": "' %12.8f (an_adeq_type_s) "," _n
file write `fh' `"  "an_adeq_type_m": "' %12.8f (an_adeq_type_m) "," _n
file write `fh' `"  "emp_pilot_power": "' %12.8f (emp_pilot_power) "," _n
file write `fh' `"  "emp_pilot_type_s": "' %12.8f (emp_pilot_type_s) "," _n
file write `fh' `"  "emp_pilot_type_m": "' %12.8f (emp_pilot_type_m) "," _n
file write `fh' `"  "emp_pilot_mean_sig": "' %12.8f (emp_pilot_mean_sig) "," _n
file write `fh' `"  "emp_pilot_mean_all": "' %12.8f (emp_pilot_mean_all) "," _n
file write `fh' `"  "emp_pilot_ci_width": "' %12.8f (emp_pilot_ci_width) "," _n
file write `fh' `"  "emp_pilot_ci_cov": "' %12.8f (emp_pilot_ci_cov) "," _n
file write `fh' `"  "emp_under_power": "' %12.8f (emp_under_power) "," _n
file write `fh' `"  "emp_under_type_s": "' %12.8f (emp_under_type_s) "," _n
file write `fh' `"  "emp_under_type_m": "' %12.8f (emp_under_type_m) "," _n
file write `fh' `"  "emp_under_mean_sig": "' %12.8f (emp_under_mean_sig) "," _n
file write `fh' `"  "emp_under_mean_all": "' %12.8f (emp_under_mean_all) "," _n
file write `fh' `"  "emp_under_ci_width": "' %12.8f (emp_under_ci_width) "," _n
file write `fh' `"  "emp_under_ci_cov": "' %12.8f (emp_under_ci_cov) "," _n
file write `fh' `"  "emp_adeq_power": "' %12.8f (emp_adeq_power) "," _n
file write `fh' `"  "emp_adeq_type_s": "' %12.8f (emp_adeq_type_s) "," _n
file write `fh' `"  "emp_adeq_type_m": "' %12.8f (emp_adeq_type_m) "," _n
file write `fh' `"  "emp_adeq_mean_sig": "' %12.8f (emp_adeq_mean_sig) "," _n
file write `fh' `"  "emp_adeq_mean_all": "' %12.8f (emp_adeq_mean_all) "," _n
file write `fh' `"  "emp_adeq_ci_width": "' %12.8f (emp_adeq_ci_width) "," _n
file write `fh' `"  "emp_adeq_ci_cov": "' %12.8f (emp_adeq_ci_cov) "," _n
file write `fh' `"  "n_prec_cont": "' %12.8f (n_prec_cont) "," _n
file write `fh' `"  "n_prec_rd": "' %12.8f (n_prec_rd) "," _n
file write `fh' `"  "d_prec_hr": "' %12.8f (d_prec_hr) "," _n
file write `fh' `"  "pilot_break_n_median": "' %12.8f (pilot_break_n_median) _n
file write `fh' "}" _n
file close `fh'

log close
