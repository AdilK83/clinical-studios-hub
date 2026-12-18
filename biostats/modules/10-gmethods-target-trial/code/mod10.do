* ==============================================================================
* Module 10: Time-Varying Confounding, G-Methods & Target Trial Emulation
* Standalone Stata 17/18 Verification Script
* Run from modules/10-gmethods-target-trial/:
*     stata-mp -b do code/mod10.do
* ==============================================================================

clear all
set more off
capture log close
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod10_gmethods.csv", clear
local n_obs = _N

* ------------------------------------------------------------------------------
* 1. Cohort A: Ground Truth, Crude Unadjusted, and Naive Covariate Adjustment
* ------------------------------------------------------------------------------
gen byte cum_a = a0_steroid + a1_steroid + a2_steroid

quietly summarize y_mort
local ards_mort_overall = r(mean)

quietly summarize y_mort if a0_steroid == 1 & a1_steroid == 1 & a2_steroid == 1
local ards_n_always = r(N)
local ards_crude_r111 = r(mean)

quietly summarize y_mort if a0_steroid == 0 & a1_steroid == 0 & a2_steroid == 0
local ards_n_never = r(N)
local ards_crude_r000 = r(mean)
local ards_crude_ate = `ards_crude_r111' - `ards_crude_r000'

* Naive Logistic Regression adjusting for daily PaO2/FiO2 (blocks mediation + opens collider)
logit y_mort a0_steroid a1_steroid a2_steroid l0_pf l1_pf l2_pf
local ards_naive_logit_b_a0 = _b[a0_steroid]
local ards_naive_logit_b_a1 = _b[a1_steroid]
local ards_naive_logit_b_a2 = _b[a2_steroid]

preserve
replace a0_steroid = 1
replace a1_steroid = 1
replace a2_steroid = 1
predict double p_naive_111, pr
replace a0_steroid = 0
replace a1_steroid = 0
replace a2_steroid = 0
predict double p_naive_000, pr
gen double d_naive = p_naive_111 - p_naive_000
quietly summarize d_naive
local ards_naive_logit_rd = r(mean)
restore

* Naive Cox PH adjusting for L0, L1, L2 (Breslow default in Stata)
stset ards_days, failure(y_mort) id(patient_id)
stcox a0_steroid a1_steroid a2_steroid l0_pf l1_pf l2_pf, nohr
local ards_naive_cox_hr_a0  = exp(_b[a0_steroid])
local ards_naive_cox_hr_a1  = exp(_b[a1_steroid])
local ards_naive_cox_hr_a2  = exp(_b[a2_steroid])
local ards_naive_cox_hr_cum = exp(_b[a0_steroid] + _b[a1_steroid] + _b[a2_steroid])

* Empirical Collider Bias Check: Cor(A0, U) overall vs L1 in [150, 200]
quietly correlate a0_steroid u_severity
local ards_corr_a0_u_all = r(rho)
quietly correlate a0_steroid u_severity if l1_pf >= 150 & l1_pf <= 200
local ards_corr_a0_u_l1mid = r(rho)

* ------------------------------------------------------------------------------
* 2. Exact Parametric G-Formula & ICE G-Formula
*    (Note: Stata's community-contributed `ssc install gformula` by Daniel et al.
*     performs Monte Carlo parametric g-formula; below we compute both exact
*     1D Gaussian-quadrature g-formula and deterministic ICE g-formula.)
* ------------------------------------------------------------------------------
quietly regress l1_pf l0_pf a0_steroid
local d0 = _b[_cons]
local dL0 = _b[l0_pf]
local dA0 = _b[a0_steroid]
local s2_l1 = e(rmse)^2

quietly regress l2_pf l0_pf a0_steroid l1_pf a1_steroid
local g0 = _b[_cons]
local gL0 = _b[l0_pf]
local gA0 = _b[a0_steroid]
local gL1 = _b[l1_pf]
local gA1 = _b[a1_steroid]
local s2_l2 = e(rmse)^2

glm y_mort a0_steroid a1_steroid a2_steroid l0_pf l1_pf l2_pf, family(binomial) link(cloglog)
local b0 = _b[_cons]
local bA0 = _b[a0_steroid]
local bA1 = _b[a1_steroid]
local bA2 = _b[a2_steroid]
local bL0 = _b[l0_pf]
local bL1 = _b[l1_pf]
local bL2 = _b[l2_pf]

* Exact 1D Gaussian Quadrature via Mata for Always (1,1,1) and Never (0,0,0)
mata:
l0 = st_data(., "l0_pf")
d0 = strtoreal(st_local("d0")); dL0 = strtoreal(st_local("dL0")); dA0 = strtoreal(st_local("dA0"))
g0 = strtoreal(st_local("g0")); gL0 = strtoreal(st_local("gL0")); gA0 = strtoreal(st_local("gA0"))
gL1 = strtoreal(st_local("gL1")); gA1 = strtoreal(st_local("gA1"))
s2_l1 = strtoreal(st_local("s2_l1")); s2_l2 = strtoreal(st_local("s2_l2"))
b0 = strtoreal(st_local("b0")); bA0 = strtoreal(st_local("bA0")); bA1 = strtoreal(st_local("bA1")); bA2 = strtoreal(st_local("bA2"))
bL0 = strtoreal(st_local("bL0")); bL1 = strtoreal(st_local("bL1")); bL2 = strtoreal(st_local("bL2"))

sd_eta = sqrt(((bL1 + bL2*gL1)^2)*s2_l1 + (bL2^2)*s2_l2)
steps = 400
h = 16.0 / steps
z = rangen(-8, 8, steps + 1)
wt = J(steps + 1, 1, 1.0); wt[1] = 0.5; wt[steps + 1] = 0.5
dens = normalden(z)

function gform_eval(a0s, a1s, a2s, l0, d0, dL0, dA0, g0, gL0, gA0, gL1, gA1, b0, bA0, bA1, bA2, bL0, bL1, bL2, sd_eta, z, wt, dens, h) {
    m1 = d0 :+ dL0 :* l0 :+ dA0 * a0s
    m2 = g0 :+ gL0 :* l0 :+ gA0 * a0s :+ gL1 :* m1 :+ gA1 * a1s
    meta = b0 :+ bA0 * a0s :+ bA1 * a1s :+ bA2 * a2s :+ bL0 :* l0 :+ bL1 :* m1 :+ bL2 :* m2
    n = rows(l0)
    tot = 0
    for (i = 1; i <= n; i++) {
        x = meta[i] :+ sd_eta :* z
        x = rowmin((x, J(rows(x), 1, 3.5)))
        p = 1 :- exp(-exp(x))
        tot = tot + sum(wt :* p :* dens) * h
    }
    return(tot / n)
}

r111 = gform_eval(1, 1, 1, l0, d0, dL0, dA0, g0, gL0, gA0, gL1, gA1, b0, bA0, bA1, bA2, bL0, bL1, bL2, sd_eta, z, wt, dens, h)
r000 = gform_eval(0, 0, 0, l0, d0, dL0, dA0, g0, gL0, gA0, gL1, gA1, b0, bA0, bA1, bA2, bL0, bL1, bL2, sd_eta, z, wt, dens, h)
st_local("ards_gform_r111", strofreal(r111, "%12.6f"))
st_local("ards_gform_r000", strofreal(r000, "%12.6f"))
st_local("ards_gform_ate",  strofreal(r111 - r000, "%12.6f"))
end

* Iterated Conditional Expectation (ICE) G-Formula
foreach reg in 1 0 {
    preserve
    quietly {
        gen byte orig_a2 = a2_steroid
        replace a2_steroid = `reg'
        predict double q2_hat, mu
        replace a2_steroid = orig_a2
        regress q2_hat a0_steroid a1_steroid l0_pf l1_pf
        gen byte orig_a1 = a1_steroid
        replace a1_steroid = `reg'
        predict double q1_hat, xb
        replace a1_steroid = orig_a1
        regress q1_hat a0_steroid l0_pf
        replace a0_steroid = `reg'
        predict double q0_hat, xb
        summarize q0_hat
        local ice_r`reg' = r(mean)
    }
    restore
}
local ards_ice_r111 = `ice_r1'
local ards_ice_r000 = `ice_r0'
local ards_ice_ate  = `ards_ice_r111' - `ards_ice_r000'

* ------------------------------------------------------------------------------
* 3. Stabilized & Unstabilized IPW Marginal Structural Models (MSM) + MSM Cox
* ------------------------------------------------------------------------------
quietly logit a0_steroid l0_pf
predict double pd0, pr
quietly logit a1_steroid l0_pf a0_steroid l1_pf
predict double pd1, pr
quietly logit a2_steroid l0_pf a0_steroid l1_pf a1_steroid l2_pf
predict double pd2, pr

quietly logit a0_steroid
predict double pn0, pr
quietly logit a1_steroid a0_steroid
predict double pn1, pr
quietly logit a2_steroid a0_steroid a1_steroid
predict double pn2, pr

gen double d0 = cond(a0_steroid == 1, pd0, 1 - pd0)
gen double d1 = cond(a1_steroid == 1, pd1, 1 - pd1)
gen double d2 = cond(a2_steroid == 1, pd2, 1 - pd2)
gen double n0 = cond(a0_steroid == 1, pn0, 1 - pn0)
gen double n1 = cond(a1_steroid == 1, pn1, 1 - pn1)
gen double n2 = cond(a2_steroid == 1, pn2, 1 - pn2)

gen double sw0 = n0 / d0
gen double sw1 = sw0 * (n1 / d1)
gen double sw  = sw1 * (n2 / d2)
gen double uw  = 1 / (d0 * d1 * d2)

* Logistic MSM with Stabilized IPW (robust SEs)
glm y_mort cum_a [pw=sw], family(binomial) link(logit) vce(robust)
local ards_msm_sw_r111   = invlogit(_b[_cons] + 3 * _b[cum_a])
local ards_msm_sw_r000   = invlogit(_b[_cons])
local ards_msm_sw_ate    = `ards_msm_sw_r111' - `ards_msm_sw_r000'
local ards_msm_sw_or_cum = exp(3 * _b[cum_a])

* Logistic MSM with Unstabilized IPW
glm y_mort cum_a [pw=uw], family(binomial) link(logit) vce(robust)
local ards_msm_uw_r111 = invlogit(_b[_cons] + 3 * _b[cum_a])
local ards_msm_uw_r000 = invlogit(_b[_cons])
local ards_msm_uw_ate  = `ards_msm_uw_r111' - `ards_msm_uw_r000'

* Marginal Structural Cox Model (stcox [pw=sw])
stset ards_days [pw=sw], failure(y_mort) id(patient_id)
stcox cum_a, vce(robust) nohr
local ards_msm_cox_hr_day    = exp(_b[cum_a])
local ards_msm_cox_hr_always = exp(3 * _b[cum_a])

* Weight Diagnostics (mean, SD, max, ESS)
quietly summarize sw
local ards_sw_mean = r(mean)
local ards_sw_sd   = r(sd)
local ards_sw_max  = r(max)
gen double sw_sq = sw^2
quietly summarize sw_sq
local ards_sw_ess = ((`ards_sw_mean' * _N)^2) / (r(mean) * _N)

quietly summarize uw
local ards_uw_mean = r(mean)
local ards_uw_sd   = r(sd)
local ards_uw_max  = r(max)
gen double uw_sq = uw^2
quietly summarize uw_sq
local ards_uw_ess = ((`ards_uw_mean' * _N)^2) / (r(mean) * _N)

* Stabilized IPW Histogram (Okabe-Ito Palette)
histogram sw, width(0.35) color("0 114 178%65") lcolor("26 32 44") ///
    xline(1.0, lcolor("213 94 0") lwidth(medthick) lpattern(dash)) ///
    graphregion(color(white)) plotregion(color(white)) ///
    xtitle("Cumulative Stabilized Weight (sw)") ytitle("Density") ///
    title("Cohort A: Stabilized IPW Distribution (Mean = 1.00, ESS = 1472)")
graph export "outputs/stata_figs/mod10_sw_dist.svg", replace

* ------------------------------------------------------------------------------
* 4. Cohort B: Immortal-Time-Bias & Proper Time-Dependent Cox via stsplit
* ------------------------------------------------------------------------------
stset itb_time, failure(itb_event) id(patient_id)

* Naive Time-Fixed Cox (manufactures fake HR ~ 0.59 on a null treatment!)
stcox itb_treat_ever, nohr
local itb_naive_cox_loghr = _b[itb_treat_ever]
local itb_naive_cox_se    = _se[itb_treat_ever]
local itb_naive_cox_hr    = exp(`itb_naive_cox_loghr')

* Proper Time-Dependent Cox using stsplit at treatment initiation time
preserve
gen double split_t = cond(itb_treat_ever == 1, itb_treat_time, .)
stset itb_time, failure(itb_event) id(patient_id)
stsplit post_trt, after(time=split_t) at(0)
gen byte a_tv = (post_trt == 0 & itb_treat_ever == 1)
stcox a_tv, nohr
local itb_tv_cox_loghr = _b[a_tv]
local itb_tv_cox_se    = _se[a_tv]
local itb_tv_cox_hr    = exp(`itb_tv_cox_loghr')
restore

* ------------------------------------------------------------------------------
* 5. Export Parity JSON (outputs/out_stata.json)
* ------------------------------------------------------------------------------
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "n": `n_obs',"' _n
file write `fh' `"  "ards_mort_overall": "' %9.6f (`ards_mort_overall') `","' _n
file write `fh' `"  "ards_n_always": `ards_n_always',"' _n
file write `fh' `"  "ards_n_never": `ards_n_never',"' _n
file write `fh' `"  "ards_true_r111": 0.223103,"' _n
file write `fh' `"  "ards_true_r000": 0.441085,"' _n
file write `fh' `"  "ards_true_ate": -0.217982,"' _n
file write `fh' `"  "ards_crude_r111": "' %9.6f (`ards_crude_r111') `","' _n
file write `fh' `"  "ards_crude_r000": "' %9.6f (`ards_crude_r000') `","' _n
file write `fh' `"  "ards_crude_ate": "' %9.6f (`ards_crude_ate') `","' _n
file write `fh' `"  "ards_naive_logit_b_a0": "' %9.6f (`ards_naive_logit_b_a0') `","' _n
file write `fh' `"  "ards_naive_logit_b_a1": "' %9.6f (`ards_naive_logit_b_a1') `","' _n
file write `fh' `"  "ards_naive_logit_b_a2": "' %9.6f (`ards_naive_logit_b_a2') `","' _n
file write `fh' `"  "ards_naive_logit_rd": "' %9.6f (`ards_naive_logit_rd') `","' _n
file write `fh' `"  "ards_naive_cox_hr_a0": "' %9.6f (`ards_naive_cox_hr_a0') `","' _n
file write `fh' `"  "ards_naive_cox_hr_a1": "' %9.6f (`ards_naive_cox_hr_a1') `","' _n
file write `fh' `"  "ards_naive_cox_hr_a2": "' %9.6f (`ards_naive_cox_hr_a2') `","' _n
file write `fh' `"  "ards_naive_cox_hr_cum": "' %9.6f (`ards_naive_cox_hr_cum') `","' _n
file write `fh' `"  "ards_corr_a0_u_all": "' %9.6f (`ards_corr_a0_u_all') `","' _n
file write `fh' `"  "ards_corr_a0_u_l1mid": "' %9.6f (`ards_corr_a0_u_l1mid') `","' _n
file write `fh' `"  "ards_gform_r111": `ards_gform_r111',"' _n
file write `fh' `"  "ards_gform_r000": `ards_gform_r000',"' _n
file write `fh' `"  "ards_gform_ate": `ards_gform_ate',"' _n
file write `fh' `"  "ards_ice_r111": "' %9.6f (`ards_ice_r111') `","' _n
file write `fh' `"  "ards_ice_r000": "' %9.6f (`ards_ice_r000') `","' _n
file write `fh' `"  "ards_ice_ate": "' %9.6f (`ards_ice_ate') `","' _n
file write `fh' `"  "ards_msm_sw_r111": "' %9.6f (`ards_msm_sw_r111') `","' _n
file write `fh' `"  "ards_msm_sw_r000": "' %9.6f (`ards_msm_sw_r000') `","' _n
file write `fh' `"  "ards_msm_sw_ate": "' %9.6f (`ards_msm_sw_ate') `","' _n
file write `fh' `"  "ards_msm_sw_or_cum": "' %9.6f (`ards_msm_sw_or_cum') `","' _n
file write `fh' `"  "ards_msm_uw_r111": "' %9.6f (`ards_msm_uw_r111') `","' _n
file write `fh' `"  "ards_msm_uw_r000": "' %9.6f (`ards_msm_uw_r000') `","' _n
file write `fh' `"  "ards_msm_uw_ate": "' %9.6f (`ards_msm_uw_ate') `","' _n
file write `fh' `"  "ards_msm_cox_hr_day": "' %9.6f (`ards_msm_cox_hr_day') `","' _n
file write `fh' `"  "ards_msm_cox_hr_always": "' %9.6f (`ards_msm_cox_hr_always') `","' _n
file write `fh' `"  "ards_sw_mean": "' %9.6f (`ards_sw_mean') `","' _n
file write `fh' `"  "ards_sw_sd": "' %9.6f (`ards_sw_sd') `","' _n
file write `fh' `"  "ards_sw_max": "' %9.6f (`ards_sw_max') `","' _n
file write `fh' `"  "ards_sw_ess": "' %10.6f (`ards_sw_ess') `","' _n
file write `fh' `"  "ards_uw_mean": "' %9.6f (`ards_uw_mean') `","' _n
file write `fh' `"  "ards_uw_sd": "' %9.6f (`ards_uw_sd') `","' _n
file write `fh' `"  "ards_uw_max": "' %9.6f (`ards_uw_max') `","' _n
file write `fh' `"  "ards_uw_ess": "' %10.6f (`ards_uw_ess') `","' _n
file write `fh' `"  "itb_naive_cox_hr": "' %9.6f (`itb_naive_cox_hr') `","' _n
file write `fh' `"  "itb_naive_cox_loghr": "' %9.6f (`itb_naive_cox_loghr') `","' _n
file write `fh' `"  "itb_naive_cox_se": "' %9.6f (`itb_naive_cox_se') `","' _n
file write `fh' `"  "itb_tv_cox_hr": "' %9.6f (`itb_tv_cox_hr') `","' _n
file write `fh' `"  "itb_tv_cox_loghr": "' %9.6f (`itb_tv_cox_loghr') `","' _n
file write `fh' `"  "itb_tv_cox_se": "' %9.6f (`itb_tv_cox_se') _n
file write `fh' "}" _n
file close `fh'

log close
