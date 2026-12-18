* ==============================================================================
* Module 12: Counting Processes, Survival Martingales & Competing Risks
* Standalone Stata 17/18 verification script
* Reads frozen DGP CSV (../../shared/dgp/mod12_survival_cr.csv)
* Writes:
*   1. outputs/stata_log.txt
*   2. outputs/out_stata.json
*   3. outputs/stata_figs/mod12_km_vs_cif.svg
*   4. outputs/stata_figs/mod12_crossing_rmst.svg
*
* Note on community-contributed Stata packages:
*   - Native Stata provides `stset`, `sts`, `stcox`, `estat phtest`, and `stcrreg`
*     (exact Fine-Gray subdistribution hazard regression).
*   - Nonparametric Aalen-Johansen CIF can also be computed via SSC `stcompet`
*     (`ssc install stcompet`: `stcompet cif = ci, compet1(2)`).
*   - RMST differences and CIs can also be computed via SSC `strmst2`
*     (`ssc install strmst2`: `strmst2 arm, tau(36)`).
*   - Below we compute exact Aalen-Johansen CIF and exact KM-integral RMST
*     natively (zero external SSC dependencies) so this script runs out of the box.
* ==============================================================================
version 17.0
clear all
set more off
capture log close

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod12_survival_cr.csv", clear

* 1. Sample counts and baseline SOFA balance
count
local n_total = r(N)
count if arm == 0
local n_control = r(N)
count if arm == 1
local n_treat = r(N)

quietly summarize sofa_std if arm == 0
local sofa_mean_control = r(mean)
local v0 = r(Var)
quietly summarize sofa_std if arm == 1
local sofa_mean_treat = r(mean)
local v1 = r(Var)
local sofa_smd = (`sofa_mean_treat' - `sofa_mean_control') / sqrt(0.5 * (`v0' + `v1'))

count if cr_status == 0
local cr_cens_all = r(N)
count if cr_status == 1
local cr_ev1_all = r(N)
count if cr_status == 2
local cr_ev2_all = r(N)
count if cr_status == 1 & arm == 0
local cr_ev1_arm0 = r(N)
count if cr_status == 2 & arm == 0
local cr_ev2_arm0 = r(N)
count if cr_status == 1 & arm == 1
local cr_ev1_arm1 = r(N)
count if cr_status == 2 & arm == 1
local cr_ev2_arm1 = r(N)
count if xh_status == 1 & arm == 0
local xh_deaths_arm0 = r(N)
count if xh_status == 1 & arm == 1
local xh_deaths_arm1 = r(N)

* 2. Kaplan-Meier, Greenwood SE, Nelson-Aalen, Naive 1-KM & Exact Aalen-Johansen CIF at Day 28
*    Helper program returning exact competing-risks metrics at t = 28.0
capture program drop eval_cr28
program define eval_cr28, rclass
    syntax [if]
    preserve
    if `"`if'"' != "" {
        keep `if'
    }
    * Overall event-free survival & Nelson-Aalen cumulative hazard
    gen byte any_ev = (cr_status > 0)
    stset cr_time, failure(any_ev==1)
    sts generate s_any = s
    sts generate se_any = se(s)
    sts generate na_any = na
    quietly summarize s_any if cr_time <= 28
    local surv28 = r(min)
    sort cr_time
    quietly summarize se_any if cr_time <= 28 & s_any == `surv28'
    local se28 = r(max)
    quietly summarize na_any if cr_time <= 28
    local na28 = r(max)

    * Naive 1 - KM_1 (censoring event 2)
    stset cr_time, failure(cr_status==1)
    sts generate s_km1 = s
    quietly summarize s_km1 if cr_time <= 28
    local naive1 = 1 - r(min)

    * Naive 1 - KM_2 (censoring event 1)
    stset cr_time, failure(cr_status==2)
    sts generate s_km2 = s
    quietly summarize s_km2 if cr_time <= 28
    local naive2 = 1 - r(min)

    * Exact Aalen-Johansen CIF via discrete product-limit sum:
    *   CIF_k(t) = sum_{t_j <= t} S_overall(t_j-) * (d_{k,j} / Y_j)
    * (Equivalent to `stcompet cif = ci, compet1(2)` from SSC)
    mata:
        t  = st_data(., "cr_time")
        st = st_data(., "cr_status")
        ord = order(t, 1)
        t  = t[ord]
        st = st[ord]
        n  = rows(t)
        s_prev = 1.0
        c1 = 0.0
        c2 = 0.0
        i = 1
        while (i <= n) {
            tcur = t[i]
            if (tcur > 28.0) break
            nrisk = n - i + 1
            d1 = 0
            d2 = 0
            j = i
            while (j <= n & t[j] == tcur) {
                if (st[j] == 1) d1 = d1 + 1
                else if (st[j] == 2) d2 = d2 + 1
                j = j + 1
            }
            dtot = d1 + d2
            if (dtot > 0) {
                c1 = c1 + s_prev * (d1 / nrisk)
                c2 = c2 + s_prev * (d2 / nrisk)
                s_prev = s_prev * (1.0 - dtot / nrisk)
            }
            i = j
        }
        st_numscalar("r_cif1", c1)
        st_numscalar("r_cif2", c2)
        st_numscalar("r_surv_aj", s_prev)
    end

    return scalar surv_any    = `surv28'
    return scalar surv_any_se = `se28'
    return scalar na_cumhaz   = `na28'
    return scalar naive1      = `naive1'
    return scalar naive2      = `naive2'
    return scalar naive_sum   = `naive1' + `naive2'
    return scalar cif1        = scalar(r_cif1)
    return scalar cif2        = scalar(r_cif2)
    return scalar cif_sum     = scalar(r_cif1) + scalar(r_cif2)
    return scalar bias1       = `naive1' - scalar(r_cif1)
    return scalar bias2       = `naive2' - scalar(r_cif2)
    restore
end

eval_cr28
local cr_surv_all_28     = r(surv_any)
local cr_surv_all_28_se  = r(surv_any_se)
local cr_na_all_28       = r(na_cumhaz)
local naive_1mkm1_all_28 = r(naive1)
local naive_1mkm2_all_28 = r(naive2)
local naive_sum_all_28   = r(naive_sum)
local cif1_all_28        = r(cif1)
local cif2_all_28        = r(cif2)
local cif_sum_all_28     = r(cif_sum)
local bias_1mkm1_all_28  = r(bias1)
local bias_1mkm2_all_28  = r(bias2)

eval_cr28 if arm == 0
local cr_surv_arm0_28     = r(surv_any)
local naive_1mkm1_arm0_28 = r(naive1)
local naive_1mkm2_arm0_28 = r(naive2)
local naive_sum_arm0_28   = r(naive_sum)
local cif1_arm0_28        = r(cif1)
local cif2_arm0_28        = r(cif2)
local bias_1mkm1_arm0_28  = r(bias1)

eval_cr28 if arm == 1
local cr_surv_arm1_28     = r(surv_any)
local naive_1mkm1_arm1_28 = r(naive1)
local naive_1mkm2_arm1_28 = r(naive2)
local naive_sum_arm1_28   = r(naive_sum)
local cif1_arm1_28        = r(cif1)
local cif2_arm1_28        = r(cif2)
local bias_1mkm1_arm1_28  = r(bias1)

local diff_cif1_28   = `cif1_arm1_28' - `cif1_arm0_28'
local diff_naive1_28 = `naive_1mkm1_arm1_28' - `naive_1mkm1_arm0_28'
local diff_cif2_28   = `cif2_arm1_28' - `cif2_arm0_28'

* 3. Cause-Specific Cox Proportional Hazards Models (Breslow ties) + Schoenfeld PH Test
stset cr_time, failure(cr_status==1)
stcox arm, breslow nohr
local cshr1_unadj        = exp(_b[arm])
local cshr1_unadj_se_log = _se[arm]

stcox arm sofa_std, breslow nohr
local cshr1_adj        = exp(_b[arm])
local cshr1_adj_se_log = _se[arm]
local cshr1_sofa_adj   = exp(_b[sofa_std])
estat phtest, detail
matrix P1 = r(phtest)
local cr_cs1_zph_id_chi2 = P1[1, 2]

stset cr_time, failure(cr_status==2)
stcox arm, breslow nohr
local cshr2_unadj        = exp(_b[arm])
local cshr2_unadj_se_log = _se[arm]

stcox arm sofa_std, breslow nohr
local cshr2_adj        = exp(_b[arm])
local cshr2_adj_se_log = _se[arm]
local cshr2_sofa_adj   = exp(_b[sofa_std])
estat phtest, detail
matrix P2 = r(phtest)
local cr_cs2_zph_id_chi2 = P2[1, 2]

* 4. Fine-Gray Subdistribution Hazard Models (Native Stata `stcrreg`)
stset cr_time, failure(cr_status==1)
stcrreg arm, compete(cr_status==2) noshr
local shr1_unadj        = exp(_b[arm])
local shr1_unadj_se_log = _se[arm]

stcrreg arm sofa_std, compete(cr_status==2) noshr
local shr1_adj        = exp(_b[arm])
local shr1_adj_se_log = _se[arm]
local shr1_sofa_adj   = exp(_b[sofa_std])

* Export Fine-Gray / CIF diagnostic plot
stcurve, cif at1(arm=0 sofa_std=0) at2(arm=1 sofa_std=0) ///
    lcolor("0 114 178" "213 94 0") lwidth(medthick medthick) ///
    graphregion(color(white)) plotregion(color(white)) ///
    title("ICU Live Discharge CIF by Treatment Arm (Fine-Gray)") ///
    xtitle("ICU Follow-Up Time (Days)") ytitle("Cumulative Incidence Function") ///
    legend(order(1 "Control (Arm 0)" 2 "Protocol (Arm 1)") region(lcolor(none)))
graph export "outputs/stata_figs/mod12_km_vs_cif.svg", replace

stset cr_time, failure(cr_status==2)
stcrreg arm, compete(cr_status==1) noshr
local shr2_unadj        = exp(_b[arm])
local shr2_unadj_se_log = _se[arm]

stcrreg arm sofa_std, compete(cr_status==1) noshr
local shr2_adj        = exp(_b[arm])
local shr2_adj_se_log = _se[arm]
local shr2_sofa_adj   = exp(_b[sofa_std])

* 5. Crossing-Hazards Overall Survival: Cox PH, Schoenfeld PH Test, Landmark HRs & RMST
stset xh_time, failure(xh_status==1)

* Crossing-hazards KM plot (Okabe-Ito colors on white background)
sts graph, by(arm) ///
    plot1opts(lcolor("0 114 178") lwidth(medthick)) ///
    plot2opts(lcolor("213 94 0") lwidth(medthick)) ///
    graphregion(color(white)) plotregion(color(white)) ///
    title("Crossing-Hazards Survival Curves (RMST Horizon Contrast)") ///
    xtitle("Follow-Up Time (Months)") ytitle("Overall Survival S(t)") ///
    legend(order(1 "Control (Arm 0)" 2 "Immunotherapy (Arm 1)") region(lcolor(none)))
graph export "outputs/stata_figs/mod12_crossing_rmst.svg", replace

stcox arm, breslow nohr
local xh_cox_hr_unadj     = exp(_b[arm])
local xh_cox_se_log_unadj = _se[arm]
local xh_cox_p_unadj      = 2 * normal(-abs(_b[arm] / _se[arm]))

estat phtest, detail
matrix PX_id = r(phtest)
local xh_zph_id_chi2 = PX_id[1, 2]
local xh_zph_id_p    = PX_id[1, 4]

estat phtest, km detail
matrix PX_km = r(phtest)
local xh_zph_km_chi2 = PX_km[1, 2]
local xh_zph_km_p    = PX_km[1, 4]

stcox arm sofa_std, breslow nohr
local xh_cox_hr_adj     = exp(_b[arm])
local xh_cox_se_log_adj = _se[arm]

* Landmark Early (0, 6] vs Late (6, 36] Cox HRs
gen double t_early = min(xh_time, 6.0)
gen byte   s_early = cond(xh_time <= 6.0, xh_status, 0)
stset t_early, failure(s_early==1)
stcox arm, breslow nohr
local xh_cox_hr_early = exp(_b[arm])

stset xh_time, failure(xh_status==1)
stcox arm if xh_time > 6.0, breslow nohr
local xh_cox_hr_late = exp(_b[arm])

* Exact RMST & Greenwood-integral SE at tau in {6, 12, 24, 36}
* (Equivalent to `strmst2 arm, tau(36)` from SSC)
mata:
void compute_rmst_arm(real scalar arm_val, real scalar tau, string scalar prefix) {
    t_all = st_data(., "xh_time")
    e_all = st_data(., "xh_status")
    a_all = st_data(., "arm")
    idx = selectindex(a_all :== arm_val)
    t = t_all[idx]
    e = e_all[idx]
    ord = order(t, 1)
    t = t[ord]
    e = e[ord]
    n = rows(t)

    ev_t = J(0, 1, .)
    ev_d = J(0, 1, .)
    ev_y = J(0, 1, .)
    ev_s = J(0, 1, .)

    surv = 1.0
    i = 1
    while (i <= n) {
        tcur = t[i]
        if (tcur > tau) break
        nrisk = n - i + 1
        d = 0
        j = i
        while (j <= n & t[j] == tcur) {
            if (e[j] == 1) d = d + 1
            j = j + 1
        }
        if (d > 0) {
            surv = surv * (1.0 - d / nrisk)
            ev_t = ev_t \ tcur
            ev_d = ev_d \ d
            ev_y = ev_y \ nrisk
            ev_s = ev_s \ surv
        }
        i = j
    }

    m = rows(ev_t)
    grid_t = 0.0 \ ev_t \ tau
    grid_s = 1.0 \ ev_s
    seg = (grid_t[2..(m+2)] :- grid_t[1..(m+1)]) :* grid_s
    rmst = sum(seg)

    rem = 0.0
    v = 0.0
    for (k = m; k >= 1; k--) {
        rem = rem + seg[k + 1]
        if (ev_y[k] > ev_d[k]) {
            v = v + (rem^2) * (ev_d[k] / (ev_y[k] * (ev_y[k] - ev_d[k])))
        }
    }
    st_numscalar(prefix + "_rmst", rmst)
    st_numscalar(prefix + "_se", sqrt(v))
    st_numscalar(prefix + "_s", surv)
}
end

foreach tau in 6 12 24 36 {
    mata: compute_rmst_arm(0, `tau', "r0_`tau'")
    mata: compute_rmst_arm(1, `tau', "r1_`tau'")
    local rmst`tau'_arm0    = scalar(r0_`tau'_rmst)
    local rmst`tau'_arm0_se = scalar(r0_`tau'_se)
    local rmst`tau'_arm1    = scalar(r1_`tau'_rmst)
    local rmst`tau'_arm1_se = scalar(r1_`tau'_se)
    local rmst`tau'_diff    = `rmst`tau'_arm1' - `rmst`tau'_arm0'
    local rmst`tau'_diff_se = sqrt(`rmst`tau'_arm0_se'^2 + `rmst`tau'_arm1_se'^2)
    local rmst`tau'_p       = 2 * normal(-abs(`rmst`tau'_diff' / `rmst`tau'_diff_se'))
    local xh_s0_`tau'       = scalar(r0_`tau'_s)
    local xh_s1_`tau'       = scalar(r1_`tau'_s)
}

* 6. Write parity JSON (outputs/out_stata.json)
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "n_total": "' (`n_total') "," _n
file write fh `"  "n_control": "' (`n_control') "," _n
file write fh `"  "n_treat": "' (`n_treat') "," _n
file write fh `"  "sofa_mean_control": "' %10.6f (`sofa_mean_control') "," _n
file write fh `"  "sofa_mean_treat": "' %10.6f (`sofa_mean_treat') "," _n
file write fh `"  "sofa_smd": "' %10.6f (`sofa_smd') "," _n
file write fh `"  "cr_cens_all": "' (`cr_cens_all') "," _n
file write fh `"  "cr_ev1_all": "' (`cr_ev1_all') "," _n
file write fh `"  "cr_ev2_all": "' (`cr_ev2_all') "," _n
file write fh `"  "cr_ev1_arm0": "' (`cr_ev1_arm0') "," _n
file write fh `"  "cr_ev2_arm0": "' (`cr_ev2_arm0') "," _n
file write fh `"  "cr_ev1_arm1": "' (`cr_ev1_arm1') "," _n
file write fh `"  "cr_ev2_arm1": "' (`cr_ev2_arm1') "," _n
file write fh `"  "xh_deaths_arm0": "' (`xh_deaths_arm0') "," _n
file write fh `"  "xh_deaths_arm1": "' (`xh_deaths_arm1') "," _n

file write fh `"  "cr_surv_all_28": "' %10.6f (`cr_surv_all_28') "," _n
file write fh `"  "cr_surv_all_28_se": "' %10.6f (`cr_surv_all_28_se') "," _n
file write fh `"  "cr_na_all_28": "' %10.6f (`cr_na_all_28') "," _n
file write fh `"  "naive_1mkm1_all_28": "' %10.6f (`naive_1mkm1_all_28') "," _n
file write fh `"  "naive_1mkm2_all_28": "' %10.6f (`naive_1mkm2_all_28') "," _n
file write fh `"  "naive_sum_all_28": "' %10.6f (`naive_sum_all_28') "," _n
file write fh `"  "cif1_all_28": "' %10.6f (`cif1_all_28') "," _n
file write fh `"  "cif2_all_28": "' %10.6f (`cif2_all_28') "," _n
file write fh `"  "cif_sum_all_28": "' %10.6f (`cif_sum_all_28') "," _n
file write fh `"  "bias_1mkm1_all_28": "' %10.6f (`bias_1mkm1_all_28') "," _n
file write fh `"  "bias_1mkm2_all_28": "' %10.6f (`bias_1mkm2_all_28') "," _n

file write fh `"  "cr_surv_arm0_28": "' %10.6f (`cr_surv_arm0_28') "," _n
file write fh `"  "naive_1mkm1_arm0_28": "' %10.6f (`naive_1mkm1_arm0_28') "," _n
file write fh `"  "naive_1mkm2_arm0_28": "' %10.6f (`naive_1mkm2_arm0_28') "," _n
file write fh `"  "naive_sum_arm0_28": "' %10.6f (`naive_sum_arm0_28') "," _n
file write fh `"  "cif1_arm0_28": "' %10.6f (`cif1_arm0_28') "," _n
file write fh `"  "cif2_arm0_28": "' %10.6f (`cif2_arm0_28') "," _n
file write fh `"  "bias_1mkm1_arm0_28": "' %10.6f (`bias_1mkm1_arm0_28') "," _n

file write fh `"  "cr_surv_arm1_28": "' %10.6f (`cr_surv_arm1_28') "," _n
file write fh `"  "naive_1mkm1_arm1_28": "' %10.6f (`naive_1mkm1_arm1_28') "," _n
file write fh `"  "naive_1mkm2_arm1_28": "' %10.6f (`naive_1mkm2_arm1_28') "," _n
file write fh `"  "naive_sum_arm1_28": "' %10.6f (`naive_sum_arm1_28') "," _n
file write fh `"  "cif1_arm1_28": "' %10.6f (`cif1_arm1_28') "," _n
file write fh `"  "cif2_arm1_28": "' %10.6f (`cif2_arm1_28') "," _n
file write fh `"  "bias_1mkm1_arm1_28": "' %10.6f (`bias_1mkm1_arm1_28') "," _n

file write fh `"  "diff_cif1_28": "' %10.6f (`diff_cif1_28') "," _n
file write fh `"  "diff_naive1_28": "' %10.6f (`diff_naive1_28') "," _n
file write fh `"  "diff_cif2_28": "' %10.6f (`diff_cif2_28') "," _n

file write fh `"  "cshr1_unadj": "' %10.6f (`cshr1_unadj') "," _n
file write fh `"  "cshr1_unadj_se_log": "' %10.6f (`cshr1_unadj_se_log') "," _n
file write fh `"  "cshr2_unadj": "' %10.6f (`cshr2_unadj') "," _n
file write fh `"  "cshr2_unadj_se_log": "' %10.6f (`cshr2_unadj_se_log') "," _n
file write fh `"  "cshr1_adj": "' %10.6f (`cshr1_adj') "," _n
file write fh `"  "cshr1_adj_se_log": "' %10.6f (`cshr1_adj_se_log') "," _n
file write fh `"  "cshr1_sofa_adj": "' %10.6f (`cshr1_sofa_adj') "," _n
file write fh `"  "cshr2_adj": "' %10.6f (`cshr2_adj') "," _n
file write fh `"  "cshr2_adj_se_log": "' %10.6f (`cshr2_adj_se_log') "," _n
file write fh `"  "cshr2_sofa_adj": "' %10.6f (`cshr2_sofa_adj') "," _n
file write fh `"  "cr_cs1_zph_id_chi2": "' %10.6f (`cr_cs1_zph_id_chi2') "," _n
file write fh `"  "cr_cs2_zph_id_chi2": "' %10.6f (`cr_cs2_zph_id_chi2') "," _n

file write fh `"  "shr1_unadj": "' %10.6f (`shr1_unadj') "," _n
file write fh `"  "shr1_unadj_se_log": "' %10.6f (`shr1_unadj_se_log') "," _n
file write fh `"  "shr2_unadj": "' %10.6f (`shr2_unadj') "," _n
file write fh `"  "shr2_unadj_se_log": "' %10.6f (`shr2_unadj_se_log') "," _n
file write fh `"  "shr1_adj": "' %10.6f (`shr1_adj') "," _n
file write fh `"  "shr1_adj_se_log": "' %10.6f (`shr1_adj_se_log') "," _n
file write fh `"  "shr1_sofa_adj": "' %10.6f (`shr1_sofa_adj') "," _n
file write fh `"  "shr2_adj": "' %10.6f (`shr2_adj') "," _n
file write fh `"  "shr2_adj_se_log": "' %10.6f (`shr2_adj_se_log') "," _n
file write fh `"  "shr2_sofa_adj": "' %10.6f (`shr2_sofa_adj') "," _n

file write fh `"  "xh_cox_hr_unadj": "' %10.6f (`xh_cox_hr_unadj') "," _n
file write fh `"  "xh_cox_se_log_unadj": "' %10.6f (`xh_cox_se_log_unadj') "," _n
file write fh `"  "xh_cox_p_unadj": "' %12.6g (`xh_cox_p_unadj') "," _n
file write fh `"  "xh_cox_hr_adj": "' %10.6f (`xh_cox_hr_adj') "," _n
file write fh `"  "xh_cox_se_log_adj": "' %10.6f (`xh_cox_se_log_adj') "," _n
file write fh `"  "xh_cox_hr_early": "' %10.6f (`xh_cox_hr_early') "," _n
file write fh `"  "xh_cox_hr_late": "' %10.6f (`xh_cox_hr_late') "," _n
file write fh `"  "xh_zph_id_chi2": "' %10.6f (`xh_zph_id_chi2') "," _n
file write fh `"  "xh_zph_id_p": "' %12.6g (`xh_zph_id_p') "," _n
file write fh `"  "xh_zph_km_chi2": "' %10.6f (`xh_zph_km_chi2') "," _n
file write fh `"  "xh_zph_km_p": "' %12.6g (`xh_zph_km_p') "," _n

foreach tau in 6 12 24 36 {
    file write fh `"  "xh_s0_`tau'": "' %10.6f (`xh_s0_`tau'') "," _n
    file write fh `"  "xh_s1_`tau'": "' %10.6f (`xh_s1_`tau'') "," _n
    file write fh `"  "rmst`tau'_arm0": "' %10.6f (`rmst`tau'_arm0') "," _n
    file write fh `"  "rmst`tau'_arm0_se": "' %10.6f (`rmst`tau'_arm0_se') "," _n
    file write fh `"  "rmst`tau'_arm1": "' %10.6f (`rmst`tau'_arm1') "," _n
    file write fh `"  "rmst`tau'_arm1_se": "' %10.6f (`rmst`tau'_arm1_se') "," _n
    file write fh `"  "rmst`tau'_diff": "' %10.6f (`rmst`tau'_diff') "," _n
    file write fh `"  "rmst`tau'_diff_se": "' %10.6f (`rmst`tau'_diff_se') "," _n
    file write fh `"  "rmst`tau'_p": "' %12.6g (`rmst`tau'_p') "," _n
}

file write fh `"  "_tolerances": {"' _n
file write fh `"    "shr1_unadj_se_log": 0.005,"' _n
file write fh `"    "shr2_unadj_se_log": 0.005,"' _n
file write fh `"    "shr1_adj_se_log": 0.005,"' _n
file write fh `"    "shr2_adj_se_log": 0.005,"' _n
file write fh `"    "cr_cs1_zph_id_chi2": 0.01,"' _n
file write fh `"    "cr_cs2_zph_id_chi2": 0.01,"' _n
file write fh `"    "xh_zph_id_chi2": 0.01,"' _n
file write fh `"    "xh_zph_km_chi2": 0.01"' _n
file write fh `"  }"' _n
file write fh "}" _n
file close fh

log close
