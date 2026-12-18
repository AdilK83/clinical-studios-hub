* ==============================================================================
* Module 07: Non-Collapsibility & Interactive RR vs. OR vs. HR
* Standalone Stata 17/18 verification script
* Reads frozen DGP CSV (../../shared/dgp/mod07_effect_measures.csv)
* Writes: outputs/stata_log.txt, outputs/out_stata.json
* ==============================================================================
version 17.0
clear all
set more off
capture log close

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod07_effect_measures.csv", clear

count
local n_total = r(N)
count if arm == 0
local n_control = r(N)
count if arm == 1
local n_treat = r(N)

* 1. Baseline balance check
quietly summarize x_biomarker if arm == 0
local x_mean_control = r(mean)
local x_var0 = r(Var)
quietly summarize x_biomarker if arm == 1
local x_mean_treat = r(mean)
local x_var1 = r(Var)
local x_smd = (`x_mean_treat' - `x_mean_control') / sqrt(0.5 * (`x_var0' + `x_var1'))

* 2. Binary logistic regimes: y_low, y_mod, y_high
foreach reg in low mod high {
    local yvar "y_`reg'"
    quietly summarize `yvar' if arm == 0
    local `reg'_p0 = r(mean)
    quietly summarize `yvar' if arm == 1
    local `reg'_p1 = r(mean)
    local `reg'_rd_unadj = ``reg'_p1' - ``reg'_p0'
    local `reg'_rr_unadj = ``reg'_p1' / ``reg'_p0'
    local `reg'_or_unadj = (``reg'_p1' / (1 - ``reg'_p1')) / (``reg'_p0' / (1 - ``reg'_p0'))

    * RD via OLS with HC1 robust SE
    regress `yvar' arm, vce(robust)
    local `reg'_rd_se_unadj = _se[arm]
    regress `yvar' arm x_biomarker, vce(robust)
    local `reg'_rd_adj = _b[arm]
    local `reg'_rd_se_adj = _se[arm]

    * Unadjusted & conditional logistic regression
    logit `yvar' arm
    local `reg'_or_unadj_se_log = _se[arm]
    logit `yvar' arm x_biomarker
    local `reg'_or_cond = exp(_b[arm])
    local `reg'_or_cond_se_log = _se[arm]

    * Marginal standardization (G-computation) via margins
    margins arm
    matrix M = r(b)
    local `reg'_gcomp_p0 = M[1,1]
    local `reg'_gcomp_p1 = M[1,2]
    local `reg'_gcomp_rd = ``reg'_gcomp_p1' - ``reg'_gcomp_p0'
    local `reg'_gcomp_rr = ``reg'_gcomp_p1' / ``reg'_gcomp_p0'
    local `reg'_gcomp_or = (``reg'_gcomp_p1' / (1 - ``reg'_gcomp_p1')) / (``reg'_gcomp_p0' / (1 - ``reg'_gcomp_p0'))
}

local high_rr_zhang_yu_from_or_cond = `high_or_cond' / (1 - `high_p0' + `high_p0' * `high_or_cond')
local high_rr_exact_from_or_marg = `high_or_unadj' / (1 - `high_p0' + `high_p0' * `high_or_unadj')

* 3. Constant-RR regime (y_rr_const ~ arm + x_high): exact collapsibility of RR & RD
quietly summarize y_rr_const if arm == 0
local rrc_p0 = r(mean)
quietly summarize y_rr_const if arm == 1
local rrc_p1 = r(mean)
local rrc_rd_unadj = `rrc_p1' - `rrc_p0'
local rrc_rr_unadj = `rrc_p1' / `rrc_p0'

regress y_rr_const arm x_high, vce(robust)
local rrc_rd_adj = _b[arm]

glm y_rr_const arm x_high, family(binomial) link(log)
local rrc_rr_logbin_adj = exp(_b[arm])
local rrc_rr_logbin_se_log = _se[arm]

poisson y_rr_const arm x_high
local rrc_rr_pois_adj = exp(_b[arm])
local rrc_rr_pois_se_naive = _se[arm]

poisson y_rr_const arm x_high, vce(robust)
local rrc_rr_pois_se_robust = _se[arm]

* 4. Break It: Log-binomial convergence failure vs Modified Poisson robust SE
capture glm y_high arm x_biomarker, family(binomial) link(log) iterate(50)
local break_logbin_high_failed = (_rc != 0 | e(converged) == 0)

poisson y_high arm x_biomarker
local break_pois_high_rr_adj = exp(_b[arm])
local break_pois_high_se_naive = _se[arm]

poisson y_high arm x_biomarker, vce(robust)
local break_pois_high_se_robust = _se[arm]

* 5. Survival / Cox PH non-collapsibility & depletion of susceptibles (Breslow ties)
count if arm == 0 & surv_status == 1
local surv_events_control = r(N)
count if arm == 1 & surv_status == 1
local surv_events_treat = r(N)

stset surv_time, failure(surv_status==1)
stcox arm, breslow
local cox_hr_unadj = exp(_b[arm])
local cox_se_log_hr_unadj = _se[arm]

stcox arm x_biomarker, breslow
local cox_hr_adj = exp(_b[arm])
local cox_se_log_hr_adj = _se[arm]

* Early window (0, 1.0]
gen double t_early = min(surv_time, 1.0)
gen byte ev_early = cond(surv_time <= 1.0, surv_status, 0)
stset t_early, failure(ev_early==1)
stcox arm, breslow
local cox_hr_early_unadj = exp(_b[arm])
stcox arm x_biomarker, breslow
local cox_hr_early_adj = exp(_b[arm])

* Late window (1.0, 5.0]
stset surv_time, failure(surv_status==1)
stcox arm if surv_time > 1.0, breslow
local cox_hr_late_unadj = exp(_b[arm])
stcox arm x_biomarker if surv_time > 1.0, breslow
local cox_hr_late_adj = exp(_b[arm])

* Write parity JSON (outputs/out_stata.json)
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "n_total": "' (`n_total') "," _n
file write fh `"  "n_control": "' (`n_control') "," _n
file write fh `"  "n_treat": "' (`n_treat') "," _n
file write fh `"  "x_mean_control": "' %9.6f (`x_mean_control') "," _n
file write fh `"  "x_mean_treat": "' %9.6f (`x_mean_treat') "," _n
file write fh `"  "x_smd": "' %9.6f (`x_smd') "," _n
file write fh `"  "low_p0": "' %9.6f (`low_p0') "," _n
file write fh `"  "low_p1": "' %9.6f (`low_p1') "," _n
file write fh `"  "low_rd_unadj": "' %9.6f (`low_rd_unadj') "," _n
file write fh `"  "low_rd_adj": "' %9.6f (`low_rd_adj') "," _n
file write fh `"  "low_rd_se_unadj": "' %9.6f (`low_rd_se_unadj') "," _n
file write fh `"  "low_rd_se_adj": "' %9.6f (`low_rd_se_adj') "," _n
file write fh `"  "low_rr_unadj": "' %9.6f (`low_rr_unadj') "," _n
file write fh `"  "low_or_unadj": "' %9.6f (`low_or_unadj') "," _n
file write fh `"  "low_or_cond": "' %9.6f (`low_or_cond') "," _n
file write fh `"  "mod_p0": "' %9.6f (`mod_p0') "," _n
file write fh `"  "mod_p1": "' %9.6f (`mod_p1') "," _n
file write fh `"  "mod_rd_unadj": "' %9.6f (`mod_rd_unadj') "," _n
file write fh `"  "mod_rd_adj": "' %9.6f (`mod_rd_adj') "," _n
file write fh `"  "mod_rd_se_unadj": "' %9.6f (`mod_rd_se_unadj') "," _n
file write fh `"  "mod_rd_se_adj": "' %9.6f (`mod_rd_se_adj') "," _n
file write fh `"  "mod_rr_unadj": "' %9.6f (`mod_rr_unadj') "," _n
file write fh `"  "mod_or_unadj": "' %9.6f (`mod_or_unadj') "," _n
file write fh `"  "mod_or_unadj_se_log": "' %9.6f (`mod_or_unadj_se_log') "," _n
file write fh `"  "mod_or_cond": "' %9.6f (`mod_or_cond') "," _n
file write fh `"  "mod_or_cond_se_log": "' %9.6f (`mod_or_cond_se_log') "," _n
file write fh `"  "mod_gcomp_rr": "' %9.6f (`mod_gcomp_rr') "," _n
file write fh `"  "mod_gcomp_or": "' %9.6f (`mod_gcomp_or') "," _n
file write fh `"  "high_p0": "' %9.6f (`high_p0') "," _n
file write fh `"  "high_p1": "' %9.6f (`high_p1') "," _n
file write fh `"  "high_rd_unadj": "' %9.6f (`high_rd_unadj') "," _n
file write fh `"  "high_rd_adj": "' %9.6f (`high_rd_adj') "," _n
file write fh `"  "high_rd_se_unadj": "' %9.6f (`high_rd_se_unadj') "," _n
file write fh `"  "high_rd_se_adj": "' %9.6f (`high_rd_se_adj') "," _n
file write fh `"  "high_rr_unadj": "' %9.6f (`high_rr_unadj') "," _n
file write fh `"  "high_or_unadj": "' %9.6f (`high_or_unadj') "," _n
file write fh `"  "high_or_unadj_se_log": "' %9.6f (`high_or_unadj_se_log') "," _n
file write fh `"  "high_or_cond": "' %9.6f (`high_or_cond') "," _n
file write fh `"  "high_or_cond_se_log": "' %9.6f (`high_or_cond_se_log') "," _n
file write fh `"  "high_gcomp_p0": "' %9.6f (`high_gcomp_p0') "," _n
file write fh `"  "high_gcomp_p1": "' %9.6f (`high_gcomp_p1') "," _n
file write fh `"  "high_gcomp_rd": "' %9.6f (`high_gcomp_rd') "," _n
file write fh `"  "high_gcomp_rr": "' %9.6f (`high_gcomp_rr') "," _n
file write fh `"  "high_gcomp_or": "' %9.6f (`high_gcomp_or') "," _n
file write fh `"  "high_rr_zhang_yu_from_or_cond": "' %9.6f (`high_rr_zhang_yu_from_or_cond') "," _n
file write fh `"  "high_rr_exact_from_or_marg": "' %9.6f (`high_rr_exact_from_or_marg') "," _n
file write fh `"  "rrc_p0": "' %9.6f (`rrc_p0') "," _n
file write fh `"  "rrc_p1": "' %9.6f (`rrc_p1') "," _n
file write fh `"  "rrc_rd_unadj": "' %9.6f (`rrc_rd_unadj') "," _n
file write fh `"  "rrc_rd_adj": "' %9.6f (`rrc_rd_adj') "," _n
file write fh `"  "rrc_rr_unadj": "' %9.6f (`rrc_rr_unadj') "," _n
file write fh `"  "rrc_rr_logbin_adj": "' %9.6f (`rrc_rr_logbin_adj') "," _n
file write fh `"  "rrc_rr_logbin_se_log": "' %9.6f (`rrc_rr_logbin_se_log') "," _n
file write fh `"  "rrc_rr_pois_adj": "' %9.6f (`rrc_rr_pois_adj') "," _n
file write fh `"  "rrc_rr_pois_se_naive": "' %9.6f (`rrc_rr_pois_se_naive') "," _n
file write fh `"  "rrc_rr_pois_se_robust": "' %9.6f (`rrc_rr_pois_se_robust') "," _n
file write fh `"  "break_logbin_high_failed": "' (`break_logbin_high_failed') "," _n
file write fh `"  "break_pois_high_rr_adj": "' %9.6f (`break_pois_high_rr_adj') "," _n
file write fh `"  "break_pois_high_se_naive": "' %9.6f (`break_pois_high_se_naive') "," _n
file write fh `"  "break_pois_high_se_robust": "' %9.6f (`break_pois_high_se_robust') "," _n
file write fh `"  "surv_events_control": "' (`surv_events_control') "," _n
file write fh `"  "surv_events_treat": "' (`surv_events_treat') "," _n
file write fh `"  "cox_hr_unadj": "' %9.6f (`cox_hr_unadj') "," _n
file write fh `"  "cox_se_log_hr_unadj": "' %9.6f (`cox_se_log_hr_unadj') "," _n
file write fh `"  "cox_hr_adj": "' %9.6f (`cox_hr_adj') "," _n
file write fh `"  "cox_se_log_hr_adj": "' %9.6f (`cox_se_log_hr_adj') "," _n
file write fh `"  "cox_hr_early_unadj": "' %9.6f (`cox_hr_early_unadj') "," _n
file write fh `"  "cox_hr_early_adj": "' %9.6f (`cox_hr_early_adj') "," _n
file write fh `"  "cox_hr_late_unadj": "' %9.6f (`cox_hr_late_unadj') "," _n
file write fh `"  "cox_hr_late_adj": "' %9.6f (`cox_hr_late_adj') _n
file write fh "}" _n
file close fh

log close
