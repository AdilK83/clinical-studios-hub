*===============================================================================
* Module 45: Information Content, Precision Sizing & Everyday Inference Fallacies
* Standalone Stata 17/18 Verification Script
* Run from modules/45-information-sizing-fallacies/:
*     stata-mp -b do code/mod45.do
*===============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

*-------------------------------------------------------------------------------
* 1. Information-Loss, Gini's Mean Difference & Dichotomization (n = 300)
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod45_fallacies_bbr.csv", clear
scalar bbr_n = _N

summarize sbp, detail
scalar sbp_mean = r(mean)
scalar sbp_sd   = r(sd)
scalar sbp_gmd_normal_theory = 2 * scalar(sbp_sd) / sqrt(c(pi))

summarize crp, detail
scalar crp_mean = r(mean)
scalar crp_sd   = r(sd)
scalar crp_mean_minus_sd = scalar(crp_mean) - scalar(crp_sd)
scalar crp_q25    = r(p25)
scalar crp_median = r(p50)
scalar crp_q75    = r(p75)
scalar crp_iqr    = scalar(crp_q75) - scalar(crp_q25)

* Exact Gini's Mean Difference via Mata O(n log n) order-statistic formula
mata:
    x_sbp = sort(st_data(., "sbp"), 1)
    n = rows(x_sbp)
    idx = (1::n)
    st_numscalar("sbp_gmd", (2 / (n * (n - 1))) * sum((2 :* idx :- n :- 1) :* x_sbp))

    x_crp = sort(st_data(., "crp"), 1)
    st_numscalar("crp_gmd", (2 / (n * (n - 1))) * sum((2 :* idx :- n :- 1) :* x_crp))
end
scalar sbp_gmd_over_sd = scalar(sbp_gmd) / scalar(sbp_sd)

* Continuous two-sample t-test (arm 1 vs arm 0)
ttest sbp, by(arm) reverse
scalar sbp_cont_diff = r(mu_1) - r(mu_2)
scalar sbp_cont_t    = r(t)
scalar sbp_cont_p    = r(p)

* Dichotomization at median & 10% extreme cutoff
summarize sbp_above_med
scalar sbp_med_p_overall = r(mean)
scalar sbp_med_ess_bbr   = 3 * scalar(bbr_n) * scalar(sbp_med_p_overall) * (1 - scalar(sbp_med_p_overall))
scalar sbp_med_eff_ratio = 3 * scalar(sbp_med_p_overall) * (1 - scalar(sbp_med_p_overall))
tabulate arm sbp_above_med, chi2
scalar sbp_med_chi2_p = r(p)

summarize sbp_extreme10
scalar sbp_ext10_p_overall = r(mean)
scalar sbp_ext10_ess_bbr   = 3 * scalar(bbr_n) * scalar(sbp_ext10_p_overall) * (1 - scalar(sbp_ext10_p_overall))
scalar sbp_ext10_eff_ratio = 3 * scalar(sbp_ext10_p_overall) * (1 - scalar(sbp_ext10_p_overall))
tabulate arm sbp_extreme10, chi2
scalar sbp_ext10_chi2_p = r(p)

* Precision-based pilot sample size & power demonstration
power twomeans 138 134, sd(14) n(300)
scalar z_crit = invnormal(0.975)
scalar pilot_n_me10_exact = (scalar(z_crit) / 0.10)^2 * 0.25
scalar pilot_n_me05_exact = (scalar(z_crit) / 0.05)^2 * 0.25

*-------------------------------------------------------------------------------
* 2. Overlapping-95%-CI Pair (n1 = n2 = 50, p = 0.028)
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod45_ci_overlap.csv", clear
gen byte is_b = (group == "B")
ttest y, by(is_b) reverse
scalar ci_mean_b = r(mu_1)
scalar ci_mean_a = r(mu_2)
scalar ci_diff   = r(mu_1) - r(mu_2)
scalar ci_se_b   = r(se_1)
scalar ci_se_a   = r(se_2)
scalar ci_se_diff = r(se)
scalar ci_t_stat = r(t)
scalar ci_p_val  = r(p)

scalar t975_arm = invttail(49, 0.025)
scalar ci_a_hi95 = scalar(ci_mean_a) + scalar(t975_arm) * scalar(ci_se_a)
scalar ci_b_lo95 = scalar(ci_mean_b) - scalar(t975_arm) * scalar(ci_se_b)
scalar ci_hw95_avg = 0.5 * scalar(t975_arm) * (scalar(ci_se_a) + scalar(ci_se_b))
scalar ci_overlap_units = scalar(ci_a_hi95) - scalar(ci_b_lo95)
scalar ci_overlap_pct_each_hw = 100 * scalar(ci_overlap_units) / (2 * scalar(ci_hw95_avg))
scalar ci_overlap_pct_one_hw  = 100 * scalar(ci_overlap_units) / scalar(ci_hw95_avg)
scalar ci_touching_conf_level = 100 * (2 * normal(scalar(z_crit) / sqrt(2)) - 1)

*-------------------------------------------------------------------------------
* 3. Equivalence / Non-Inferiority TOST (n = 240, bounds [-2, +2])
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod45_tost_trial.csv", clear
ttest y_wide, by(arm) reverse
scalar tost_wide_diff   = r(mu_1) - r(mu_2)
scalar tost_wide_se     = r(se)
scalar tost_wide_p_null = r(p)
scalar dof_tost         = r(df_t)
scalar tost_wide_t_lower = (scalar(tost_wide_diff) + 2.0) / scalar(tost_wide_se)
scalar tost_wide_t_upper = (scalar(tost_wide_diff) - 2.0) / scalar(tost_wide_se)
scalar tost_wide_p_lower = ttail(scalar(dof_tost), scalar(tost_wide_t_lower))
scalar tost_wide_p_upper = 1 - ttail(scalar(dof_tost), scalar(tost_wide_t_upper))
scalar tost_wide_p_tost  = max(scalar(tost_wide_p_lower), scalar(tost_wide_p_upper))

ttest y_tight, by(arm) reverse
scalar tost_tight_diff   = r(mu_1) - r(mu_2)
scalar tost_tight_se     = r(se)
scalar tost_tight_p_null = r(p)
scalar tost_tight_t_lower = (scalar(tost_tight_diff) + 2.0) / scalar(tost_tight_se)
scalar tost_tight_t_upper = (scalar(tost_tight_diff) - 2.0) / scalar(tost_tight_se)
scalar tost_tight_p_lower = ttail(scalar(dof_tost), scalar(tost_tight_t_lower))
scalar tost_tight_p_upper = 1 - ttail(scalar(dof_tost), scalar(tost_tight_t_upper))
scalar tost_tight_p_tost  = max(scalar(tost_tight_p_lower), scalar(tost_tight_p_upper))

*-------------------------------------------------------------------------------
* 4. Subgroup Interaction Fallacy (Gelman & Stern, n = 400)
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod45_subgroup_interaction.csv", clear
gen byte is_male = (sex == "Male")

ttest y if is_male == 1, by(trt) reverse
scalar sub_male_diff = r(mu_1) - r(mu_2)
scalar sub_male_se   = r(se)
scalar sub_male_p    = r(p)

ttest y if is_male == 0, by(trt) reverse
scalar sub_fem_diff = r(mu_1) - r(mu_2)
scalar sub_fem_se   = r(se)
scalar sub_fem_p    = r(p)

regress y i.trt##i.is_male
lincom 1.trt#1.is_male
scalar sub_int_ols_est = r(estimate)
scalar sub_int_ols_se  = r(se)
scalar sub_int_ols_t   = r(t)
scalar sub_int_ols_p   = r(p)

*-------------------------------------------------------------------------------
* 5. Hoenig-Heisey Bijection & False Positive Report Probability (Mata)
*-------------------------------------------------------------------------------
mata:
    zc = invnormal(0.975)
    for (k = 1; k <= 4; k++) {
        pv = (0.05, 0.10, 0.20, 0.34)[k]
        zo = invnormal(1 - pv / 2)
        op = normal(zo - zc) + normal(-zo - zc)
        printf("p = %4.2f => observed power = %8.6f\n", pv, op)
    }
    st_numscalar("fprp_prior10_pow80", (0.05 * 0.90) / (0.05 * 0.90 + 0.80 * 0.10))
end

display "=== Module 45 Stata Verification Summary ==="
display "SBP GMD = " %8.4f scalar(sbp_gmd) " | CRP GMD = " %8.4f scalar(crp_gmd)
display "CI Overlap % (each HW) = " %6.2f scalar(ci_overlap_pct_each_hw) "% | p = " %6.4f scalar(ci_p_val)
display "TOST Wide p_TOST = " %6.4f scalar(tost_wide_p_tost) " | TOST Tight p_TOST = " %6.4f scalar(tost_tight_p_tost)
display "Subgroup Interaction OLS est = " %6.4f scalar(sub_int_ols_est) " | p = " %6.4f scalar(sub_int_ols_p)
display "FPRP (prior=0.10, power=0.80, alpha=0.05) = " %6.4f scalar(fprp_prior10_pow80)
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "45-information-sizing-fallacies","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
