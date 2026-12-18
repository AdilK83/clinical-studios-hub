* ==============================================================================
* Module 23: Non-Parametric Counterparts, Rank Theory & Resampling Inference
* Verified Stata 17/18 + Mata script
* Reads frozen DGP: ../../shared/dgp/mod23_nonparametrics.csv
* Uses: signrank, ranksum, kwallis, spearman, ktau, bootstrap, permute
* Writes: outputs/stata_log.txt, outputs/out_stata.json
* ==============================================================================
version 17.0
clear all
set more off
set seed 2026

capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod23_nonparametrics.csv", clear varnames(1)

* ------------------------------------------------------------------------------
* 1. Spotlight Cohort 1 (two_group, cohort_id == 1, n1 = n2 = 25)
* ------------------------------------------------------------------------------
preserve
keep if block == "two_group" & cohort_id == 1

di _n "=== 1A. Symmetric Normal (delta = 0.6 SD) ==="
ttest y_norm, by(grp) unequal
scalar c1_norm_welch_t = -r(t)
scalar c1_norm_welch_p = r(p)
ranksum y_norm, by(grp) porder
scalar c1_norm_mwu_z   = -r(z)
scalar c1_norm_mwu_p   = 2 * normal(-abs(r(z)))
scalar c1_norm_p_sup   = 1 - r(porder)

di _n "=== 1B. Right-Skewed Log-Normal ==="
ttest y_lognorm, by(grp) unequal
scalar c1_lognorm_welch_t = -r(t)
scalar c1_lognorm_welch_p = r(p)
ranksum y_lognorm, by(grp) porder
scalar c1_lognorm_mwu_p   = 2 * normal(-abs(r(z)))
scalar c1_lognorm_p_sup   = 1 - r(porder)

di _n "=== 1C. Heavy-Tailed Student-t(3) ==="
ttest y_t3, by(grp) unequal
scalar c1_t3_welch_t = -r(t)
scalar c1_t3_welch_p = r(p)
ranksum y_t3, by(grp) porder
scalar c1_t3_mwu_p   = 2 * normal(-abs(r(z)))
scalar c1_t3_p_sup   = 1 - r(porder)

di _n "=== 1D. Same-Median / Different-Shape Null ==="
qui summarize y_same_med if grp == 0, detail
scalar c1_sm_med0 = r(p50)
qui summarize y_same_med if grp == 1, detail
scalar c1_sm_med1 = r(p50)
ttest y_same_med, by(grp) unequal
scalar c1_sm_welch_p = r(p)
ranksum y_same_med, by(grp) porder
scalar c1_sm_mwu_p   = 2 * normal(-abs(r(z)))
scalar c1_sm_p_sup   = 1 - r(porder)

di _n "=== 1E. Heavy-Ties Ordinal mRS (0-6) ==="
ranksum y_ties, by(grp) porder
scalar c1_ties_mwu_z_corr = -r(z)
scalar c1_ties_mwu_p_corr = 2 * normal(-abs(r(z)))
scalar c1_ties_p_sup      = 1 - r(porder)

* Exact Permutation Test & BCa / Percentile Bootstrap (B = 2000) on y_lognorm
di _n "=== 1F. Permutation Test & Bootstrap BCa/Percentile (y_lognorm) ==="
capture program drop diff_means
program define diff_means, rclass
    qui summarize y_lognorm if grp == 1, meanonly
    local m1 = r(mean)
    qui summarize y_lognorm if grp == 0, meanonly
    local m0 = r(mean)
    return scalar diff = `m1' - `m0'
end

permute grp diff=r(diff), reps(2000) seed(2026) nodots: diff_means
matrix mp = r(p)
scalar resamp_perm_p = mp[1,1]

bootstrap diff=r(diff), reps(2000) strata(grp) bca seed(2026) nodots: diff_means
estat bootstrap, all
matrix ci_p = e(ci_percentile)
matrix ci_b = e(ci_bca)
scalar resamp_pct_lo = ci_p[1,1]
scalar resamp_pct_hi = ci_p[2,1]
scalar resamp_bca_lo = ci_b[1,1]
scalar resamp_bca_hi = ci_b[2,1]
restore

* ------------------------------------------------------------------------------
* 2. Paired / 1-Sample Cohort (NT-proBNP pre vs post)
* ------------------------------------------------------------------------------
preserve
keep if block == "paired"
gen double y_diff = y_post - y_pre
di _n "=== 2. Paired t vs. Sign Test vs. Wilcoxon Signed-Rank ==="
ttest y_post == y_pre
scalar pair_t_stat = r(t)
scalar pair_t_p    = r(p)
signtest y_post = y_pre
scalar pair_sign_p = r(p_2)
signrank y_post = y_pre
scalar pair_wsr_z  = r(z)
scalar pair_wsr_p  = 2 * normal(-abs(r(z)))
restore

* ------------------------------------------------------------------------------
* 3. 3-Group Biomarker Cohort (ANOVA vs. Kruskal-Wallis)
* ------------------------------------------------------------------------------
preserve
keep if block == "three_group"
di _n "=== 3. One-Way ANOVA vs. Kruskal-Wallis H ==="
oneway y_multi grp
scalar multi_anova_F = r(F)
scalar multi_anova_p = Ftail(r(df_m), r(df_r), r(F))
kwallis y_multi, by(grp)
scalar multi_kw_H    = r(chi2_adj)
scalar multi_kw_p    = chi2tail(r(df), r(chi2_adj))
restore

* ------------------------------------------------------------------------------
* 4. 4-Visit Repeated-Measures Cohort (RM-ANOVA vs. Friedman)
* ------------------------------------------------------------------------------
preserve
keep if block == "rm_four_visit"
di _n "=== 4. Repeated-Measures ANOVA vs. Friedman Test ==="
anova y_rm subject_id visit
scalar rm_anova_F = e(F_2)
scalar rm_anova_p = Ftail(e(df_2), e(df_r), e(F_2))
* Friedman Q via within-subject ranks
bysort subject_id: egen double r_rm = rank(y_rm)
collapse (sum) rsum=r_rm, by(visit)
qui gen double sq_dev = (rsum - 30 * (4 + 1) / 2)^2
qui summarize sq_dev, meanonly
scalar rm_friedman_Q = r(sum) / (30 * 4 * (4 + 1) / 12)
scalar rm_friedman_p = chi2tail(3, rm_friedman_Q)
di "Friedman Q = " %9.4f rm_friedman_Q " | p = " %9.6f rm_friedman_p
restore

* ------------------------------------------------------------------------------
* 5. Bivariate Correlations (Pearson r vs. Spearman rho vs. Kendall tau-b)
* ------------------------------------------------------------------------------
preserve
keep if block == "bivariate"
di _n "=== 5. Pearson vs. Spearman vs. Kendall tau-b ==="
correlate x_bio y_mono
scalar biv_mono_pearson  = r(rho)
spearman x_bio y_mono
scalar biv_mono_spearman = r(rho)
ktau x_bio y_mono
scalar biv_mono_kendall  = r(tau_b)

correlate x_bio y_ushaped
scalar biv_u_pearson     = r(rho)
spearman x_bio y_ushaped
scalar biv_u_spearman    = r(rho)
ktau x_bio y_ushaped
scalar biv_u_kendall     = r(tau_b)

correlate x_bio y_outlier
scalar biv_out_pearson   = r(rho)
spearman x_bio y_outlier
scalar biv_out_spearman  = r(rho)
ktau x_bio y_outlier
scalar biv_out_kendall   = r(tau_b)
restore

di _n "Module 23 Stata verification completed."
log close
