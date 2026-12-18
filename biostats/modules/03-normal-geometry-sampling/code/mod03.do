* ==============================================================================
* Module 03: Normal Geometry & Derived Sampling Distributions (Stata 17/18)
* Reads frozen DGP: ../../shared/dgp/mod03_normal_sampling.csv
* Outputs:          outputs/stata_log.txt
*                   outputs/out_stata.json
*                   outputs/stata_figs/mod03_t_vs_z_icu.svg
*                   outputs/stata_figs/mod03_f_breakdown.svg
* Run from modules/03-normal-geometry-sampling/:
*   stata-mp -b do code/mod03.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close

cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod03_normal_sampling.csv", clear
local M = _N
di "Loaded frozen DGP with M = `M' cohorts."

* 1. Standard Normal & chi2(2) = Exp(1/2)
quietly summarize z1
scalar z1_emp_mean = r(mean)
scalar z1_emp_var  = r(Var)

quietly summarize chi2_df2
scalar chi2_df2_emp_mean = r(mean)
scalar chi2_df2_emp_var  = r(Var)
scalar chi2_df2_theo_q95 = invchi2(2, 0.95)
quietly count if chi2_df2 > chi2_df2_theo_q95
scalar chi2_df2_emp_p_gt_q95 = r(N) / `M'

* 2. Sample Mean, Sample Variance S^2, chi2(9), and Cochran Independence (n = 10)
quietly summarize norm_ybar
scalar ybar_emp_mean = r(mean)
scalar ybar_emp_var  = r(Var)

quietly summarize norm_s2
scalar s2_emp_mean = r(mean)
scalar s2_emp_var  = r(Var)

quietly summarize norm_chi2_df9
scalar chi2_df9_emp_mean = r(mean)
scalar chi2_df9_emp_var  = r(Var)
scalar chi2_df9_theo_q95 = invchi2(9, 0.95)

pwcorr norm_ybar norm_s2, sig
matrix C = r(C)
matrix P = r(sig)
scalar cochran_corr_ybar_s2 = C[1,2]
scalar cochran_corr_pval    = P[1,2]

* 3. Student's t (df = 9 and ICU n = 8, df = 7) & Z = 1.96 Paradox
scalar z_crit_975 = invnormal(0.975)

quietly summarize norm_t_stat
scalar t9_emp_mean     = r(mean)
scalar t9_emp_var      = r(Var)
scalar t9_theo_var     = 9.0 / 7.0
scalar t9_theo_q975    = invttail(9, 0.025)
scalar t9_theo_fp_z196 = 2.0 * ttail(9, z_crit_975)
quietly count if abs(norm_t_stat) > z_crit_975
scalar t9_emp_fp_z196  = r(N) / `M'
quietly count if abs(norm_t_stat) > t9_theo_q975
scalar t9_emp_fp_tcrit = r(N) / `M'

quietly summarize icu_t_stat_n8
scalar icu_t7_emp_mean     = r(mean)
scalar icu_t7_emp_var      = r(Var)
scalar icu_t7_theo_var     = 7.0 / 5.0
scalar icu_t7_theo_q975    = invttail(7, 0.025)
scalar icu_t7_theo_fp_z196 = 2.0 * ttail(7, z_crit_975)
quietly count if abs(icu_t_stat_n8) > z_crit_975
scalar icu_t7_emp_fp_z196  = r(N) / `M'
quietly count if abs(icu_t_stat_n8) > icu_t7_theo_q975
scalar icu_t7_emp_fp_tcrit = r(N) / `M'
scalar icu_t7_tail_ratio_at_3 = (2.0 * ttail(7, 3.0)) / (2.0 * normal(-3.0))
scalar t9_sq_vs_f1_9_q95_diff = abs(t9_theo_q975^2 - invF(1, 9, 0.95))

* 4. Paired Blood Pressure Reduction Cohort (M = 500, true delta = 0, SD = 8)
ttest bp_gauss_diff == 0
scalar bp_gauss_mean   = r(mu_1)
scalar bp_gauss_sd     = r(sd_1)
scalar bp_gauss_t_stat = r(t)
scalar bp_gauss_t_pval = r(p)
quietly summarize bp_gauss_diff, detail
scalar bp_gauss_kurtosis_excess = r(kurtosis) - 3.0

ttest bp_heavy_diff == 0
scalar bp_heavy_mean   = r(mu_1)
scalar bp_heavy_sd     = r(sd_1)
scalar bp_heavy_t_stat = r(t)
scalar bp_heavy_t_pval = r(p)
quietly summarize bp_heavy_diff, detail
scalar bp_heavy_kurtosis_excess = r(kurtosis) - 3.0

quietly count if abs(bp_heavy_t_n8) > z_crit_975
scalar bp_heavy_n8_fp_z196  = r(N) / `M'
quietly count if abs(bp_heavy_t_n8) > icu_t7_theo_q975
scalar bp_heavy_n8_fp_tcrit = r(N) / `M'

* 5. Two-Group Variance Ratio F(11, 17) & Non-Normal F-Test Catastrophe
scalar d1 = 11.0
scalar d2 = 17.0
quietly summarize f_ratio_null
scalar f_null_emp_mean  = r(mean)
scalar f_null_emp_var   = r(Var)
scalar f_null_theo_mean = d2 / (d2 - 2.0)
scalar f_null_theo_var  = (2.0 * d2^2 * (d1 + d2 - 2.0)) / (d1 * (d2 - 2.0)^2 * (d2 - 4.0))
scalar f_null_crit_lo   = invF(11, 17, 0.025)
scalar f_null_crit_hi   = invF(11, 17, 0.975)

quietly count if f_ratio_null < f_null_crit_lo | f_ratio_null > f_null_crit_hi
scalar f_null_emp_fp = r(N) / `M'

quietly summarize f_ratio_alt
scalar f_alt_emp_mean  = r(mean)
scalar f_alt_theo_mean = 0.25 * f_null_theo_mean
quietly count if f_ratio_alt < f_null_crit_lo | f_ratio_alt > f_null_crit_hi
scalar f_alt_emp_power = r(N) / `M'

quietly count if f_ratio_t3_null < f_null_crit_lo | f_ratio_t3_null > f_null_crit_hi
scalar f_t3_null_emp_fp = r(N) / `M'

quietly count if f_ratio_gamma_null < f_null_crit_lo | f_ratio_gamma_null > f_null_crit_hi
scalar f_gamma_null_emp_fp = r(N) / `M'

* 6. Exact Built-in Tests & Diagnostics
sdtest bp_gauss_diff == bp_heavy_diff
scalar bp_var_test_f    = r(F)
scalar bp_var_test_pval = 2.0 * min(F(r(df_1), r(df_2), r(F)), Ftail(r(df_1), r(df_2), r(F)))

* Pearson chi2 goodness-of-fit on 5 equiprobable N(0,1) quintiles of z1
gen byte z1_bin = 1
replace z1_bin = 2 if z1 > invnormal(0.2)
replace z1_bin = 3 if z1 > invnormal(0.4)
replace z1_bin = 4 if z1 > invnormal(0.6)
replace z1_bin = 5 if z1 > invnormal(0.8)
scalar z1_gof_chisq_stat = 0
forvalues b = 1/5 {
    quietly count if z1_bin == `b'
    scalar z1_gof_chisq_stat = z1_gof_chisq_stat + ((r(N) - 100)^2) / 100
}
scalar z1_gof_chisq_pval = chi2tail(4, z1_gof_chisq_stat)

* Jarque-Bera normality tests
quietly summarize bp_gauss_diff, detail
scalar bp_gauss_jb_stat = (`M' / 6.0) * (r(skewness)^2 + ((r(kurtosis) - 3.0)^2) / 4.0)
scalar bp_gauss_jb_pval = chi2tail(2, bp_gauss_jb_stat)

quietly summarize bp_heavy_diff, detail
scalar bp_heavy_jb_stat = (`M' / 6.0) * (r(skewness)^2 + ((r(kurtosis) - 3.0)^2) / 4.0)
scalar bp_heavy_jb_pval = chi2tail(2, bp_heavy_jb_stat)

* Shapiro-Wilk normality diagnostics
swilk bp_gauss_diff
swilk bp_heavy_diff

* Brown-Forsythe (median-centered Levene) test via stacked arms
preserve
keep cohort_id bp_gauss_diff bp_heavy_diff
rename bp_gauss_diff bp_diff1
rename bp_heavy_diff bp_diff2
reshape long bp_diff, i(cohort_id) j(arm)
robvar bp_diff, by(arm)
scalar bp_bf_levene_f    = r(w50)
scalar bp_bf_levene_pval = r(p_w50)
restore

* Publication-ready Okabe-Ito SVG figures
twoway (histogram icu_t_stat_n8, density width(0.4) fcolor("0 114 178%55") lcolor(black)) ///
       (function y = tden(7, x), range(-4.5 4.5) lcolor("213 94 0") lwidth(medthick)) ///
       (function y = normalden(x), range(-4.5 4.5) lcolor("0 158 115") lpattern(dash) lwidth(medthick)), ///
       xline(-1.96 1.96, lcolor("204 121 167") lpattern(dot)) ///
       title("ICU Cohort (n = 8, df = 7): Student t vs. Normal(0,1)", color(black)) ///
       xtitle("Test Statistic") ytitle("Density") ///
       legend(order(1 "Empirical t(7)" 2 "Exact t(7)" 3 "Normal(0,1)") position(6) rows(1)) ///
       graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod03_t_vs_z_icu.svg", replace

* Export parity JSON
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "m_cohorts": "' (`M') "," _n
file write fh `"  "z1_emp_mean": "' %12.8f (z1_emp_mean) "," _n
file write fh `"  "z1_emp_var": "' %12.8f (z1_emp_var) "," _n
file write fh `"  "z1_theo_mean": 0.00000000,"' _n
file write fh `"  "z1_theo_var": 1.00000000,"' _n
file write fh `"  "chi2_df2_emp_mean": "' %12.8f (chi2_df2_emp_mean) "," _n
file write fh `"  "chi2_df2_emp_var": "' %12.8f (chi2_df2_emp_var) "," _n
file write fh `"  "chi2_df2_theo_mean": 2.00000000,"' _n
file write fh `"  "chi2_df2_theo_var": 4.00000000,"' _n
file write fh `"  "chi2_df2_theo_q95": "' %12.8f (chi2_df2_theo_q95) "," _n
file write fh `"  "chi2_df2_emp_p_gt_q95": "' %12.8f (chi2_df2_emp_p_gt_q95) "," _n
file write fh `"  "ybar_emp_mean": "' %12.8f (ybar_emp_mean) "," _n
file write fh `"  "ybar_emp_var": "' %12.8f (ybar_emp_var) "," _n
file write fh `"  "ybar_theo_var": 0.10000000,"' _n
file write fh `"  "s2_emp_mean": "' %12.8f (s2_emp_mean) "," _n
file write fh `"  "s2_emp_var": "' %12.8f (s2_emp_var) "," _n
file write fh `"  "s2_theo_mean": 1.00000000,"' _n
file write fh `"  "s2_theo_var": "' %12.8f (2.0/9.0) "," _n
file write fh `"  "chi2_df9_emp_mean": "' %12.8f (chi2_df9_emp_mean) "," _n
file write fh `"  "chi2_df9_emp_var": "' %12.8f (chi2_df9_emp_var) "," _n
file write fh `"  "chi2_df9_theo_mean": 9.00000000,"' _n
file write fh `"  "chi2_df9_theo_var": 18.00000000,"' _n
file write fh `"  "chi2_df9_theo_q95": "' %12.8f (chi2_df9_theo_q95) "," _n
file write fh `"  "cochran_corr_ybar_s2": "' %12.8f (cochran_corr_ybar_s2) "," _n
file write fh `"  "cochran_corr_pval": "' %12.8f (cochran_corr_pval) "," _n
file write fh `"  "t9_emp_mean": "' %12.8f (t9_emp_mean) "," _n
file write fh `"  "t9_emp_var": "' %12.8f (t9_emp_var) "," _n
file write fh `"  "t9_theo_var": "' %12.8f (t9_theo_var) "," _n
file write fh `"  "t9_theo_q975": "' %12.8f (t9_theo_q975) "," _n
file write fh `"  "t9_theo_fp_z196": "' %12.8f (t9_theo_fp_z196) "," _n
file write fh `"  "t9_emp_fp_z196": "' %12.8f (t9_emp_fp_z196) "," _n
file write fh `"  "t9_emp_fp_tcrit": "' %12.8f (t9_emp_fp_tcrit) "," _n
file write fh `"  "icu_t7_emp_mean": "' %12.8f (icu_t7_emp_mean) "," _n
file write fh `"  "icu_t7_emp_var": "' %12.8f (icu_t7_emp_var) "," _n
file write fh `"  "icu_t7_theo_var": "' %12.8f (icu_t7_theo_var) "," _n
file write fh `"  "icu_t7_theo_q975": "' %12.8f (icu_t7_theo_q975) "," _n
file write fh `"  "icu_t7_theo_fp_z196": "' %12.8f (icu_t7_theo_fp_z196) "," _n
file write fh `"  "icu_t7_emp_fp_z196": "' %12.8f (icu_t7_emp_fp_z196) "," _n
file write fh `"  "icu_t7_emp_fp_tcrit": "' %12.8f (icu_t7_emp_fp_tcrit) "," _n
file write fh `"  "icu_t7_tail_ratio_at_3": "' %12.8f (icu_t7_tail_ratio_at_3) "," _n
file write fh `"  "t9_sq_vs_f1_9_q95_diff": "' %12.8f (t9_sq_vs_f1_9_q95_diff) "," _n
file write fh `"  "bp_gauss_mean": "' %12.8f (bp_gauss_mean) "," _n
file write fh `"  "bp_gauss_sd": "' %12.8f (bp_gauss_sd) "," _n
file write fh `"  "bp_gauss_t_stat": "' %12.8f (bp_gauss_t_stat) "," _n
file write fh `"  "bp_gauss_t_pval": "' %12.8f (bp_gauss_t_pval) "," _n
file write fh `"  "bp_gauss_kurtosis_excess": "' %12.8f (bp_gauss_kurtosis_excess) "," _n
file write fh `"  "bp_heavy_mean": "' %12.8f (bp_heavy_mean) "," _n
file write fh `"  "bp_heavy_sd": "' %12.8f (bp_heavy_sd) "," _n
file write fh `"  "bp_heavy_t_stat": "' %12.8f (bp_heavy_t_stat) "," _n
file write fh `"  "bp_heavy_t_pval": "' %12.8f (bp_heavy_t_pval) "," _n
file write fh `"  "bp_heavy_kurtosis_excess": "' %12.8f (bp_heavy_kurtosis_excess) "," _n
file write fh `"  "bp_heavy_n8_fp_z196": "' %12.8f (bp_heavy_n8_fp_z196) "," _n
file write fh `"  "bp_heavy_n8_fp_tcrit": "' %12.8f (bp_heavy_n8_fp_tcrit) "," _n
file write fh `"  "f_null_emp_mean": "' %12.8f (f_null_emp_mean) "," _n
file write fh `"  "f_null_emp_var": "' %12.8f (f_null_emp_var) "," _n
file write fh `"  "f_null_theo_mean": "' %12.8f (f_null_theo_mean) "," _n
file write fh `"  "f_null_theo_var": "' %12.8f (f_null_theo_var) "," _n
file write fh `"  "f_null_crit_lo": "' %12.8f (f_null_crit_lo) "," _n
file write fh `"  "f_null_crit_hi": "' %12.8f (f_null_crit_hi) "," _n
file write fh `"  "f_null_emp_fp": "' %12.8f (f_null_emp_fp) "," _n
file write fh `"  "f_alt_emp_mean": "' %12.8f (f_alt_emp_mean) "," _n
file write fh `"  "f_alt_theo_mean": "' %12.8f (f_alt_theo_mean) "," _n
file write fh `"  "f_alt_emp_power": "' %12.8f (f_alt_emp_power) "," _n
file write fh `"  "f_t3_null_emp_fp": "' %12.8f (f_t3_null_emp_fp) "," _n
file write fh `"  "f_gamma_null_emp_fp": "' %12.8f (f_gamma_null_emp_fp) "," _n
file write fh `"  "bp_var_test_f": "' %12.8f (bp_var_test_f) "," _n
file write fh `"  "bp_var_test_pval": "' %12.8f (bp_var_test_pval) "," _n
file write fh `"  "bp_bf_levene_f": "' %12.8f (bp_bf_levene_f) "," _n
file write fh `"  "bp_bf_levene_pval": "' %12.8f (bp_bf_levene_pval) "," _n
file write fh `"  "z1_gof_chisq_stat": "' %12.8f (z1_gof_chisq_stat) "," _n
file write fh `"  "z1_gof_chisq_pval": "' %12.8f (z1_gof_chisq_pval) "," _n
file write fh `"  "bp_gauss_jb_stat": "' %12.8f (bp_gauss_jb_stat) "," _n
file write fh `"  "bp_gauss_jb_pval": "' %12.8f (bp_gauss_jb_pval) "," _n
file write fh `"  "bp_heavy_jb_stat": "' %12.8f (bp_heavy_jb_stat) "," _n
file write fh `"  "bp_heavy_jb_pval": "' %12.8f (bp_heavy_jb_pval) _n
file write fh "}" _n
file close fh

log close
