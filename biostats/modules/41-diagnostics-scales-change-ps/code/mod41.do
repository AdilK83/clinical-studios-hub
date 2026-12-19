* ==============================================================================
* Module 41: Regression Diagnostics, Scale Transformations, Change Scores &
*            Propensity-Score Myths
* Standalone Stata 17/18 Verification Script
* Reads:  ../../shared/dgp/mod41_*.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json
* ==============================================================================

version 17.0
clear all
set more off

capture mkdir outputs
capture log close
log using "outputs/stata_log.txt", text replace

* ==============================================================================
* BLOCK A: Skewed Hospital Cost & CRP — Jensen, log(Y+1), Duan & Gamma GLM
* ==============================================================================
import delimited "../../shared/dgp/mod41_skewed_scale.csv", clear

* 1. Raw OLS on hospital cost
regress cost_inr trt severity
scalar ols_raw_beta_trt = _b[trt]
scalar ols_raw_se_trt   = _se[trt]
scalar ols_raw_mean_c0  = _b[_cons]
scalar ols_raw_mean_c1  = _b[_cons] + _b[trt]

* 2. Log-OLS + Naive Back-Transformation + Duan's Smearing Estimator
gen double log_cost = ln(cost_inr)
regress log_cost trt severity
scalar log_ols_beta_trt = _b[trt]
scalar log_ols_se_trt   = _se[trt]
scalar log_ols_ratio    = exp(_b[trt])
scalar log_ols_sigma    = e(rmse)

predict double log_hat, xb
predict double log_res, resid
gen double exp_res = exp(log_res)
quietly summarize exp_res
scalar duan_smear = r(mean)

gen double naive_pred = exp(log_hat)
quietly summarize cost_inr
scalar emp_mean_all = r(mean)
quietly summarize naive_pred
scalar naive_mean_all = r(mean)
scalar duan_mean_all  = naive_mean_all * duan_smear
scalar jensen_bias_pct = 100 * (emp_mean_all - naive_mean_all) / emp_mean_all
scalar naive_mean_c0 = exp(_b[_cons])
scalar naive_mean_c1 = exp(_b[_cons] + _b[trt])
scalar duan_mean_c0  = naive_mean_c0 * duan_smear
scalar duan_mean_c1  = naive_mean_c1 * duan_smear

* 3. Gamma GLM (log link) — Exact Unit Invariance Check (cost vs cost/100)
glm cost_inr trt severity, family(gamma) link(log) scale(x2)
scalar gamma_beta_trt = _b[trt]
scalar gamma_se_trt   = _se[trt]
scalar gamma_t_trt    = _b[trt] / _se[trt]
scalar gamma_ratio    = exp(_b[trt])
scalar gamma_mean_c0  = exp(_b[_cons])
scalar gamma_mean_c1  = exp(_b[_cons] + _b[trt])

* Also check robust SE Gamma GLM for clinical practice
glm cost_inr trt severity, family(gamma) link(log) vce(robust)

gen double cost_div100 = cost_inr / 100
glm cost_div100 trt severity, family(gamma) link(log) scale(x2)
scalar gamma_div100_beta_trt = _b[trt]
scalar gamma_div100_se_trt   = _se[trt]
scalar gamma_div100_t_trt    = _b[trt] / _se[trt]

* 4. log(Y + 1) Unit-Dependence Distortion on CRP (mg/L vs mg/L / 100)
gen double log1p_raw    = ln(crp_mg_l + 1)
gen double log1p_div100 = ln(crp_mg_l / 100 + 1)

regress log1p_raw trt severity
scalar log1p_raw_beta_trt = _b[trt]
scalar log1p_raw_ratio    = exp(_b[trt])
scalar log1p_raw_t_trt    = _b[trt] / _se[trt]
scalar log1p_raw_p_trt    = 2 * ttail(e(df_r), abs(_b[trt] / _se[trt]))

regress log1p_div100 trt severity
scalar log1p_div100_beta_trt = _b[trt]
scalar log1p_div100_ratio    = exp(_b[trt])
scalar log1p_div100_t_trt    = _b[trt] / _se[trt]
scalar log1p_div100_p_trt    = 2 * ttail(e(df_r), abs(_b[trt] / _se[trt]))

* ==============================================================================
* BLOCK B: Change Scores, Percent-Change Asymmetry & Linear/Spline ANCOVA
* ==============================================================================
import delimited "../../shared/dgp/mod41_prepost_change.csv", clear

quietly correlate z_pre z_post
scalar rho_z = r(rho)
gen double z_chg = z_post - z_pre
regress z_chg trt
scalar z_chg_beta = _b[trt]
scalar z_chg_se   = _se[trt]

regress z_post trt z_pre
scalar z_anc_beta  = _b[trt]
scalar z_anc_se    = _se[trt]
scalar z_var_ratio = (z_anc_se / z_chg_se)^2

quietly correlate y_pre y_post
scalar rho_kccq = r(rho)

gen double y_chg = y_post - y_pre
gen double y_pct = 100 * (y_post - y_pre) / y_pre

regress y_chg trt
scalar kccq_chg_beta = _b[trt]
scalar kccq_chg_se   = _se[trt]
scalar kccq_chg_r2   = e(r2)

regress y_pct trt
scalar kccq_pct_beta = _b[trt]
scalar kccq_pct_se   = _se[trt]
scalar kccq_pct_r2   = e(r2)

regress y_post trt y_pre
scalar kccq_anc_beta = _b[trt]
scalar kccq_anc_se   = _se[trt]
scalar kccq_anc_r2   = e(r2)

* Quadratic & Restricted Cubic Spline ANCOVA
regress y_post c.y_pre##c.y_pre i.trt
mkspline y_rcs = y_pre, cubic nknots(4)
regress y_post trt y_rcs*
scalar kccq_rcs_beta = _b[trt]
scalar kccq_rcs_se   = _se[trt]
scalar kccq_rcs_r2   = e(r2)
test y_rcs2 y_rcs3
scalar kccq_rcs_nonlin_f = r(F)

* Multiplicative Biomarker Percent-Change Asymmetry
gen double bio_log_rat = ln(bio_post / bio_pre)
gen double bio_pct_chg = 100 * (bio_post - bio_pre) / bio_pre
quietly summarize bio_log_rat
scalar bio_mean_log_ratio = r(mean)
scalar bio_gmr            = exp(r(mean))
quietly summarize bio_pct_chg
scalar bio_mean_pct_change = r(mean)
scalar bio_pct_t_stat      = r(mean) / (r(sd) / sqrt(r(N)))

* ==============================================================================
* BLOCK C: Leverage, Studentized Residuals, Cook's D, VIF & HC3
* ==============================================================================
import delimited "../../shared/dgp/mod41_leverage_vif.csv", clear

regress y trt x_main c1 c2
estat vif
predict double h_hat, hat
predict double r_stud, rstudent
predict double cooks_d, cooksd

scalar beta_x_all = _b[x_main]
scalar h_118      = h_hat[118]
scalar rstud_118  = r_stud[118]
scalar cooksd_118 = cooks_d[118]
scalar h_119      = h_hat[119]
scalar rstud_119  = r_stud[119]
scalar cooksd_119 = cooks_d[119]
scalar h_120      = h_hat[120]
scalar rstud_120  = r_stud[120]
scalar cooksd_120 = cooks_d[120]

regress y trt x_main c1 c2 if id != 120
scalar beta_x_no120 = _b[x_main]
regress y trt x_main c1 c2 if id != 118
scalar beta_x_no118 = _b[x_main]

* Confounded model: full vs dropping high-VIF confounders
regress y_conf trt_conf x_main c1 c2
estat vif
scalar conf_full_beta_trt = _b[trt_conf]
scalar conf_full_se_trt   = _se[trt_conf]

regress y_conf trt_conf x_main
scalar conf_drop_beta_trt = _b[trt_conf]
scalar conf_drop_se_trt   = _se[trt_conf]

* Heteroscedastic SE comparison on regular n=117 cohort (Naive vs HC2 vs HC3)
regress y trt x_main c1 c2 if id <= 117
scalar se_ols_x_reg = _se[x_main]
regress y trt x_main c1 c2 if id <= 117, vce(hc2)
scalar se_hc2_x_reg = _se[x_main]
regress y trt x_main c1 c2 if id <= 117, vce(hc3)
scalar se_hc3_x_reg = _se[x_main]

* ==============================================================================
* BLOCK D: Propensity Score Matching vs Direct Spline vs Harrell PS-Spline
* ==============================================================================
import delimited "../../shared/dgp/mod41_ps_observational.csv", clear

regress y trt
scalar ps_unadj_beta = _b[trt]
scalar ps_unadj_se   = _se[trt]

* 1:1 Propensity Score Matching via teffects psmatch
teffects psmatch (y) (trt x1-x10 p1 p2), atet nn(1)

* Direct Multivariable Spline Adjustment
mkspline x1_rcs = x1, cubic nknots(4)
regress y trt x1_rcs* x2-x10 p1 p2
scalar ps_direct_beta = _b[trt]
scalar ps_direct_se   = _se[trt]

* Harrell's PS-Spline + Strong Prognostic Covariate Adjustment
logit trt x1-x10 p1 p2
predict double logit_ps, xb
mkspline lps_rcs = logit_ps, cubic nknots(4)
regress y trt lps_rcs* p1 p2
scalar ps_harrell_beta = _b[trt]
scalar ps_harrell_se   = _se[trt]

* Write JSON summary for check_parity.py
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "ols_raw_beta_trt": "'      %12.6f (ols_raw_beta_trt) "," _n
file write fh `"  "log_ols_beta_trt": "'      %12.6f (log_ols_beta_trt) "," _n
file write fh `"  "duan_smear": "'            %12.6f (duan_smear) "," _n
file write fh `"  "gamma_beta_trt": "'        %12.6f (gamma_beta_trt) "," _n
file write fh `"  "gamma_div100_beta_trt": "' %12.6f (gamma_div100_beta_trt) "," _n
file write fh `"  "log1p_raw_beta_trt": "'    %12.6f (log1p_raw_beta_trt) "," _n
file write fh `"  "log1p_div100_beta_trt": "' %12.6f (log1p_div100_beta_trt) "," _n
file write fh `"  "kccq_chg_beta": "'         %12.6f (kccq_chg_beta) "," _n
file write fh `"  "kccq_anc_beta": "'         %12.6f (kccq_anc_beta) "," _n
file write fh `"  "kccq_rcs_beta": "'         %12.6f (kccq_rcs_beta) "," _n
file write fh `"  "bio_mean_pct_change": "'   %12.6f (bio_mean_pct_change) "," _n
file write fh `"  "cooksd_120": "'            %12.6f (cooksd_120) "," _n
file write fh `"  "se_hc3_x_reg": "'          %12.6f (se_hc3_x_reg) "," _n
file write fh `"  "ps_direct_beta": "'        %12.6f (ps_direct_beta) "," _n
file write fh `"  "ps_harrell_beta": "'       %12.6f (ps_harrell_beta) _n
file write fh "}" _n
file close fh

log close
