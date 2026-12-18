* ==============================================================================
* Module 22: Sufficient Statistics, Exponential Families & Likelihood Variants
* Standalone Stata 17/18 Verification Script
* Reads frozen DGP CSV: ../../shared/dgp/mod22_sufficiency_lik.csv
* Outputs:
*   - outputs/stata_log.txt
*   - outputs/out_stata.json
*   - outputs/stata_figs/mod22_rb_comparison.svg
* ==============================================================================
version 17.0
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

local csv_path "../../shared/dgp/mod22_sufficiency_lik.csv"

* ------------------------------------------------------------------------------
* 1. Rao-Blackwell Poisson Wards (M = 500, n = 12, lambda = 2.4)
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(1)
keep if cohort == "rao_blackwell"
destring y1 sum_y n_beds, replace

scalar lam_true   = 2.4
scalar n_beds_sc  = 12
scalar theta_true = exp(-lam_true)

gen double crude_ind = (y1 == 0)
gen double rb_est    = ((n_beds - 1) / n_beds)^sum_y
gen double lam_hat   = sum_y / n_beds

quietly summarize crude_ind
scalar rb_crude_mean = r(mean)
scalar rb_crude_var  = r(Var)

gen double crude_sqerr = (crude_ind - theta_true)^2
quietly summarize crude_sqerr
scalar rb_crude_mse = r(mean)

quietly summarize rb_est
scalar rb_umvue_mean = r(mean)
scalar rb_umvue_var  = r(Var)

gen double rb_sqerr = (rb_est - theta_true)^2
quietly summarize rb_sqerr
scalar rb_umvue_mse = r(mean)

quietly summarize lam_hat
scalar rb_lambda_hat_mean = r(mean)

scalar rb_var_ratio        = rb_crude_var / rb_umvue_var
scalar rb_mse_ratio        = rb_crude_mse / rb_umvue_mse
scalar rb_theory_crude_var = theta_true * (1 - theta_true)
scalar rb_theory_umvue_var = exp(-2 * lam_true) * (exp(lam_true / n_beds_sc) - 1)
scalar rb_theory_var_ratio = rb_theory_crude_var / rb_theory_umvue_var

display as text "=== 1. Rao-Blackwell Variance Reduction ==="
display "True exp(-2.4)       = " %9.6f theta_true
display "Crude Mean / Var     = " %9.6f rb_crude_mean " / " %9.6f rb_crude_var
display "RB UMVUE Mean / Var  = " %9.6f rb_umvue_mean " / " %9.6f rb_umvue_var
display "Empirical Var Ratio  = " %9.4f rb_var_ratio " (Theory: " %9.4f rb_theory_var_ratio ")"

twoway (histogram rb_est, width(0.015) color("0 114 178%60") lcolor("0 114 178")), ///
    xline(`=theta_true', lcolor("213 94 0") lwidth(medthick) lpattern(dash)) ///
    title("Rao-Blackwell UMVUE Sampling Distribution (M = 500 Wards)") ///
    xtitle("Estimated Zero-Event Probability exp(-lambda)") ytitle("Density") ///
    graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod22_rb_comparison.svg", replace

* ------------------------------------------------------------------------------
* 2. Exponential-Family Cumulant Derivatives A(eta), A'(eta), A''(eta)
* ------------------------------------------------------------------------------
scalar ef_bern_eta  = ln(0.30 / 0.70)
scalar ef_bern_A    = ln(1 + exp(ef_bern_eta))
scalar ef_bern_mean = invlogit(ef_bern_eta)
scalar ef_bern_var  = ef_bern_mean * (1 - ef_bern_mean)

scalar ef_pois_eta  = ln(2.40)
scalar ef_pois_A    = exp(ef_pois_eta)
scalar ef_pois_mean = exp(ef_pois_eta)
scalar ef_pois_var  = exp(ef_pois_eta)

scalar ef_exp_eta   = -0.50
scalar ef_exp_A     = -ln(-ef_exp_eta)
scalar ef_exp_mean  = -1 / ef_exp_eta
scalar ef_exp_var   = 1 / (ef_exp_eta^2)

scalar ef_norm_eta  = 3.5 / 4.0
scalar ef_norm_A    = 0.5 * 4.0 * (ef_norm_eta^2)
scalar ef_norm_mean = 4.0 * ef_norm_eta
scalar ef_norm_var  = 4.0

* ------------------------------------------------------------------------------
* 3. 1:1 Matched Case-Control: Conditional (clogit) vs Unconditional (logit)
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(1)
keep if cohort == "matched_cc"
destring pair_id exposure outcome, replace

clogit outcome exposure, group(pair_id)
scalar cc_cond_beta = _b[exposure]
scalar cc_cond_se   = _se[exposure]
scalar cc_cond_or   = exp(cc_cond_beta)

logit outcome exposure i.pair_id
scalar cc_uncond_beta     = _b[exposure]
scalar cc_uncond_or       = exp(cc_uncond_beta)
scalar cc_inflation_ratio = cc_uncond_beta / cc_cond_beta

display as text "=== 3. 1:1 Matched Case-Control ==="
display "Conditional log-OR   = " %9.6f cc_cond_beta " (SE = " %9.6f cc_cond_se ", OR = " %9.4f cc_cond_or ")"
display "Unconditional log-OR = " %9.6f cc_uncond_beta " (OR = " %9.4f cc_uncond_or ", Ratio = " %9.6f cc_inflation_ratio ")"

* ------------------------------------------------------------------------------
* 4. Rare-Event Quasi-Separated ICU Cohort (0/30 vs 10/30): Firth & Profile CI
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(1)
keep if cohort == "rare_separation"
destring exposure outcome, replace

* Note: If community-contributed `firthlogit` is installed (`ssc install firthlogit`),
* run `firthlogit outcome exposure`. Below we also solve the exact Firth modified
* score U*(beta) = X'(y - p + h*(0.5 - p)) = 0 in Mata with zero external packages.
capture which firthlogit
if _rc == 0 {
    firthlogit outcome exposure
}

mata:
void solve_firth() {
    x = st_data(., "exposure")
    y = st_data(., "outcome")
    n = rows(x)
    X = J(n, 1, 1), x
    b = (0 \ 0)
    for (iter = 1; iter <= 80; iter++) {
        eta = X * b
        p = 1 :/ (1 :+ exp(-eta))
        w = p :* (1 :- p)
        I = X' * (X :* w)
        Iinv = invsym(I)
        h = rowsum((X * Iinv) :* X) :* w
        U = X' * ((y :- p) :+ h :* (0.5 :- p))
        delta = Iinv * U
        b = b + delta
        if (max(abs(delta)) < 1e-12) break
    }
    eta = X * b
    p = 1 :/ (1 :+ exp(-eta))
    w = p :* (1 :- p)
    I = X' * (X :* w)
    se1 = sqrt(invsym(I)[2, 2])
    st_numscalar("sep_firth_beta0", b[1])
    st_numscalar("sep_firth_beta1", b[2])
    st_numscalar("sep_firth_or", exp(b[2]))
    st_numscalar("sep_firth_wald_se", se1)
}
solve_firth()
end

display as text "=== 4. Rare-Event Separation (Firth Penalized Logit) ==="
display "Firth beta0 / beta1  = " %9.6f sep_firth_beta0 " / " %9.6f sep_firth_beta1
display "Firth OR / Wald SE   = " %9.6f sep_firth_or " / " %9.6f sep_firth_wald_se

* ------------------------------------------------------------------------------
* 5. Overdispersed Counts: Poisson MLE vs Quasi-Poisson (scale(x2))
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(1)
keep if cohort == "overdisp_counts"
destring exposure count_y, replace

glm count_y exposure, family(poisson) link(log)
scalar qp_beta0    = _b[_cons]
scalar qp_beta1    = _b[exposure]
scalar qp_rr       = exp(qp_beta1)
scalar qp_pois_se1 = _se[exposure]
scalar qp_pois_z1  = qp_beta1 / qp_pois_se1
scalar qp_pois_p1  = 2 * normal(-abs(qp_pois_z1))

glm count_y exposure, family(poisson) link(log) scale(x2)
scalar qp_phi_pearson = e(phi)
scalar qp_qpois_se1   = _se[exposure]
scalar qp_qpois_t1    = qp_beta1 / qp_qpois_se1
scalar qp_qpois_p1    = 2 * ttail(e(df), abs(qp_qpois_t1))

display as text "=== 5. Poisson vs Quasi-Poisson ==="
display "Beta1 (identical)    = " %9.6f qp_beta1 " (RR = " %9.4f qp_rr ")"
display "Poisson SE / p       = " %9.6f qp_pois_se1 " / " %9.6f qp_pois_p1
display "Pearson phi          = " %9.6f qp_phi_pearson
display "Quasi-Poisson SE / p = " %9.6f qp_qpois_se1 " / " %9.6f qp_qpois_p1

* ------------------------------------------------------------------------------
* Write parity JSON (outputs/out_stata.json)
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "rb_theta_true": "'       %10.6f (theta_true) "," _n
file write fh `"  "rb_crude_mean": "'       %10.6f (rb_crude_mean) "," _n
file write fh `"  "rb_crude_var": "'        %10.6f (rb_crude_var) "," _n
file write fh `"  "rb_crude_mse": "'        %10.6f (rb_crude_mse) "," _n
file write fh `"  "rb_umvue_mean": "'       %10.6f (rb_umvue_mean) "," _n
file write fh `"  "rb_umvue_var": "'        %10.6f (rb_umvue_var) "," _n
file write fh `"  "rb_umvue_mse": "'        %10.6f (rb_umvue_mse) "," _n
file write fh `"  "rb_var_ratio": "'        %10.4f (rb_var_ratio) "," _n
file write fh `"  "rb_mse_ratio": "'        %10.4f (rb_mse_ratio) "," _n
file write fh `"  "cc_cond_beta": "'        %10.6f (cc_cond_beta) "," _n
file write fh `"  "cc_cond_se": "'          %10.6f (cc_cond_se) "," _n
file write fh `"  "cc_cond_or": "'          %10.6f (cc_cond_or) "," _n
file write fh `"  "cc_uncond_beta": "'      %10.6f (cc_uncond_beta) "," _n
file write fh `"  "cc_uncond_or": "'        %10.6f (cc_uncond_or) "," _n
file write fh `"  "cc_inflation_ratio": "'  %10.6f (cc_inflation_ratio) "," _n
file write fh `"  "sep_firth_beta0": "'     %10.6f (sep_firth_beta0) "," _n
file write fh `"  "sep_firth_beta1": "'     %10.6f (sep_firth_beta1) "," _n
file write fh `"  "sep_firth_or": "'        %10.6f (sep_firth_or) "," _n
file write fh `"  "sep_firth_wald_se": "'   %10.6f (sep_firth_wald_se) "," _n
file write fh `"  "qp_beta0": "'            %10.6f (qp_beta0) "," _n
file write fh `"  "qp_beta1": "'            %10.6f (qp_beta1) "," _n
file write fh `"  "qp_rr": "'               %10.6f (qp_rr) "," _n
file write fh `"  "qp_pois_se1": "'         %10.6f (qp_pois_se1) "," _n
file write fh `"  "qp_phi_pearson": "'      %10.6f (qp_phi_pearson) "," _n
file write fh `"  "qp_qpois_se1": "'        %10.6f (qp_qpois_se1) "," _n
file write fh `"  "qp_qpois_t1": "'         %10.6f (qp_qpois_t1) "," _n
file write fh `"  "qp_qpois_p1": "'         %10.6f (qp_qpois_p1) _n
file write fh "}" _n
file close fh

log close
