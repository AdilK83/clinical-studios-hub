* ==============================================================================
* Module 05: Geometry of Likelihood, Information & Misspecification
* Standalone Stata 17/18 Verification Script
* Reads:  ../../shared/dgp/mod05_likelihood.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json
* Run from modules/05-likelihood-geometry/:
*     stata-mp -b do code/mod05.do
* ==============================================================================
version 17.0
clear all
set more off

cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
cap log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod05_likelihood.csv", clear
count
local n_obs = r(N)

* ------------------------------------------------------------------------------
* PART A: Custom ML Working Exponential on Skewed Log-Normal Biomarker
* ------------------------------------------------------------------------------
program drop _all
program define exp_ll
    version 17.0
    args lnf lnlam
    quietly replace `lnf' = `lnlam' - exp(`lnlam') * $ML_y1
end

ml model lf exp_ll (lnlam: biomarker_skewed =)
ml maximize, nolog
ml model lf exp_ll (lnlam: biomarker_skewed =), vce(robust)
ml maximize, nolog

quietly summarize biomarker_skewed
local bio_mean = r(mean)
local bio_var  = r(Var)
local lam_hat  = 1 / `bio_mean'
local lam_0    = 0.50

quietly summarize biomarker_skewed
local sum_y = r(sum)
local bio_score_null = `n_obs' / `lam_0' - `sum_y'
local bio_score_mle  = `n_obs' / `lam_hat' - `sum_y'
local bio_A_mle      = `n_obs' / (`lam_hat'^2)
local bio_A_null     = `n_obs' / (`lam_0'^2)

gen double u_bio = (1 / `lam_hat') - biomarker_skewed
gen double u_bio_sq = u_bio^2
quietly summarize u_bio_sq
local bio_B_mle = r(sum)
local bio_info_ratio = `bio_B_mle' / `bio_A_mle'
local bio_se_model = sqrt(1 / `bio_A_mle')
local bio_se_sandwich = sqrt(`bio_B_mle' / (`bio_A_mle'^2))
local bio_se_infl = `bio_se_sandwich' / `bio_se_model'

local ll_hat = `n_obs' * ln(`lam_hat') - `lam_hat' * `sum_y'
local ll_0   = `n_obs' * ln(`lam_0')   - `lam_0'   * `sum_y'
local bio_wald  = (`lam_hat' - `lam_0')^2 * `bio_A_mle'
local bio_score = (`bio_score_null'^2) / `bio_A_null'
local bio_lrt   = 2 * (`ll_hat' - `ll_0')
local bio_wald_p  = chi2tail(1, `bio_wald')
local bio_score_p = chi2tail(1, `bio_score')
local bio_lrt_p   = chi2tail(1, `bio_lrt')
local bio_kl_star = exp(-(0.40 + 0.5 * (1.05^2)))

* ------------------------------------------------------------------------------
* PART B: Working Poisson GLM (Model-Based vs Huber-White vce(robust) + lrtest)
* ------------------------------------------------------------------------------
* B1: Well-specified Poisson
poisson count_pois_wellspec tx_arm severity_z, nolog
estimates store pois_full
poisson count_pois_wellspec severity_z, nolog
estimates store pois_null
lrtest pois_full pois_null
local pois_lrt = r(chi2)

poisson count_pois_wellspec tx_arm severity_z, vce(robust) nolog

* B2: Overdispersed Negative Binomial (Misspecified Working Poisson)
poisson count_nb_misspec tx_arm severity_z, nolog
estimates store nb_full
poisson count_nb_misspec severity_z, nolog
estimates store nb_null
lrtest nb_full nb_null
local nb_lrt = r(chi2)

poisson count_nb_misspec tx_arm severity_z, vce(robust) nolog

* Exact HC0 sandwich A^-1 B A^-1 and Rao Score via Mata for cross-engine parity
mata:
void analyze_pois_mata(string scalar yvar, string scalar prefix) {
    y   = st_data(., yvar)
    tx  = st_data(., "tx_arm")
    sev = st_data(., "severity_z")
    n   = rows(y)
    X   = J(n, 1, 1), tx, sev
    X0  = J(n, 1, 1), sev

    // Full model IRWLS
    b = J(3, 1, 0); b[1] = ln(mean(y))
    for (it=1; it<=50; it++) {
        mu = exp(X * b)
        g  = X' * (y - mu)
        H  = X' * (X :* mu)
        step = lusolve(H, g)
        b = b + step
        if (max(abs(step)) < 1e-12) break
    }
    mu = exp(X * b)
    A = X' * (X :* mu)
    Ainv = luinv(A)
    U = X :* (y - mu)
    B = U' * U
    Vsw = Ainv * B * Ainv

    // Null model IRWLS
    b0 = J(2, 1, 0); b0[1] = ln(mean(y))
    for (it=1; it<=50; it++) {
        mu0 = exp(X0 * b0)
        g0  = X0' * (y - mu0)
        H0  = X0' * (X0 :* mu0)
        step = lusolve(H0, g0)
        b0 = b0 + step
        if (max(abs(step)) < 1e-12) break
    }
    mu0 = exp(X0 * b0)
    U0 = X' * (y - mu0)
    I0 = X' * (X :* mu0)
    score_stat = (U0' * lusolve(I0, U0))[1, 1]

    se_m = sqrt(Ainv[2, 2])
    se_r = sqrt(Vsw[2, 2])
    w_m  = (b[2] / se_m)^2
    w_r  = (b[2] / se_r)^2
    pdisp = sum(((y - mu):^2) :/ mu) / (n - 3)

    st_local(prefix + "_b0", strofreal(b[1], "%12.6f"))
    st_local(prefix + "_b1", strofreal(b[2], "%12.6f"))
    st_local(prefix + "_b2", strofreal(b[3], "%12.6f"))
    st_local(prefix + "_A",  strofreal(A[2, 2], "%12.6f"))
    st_local(prefix + "_B",  strofreal(B[2, 2], "%12.6f"))
    st_local(prefix + "_rat", strofreal(B[2, 2] / A[2, 2], "%12.6f"))
    st_local(prefix + "_sem", strofreal(se_m, "%12.6f"))
    st_local(prefix + "_ser", strofreal(se_r, "%12.6f"))
    st_local(prefix + "_inf", strofreal(se_r / se_m, "%12.6f"))
    st_local(prefix + "_wm",  strofreal(w_m, "%12.6f"))
    st_local(prefix + "_wr",  strofreal(w_r, "%12.6f"))
    st_local(prefix + "_sc",  strofreal(score_stat, "%12.6f"))
    st_local(prefix + "_pwm", strofreal(chi2tail(1, w_m), "%12.6f"))
    st_local(prefix + "_pwr", strofreal(chi2tail(1, w_r), "%12.6f"))
    st_local(prefix + "_psc", strofreal(chi2tail(1, score_stat), "%12.6f"))
    st_local(prefix + "_pd",  strofreal(pdisp, "%12.6f"))
}
analyze_pois_mata("count_pois_wellspec", "pois")
analyze_pois_mata("count_nb_misspec", "nb")
end

local pois_plrt = chi2tail(1, `pois_lrt')
local nb_plrt   = chi2tail(1, `nb_lrt')

* ------------------------------------------------------------------------------
* PART C: Small-Sample ICU Near-Separation Logistic Regression (n = 40)
* ------------------------------------------------------------------------------
preserve
keep if small_sample_flag == 1
count
local hd_n = r(N)

logit icu_death_hd shock_severe, nolog
estimates store hd_full
local hd_b1 = _b[shock_severe]
local hd_se = _se[shock_severe]
local hd_or = exp(`hd_b1')
local hd_wald = (`hd_b1' / `hd_se')^2
local hd_wlo = `hd_b1' - invnormal(0.975) * `hd_se'
local hd_whi = `hd_b1' + invnormal(0.975) * `hd_se'

logit icu_death_hd, nolog
estimates store hd_null
lrtest hd_full hd_null
local hd_lrt = r(chi2)

* Score test via Pearson chi2 on 2x2 table (equals exact Rao Score for 1-binary logit)
tabulate shock_severe icu_death_hd, chi2
local hd_score = r(chi2)
restore

* ------------------------------------------------------------------------------
* Export outputs/out_stata.json for check_parity.py
* ------------------------------------------------------------------------------
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "bio_n": `n_obs',"' _n
file write fh `"  "bio_mean": `=string(`bio_mean', "%12.6f")',"' _n
file write fh `"  "bio_var": `=string(`bio_var', "%12.6f")',"' _n
file write fh `"  "bio_lambda_hat": `=string(`lam_hat', "%12.6f")',"' _n
file write fh `"  "bio_score_at_null": `=string(`bio_score_null', "%12.6f")',"' _n
file write fh `"  "bio_score_at_mle": `=string(`bio_score_mle', "%12.6f")',"' _n
file write fh `"  "bio_info_obs_mle": `=string(`bio_A_mle', "%12.6f")',"' _n
file write fh `"  "bio_meat_B_mle": `=string(`bio_B_mle', "%12.6f")',"' _n
file write fh `"  "bio_info_ratio_B_over_A": `=string(`bio_info_ratio', "%12.6f")',"' _n
file write fh `"  "bio_se_model": `=string(`bio_se_model', "%12.6f")',"' _n
file write fh `"  "bio_se_sandwich": `=string(`bio_se_sandwich', "%12.6f")',"' _n
file write fh `"  "bio_se_inflation_ratio": `=string(`bio_se_infl', "%12.6f")',"' _n
file write fh `"  "bio_wald_stat": `=string(`bio_wald', "%12.6f")',"' _n
file write fh `"  "bio_score_stat": `=string(`bio_score', "%12.6f")',"' _n
file write fh `"  "bio_lrt_stat": `=string(`bio_lrt', "%12.6f")',"' _n
file write fh `"  "bio_wald_p": `=string(`bio_wald_p', "%12.6f")',"' _n
file write fh `"  "bio_score_p": `=string(`bio_score_p', "%12.6f")',"' _n
file write fh `"  "bio_lrt_p": `=string(`bio_lrt_p', "%12.6f")',"' _n
file write fh `"  "bio_kl_pseudo_true_lambda": `=string(`bio_kl_star', "%12.6f")',"' _n
file write fh `"  "pois_beta0": `pois_b0',"' _n
file write fh `"  "pois_beta1_tx": `pois_b1',"' _n
file write fh `"  "pois_beta2_sev": `pois_b2',"' _n
file write fh `"  "pois_info_obs_tx": `pois_A',"' _n
file write fh `"  "pois_meat_B_tx": `pois_B',"' _n
file write fh `"  "pois_info_ratio_tx": `pois_rat',"' _n
file write fh `"  "pois_se_model_tx": `pois_sem',"' _n
file write fh `"  "pois_se_sandwich_tx": `pois_ser',"' _n
file write fh `"  "pois_se_inflation_tx": `pois_inf',"' _n
file write fh `"  "pois_wald_tx_model": `pois_wm',"' _n
file write fh `"  "pois_wald_tx_robust": `pois_wr',"' _n
file write fh `"  "pois_score_tx_model": `pois_sc',"' _n
file write fh `"  "pois_lrt_tx_model": `=string(`pois_lrt', "%12.6f")',"' _n
file write fh `"  "pois_p_wald_model": `pois_pwm',"' _n
file write fh `"  "pois_p_wald_robust": `pois_pwr',"' _n
file write fh `"  "pois_p_score_model": `pois_psc',"' _n
file write fh `"  "pois_p_lrt_model": `=string(`pois_plrt', "%12.6f")',"' _n
file write fh `"  "pois_pearson_disp": `pois_pd',"' _n
file write fh `"  "nb_beta0": `nb_b0',"' _n
file write fh `"  "nb_beta1_tx": `nb_b1',"' _n
file write fh `"  "nb_beta2_sev": `nb_b2',"' _n
file write fh `"  "nb_info_obs_tx": `nb_A',"' _n
file write fh `"  "nb_meat_B_tx": `nb_B',"' _n
file write fh `"  "nb_info_ratio_tx": `nb_rat',"' _n
file write fh `"  "nb_se_model_tx": `nb_sem',"' _n
file write fh `"  "nb_se_sandwich_tx": `nb_ser',"' _n
file write fh `"  "nb_se_inflation_tx": `nb_inf',"' _n
file write fh `"  "nb_wald_tx_model": `nb_wm',"' _n
file write fh `"  "nb_wald_tx_robust": `nb_wr',"' _n
file write fh `"  "nb_score_tx_model": `nb_sc',"' _n
file write fh `"  "nb_lrt_tx_model": `=string(`nb_lrt', "%12.6f")',"' _n
file write fh `"  "nb_p_wald_model": `nb_pwm',"' _n
file write fh `"  "nb_p_wald_robust": `nb_pwr',"' _n
file write fh `"  "nb_p_score_model": `nb_psc',"' _n
file write fh `"  "nb_p_lrt_model": `=string(`nb_plrt', "%12.6f")',"' _n
file write fh `"  "nb_pearson_disp": `nb_pd',"' _n
file write fh `"  "hd_n": `hd_n',"' _n
file write fh `"  "hd_beta1": `=string(`hd_b1', "%12.6f")',"' _n
file write fh `"  "hd_or": `=string(`hd_or', "%12.6f")',"' _n
file write fh `"  "hd_se_wald": `=string(`hd_se', "%12.6f")',"' _n
file write fh `"  "hd_wald_stat": `=string(`hd_wald', "%12.6f")',"' _n
file write fh `"  "hd_score_stat": `=string(`hd_score', "%12.6f")',"' _n
file write fh `"  "hd_lrt_stat": `=string(`hd_lrt', "%12.6f")',"' _n
file write fh `"  "hd_wald_ci_lo": `=string(`hd_wlo', "%12.6f")',"' _n
file write fh `"  "hd_wald_ci_hi": `=string(`hd_whi', "%12.6f")'"' _n
file write fh "}" _n
file close fh

log close
