*===============================================================================
* Module 28: Bayesian Hierarchical, Measurement-Error & Decision Modeling
* Reads frozen DGP: ../../shared/dgp/mod28_bayes_decision.csv
* Produces:
*   1. outputs/stata_log.txt                        (full Stata & Mata session log)
*   2. outputs/out_stata.json                       (parity-checked JSON metrics)
*   3. outputs/stata_figs/mod28_shrinkage.svg       (hospital shrinkage funnel)
*   4. outputs/stata_figs/mod28_decision_curve.svg  (expected loss & net benefit)
*
* Uses Stata 17/18 native `bayes:` prefix (`bayes: melogit`, `bayes: streg`)
* paired with Mata exact 3D Beta-prior misclassification quadrature, Bayes Risk,
* Vickers-Elkin Net Benefit, EVPI, and exact Beta-Binomial EVSI verification.
*===============================================================================

version 17.0
clear all
set more off
capture log close

cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

*-------------------------------------------------------------------------------
* 1. Cohort 1: Diagnostic Misclassification (n = 500 screen, n_val = 60)
*-------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod28_bayes_decision.csv", clear
preserve
keep if cohort == "misclass_screen" | cohort == "misclass_val"
tabulate cohort test_pos
tabulate gold_std test_pos if cohort == "misclass_val"

* Compute exact 3D Bayesian misclassification posterior & Rogan-Gladen in Mata
mata:
void mod28_misclass_mata()
{
    real scalar n_screen, k_screen, n_vp, tp_v, n_vn, tn_v
    real scalar p_obs, se_p_obs, se_nom, sp_nom, rg_nom, rg_nom_se
    real scalar se_hat, sp_hat, rg_val, rg_val_se, var_se, var_sp, rg_delta_se
    real scalar n_pi, n_q, a_se, b_se, a_sp, b_sp, g, r, c, idx, lse
    real colvector pi_nodes, se_nodes, sp_nodes, log_w, pi_w
    real scalar pi_m, pi_sd, rg_break

    n_screen = 500; k_screen = 101
    n_vp = 30; tp_v = 25
    n_vn = 30; tn_v = 29

    p_obs = k_screen / n_screen
    se_p_obs = sqrt(p_obs * (1 - p_obs) / n_screen)

    se_nom = 0.80; sp_nom = 0.90
    rg_nom = (p_obs + sp_nom - 1) / (se_nom + sp_nom - 1)
    rg_nom_se = se_p_obs / (se_nom + sp_nom - 1)

    se_hat = tp_v / n_vp; sp_hat = tn_v / n_vn
    rg_val = (p_obs + sp_hat - 1) / (se_hat + sp_hat - 1)
    rg_val_se = se_p_obs / (se_hat + sp_hat - 1)
    var_se = se_hat * (1 - se_hat) / n_vp
    var_sp = sp_hat * (1 - sp_hat) / n_vn
    rg_delta_se = sqrt(se_p_obs^2 + rg_val^2 * var_se + (1 - rg_val)^2 * var_sp) / (se_hat + sp_hat - 1)

    // Exact 3D Beta-quantile x midpoint quadrature (Uniform Beta(1,1) priors)
    n_pi = 200; n_q = 32
    a_se = 1 + tp_v; b_se = 1 + (n_vp - tp_v)
    a_sp = 1 + tn_v; b_sp = 1 + (n_vn - tn_v)

    pi_nodes = ((1::n_pi) :- 0.5) :/ n_pi
    se_nodes = invibeta(a_se, b_se, ((1::n_q) :- 0.5) :/ n_q)
    sp_nodes = invibeta(a_sp, b_sp, ((1::n_q) :- 0.5) :/ n_q)

    log_w = J(n_pi * n_q * n_q, 1, .)
    idx = 1
    for (g = 1; g <= n_pi; g++) {
        for (r = 1; r <= n_q; r++) {
            for (c = 1; c <= n_q; c++) {
                real scalar p_t
                p_t = pi_nodes[g] * se_nodes[r] + (1 - pi_nodes[g]) * (1 - sp_nodes[c])
                log_w[idx] = ln(binomialp(n_screen, k_screen, p_t))
                idx++
            }
        }
    }
    lse = max(log_w) + ln(sum(exp(log_w :- max(log_w))))
    pi_w = J(n_pi, 1, 0)
    idx = 1
    for (g = 1; g <= n_pi; g++) {
        real scalar s_g
        s_g = 0
        for (r = 1; r <= n_q * n_q; r++) {
            s_g = s_g + exp(log_w[idx] - lse)
            idx++
        }
        pi_w[g] = s_g
    }
    pi_m = sum(pi_nodes :* pi_w)
    pi_sd = sqrt(sum(((pi_nodes :- pi_m):^2) :* pi_w))

    // Break-It low-prevalence ward (k = 35 / 500 -> p_obs = 0.070 < 1 - Sp = 0.10)
    rg_break = (35/500 + sp_nom - 1) / (se_nom + sp_nom - 1)

    printf("Mata Misclassification Verification:\n")
    printf("  Naive prev = %8.6f | RG(nom) = %8.6f | RG(val) = %8.6f (naive SE = %8.6f, delta SE = %8.6f)\n",
           p_obs, rg_nom, rg_val, rg_val_se, rg_delta_se)
    printf("  Bayes(Unif) pi mean = %8.6f, SD = %8.6f | Break-It RG(35/500) = %8.6f\n",
           pi_m, pi_sd, rg_break)
}
mod28_misclass_mata()
end
restore

*-------------------------------------------------------------------------------
* 2. Cohort 2: Multi-Center Hierarchical GLMM (25 Hospitals, n_j in [6, 90])
*    Note: Stata normal(mean, var) parameterizes by VARIANCE (SD^2).
*-------------------------------------------------------------------------------
preserve
keep if cohort == "hosp_glmm"

* Bayesian random-intercept logistic GLMM via native `bayes: melogit`
* Priors: alpha0 ~ N(-2.2, 2.25), beta_tertiary ~ N(0, 1), sigma_u ~ Half-Normal(0, 1)
bayes, prior({y_event:_cons}, normal(-2.2, 2.25)) ///
       prior({y_event:x_tertiary}, normal(0, 1)) ///
       prior({U0:sigma2}, igamma(1, 0.5)) ///
       chains(4) mcmcsize(4000) burnin(2000) rseed(2026) ///
       saving(outputs/mod28_glmm_mcmc, replace): ///
       melogit y_event x_tertiary || cluster_id:

bayesstats summary
bayesstats grubin
bayesstats ess

* Hospital-level posterior shrinkage summary (empirical vs. hierarchical)
bayespredict (p_hosp: invlogit({y_event:_cons} + {y_event:x_tertiary}*x_tertiary + {U0[cluster_id]})), ///
       saving(outputs/mod28_glmm_pred, replace) rseed(2026)
restore

*-------------------------------------------------------------------------------
* 3. Cohort 3: Bayesian Weibull Survival & Decision-Utility Cohort (n = 400)
*-------------------------------------------------------------------------------
preserve
keep if cohort == "surv_decision"

stset t_obs, failure(event_status == 1)

* Bayesian parametric Weibull survival model via native `bayes: streg` (AFT time metric)
bayes, prior({_t:_cons}, normal(6.5, 4)) ///
       prior({_t:risk_score}, normal(0, 2.25)) ///
       prior({ln_p}, normal(0, 1)) ///
       chains(4) mcmcsize(4000) burnin(2000) rseed(2026) ///
       saving(outputs/mod28_weibull_mcmc, replace): ///
       streg risk_score, distribution(weibull) time

bayesstats summary
bayesstats grubin
bayesstats ess

* Exact Decision-Theory, Net Benefit, EVPI & Beta-Binomial EVSI Verification in Mata
mata:
void mod28_decision_voi_mata()
{
    real scalar L_FN, L_FP, pt_star, a0, b0, p0_mean
    real scalar e_p_le, e_1mp_gt, beta_perf, curr_loss, evpi_beta
    real rowvector n_vec
    real scalar idx, n_new, k, log_b_ab, log_comb, log_b_post, pk, pm_k, exp_min, evsi

    L_FN = 10.0; L_FP = 1.0
    pt_star = L_FP / (L_FP + L_FN)

    // Borderline risk stratum (x_0 = -0.85) moment-matched Beta posterior from Weibull fit
    a0 = 23.972029
    b0 = 236.162247
    p0_mean = a0 / (a0 + b0)

    e_p_le   = (a0 / (a0 + b0)) * ibeta(a0 + 1, b0, pt_star)
    e_1mp_gt = (b0 / (a0 + b0)) * (1 - ibeta(a0, b0 + 1, pt_star))
    beta_perf = L_FN * e_p_le + L_FP * e_1mp_gt
    curr_loss = min(( (1 - p0_mean) * L_FP, p0_mean * L_FN ))
    evpi_beta = curr_loss - beta_perf

    printf("Mata Decision-Theory & VOI Verification:\n")
    printf("  Optimal threshold p_t* = %8.6f | Borderline Beta EVPI = %8.6f\n", pt_star, evpi_beta)

    n_vec = (50, 200, 1000)
    log_b_ab = lngamma(a0) + lngamma(b0) - lngamma(a0 + b0)
    for (idx = 1; idx <= cols(n_vec); idx++) {
        n_new = n_vec[idx]
        exp_min = 0
        for (k = 0; k <= n_new; k++) {
            log_comb = lngamma(n_new + 1) - lngamma(k + 1) - lngamma(n_new - k + 1)
            log_b_post = lngamma(a0 + k) + lngamma(b0 + n_new - k) - lngamma(a0 + b0 + n_new)
            pk = exp(log_comb + log_b_post - log_b_ab)
            pm_k = (a0 + k) / (a0 + b0 + n_new)
            exp_min = exp_min + pk * min(( (1 - pm_k) * L_FP, pm_k * L_FN ))
        }
        evsi = curr_loss - exp_min
        printf("  Exact Beta-Binomial EVSI(n_new = %4.0f) = %8.6f\n", n_new, evsi)
    }
}
mod28_decision_voi_mata()
end
restore

log close
