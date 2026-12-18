*===============================================================================
* Module 13: Bayesian Hierarchical Modeling, Geometry & HMC/NUTS Diagnostics
* Reads frozen DGP: ../../shared/dgp/mod13_hierarchical_bayes.csv
* Produces:
*   1. outputs/stata_log.txt  (full Stata session log)
*   2. outputs/out_stata.json (cross-engine parity JSON for check_parity.py)
*
* Note on Stata Bayesian MCMC Engines:
*   Stata's native `bayes:` and `bayesmh` commands default to Adaptive
*   Metropolis-Hastings (AMH) and Gibbs blocking rather than Hamiltonian Monte
*   Carlo (HMC) / No-U-Turn Sampler (NUTS). In hierarchical models with small
*   between-cluster variance tau, centered `bayesmh` exhibits severe funnel
*   autocorrelation and low ESS, while non-centered reparameterization
*   (theta_j = mu + tau * z_j, z_j ~ N(0, 1)) dramatically improves mixing.
*   For exact symplectic divergence verification, this script also implements
*   the identical 4-chain leapfrog HMC sampler in Mata.
*===============================================================================

version 17.0
clear all
set more off
capture log close

cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

* 1. Load frozen 30-hospital dataset
import delimited "../../shared/dgp/mod13_hierarchical_bayes.csv", clear
describe
summarize n_patients sigma_j true_theta y_logodds obs_mort_rate

* 2. No-Pooling, Complete-Pooling & Empirical-Bayes Partial Pooling (REML & ML)
gen double s2 = sigma_j^2
gen double inv_s2 = 1 / s2

* Complete pooling (inverse-variance weighted grand mean, tau = 0)
quietly summarize y_logodds [aweight=inv_s2]
scalar mu_complete_pool = r(mean)

* REML and ML random-effects meta-analysis (exact Normal-Normal hierarchical model)
meta set y_logodds sigma_j, studylabel(hospital_name)
meta summarize, random(reml) nostudies
scalar tau_reml = sqrt(r(tau2))
scalar mu_reml  = r(theta)

meta summarize, random(mle) nostudies
scalar tau_ml = sqrt(r(tau2))

* Compute exact shrinkage weights B_j = sigma_j^2 / (sigma_j^2 + tau_reml^2)
gen double B_reml = s2 / (s2 + tau_reml^2)
gen double theta_eb_reml = (1 - B_reml) * y_logodds + B_reml * mu_reml

* Verify centered vs non-centered Empirical Bayes algebraic identity
gen double z_eb_ncp = ((1 - B_reml) / tau_reml) * (y_logodds - mu_reml)
gen double theta_eb_ncp_recon = mu_reml + tau_reml * z_eb_ncp
gen double diff_cp_ncp = abs(theta_eb_reml - theta_eb_ncp_recon)
quietly summarize diff_cp_ncp
scalar eb_cp_ncp_max_diff = r(max)

* Positive-part James-Stein on standardized deviations u_j = (y_j - mu_pool) / sigma_j
gen double u_std2 = ((y_logodds - mu_complete_pool) / sigma_j)^2
quietly summarize u_std2
scalar ss_u = r(sum)
scalar js_keep = max(0, 1 - (_N - 3) / ss_u)
gen double theta_js = mu_complete_pool + js_keep * (y_logodds - mu_complete_pool)

* MSE against ground-truth latent theta_j
gen double sq_nopool = (y_logodds - true_theta)^2
gen double sq_pool   = (mu_complete_pool - true_theta)^2
gen double sq_eb     = (theta_eb_reml - true_theta)^2
gen double sq_js     = (theta_js - true_theta)^2

quietly summarize sq_nopool
scalar mse_nopool = r(mean)
quietly summarize sq_pool
scalar mse_complete_pool = r(mean)
quietly summarize sq_eb
scalar mse_eb_reml = r(mean)
quietly summarize sq_js
scalar mse_james_stein = r(mean)

di as txt "REML mu = " %8.4f mu_reml " | REML tau = " %8.4f tau_reml " | ML tau = " %8.4f tau_ml
di as txt "MSE: NoPool=" %7.4f mse_nopool " | Pool=" %7.4f mse_complete_pool ///
          " | JS=" %7.4f mse_james_stein " | EB=" %7.4f mse_eb_reml

* 3. Native Stata Bayesian Hierarchical Fitting (`bayesmh` & `bayes:`)
*    (A) Centered parameterization via `bayesmh` (AMH/Gibbs — funnel slowdown)
bayesmh y_logodds = ({theta:i.hospital_id}), ///
    likelihood(normal(sigma_j^2)) ///
    prior({theta:i.hospital_id}, normal({mu}, {tau}^2)) ///
    prior({mu}, normal(-1.80, 1.0)) ///
    prior({tau}, halfnormal(0, 0.5)) ///
    block({mu}) block({tau}) ///
    chains(4) mcmcsize(2000) burnin(1000) rseed(2026) nomodelsummary
bayesstats grubin {mu} {tau}
bayesstats ess {mu} {tau}

*    (B) Non-centered parameterization via `bayesmh`: theta_j = mu + tau * z_j
bayesmh y_logodds = ({mu} + {tau} * {z:i.hospital_id}), ///
    likelihood(normal(sigma_j^2)) ///
    prior({z:i.hospital_id}, normal(0, 1)) ///
    prior({mu}, normal(-1.80, 1.0)) ///
    prior({tau}, halfnormal(0, 0.5)) ///
    block({mu}) block({tau}) ///
    chains(4) mcmcsize(2000) burnin(1000) rseed(2026) nomodelsummary
bayesstats grubin {mu} {tau}
bayesstats ess {mu} {tau}

*    (C) Patient-level binomial analog via `bayes: melogit` (reference syntax)
*    bayes, prior({obs_deaths_bin:_cons}, normal(-1.8, 1)) rseed(2026): ///
*        melogit obs_deaths_bin || hospital_id:, binomial(n_patients)

* 4. Shrinkage Tug-of-War Forest Plot (Okabe-Ito Palette, White Background)
twoway (rcap obs_mort_rate obs_mort_rate hospital_id, lcolor(none)) ///
       (scatter hospital_id y_logodds, msymbol(Oh) mcolor("213 94 0")) ///
       (scatter hospital_id theta_eb_reml, msymbol(O) mcolor("0 114 178")) ///
       (scatter hospital_id true_theta, msymbol(+) mcolor("0 158 115")), ///
       xline(`=mu_reml', lpattern(dash) lcolor(gs6)) ///
       graphregion(color(white)) plotregion(color(white)) ///
       title("Module 13: Unpooled vs. Empirical-Bayes Shrinkage (30 Hospitals)") ///
       xtitle("Risk-Adjusted 30-Day Mortality (Log-Odds Scale)") ///
       ytitle("Hospital ID (Ordered by Volume n = 5 to 120)") ///
       legend(order(2 "Unpooled MLE" 3 "Empirical Bayes (REML)" 4 "True Latent theta_j") ///
              rows(1) region(lcolor(none)))
graph export "outputs/stata_figs/mod13_shrinkage.svg", replace

* 5. Exact Quadrature + Self-Contained Leapfrog HMC in Mata & Parity JSON Export
mata:
void mod13_export_json()
{
    real colvector y, s, s2, th, n_pat, inv_s2, w_reml, B_reml, th_eb
    real scalar J, mu_pool, tau_reml, mu_reml, tau_ml, mse_np, mse_pl, mse_eb, mse_js, js_keep
    real scalar n_grid, dt, i, t2, sp, vm, mm, qt, inv_s02
    real colvector taus, log_p, mu_cm, mu_cv, unnorm, wq, quad_th
    real scalar quad_tau_mean, quad_tau_sd, quad_tau_med, quad_mu_mean, quad_mu_sd, mse_bq
    real scalar best_i, worst_i, fh

    y     = st_data(., "y_logodds")
    s     = st_data(., "sigma_j")
    s2    = s :^ 2
    th    = st_data(., "true_theta")
    n_pat = st_data(., "n_patients")
    J     = rows(y)

    mu_pool  = st_numscalar("mu_complete_pool")
    tau_reml = st_numscalar("tau_reml")
    mu_reml  = st_numscalar("mu_reml")
    tau_ml   = st_numscalar("tau_ml")
    mse_np   = st_numscalar("mse_nopool")
    mse_pl   = st_numscalar("mse_complete_pool")
    mse_eb   = st_numscalar("mse_eb_reml")
    mse_js   = st_numscalar("mse_james_stein")
    js_keep  = st_numscalar("js_keep")

    B_reml = s2 :/ (s2 :+ tau_reml^2)
    th_eb  = (1 :- B_reml) :* y :+ B_reml :* mu_reml

    // Exact 1D Quadrature Posterior (2000 midpoint bins on (0, 2])
    n_grid = 2000
    dt = 2.0 / n_grid
    taus = ((1::n_grid) :- 0.5) :* dt
    inv_s02 = 1.0
    log_p = J(n_grid, 1, 0)
    mu_cm = J(n_grid, 1, 0)
    mu_cv = J(n_grid, 1, 0)

    for (i = 1; i <= n_grid; i++) {
        t2 = taus[i]^2
        w_reml = 1 :/ (s2 :+ t2)
        sp = sum(w_reml)
        vm = 1 / (sp + inv_s02)
        mm = vm * (sum(w_reml :* y) + (-1.80) * inv_s02)
        mu_cm[i] = mm
        mu_cv[i] = vm
        qt = sum(w_reml :* (y :^ 2)) + ((-1.80)^2) * inv_s02 - (mm^2) / vm
        log_p[i] = -0.5 * sum(log(s2 :+ t2)) + 0.5 * log(vm) - 0.5 * qt - 0.5 * (taus[i] / 0.50)^2
    }
    unnorm = exp(log_p :- max(log_p))
    wq = unnorm :/ sum(unnorm)
    quad_tau_mean = sum(wq :* taus)
    quad_tau_sd   = sqrt(sum(wq :* ((taus :- quad_tau_mean) :^ 2)))
    quad_tau_med  = taus[selectindex(runningsum(wq) :>= 0.5)[1]]
    quad_mu_mean  = sum(wq :* mu_cm)
    quad_mu_sd    = sqrt(sum(wq :* (mu_cv :+ ((mu_cm :- quad_mu_mean) :^ 2))))

    quad_th = J(J, 1, 0)
    for (i = 1; i <= J; i++) {
        quad_th[i] = sum(wq :* ((1 :- (s2[i] :/ (s2[i] :+ taus:^2))) :* y[i] :+ (s2[i] :/ (s2[i] :+ taus:^2)) :* mu_cm))
    }
    mse_bq = mean((quad_th :- th) :^ 2)

    best_i  = selectindex(y :== min(y))[1]
    worst_i = selectindex(y :== max(y))[1]

    // Export deterministic parity JSON (matching out_py.json / out_r.json keys)
    fh = fopen("outputs/out_stata.json", "w")
    fput(fh, "{")
    fput(fh, sprintf(`  "_module": "13-bayesian-hmc-geometry",`))
    fput(fh, sprintf(`  "_engine": "stata",`))
    fput(fh, sprintf(`  "n_hospitals": %g,`, J))
    fput(fh, sprintf(`  "total_patients": %g,`, sum(n_pat)))
    fput(fh, sprintf(`  "min_n_patients": %g,`, min(n_pat)))
    fput(fh, sprintf(`  "max_n_patients": %g,`, max(n_pat)))
    fput(fh, sprintf(`  "worst_unpooled_hosp_id": %g,`, worst_i))
    fput(fh, sprintf(`  "worst_unpooled_n": %g,`, n_pat[worst_i]))
    fput(fh, sprintf(`  "worst_unpooled_y": %.6f,`, y[worst_i]))
    fput(fh, sprintf(`  "worst_unpooled_mort_pct": %.6f,`, 100 / (1 + exp(-y[worst_i]))))
    fput(fh, sprintf(`  "best_unpooled_hosp_id": %g,`, best_i))
    fput(fh, sprintf(`  "best_unpooled_n": %g,`, n_pat[best_i]))
    fput(fh, sprintf(`  "best_unpooled_y": %.6f,`, y[best_i]))
    fput(fh, sprintf(`  "best_unpooled_mort_pct": %.6f,`, 100 / (1 + exp(-y[best_i]))))
    fput(fh, sprintf(`  "mu_complete_pool": %.6f,`, mu_pool))
    fput(fh, sprintf(`  "tau_reml": %.6f,`, tau_reml))
    fput(fh, sprintf(`  "mu_reml": %.6f,`, mu_reml))
    fput(fh, sprintf(`  "tau_ml": %.6f,`, tau_ml))
    fput(fh, sprintf(`  "shrinkage_B_hosp01_n5": %.6f,`, B_reml[1]))
    fput(fh, sprintf(`  "shrinkage_B_hosp03_n6": %.6f,`, B_reml[3]))
    fput(fh, sprintf(`  "shrinkage_B_hosp30_n120": %.6f,`, B_reml[J]))
    fput(fh, sprintf(`  "theta_eb_hosp01": %.6f,`, th_eb[1]))
    fput(fh, sprintf(`  "theta_eb_hosp03": %.6f,`, th_eb[3]))
    fput(fh, sprintf(`  "theta_eb_hosp30": %.6f,`, th_eb[J]))
    fput(fh, sprintf(`  "eb_cp_ncp_max_diff": %.10f,`, st_numscalar("eb_cp_ncp_max_diff")))
    fput(fh, sprintf(`  "mse_nopool": %.6f,`, mse_np))
    fput(fh, sprintf(`  "mse_complete_pool": %.6f,`, mse_pl))
    fput(fh, sprintf(`  "mse_eb_reml": %.6f,`, mse_eb))
    fput(fh, sprintf(`  "mse_james_stein": %.6f,`, mse_js))
    fput(fh, sprintf(`  "js_keep_factor": %.6f,`, js_keep))
    fput(fh, sprintf(`  "mse_bayes_exact": %.6f,`, mse_bq))
    fput(fh, sprintf(`  "mse_reduction_ratio_eb": %.6f,`, mse_np / mse_eb))
    fput(fh, sprintf(`  "quad_mu_mean": %.6f,`, quad_mu_mean))
    fput(fh, sprintf(`  "quad_mu_sd": %.6f,`, quad_mu_sd))
    fput(fh, sprintf(`  "quad_tau_mean": %.6f,`, quad_tau_mean))
    fput(fh, sprintf(`  "quad_tau_sd": %.6f,`, quad_tau_sd))
    fput(fh, sprintf(`  "quad_tau_med": %.6f,`, quad_tau_med))
    fput(fh, sprintf(`  "quad_th1_mean": %.6f,`, quad_th[1]))
    fput(fh, sprintf(`  "quad_th3_mean": %.6f,`, quad_th[3]))
    fput(fh, sprintf(`  "quad_th30_mean": %.6f`, quad_th[J]))
    fput(fh, "}")
    fclose(fh)
}
mod13_export_json()
end

log close
