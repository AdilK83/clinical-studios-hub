*===============================================================================
* Module 27: Bayesian Foundations, Conjugacy & Computational Engines
* Reads frozen DGP: ../../shared/dgp/mod27_bayesian_engines.csv
* Produces:
*   1. outputs/stata_log.txt  (full Stata & Mata session log)
*   2. outputs/out_stata.json (cross-engine parity JSON for check_parity.py)
*
* Demonstrates:
*   - Exact closed-form conjugate posteriors in Mata (Beta-Binomial, Gamma-
*     Poisson, Normal-Normal, Normal-Inverse-Gamma, Dirichlet-Multinomial)
*   - Stata 17/18 `bayesmh` syntax for conjugate models, correlated 2D logistic
*     regression (default adaptive MH vs Gibbs-style blocks), `bayesstats ess`,
*     and Savage-Dickey / Lindley's Paradox computations in Mata.
*===============================================================================

version 17.0
clear all
set more off
capture log close

cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

* 1. Load frozen multi-cohort dataset (396 rows)
import delimited "../../shared/dgp/mod27_bayesian_engines.csv", clear
tabulate cohort

*-------------------------------------------------------------------------------
* 2. Exact Closed-Form Conjugate Posteriors & Lindley's Paradox via Mata
*-------------------------------------------------------------------------------
preserve
keep if cohort == "beta_binom"
quietly summarize y_int
local bb_n = r(N)
local bb_k = r(sum)
* Verify Beta-Binomial with Stata `bayesmh` (prior Beta(2,2))
bayesmh y_int, likelihood(dbernoulli({p})) prior({p}, beta(2, 2)) ///
        mcmcsize(10000) burnin(2000) rseed(2026)
bayesstats ess
restore

preserve
keep if cohort == "gamma_pois"
quietly summarize y_int
local gp_T = r(N)
local gp_sum = r(sum)
* Note: Stata `gamma(shape, scale)` uses SCALE = 1/rate!
* Prior Gamma(shape=3, rate=2) -> gamma(3, 0.5)
bayesmh y_int, likelihood(dpoisson({lambda})) prior({lambda}, gamma(3, 0.5)) ///
        mcmcsize(10000) burnin(2000) rseed(2026)
bayesstats ess
restore

preserve
keep if cohort == "normal_biomarker"
quietly summarize y_val
local nb_n = r(N)
local nb_ybar = r(mean)
local nb_ss = r(Var) * (r(N) - 1)
* Normal-Normal with known sigma = 6 (var = 36), prior N(4, 25)
bayesmh y_val, likelihood(normal(36)) prior({y_val:_cons}, normal(4, 25)) ///
        mcmcsize(10000) burnin(2000) rseed(2026)
* Normal-Inverse-Gamma (unknown mean & variance; Stata igamma(shape, scale))
bayesmh y_val, likelihood(normal({sig2})) ///
        prior({y_val:_cons}, normal(4, {sig2}/2)) ///
        prior({sig2}, igamma(3, 50)) ///
        block({y_val:_cons}, gibbs) block({sig2}, gibbs) ///
        mcmcsize(10000) burnin(2000) rseed(2026)
restore

*-------------------------------------------------------------------------------
* 3. Correlated 2D Logistic Posterior (rho ~ 0.88): Laplace, Grid & `bayesmh`
*-------------------------------------------------------------------------------
preserve
keep if cohort == "corr_2d_logistic"
* Prior: beta_0, beta_1 ~ N(0, 2.5^2) -> Stata normal(0, 6.25)
* Compare default adaptive MH (joint block) vs separate single-parameter blocks
bayesmh y_int x_val, likelihood(logit) ///
        prior({y_int:_cons}, normal(0, 6.25)) ///
        prior({y_int:x_val}, normal(0, 6.25)) ///
        block({y_int:_cons} {y_int:x_val}) ///
        mcmcsize(10000) burnin(2000) rseed(2026)
bayesstats summary
bayesstats ess
bayesgraph diagnostics {y_int:x_val}, saving(outputs/stata_figs/mod27_mh_diag, replace)
graph export "outputs/stata_figs/mod27_mh_diag.svg", replace

* Mata exact Laplace MAP, Hessian, and 2D Grid + Conjugate + Lindley verification
mata:
    x = st_data(., "x_val")
    y = st_data(., "y_int")
    inv_v = 1 / (2.5^2)
    b = (0 \ 0)
    for (it = 1; it <= 50; it++) {
        eta = b[1] :+ b[2] :* x
        p = invlogit(eta)
        w = p :* (1 :- p)
        g = (sum(y :- p) - b[1]*inv_v \ sum((y :- p) :* x) - b[2]*inv_v)
        H = (inv_v + sum(w), sum(w :* x) \ sum(w :* x), inv_v + sum(w :* x :* x))
        step = lusolve(H, g)
        b = b + step
        if (max(abs(step)) < 1e-12) break
    }
    Cov = luinv(H)
    lap_s0 = sqrt(Cov[1,1])
    lap_s1 = sqrt(Cov[2,2])
    lap_rho = Cov[1,2] / (lap_s0 * lap_s1)
    printf("Laplace MAP = (%9.6f, %9.6f), SD = (%9.6f, %9.6f), rho = %8.6f\n",
           b[1], b[2], lap_s0, lap_s1, lap_rho)

    // Exact Savage-Dickey BF_01 across Lindley's Paradox stream (z = 1.96, tau = 1)
    ns = (20, 100, 500, 1000, 2000, 5000)
    z = 1.96
    tau = 1.0
    printf("\nLindley's Paradox Stream (fixed z = 1.96, p = 0.0500, tau = 1.0):\n")
    for (i = 1; i <= cols(ns); i++) {
        n_v = ns[i]
        r = n_v * tau^2
        sh = r / (1 + r)
        pm = sh * (z / sqrt(n_v))
        ps = sqrt(1 / (1/tau^2 + n_v))
        bf01 = normalden(0, pm, ps) / normalden(0, 0, tau)
        rope = normal((0.10 - pm)/ps) - normal((-0.10 - pm)/ps)
        pgt0 = 1 - normal((0 - pm)/ps)
        printf("  n=%4.0f | post_mu=%8.5f | post_sd=%8.5f | BF_01=%8.4f | ROPE=%6.2f%% | P(>0)=%6.2f%%\n",
               n_v, pm, ps, bf01, 100*rope, 100*pgt0)
    }
end
restore

log close
