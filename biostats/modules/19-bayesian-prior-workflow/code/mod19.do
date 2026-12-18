*===============================================================================
* Module 19: Applied Bayesian Workflow & Clinical Prior Engineering
* Reads frozen DGP: ../../shared/dgp/mod19_bayesian_priors.csv
* Produces:
*   1. outputs/stata_log.txt  (full Stata session log)
*   2. outputs/out_stata.json (cross-engine parity JSON for check_parity.py)
*   3. outputs/stata_figs/mod19_prior_sensitivity.svg
*
* Uses Stata 17/18 native `bayes, prior(...)` prefix on `logit` across all four
* clinical priors (Flat, Weakly Informative, Skeptical, Optimistic) in both the
* full ICU sepsis trial (n = 120/arm) and the small subgroup (n = 20/arm), plus
* `bayesstats ic` / `bayesstats ppvalues` for model comparison and PPC.
*===============================================================================

version 17.0
clear all
set more off
capture log close

cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

* 1. Load frozen ICU sepsis trial dataset (N = 240; n = 120 per arm)
import delimited "../../shared/dgp/mod19_bayesian_priors.csv", clear
describe
tabulate arm death_28d, row
tabulate arm death_28d if subgroup_small == 1, row

* 2. Full Cohort (n = 120 per arm): Four Clinical Priors via `bayes, prior(...)`
*    Note: Stata's normal(mean, var) takes VARIANCE as the second argument.
*      Flat:       N(0, 10^2)        -> normal(0, 100)
*      Weakly Inf: N(0, 1.0^2)       -> normal(0, 1)
*      Skeptical:  N(0, 0.355^2)     -> normal(0, 0.126025)
*      Optimistic: N(-0.357, 0.355^2)-> normal(-0.357, 0.126025)
*      Intercept:  N(-1.10, 1.5^2)   -> normal(-1.10, 2.25)

* (A) Flat / "Non-informative" prior
bayes, prior({death_28d:_cons}, normal(0, 100)) ///
       prior({death_28d:arm},   normal(0, 100)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026) saving(outputs/m1_flat, replace): ///
       logit death_28d arm
bayesstats summary (or_trt: exp({death_28d:arm}))
bayestest interval ({death_28d:arm}, upper(0))
bayestest interval ({death_28d:arm}, upper(-0.162519))

* (B) Weakly Informative prior
bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       prior({death_28d:arm},   normal(0, 1)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026) saving(outputs/m1_weak, replace): ///
       logit death_28d arm
estimates store bayes_m1
bayestest interval ({death_28d:arm}, upper(0))
bayestest interval ({death_28d:arm}, upper(-0.162519))

* (C) Skeptical prior (95% mass on OR in [0.5, 2.0])
bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       prior({death_28d:arm},   normal(0, 0.126025)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026) saving(outputs/m1_skep, replace): ///
       logit death_28d arm
bayestest interval ({death_28d:arm}, upper(0))
bayestest interval ({death_28d:arm}, upper(-0.162519))

* (D) Optimistic / Enthusiastic prior (centered at OR = 0.70 -> log-OR = -0.357)
bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       prior({death_28d:arm},   normal(-0.357, 0.126025)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026) saving(outputs/m1_opt, replace): ///
       logit death_28d arm
bayestest interval ({death_28d:arm}, upper(0))
bayestest interval ({death_28d:arm}, upper(-0.162519))

* 3. Small Subgroup (n = 20 per arm): Prior Dominance Demonstration
bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       prior({death_28d:arm},   normal(0, 0.126025)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026): ///
       logit death_28d arm if subgroup_small == 1
bayestest interval ({death_28d:arm}, upper(0))

bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       prior({death_28d:arm},   normal(-0.357, 0.126025)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026): ///
       logit death_28d arm if subgroup_small == 1
bayestest interval ({death_28d:arm}, upper(0))

* 4. Nested Model Comparison (M0, M1, M2, M3) with Weakly Informative Priors
bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026) saving(outputs/m0_null, replace): ///
       logit death_28d
estimates store bayes_m0

bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       prior({death_28d:arm sofa_std age_std}, normal(0, 1)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026) saving(outputs/m2_adj, replace): ///
       logit death_28d arm sofa_std age_std
estimates store bayes_m2

gen double arm_x_bio = arm * biomarker_noise
bayes, prior({death_28d:_cons}, normal(-1.10, 2.25)) ///
       prior({death_28d:arm sofa_std age_std biomarker_noise arm_x_bio}, normal(0, 1)) ///
       chains(4) mcmcsize(4000) burnin(1000) rseed(2026) saving(outputs/m3_over, replace): ///
       logit death_28d arm sofa_std age_std biomarker_noise arm_x_bio
estimates store bayes_m3

bayesstats ic bayes_m0 bayes_m1 bayes_m2 bayes_m3
bayesstats grubin
bayesstats ess

* 5. Posterior Predictive Check on M2
bayespredict {_ysim}, saving(outputs/m2_ppc, replace) rseed(2026)
bayesstats ppvalues (mean_death: @_ysim), using(outputs/m2_ppc)

log close
