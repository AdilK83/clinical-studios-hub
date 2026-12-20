* ==============================================================================
* Module 37: Evidence Synthesis — Meta-Analysis & Network Meta-Analysis (NMA)
* Stata 17/18 Verification Script (reads ../../shared/dgp/mod37_meta_nma.csv)
* Uses native `meta` suite + Mata contrast-based WLS/GLS NMA & optional `network`
* ==============================================================================
version 17.0
clear all
set more off

capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Pairwise Meta-Analysis (Full k = 14 Cohort)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod37_meta_nma.csv", clear
keep if cohort == "pairwise"

* Declare precomputed log-OR and SE (matches Woolf formula exactly)
meta set yi sei, studylabel(study_label)

* Fixed-effect (inverse-variance)
meta summarize, common(invvariance)
scalar pw_fe_mu = r(theta)
scalar pw_fe_se = r(se)
scalar pw_Q     = r(Q)
scalar pw_I2_Q  = r(I2) / 100

* Random-effects: DerSimonian-Laird (Wald CI)
meta summarize, random(dlaird)
scalar pw_dl_tau2 = r(tau2)
scalar pw_dl_mu   = r(theta)
scalar pw_dl_se   = r(se)

* Random-effects: Paule-Mandel + HKSJ
meta summarize, random(pmandel) se(khartung, truncated(none))
scalar pw_pm_tau2 = r(tau2)
scalar pw_pm_mu   = r(theta)

* Random-effects: REML + HKSJ + 95% Prediction Interval
meta summarize, random(reml) se(khartung, truncated(none)) predinterval
scalar pw_reml_tau2    = r(tau2)
scalar pw_reml_mu      = r(theta)
scalar pw_reml_se_hksj = r(se)
scalar pw_reml_hksj_lo = r(ci_lb)
scalar pw_reml_hksj_hi = r(ci_ub)
scalar pw_reml_pi_lo   = r(pi_lb)
scalar pw_reml_pi_hi   = r(pi_ub)

* Contour-enhanced funnel plot (1%, 5%, 10% two-sided significance bands)
capture mkdir "outputs/stata_figs"
meta funnelplot, contours(1 5 10) ///
    graphregion(color(white)) plotregion(color(white)) ///
    title("Contour-Enhanced Funnel Plot (k = 14 RCTs)")
graph export "outputs/stata_figs/mod37_funnel.svg", replace

* Egger's weighted regression test for small-study effects
meta bias, egger
scalar egger_t = r(z)
scalar egger_p = r(p)

* Leave-one-out sensitivity analysis (REML)
meta summarize, random(reml) leaveoneout

* ------------------------------------------------------------------------------
* 2. Small Subset (k = 5): DL + Wald vs. REML/PM + HKSJ
* ------------------------------------------------------------------------------
preserve
keep if small_subset == 1
meta set yi sei, studylabel(study_label)
meta summarize, random(dlaird)
scalar sub_dl_mu      = r(theta)
scalar sub_dl_wald_lo = r(ci_lb)
scalar sub_dl_wald_hi = r(ci_ub)
scalar sub_dl_p_wald  = r(p)

meta summarize, random(reml) se(khartung, truncated(none))
scalar sub_reml_mu      = r(theta)
scalar sub_reml_hksj_lo = r(ci_lb)
scalar sub_reml_hksj_hi = r(ci_ub)
scalar sub_reml_p_hksj  = r(p)

meta bias, egger
scalar sub_egger_p = r(p)
restore

* ------------------------------------------------------------------------------
* 3. Break-It 1: 10x Sample Size Scaling (I^2 Inflation vs. tau^2)
* ------------------------------------------------------------------------------
preserve
gen double sei_10x = sei / sqrt(10)
meta set yi sei_10x, studylabel(study_label)
meta summarize, random(reml)
scalar brk1_reml_tau2 = r(tau2)
scalar brk1_I2_Q      = r(I2) / 100
restore

* ------------------------------------------------------------------------------
* 4. 4-Treatment Network Meta-Analysis (16 Trials, Contrast-Based WLS in Mata)
*    Optional community package syntax:
*      network setup e_trt n_trt, studyvars(study_id) trtvar(trt) ref(Placebo)
*      network meta consistency
*      network sidesplit Drug_A Drug_B
*      network rank min, reps(20000)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod37_meta_nma.csv", clear
keep if cohort == "nma"

gen double xA = (trt1 == "Drug_A") - (trt0 == "Drug_A")
gen double xB = (trt1 == "Drug_B") - (trt0 == "Drug_B")
gen double xC = (trt1 == "Drug_C") - (trt0 == "Drug_C")

mata:
X = st_data(., ("xA", "xB", "xC"))
y = st_data(., "yi")
v = st_data(., "vi")
m = rows(X); p = cols(X)

w = 1 :/ v
W = diag(w)
cov_fe = invsym(X' * W * X)
beta_fe = cov_fe * X' * (w :* y)
resid = y - X * beta_fe
Q_tot = sum(w :* (resid :^ 2))

tr_term = trace(cov_fe * X' * diag(w :^ 2) * X)
tau2_nma = max((0, (Q_tot - (m - p)) / (sum(w) - tr_term)))

w_re = 1 :/ (v :+ tau2_nma)
cov_re = invsym(X' * diag(w_re) * X)
beta_re = cov_re * X' * (w_re :* y)
se_re = sqrt(diagonal(cov_re))

st_numscalar("nma_tau2", tau2_nma)
st_numscalar("nma_Q_total", Q_tot)
st_numscalar("nma_d_A", beta_re[1])
st_numscalar("nma_se_A", se_re[1])
st_numscalar("nma_d_B", beta_re[2])
st_numscalar("nma_se_B", se_re[2])
st_numscalar("nma_d_C", beta_re[3])
st_numscalar("nma_se_C", se_re[3])

// Analytical P-scores (Rucker & Schwarzer 2015)
d_full = (0 \ beta_re)
V_full = J(4, 4, 0)
V_full[2..4, 2..4] = cov_re
ps = J(4, 1, 0)
for (j = 1; j <= 4; j++) {
    s = 0
    for (l = 1; l <= 4; l++) {
        if (l == j) continue
        diff = d_full[l] - d_full[j]
        vd = V_full[j, j] + V_full[l, l] - 2 * V_full[j, l]
        s = s + normal(diff / sqrt(max((vd, 1e-15))))
    }
    ps[j] = s / 3
}
st_numscalar("nma_pscore_placebo", ps[1])
st_numscalar("nma_pscore_drug_a",  ps[2])
st_numscalar("nma_pscore_drug_b",  ps[3])
st_numscalar("nma_pscore_drug_c",  ps[4])
end

display as text "REML tau2 = " %9.6f pw_reml_tau2 " | mu = " %9.6f pw_reml_mu
display as text "NMA d_A   = " %9.6f nma_d_A " | d_B = " %9.6f nma_d_B " | d_C = " %9.6f nma_d_C
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "37-meta-analysis-nma","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
