* ==============================================================================
* Module 40: Degrees of Freedom, Projection Geometry, ANOVA Types I-III,
*            Contrasts & Multiplicity
* Standalone Stata 17/18 Verification Script
* Run from modules/40-df-projection-anova-multiplicity/:
*     stata-mp -b do code/mod40.do
* ==============================================================================

version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Unbalanced 2x2 Cohort: Projection Geometry & ANOVA Types I, II, III
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod40_anova_multiplicity.csv", clear
encode drug, gen(drug_f)
encode severity, gen(sev_f)

* Verify cell counts and means
tabstat sbp_drop, by(drug_f) statistics(n mean sd)
table drug_f sev_f, statistic(frequency) statistic(mean sbp_drop)

* Type I (Sequential) ANOVA: Drug first vs Severity first
anova sbp_drop drug_f sev_f drug_f#sev_f, sequential
anova sbp_drop sev_f drug_f drug_f#sev_f, sequential

* Type III (Partial) ANOVA (Stata default uses marginal/sum-to-zero weights)
anova sbp_drop drug_f sev_f drug_f#sev_f

* Compare Dummy vs Sum-to-Zero coding in regress
regress sbp_drop i.drug_f##i.sev_f
test 2.drug_f   // Simple effect of Drug in Mild (Dummy Type III)

* Simple effects of Drug within each Severity level
contrast r.drug_f@sev_f, effects

* Mata verification of Projection Geometry: P = X (X'X)^{-1} X'
gen byte d_bin = (drug == "B")
gen byte s_bin = (severity == "Severe")
gen byte ds_bin = d_bin * s_bin
gen byte cons = 1

mata:
    y = st_data(., "sbp_drop")
    X = st_data(., ("cons", "d_bin", "s_bin", "ds_bin"))
    n = rows(X)
    XtX_inv = invsym(cross(X, X))
    P = X * XtX_inv * X'
    yhat = P * y
    e = y - yhat
    max_idemp = max(abs(P * P - P))
    max_sym   = max(abs(P - P'))
    tr_P      = trace(P)
    tr_M      = n - tr_P
    orth_dot  = abs(yhat' * e)
    pythag    = abs(y' * y - (yhat' * yhat + e' * e))
    printf("Projection checks: tr(P)=%g, tr(I-P)=%g, idemp=%g, sym=%g, orth=%g, pythag=%g\n",
           tr_P, tr_M, max_idemp, max_sym, orth_dot, pythag)
end

* ------------------------------------------------------------------------------
* 2. 4-Level Dose-Response Cohort: Contrasts & Tukey HSD
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod40_dose_contrasts.csv", clear
gen byte dose_idx = cond(dose_mg==0, 1, cond(dose_mg==50, 2, cond(dose_mg==100, 3, 4)))
label define d_lbl 1 "0mg" 2 "50mg" 3 "100mg" 4 "200mg"
label values dose_idx d_lbl

anova ldl_drop_pct dose_idx
regress ldl_drop_pct i.dose_idx

* Explicit contrast codings: Reference (Dummy), Adjacent/Grand-mean, Helmert, Orthogonal Polynomial
contrast r.dose_idx, effects
contrast g.dose_idx, effects
contrast h.dose_idx, effects
contrast p.dose_idx, effects

* Pairwise comparisons: Unadjusted vs Tukey HSD vs Bonferroni vs Holm
pwcompare dose_idx, effects
pwcompare dose_idx, mcompare(tukey) effects
pwcompare dose_idx, mcompare(bonferroni) effects

* ------------------------------------------------------------------------------
* 3. Biomarker Multiplicity Screen (m = 40): Bonferroni, Holm, BH (Mata)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod40_biomarker_screen.csv", clear

mata:
    p = st_data(., "p_value")
    sig = st_data(., "is_true_signal")
    m = rows(p)
    ord = order(p, 1)

    // Bonferroni
    p_bonf = rowmin((J(m, 1, 1), m * p))

    // Holm-Bonferroni step-down
    p_holm = J(m, 1, 0)
    rmax = 0
    for (r = 1; r <= m; r++) {
        idx = ord[r]
        val = min((1, (m - r + 1) * p[idx]))
        if (val > rmax) rmax = val
        p_holm[idx] = rmax
    }

    // Benjamini-Hochberg step-up
    p_bh = J(m, 1, 0)
    rmin = 1
    for (r = m; r >= 1; r--) {
        idx = ord[r]
        val = min((1, (m / r) * p[idx]))
        if (val < rmin) rmin = val
        p_bh[idx] = rmin
    }

    printf("Unadj (<0.05): %g (TP=%g)\n", sum(p :< 0.05), sum((p :< 0.05) :& (sig :== 1)))
    printf("Bonf  (<0.05): %g (TP=%g)\n", sum(p_bonf :< 0.05), sum((p_bonf :< 0.05) :& (sig :== 1)))
    printf("Holm  (<0.05): %g (TP=%g)\n", sum(p_holm :< 0.05), sum((p_holm :< 0.05) :& (sig :== 1)))
    printf("BH    (<0.05): %g (TP=%g)\n", sum(p_bh :< 0.05), sum((p_bh :< 0.05) :& (sig :== 1)))
    printf("BH    (<0.10): %g (TP=%g)\n", sum(p_bh :< 0.10), sum((p_bh :< 0.10) :& (sig :== 1)))
end
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "40-df-projection-anova-multiplicity","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
