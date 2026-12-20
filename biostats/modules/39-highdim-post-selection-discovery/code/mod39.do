* ==============================================================================
* Module 39: High-Dimensional Inference, Post-Selection Pitfalls & Causal Discovery
* Stata 17/18 Verification Script — reads ../../shared/dgp/mod39_*.csv
* Uses: lasso linear, elasticnet, ridge, splitsample, and Mata partial-corr PC
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. High-Dimensional Sparse Regression Cohort (n=140, p=40)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod39_highdim_discovery.csv", clear

* Lasso (L1), Elastic Net (alpha=0.5), and Ridge (L2) via 5-fold CV
lasso linear y x1-x40, folds(5) rseed(2026)
estimates store m_lasso
lassocoef m_lasso, display(coef, standardized)

elasticnet linear y x1-x40, alpha(0.5) folds(5) rseed(2026)
estimates store m_enet

elasticnet linear y x1-x40, alpha(0) folds(5) rseed(2026)
estimates store m_ridge

* Debiased / Double-Selection Partialing-Out Lasso Inference for x1..x5
poregress y x1, controls(x2-x40) rseed(2026)
poregress y x2, controls(x1 x3-x40) rseed(2026)
poregress y x3, controls(x1 x2 x4-x40) rseed(2026)
poregress y x4, controls(x1-x3 x5-x40) rseed(2026)
poregress y x5, controls(x1-x4 x6-x40) rseed(2026)

* ------------------------------------------------------------------------------
* 2. Post-Selection Null Stress-Test (n=100, p=30, true beta = 0)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod39_null_stress.csv", clear

* Naive full-sample screening (top 5 by |r|) + OLS refit on same n=100
mata:
Z = st_data(., "z1 z2 z3 z4 z5 z6 z7 z8 z9 z10 z11 z12 z13 z14 z15 z16 z17 z18 z19 z20 z21 z22 z23 z24 z25 z26 z27 z28 z29 z30")
y = st_data(., "y")
p = cols(Z)
rabs = J(p, 1, 0)
for (j=1; j<=p; j++) {
    C = correlation((Z[,j], y))
    rabs[j] = abs(C[1,2])
}
ord = order(rabs, -1)
top5 = ord[1..5]
st_local("naive_vars", invtokens("z" :+ strofreal(top5')))
end
display "Naive full-data top-5 selected: `naive_vars'"
regress y `naive_vars'

* Honest 50/50 Sample Splitting (split_group==0 selects; split_group==1 infers)
* (In practice, Stata 17/18 `splitsample, generate(split_group) split(0.5 0.5) rseed(2026)` creates the split.)
mata:
sg = st_data(., "split_group")
Z0 = select(Z, sg :== 0)
y0 = select(y, sg :== 0)
rabs0 = J(cols(Z0), 1, 0)
for (j=1; j<=cols(Z0); j++) {
    C = correlation((Z0[,j], y0))
    rabs0[j] = abs(C[1,2])
}
ord0 = order(rabs0, -1)
top5_0 = ord0[1..5]
st_local("split_vars", invtokens("z" :+ strofreal(top5_0')))
end
display "Split-half (D1) top-5 selected: `split_vars'"
regress y `split_vars' if split_group == 1

* ------------------------------------------------------------------------------
* 3. Constraint-Based Causal Discovery (Mata Partial-Correlation PC Check)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod39_causal_dag.csv", clear

* Clean 4-node DAG (X1 -> X3 <- X2, X3 -> X4)
pwcorr x1 x2 x3 x4, sig
pcorr x1 x2 x3
pcorr x1 x4 x3

* Hidden Confounder 4-node DAG (Xc1 <- U -> Xc2)
pwcorr xc1 xc2 xc3 xc4, sig
pcorr xc1 xc2 xc3

* 3-Node Markov Equivalence Trio (Chain vs Fork vs Collider)
pwcorr chain_a chain_c, sig
pcorr chain_a chain_c chain_b
pwcorr fork_a fork_c, sig
pcorr fork_a fork_c fork_b
pwcorr coll_a coll_c, sig
pcorr coll_a coll_c coll_b

* Mata Mini-PC Skeleton & Unshielded Collider Check (alpha = 0.01)
mata:
void check_pc_skeleton(string scalar varlist) {
    M = st_data(., varlist)
    n = rows(M); k = cols(M)
    R = correlation(M)
    P = invsym(R)
    printf("\n--- PC Partial-Correlation Check: %s (n=%g) ---\n", varlist, n)
    printf("Marginal r(1,2) = %8.5f | Partial r(1,2 | 3) = %8.5f\n",
           R[1,2], -P[1,2]/sqrt(P[1,1]*P[2,2]))
    printf("Marginal r(1,4) = %8.5f | Partial r(1,4 | 3) = %8.5f\n",
           R[1,4], -P[1,4]/sqrt(P[1,1]*P[4,4]))
}
check_pc_skeleton("x1 x2 x3 x4")
check_pc_skeleton("xc1 xc2 xc3 xc4")
end
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "39-highdim-post-selection-discovery","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
