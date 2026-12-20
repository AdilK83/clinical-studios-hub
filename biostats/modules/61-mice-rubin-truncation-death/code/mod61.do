* ==============================================================================
* Module 61: Multiple Imputation (MICE), Rubin's Rules & Truncation by Death
* Standalone Stata 17/18 Verification Script
* Run from: modules/61-mice-rubin-truncation-death/
*   stata-mp -b do code/mod61.do
* ==============================================================================

version 17.0
clear all
set more off
set seed 2026

cap log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* Part 1: Cohort A — MAR Missing-Covariate & Interaction Cohort (n = 600)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod61_mice_truncation.csv", clear varnames(1)
keep if cohort == "mice_interaction"

destring z x1_true x2_true x1_obs x2_obs y, replace force

di as text "=== Cohort A: Missingness Summary ==="
misstable summarize x1_obs x2_obs

* 1. Oracle Full-Data OLS
gen double x12_true = x1_true * x2_true
regress y x1_true x2_true x12_true z

* 2. Complete-Case OLS
gen double x12_obs = x1_obs * x2_obs
regress y x1_obs x2_obs x12_obs z

* 3. Single Deterministic Regression Imputation (demonstrates SE collapse)
regress x1_obs z y
predict double x1_hat, xb
gen double x1_sing = cond(missing(x1_obs), x1_hat, x1_obs)

regress x2_obs z y
predict double x2_hat, xb
gen double x2_sing = cond(missing(x2_obs), x2_hat, x2_obs)

gen double x12_sing = x1_sing * x2_sing
regress y x1_sing x2_sing x12_sing z

* 4. Uncongenial MICE Omitting Outcome Y (demonstrates >30% attenuation bias)
preserve
    mi set wide
    mi register imputed x1_obs x2_obs
    mi register regular z y
    mi impute chained (regress) x1_obs x2_obs = z, add(40) burnin(10) rseed(2026)
    mi passive: gen double x12_pass = x1_obs * x2_obs
    mi estimate, vartable: regress y x1_obs x2_obs x12_pass z
restore

* 5. Congenial MICE Including Outcome Y (Passive interaction X1*X2, m = 40)
preserve
    mi set wide
    mi register imputed x1_obs x2_obs
    mi register regular z y
    mi impute chained (regress) x1_obs x2_obs = z y, add(40) burnin(10) rseed(2026)
    mi passive: gen double x12_pass = x1_obs * x2_obs
    mi estimate, vartable dftable: regress y x1_obs x2_obs x12_pass z
restore

* 6. Just-Another-Variable (JAV) MICE Including Y and X12 = X1*X2 (m = 40)
preserve
    mi set wide
    mi register imputed x1_obs x2_obs x12_obs
    mi register regular z y
    mi impute chained (regress) x1_obs x2_obs x12_obs = z y, add(40) burnin(10) rseed(2026)
    mi estimate, vartable dftable: regress y x1_obs x2_obs x12_obs z
restore

* ------------------------------------------------------------------------------
* Part 2: Exact Rubin's Rules Verification (m = 5 Fixed Benchmark)
* ------------------------------------------------------------------------------
mata:
    Q = (2.85, 3.12, 2.94, 3.21, 2.98)
    U = (0.0210, 0.0225, 0.0205, 0.0218, 0.0212)
    m = cols(Q)
    Qbar = mean(Q')
    W = mean(U')
    B = sum((Q :- Qbar):^2) / (m - 1)
    T = W + (1 + 1/m) * B
    SE = sqrt(T)
    r = ((1 + 1/m) * B) / W
    lam = ((1 + 1/m) * B) / T
    df_com = 595
    df_old = (m - 1) * (1 + 1/r)^2
    df_obs = ((df_com + 1) / (df_com + 3)) * df_com * (1 - lam)
    df_br = 1 / (1/df_old + 1/df_obs)
    fmi = (r + 2/(df_br + 3)) / (r + 1)
    printf("Rubin Unit Check: Qbar=%.6f W=%.6f B=%.6f T=%.6f SE=%.6f FMI=%.6f df_BR=%.4f\n", ///
        Qbar, W, B, T, SE, fmi, df_br)
end

* ------------------------------------------------------------------------------
* Part 3: Cohort B — Truncation by Death, Worst-Rank Composite & SACE Bounds
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod61_mice_truncation.csv", clear varnames(1)
keep if cohort == "truncation_death"
destring a severity alive_90d q_obs q_comp, replace force

di as text "=== Cohort B: 90-Day Survival by Arm ==="
tab a alive_90d, row

di as text "=== Survivor-Only Comparison (Biased by Post-Randomization Selection) ==="
ttest q_obs if alive_90d == 1, by(a) unequal

di as text "=== Coherent Worst-Rank Composite (Q_comp = -1 for Dead) ==="
ranksum q_comp, by(a) porder

* Zhang-Rubin (2003) Nonparametric SACE Bounds under Monotonicity
quietly sum alive_90d if a == 0
scalar s0 = r(mean)
quietly sum alive_90d if a == 1
scalar s1 = r(mean)
scalar pi_ll = s0 / s1

quietly sum q_obs if a == 0 & alive_90d == 1
scalar m0 = r(mean)

preserve
    keep if a == 1 & alive_90d == 1
    sort q_obs
    local n1 = _N
    local k = round(pi_ll * `n1')
    quietly sum q_obs in 1/`k'
    scalar sace_lo = r(mean) - m0
    local start_hi = `n1' - `k' + 1
    quietly sum q_obs in `start_hi'/`n1'
    scalar sace_hi = r(mean) - m0
    di as text "Zhang-Rubin SACE Bounds: pi_LL = " %6.4f pi_ll ///
        " | Lower = " %7.4f sace_lo " | Upper = " %7.4f sace_hi
restore

log close
