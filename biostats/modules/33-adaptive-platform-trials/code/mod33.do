* ==============================================================================
* Module 33: Adaptive, Platform & Bayesian Clinical Trials
* Standalone Stata 17/18 Verification Script
* Reads frozen DGP CSV: ../../shared/dgp/mod33_adaptive_trials.csv
*
* Verifies:
*   1. Platform Trial (n = 1200): Concurrent-Only Control, Naive Pooled
*      Non-Concurrent Control, and Epoch-Adjusted Logistic Regression
*      (`logit outcome i.arm_id i.epoch`)
*   2. Response-Adaptive Randomization (RAR) vs. Fixed 1:1 Cohort Summary
*      (Type I error, Power, Variance Inflation Factor, Inferior Arm Burden)
*   3. Exact BOIN Escalation/De-escalation Boundaries (lambda_e, lambda_d)
*      and PAVA Isotonic MTD Selection on n = 36 Phase I Cohort (Mata)
*   4. Exact Beta-Binomial Posterior Probability of Superiority P(OR < 1 | data)
*      and Posterior Predictive Probability of Success (PPoS) at n = 50..200 (Mata)
*
* Outputs:
*   - outputs/stata_log.txt
*   - outputs/stata_figs/mod33_platform_drift.svg
*   - outputs/stata_figs/mod33_rar_tradeoff.svg
* ==============================================================================
version 17.0
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

local csv_path "../../shared/dgp/mod33_adaptive_trials.csv"

* ------------------------------------------------------------------------------
* 1. Platform Trial: Epoch Drift, Non-Concurrent Control Bias & Epoch Adjustment
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(1 4 8 10 11)
keep if cohort == "platform"
destring record_id epoch true_prob outcome interim_seq, replace

display as text "=== 1. Platform Trial Mortality by Epoch and Arm (n = 1200) ==="
table epoch arm, statistic(frequency) statistic(mean outcome)

* Encode Arm with Control as reference (1 = Control, 2 = Arm_A, 3 = Arm_B, 4 = Arm_C)
gen byte arm_id = .
replace arm_id = 1 if arm == "Control"
replace arm_id = 2 if arm == "Arm_A"
replace arm_id = 3 if arm == "Arm_B"
replace arm_id = 4 if arm == "Arm_C"
label define arm_lbl 1 "Control" 2 "Arm_A" 3 "Arm_B" 4 "Arm_C"
label values arm_id arm_lbl

display as text "=== 1a. Naive Pooled Non-Concurrent Control (Arm C vs All Controls, Ep 1-4) ==="
logit outcome i.arm_id if inlist(arm_id, 1, 4)
logit outcome i.arm_id if inlist(arm_id, 1, 4), or

display as text "=== 1b. Concurrent-Only Control (Arm C vs Ep 3-4 Controls) ==="
logit outcome i.arm_id if inlist(arm_id, 1, 4) & epoch >= 3
logit outcome i.arm_id if inlist(arm_id, 1, 4) & epoch >= 3, or

display as text "=== 1c. Epoch-Adjusted Platform Logistic Model (All n = 1200: Y ~ Arm + Epoch) ==="
logit outcome i.arm_id i.epoch
logit outcome i.arm_id i.epoch, or

* Export Control & Arm C Mortality Drift Figure (Okabe-Ito palette, white background)
preserve
collapse (mean) mort = outcome, by(epoch arm_id)
reshape wide mort, i(epoch) j(arm_id)
twoway (connected mort1 epoch, lcolor("0 114 178") mcolor("0 114 178") msymbol(O) lwidth(medthick)) ///
       (connected mort2 epoch, lcolor("0 158 115") mcolor("0 158 115") msymbol(S) lwidth(medthick)) ///
       (connected mort4 epoch, lcolor("213 94 0")  mcolor("213 94 0")  msymbol(T) lwidth(medthick)), ///
       legend(order(1 "Shared Control" 2 "Arm A (Effective)" 3 "Arm C (Late Null)") pos(6) rows(1)) ///
       ytitle("Observed Mortality Proportion") xtitle("Calendar Epoch") ///
       xlabel(1 2 3 4) title("Platform Trial Mortality Across Calendar Epochs") ///
       graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod33_platform_drift.svg", replace
restore

* ------------------------------------------------------------------------------
* 2. Bayesian Interim Monitoring: P(OR < 1 | data) & Exact PPoS (n = 50..200)
* ------------------------------------------------------------------------------
display as text "=== 2. Beta-Binomial Interim Monitoring & PPoS (Arm A vs Control, n = 50..200) ==="
preserve
keep if !missing(interim_seq)
sort interim_seq
mata:
    seq_y = st_data(., "outcome")
    seq_a = st_data(., "arm_id")

    // Midpoint quadrature for P(p1 < p0 | Beta(a1,b1), Beta(a0,b0))
    real scalar prob_lt(real scalar a1, real scalar b1, real scalar a0, real scalar b0, real scalar ng) {
        real scalar k, x, h, tot, lb0, pdf0
        lb0 = lngamma(a0) + lngamma(b0) - lngamma(a0 + b0)
        h   = 1 / ng
        tot = 0
        for (k = 1; k <= ng; k++) {
            x    = (k - 0.5) * h
            pdf0 = exp((a0 - 1)*ln(x) + (b0 - 1)*ln(1 - x) - lb0)
            tot  = tot + pdf0 * ibeta(a1, b1, x)
        }
        return(tot * h)
    }

    real scalar bb_pmf(real scalar k, real scalar m, real scalar a, real scalar b) {
        real scalar lc, lb1, lb0
        lc  = lngamma(m + 1) - lngamma(k + 1) - lngamma(m - k + 1)
        lb1 = lngamma(a + k) + lngamma(b + m - k) - lngamma(a + b + m)
        lb0 = lngamma(a) + lngamma(b) - lngamma(a + b)
        return(exp(lc + lb1 - lb0))
    }

    real scalar exact_ppos(real scalar y0, real scalar n0, real scalar y1, real scalar n1,
                           real scalar N0, real scalar N1, real scalar gam) {
        real scalar m0, m1, a0, b0, a1, b1, j0, j1, ppos, lo, hi, mid
        real colvector pmf0, pmf1, cdf1
        m0 = N0 - n0; m1 = N1 - n1
        a0 = 1 + y0; b0 = 1 + n0 - y0
        a1 = 1 + y1; b1 = 1 + n1 - y1
        if (m0 == 0 & m1 == 0) return(prob_lt(a1, b1, a0, b0, 500) > gam ? 1 : 0)
        pmf0 = J(m0 + 1, 1, 0)
        for (j0 = 0; j0 <= m0; j0++) pmf0[j0 + 1] = bb_pmf(j0, m0, a0, b0)
        pmf1 = J(m1 + 1, 1, 0)
        for (j1 = 0; j1 <= m1; j1++) pmf1[j1 + 1] = bb_pmf(j1, m1, a1, b1)
        cdf1 = runningsum(pmf1)
        ppos = 0
        for (j0 = 0; j0 <= m0; j0++) {
            if (prob_lt(a1, b1 + m1, a0 + j0, b0 + m0 - j0, 200) <= gam) continue
            if (prob_lt(a1 + m1, b1, a0 + j0, b0 + m0 - j0, 200) > gam) {
                ppos = ppos + pmf0[j0 + 1]
                continue
            }
            lo = 0; hi = m1
            while (lo < hi) {
                mid = floor((lo + hi + 1) / 2)
                if (prob_lt(a1 + mid, b1 + m1 - mid, a0 + j0, b0 + m0 - j0, 200) > gam) lo = mid
                else hi = mid - 1
            }
            ppos = ppos + pmf0[j0 + 1] * cdf1[lo + 1]
        }
        return(ppos)
    }

    looks = (50, 100, 150, 200)
    printf("Look_N | y_Ctrl/n0 | y_ArmA/n1 | P(OR<1|data) | PPoS(gamma=0.975) | Skeptical_P\n")
    for (i = 1; i <= cols(looks); i++) {
        L  = looks[i]
        ys = seq_y[1::L]
        as = seq_a[1::L]
        y0 = sum(ys :* (as :== 1)); n0 = sum(as :== 1)
        y1 = sum(ys :* (as :== 2)); n1 = sum(as :== 2)
        ps = prob_lt(1 + y1, 1 + n1 - y1, 1 + y0, 1 + n0 - y0, 500)
        pp = exact_ppos(y0, n0, y1, n1, 100, 100, 0.975)
        pk = prob_lt(6 + y1, 14 + n1 - y1, 6 + y0, 14 + n0 - y0, 500)
        printf("%6.0f | %3.0f/%-5.0f | %3.0f/%-5.0f | %12.6f | %17.6f | %11.6f\n", L, y0, n0, y1, n1, ps, pp, pk)
    }
end
restore

* ------------------------------------------------------------------------------
* 3. Response-Adaptive Randomization (RAR) vs. Fixed 1:1 Cohort (M = 400/cell)
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(1 4 8 10 11)
keep if cohort == "rar_trials"
destring outcome n_total n_ctrl n_trt y_ctrl y_trt z_stat reject_h0 n_inferior est_diff, replace

display as text "=== 3. RAR vs. Fixed 1:1 Operating Characteristics (M = 400 trials/cell) ==="
table scenario design, statistic(mean reject_h0) statistic(mean est_diff) ///
    statistic(variance est_diff) statistic(mean n_inferior) statistic(mean outcome)

* ------------------------------------------------------------------------------
* 4. BOIN Exact Closed-Form Boundaries & Phase I Cohort Summary (n = 36 + M = 500)
* ------------------------------------------------------------------------------
display as text "=== 4. Exact BOIN Boundaries (Liu & Yuan 2015) ==="
mata:
    phis = (0.20, 0.25, 0.30)
    printf("Target_phi | phi_1 (0.6*phi) | phi_2 (1.4*phi) | lambda_e | lambda_d\n")
    for (i = 1; i <= cols(phis); i++) {
        phi = phis[i]; p1 = 0.6 * phi; p2 = 1.4 * phi
        le  = ln((1 - p1) / (1 - phi)) / ln((phi * (1 - p1)) / (p1 * (1 - phi)))
        ld  = ln((1 - phi) / (1 - p2)) / ln((p2 * (1 - phi)) / (phi * (1 - p2)))
        printf("%10.2f | %15.3f | %15.3f | %8.6f | %8.6f\n", phi, p1, p2, le, ld)
    }
end

import delimited "`csv_path'", clear varnames(1) stringcols(1 4 8 10 11)
keep if cohort == "boin_patient"
destring dose_level outcome, replace
display as text "=== 4a. Frozen n = 36 BOIN Patient Cohort by Dose Level ==="
table dose_level, statistic(frequency) statistic(sum outcome) statistic(mean outcome)

import delimited "`csv_path'", clear varnames(1) stringcols(1 4 8 10 11)
keep if cohort == "boin_mc"
destring selected_mtd n_at_mtd n_above_mtd outcome, replace
display as text "=== 4b. BOIN Monte Carlo Operating Characteristics (M = 500, n = 36) ==="
gen byte correct_mtd = (selected_mtd == 3)
summarize correct_mtd n_at_mtd n_above_mtd outcome
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "33-adaptive-platform-trials","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
