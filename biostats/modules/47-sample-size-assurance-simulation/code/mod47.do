* ==============================================================================
* Module 47 Stata 17/18 Verification Script
* Feasibility, Precision Sizing & End-to-End Monte Carlo Assurance
* Run from modules/47-sample-size-assurance-simulation/:
*     stata-mp -b do code/mod47.do
* ==============================================================================
version 17.0
clear all
set more off
set seed 2026

cap mkdir "outputs"
log using "outputs/stata_log.txt", text replace

* 1. Load frozen reference grid and 12-month hospital accrual calendar
import delimited "../../shared/dgp/mod47_accrual_calendar.csv", clear
summarize screened analyzable pos_mid pos_low
total screened analyzable pos_mid pos_low

* 2. Wilson vs. Wald 95% CI near boundary (38/40 = 0.95)
cii proportions 40 38, wald
cii proportions 40 38, wilson
cii proportions 40 34, wilson

* 3. Two-Arm Trial Classic Power (p0 = 0.30, p1 = 0.20, power = 0.80, alpha = 0.05)
power twoproportions 0.30 0.20, power(0.80) alpha(0.05)
scalar ret2 = (1 - 0.15) * (1 - 0.08)
scalar n_twoarm_screen = ceil(r(N) / ret2)
display "Two-arm analyzable N = " r(N) " | Gross screened N = " n_twoarm_screen

* 4. Precision-Only Prevalence Sizing (p = 0.25, ME = 0.05), FPC (N_pop = 800), DEFF (m = 25, ICC = 0.03)
scalar z975 = invnormal(0.975)
scalar n_prec_wald = ceil((z975^2) * 0.25 * 0.75 / (0.05^2))
scalar n_prec_fpc  = ceil(n_prec_wald / (1 + (n_prec_wald - 1) / 800))
scalar deff        = 1 + (25 - 1) * 0.03
scalar n_prec_cl   = ceil(n_prec_wald * deff)
scalar n_prec_cl_s = ceil(n_prec_cl / ret2)
display "Precision SRS=" n_prec_wald " | FPC(800)=" n_prec_fpc " | Cluster=" n_prec_cl " | Screened=" n_prec_cl_s

* 5. Riley Binary Prediction Model Criteria (P = 12, phi = 0.15, R2_CS = 0.10, S = 0.90)
scalar phi = 0.15
scalar p_par = 12
scalar r2cs = 0.10
scalar lnL0 = phi * ln(phi) + (1 - phi) * ln(1 - phi)
scalar max_r2 = 1 - exp(2 * lnL0)
scalar n1_riley = ceil(p_par / ((0.90 - 1) * ln(1 - r2cs / 0.90)))
scalar s_opt = r2cs / (r2cs + 0.05 * max_r2)
scalar n2_riley = ceil(p_par / ((s_opt - 1) * ln(1 - r2cs / s_opt)))
scalar n3_riley = ceil(((z975 / 0.05)^2) * phi * (1 - phi))
scalar n_riley  = max(n1_riley, n2_riley, n3_riley)
display "Riley N1=" n1_riley " N2=" n2_riley " N3=" n3_riley " -> N_min=" n_riley " (vs 10 EPV = 800)"

* 6. Mata Monte Carlo Assurance Loop (M = 1,000, seed 2026) with Contingency Triggers
mata:
    rseed(2026)
    M = 1000
    z = invnormal(0.975)
    z2 = z^2
    ret = (1 - 0.15) * (1 - 0.08)

    real scalar wilson_lo(real scalar x, real scalar n, real scalar z, real scalar z2) {
        if (n <= 0) return(0)
        real scalar p, denom, center, hw
        p = x / n
        denom = 1 + z2 / n
        center = (p + z2 / (2 * n)) / denom
        hw = (z * sqrt(p * (1 - p) / n + z2 / (4 * n^2))) / denom
        return(max((0, center - hw)))
    }

    p400_30 = 0; p400_15 = 0; p2s_15 = 0; penr_15 = 0; trig = 0
    for (i = 1; i <= M; i++) {
        ne30 = rbinomial(1, 1, 400, ret)
        np30 = rbinomial(1, 1, ne30, 0.30)
        if (np30 > 0) {
            tp30 = rbinomial(1, 1, np30, 0.85)
            if (wilson_lo(tp30, np30, z, z2) >= 0.70) p400_30++
        }

        ne15 = rbinomial(1, 1, 400, ret)
        np15 = rbinomial(1, 1, ne15, 0.15)
        tp15 = (np15 > 0 ? rbinomial(1, 1, np15, 0.85) : 0)
        if (np15 > 0 & wilson_lo(tp15, np15, z, z2) >= 0.70) p400_15++

        if (np15 < 80) {
            trig++
            ne2 = rbinomial(1, 1, 400, ret)
            np2 = rbinomial(1, 1, ne2, 0.15)
            tp2 = (np2 > 0 ? rbinomial(1, 1, np2, 0.85) : 0)
            if ((np15 + np2) > 0 & wilson_lo(tp15 + tp2, np15 + np2, z, z2) >= 0.70) p2s_15++

            tpe = rbinomial(1, 1, 45, 0.85)
            if (wilson_lo(tp15 + tpe, np15 + 45, z, z2) >= 0.70) penr_15++
        }
        else {
            if (wilson_lo(tp15, np15, z, z2) >= 0.70) {
                p2s_15++
                penr_15++
            }
        }
    }

    printf("MC Assurance N=400 pi=0.30 : %6.4f\n", p400_30 / M)
    printf("MC Assurance N=400 pi=0.15 : %6.4f (trigger rate = %6.4f)\n", p400_15 / M, trig / M)
    printf("MC Assurance 2-Season Ext  : %6.4f\n", p2s_15 / M)
    printf("MC Assurance Enriched PPA  : %6.4f\n", penr_15 / M)
end
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "47-sample-size-assurance-simulation","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
