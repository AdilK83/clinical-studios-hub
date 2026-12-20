* ==============================================================================
* Module 51: Critical Appraisal, Viva Defense & High-Impact Reporting
* Standalone Stata 17/18 Verification Script
* Run from: modules/51-critical-appraisal-viva-reporting/
*   stata-mp -b do code/mod51.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* 1. Load Frozen Observational Cohort (n = 600)
import delimited "../../shared/dgp/mod51_qba_defense.csv", clear

* Exact 2x2 table: Observed OR, RR, RD
cc y e_obs, woolf
cs y e_obs
mhodds y e_obs, by(u_unmeasured)
cc y e_true, woolf

* 2. Exact E-Values, Ding-VanderWeele Bias Factor & QBA Matrix Inversion (Mata)
quietly count if e_obs == 1 & y == 1
scalar a_obs = r(N)
quietly count if e_obs == 1 & y == 0
scalar b_obs = r(N)
quietly count if e_obs == 0 & y == 1
scalar c_obs = r(N)
quietly count if e_obs == 0 & y == 0
scalar d_obs = r(N)

mata:
a = st_numscalar("a_obs"); b = st_numscalar("b_obs")
c = st_numscalar("c_obs"); d = st_numscalar("d_obs")
z = invnormal(0.975)

p1 = a / (a + b)
p0 = c / (c + d)
or_obs = (a * d) / (b * c)
se_lor = sqrt(1/a + 1/b + 1/c + 1/d)
or_lci = exp(ln(or_obs) - z * se_lor)
or_uci = exp(ln(or_obs) + z * se_lor)

rr_obs = p1 / p0
se_lrr = sqrt((1 - p1)/a + (1 - p0)/c)
rr_lci = exp(ln(rr_obs) - z * se_lrr)
rr_uci = exp(ln(rr_obs) + z * se_lrr)

// VanderWeele & Ding (2017) E-value function
real scalar eval_rr(real scalar r) {
    if (r <= 1) return(1)
    return(r + sqrt(r * (r - 1)))
}

// Ding-VanderWeele Bias Factor
real scalar bf_dw(real scalar r_eu, real scalar r_uy) {
    return((r_eu * r_uy) / (r_eu + r_uy - 1))
}

printf("Observed OR = %8.4f (95%% CI: %7.4f to %7.4f)\n", or_obs, or_lci, or_uci)
printf("Observed RR = %8.4f (95%% CI: %7.4f to %7.4f)\n", rr_obs, rr_lci, rr_uci)
printf("Exact RR E-value:      Point = %7.4f | Lower CI = %7.4f\n", eval_rr(rr_obs), eval_rr(rr_lci))
printf("Non-rare sqrt(OR) E:   Point = %7.4f | Lower CI = %7.4f\n", eval_rr(sqrt(or_obs)), eval_rr(sqrt(or_lci)))
printf("Rare OR E-value:       Point = %7.4f | Lower CI = %7.4f\n", eval_rr(or_obs), eval_rr(or_lci))

// Deterministic Unmeasured Confounder QBA
b_mod = bf_dw(2.0, 2.0)
b_str = bf_dw(3.0, 3.0)
printf("Bias Factor U(2,2) = %6.4f -> Adjusted RR = %7.4f (LCI = %7.4f)\n", b_mod, rr_obs/b_mod, rr_lci/b_mod)
printf("Bias Factor U(3,3) = %6.4f -> Adjusted RR = %7.4f\n", b_str, rr_obs/b_str)

// Lash-Fox-Fink Exposure Misclassification Matrix Inversion
// (a) Non-differential: Se = 0.85, Sp = 0.90
m1 = a + c; m0 = b + d
a_nd = (a - (1 - 0.90)*m1) / (0.85 + 0.90 - 1)
c_nd = m1 - a_nd
b_nd = (b - (1 - 0.90)*m0) / (0.85 + 0.90 - 1)
d_nd = m0 - b_nd
or_nd = (a_nd * d_nd) / (b_nd * c_nd)
rr_nd = (a_nd / (a_nd + b_nd)) / (c_nd / (c_nd + d_nd))
printf("Non-diff QBA (Se=0.85, Sp=0.90): OR = %7.4f | RR = %7.4f\n", or_nd, rr_nd)

// (b) Differential: Cases Se=0.92, Sp=0.85; Controls Se=0.80, Sp=0.92
a_df = (a - (1 - 0.85)*m1) / (0.92 + 0.85 - 1)
c_df = m1 - a_df
b_df = (b - (1 - 0.92)*m0) / (0.80 + 0.92 - 1)
d_df = m0 - b_df
or_df = (a_df * d_df) / (b_df * c_df)
rr_df = (a_df / (a_df + b_df)) / (c_df / (c_df + d_df))
printf("Diff QBA (Recall bias):          OR = %7.4f | RR = %7.4f\n", or_df, rr_df)

// 3. Non-Inferiority Margin Scale Audit (RD vs RR)
// Planned p0 = 0.15, delta_RD = +0.10 -> RR_margin_plan = 1.6667
// Observed trial: 30/250 (12.0%) vs 20/250 (8.0%)
n_arm = 250; e1 = 30; e0 = 20
p1_ni = e1 / n_arm; p0_ni = e0 / n_arm
rd_ni = p1_ni - p0_ni
se_rd = sqrt(p1_ni*(1-p1_ni)/n_arm + p0_ni*(1-p0_ni)/n_arm)
rd_uci = rd_ni + z * se_rd

rr_ni = p1_ni / p0_ni
se_lrr_ni = sqrt((1-p1_ni)/e1 + (1-p0_ni)/e0)
rr_uci = exp(ln(rr_ni) + z * se_lrr_ni)

printf("\nNon-Inferiority Scale Audit (30/250 vs 20/250; planned p0=15%%, delta=+10%%):\n")
printf("  RD = %+7.4f (Upper 95%% CI = %+7.4f vs +0.1000) -> PASSES RD margin\n", rd_ni, rd_uci)
printf("  RR =  %7.4f (Upper 95%% CI =  %7.4f vs  1.6667) -> FAILS preserved RR margin\n", rr_ni, rr_uci)
printf("  Implied RR margin at p0=8%%:  %6.4f | at p0=5%%: %6.4f\n", (0.08+0.10)/0.08, (0.05+0.10)/0.05)
end

* Immediate 2x2 verification of NI trial in Stata
csi 30 20 220 230
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "51-critical-appraisal-viva-reporting","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
