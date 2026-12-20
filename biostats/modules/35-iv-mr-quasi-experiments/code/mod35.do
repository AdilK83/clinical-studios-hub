* ==============================================================================
* Module 35: Instrumental Variables, Mendelian Randomization & Quasi-Experiments
* Standalone Stata 17/18 Verification Script
* Reads frozen DGP CSV: ../../shared/dgp/mod35_quasi_exp.csv
* Run from modules/35-iv-mr-quasi-experiments/:
*     stata-mp -b do code/mod35.do
* ==============================================================================

version 17.0
clear all
set more off
capture log close
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. INSTRUMENTAL VARIABLES (IV / 2SLS / FIRST-STAGE F / ANDERSON-RUBIN CI)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod35_quasi_exp.csv", clear varnames(1) stringcols(2 9)
keep if dataset == "iv_cohort"
destring z_strong z_weak treat_a y_sbp age_z, replace

display as result _n "=== 1. IV / 2SLS & WEAK-INSTRUMENT DIAGNOSTICS (n = 2000) ==="

* Naive confounded OLS
regress y_sbp treat_a

* Strong IV: Wald ratio, 2SLS, first-stage F, and covariate-adjusted 2SLS
regress treat_a z_strong
regress y_sbp z_strong
ivregress 2sls y_sbp (treat_a = z_strong), small
estat firststage

ivregress 2sls y_sbp age_z (treat_a = z_strong), small
estat firststage

* Weak IV: First-stage F ~= 4.3, inflated SEs, and weak-IV distortion
ivregress 2sls y_sbp (treat_a = z_weak), small
estat firststage

* Exact Anderson-Rubin 95% confidence interval via Mata quadratic inversion
mata:
y = st_data(., "y_sbp")
a = st_data(., "treat_a")
for (k = 1; k <= 2; k++) {
    zname = (k == 1 ? "z_strong" : "z_weak")
    z = st_data(., zname)
    n = rows(y)
    yt = y :- mean(y); at = a :- mean(a); zt = z :- mean(z)
    Szz = sum(zt:^2); Szy = sum(zt:*yt); Sza = sum(zt:*at)
    Syy = sum(yt:^2); Saa = sum(at:^2); Sya = sum(yt:*at)
    c_crit = invF(1, n - 2, 0.95)
    kk = c_crit / (n - 2 + c_crit)
    q2 = Sza^2 - kk * Szz * Saa
    q1 = -2 * (Szy * Sza - kk * Szz * Sya)
    q0 = Szy^2 - kk * Szz * Syy
    disc = q1^2 - 4 * q2 * q0
    if (q2 > 0 & disc >= 0) {
        r1 = (-q1 - sqrt(disc)) / (2 * q2)
        r2 = (-q1 + sqrt(disc)) / (2 * q2)
        printf("Anderson-Rubin 95%% CI (%s): [%.4f, %.4f]\n", zname, min((r1, r2)), max((r1, r2)))
    } else {
        printf("Anderson-Rubin 95%% CI (%s): UNBOUNDED\n", zname)
    }
}
end

* ------------------------------------------------------------------------------
* 2. SUMMARY-LEVEL MENDELIAN RANDOMIZATION (IVW, MR-EGGER, WEIGHTED MEDIAN)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod35_quasi_exp.csv", clear varnames(1) stringcols(2 9)
keep if dataset == "mr_snps"
destring beta_gx se_gx beta_gy se_gy is_pleiotropic, replace

display as result _n "=== 2. MENDELIAN RANDOMIZATION: IVW, MR-EGGER & WEIGHTED MEDIAN ==="
gen double w_ivw = 1 / (se_gy^2)

* All 35 SNPs: IVW (no constant) vs. MR-Egger (free intercept)
regress beta_gy beta_gx [aweight=w_ivw], noconstant
regress beta_gy beta_gx [aweight=w_ivw]

* Clean 30 SNPs (excluding 5 directionally pleiotropic SNPs)
regress beta_gy beta_gx [aweight=w_ivw] if is_pleiotropic == 0, noconstant
regress beta_gy beta_gx [aweight=w_ivw] if is_pleiotropic == 0

* Weighted Median MR via Mata (Bowden et al., 2016)
mata:
gx = st_data(., "beta_gx"); gy = st_data(., "beta_gy"); sey = st_data(., "se_gy")
ratios = gy :/ gx
wrat = (gx:^2) :/ (sey:^2)
ord = order(ratios, 1)
r_s = ratios[ord]; w_s = wrat[ord]
cumw = (runningsum(w_s) :- 0.5 :* w_s) :/ sum(w_s)
idx = max(selectindex(cumw :<= 0.5))
wmed = r_s[idx] + ((0.5 - cumw[idx]) / (cumw[idx + 1] - cumw[idx])) * (r_s[idx + 1] - r_s[idx])
printf("Weighted Median MR (all 35 SNPs): %.6f\n", wmed)
end

* Okabe-Ito MR scatter plot
twoway (scatter beta_gy beta_gx if is_pleiotropic == 0, mcolor("0 114 178") msymbol(O)) ///
       (scatter beta_gy beta_gx if is_pleiotropic == 1, mcolor("213 94 0") msymbol(D)) ///
       (lfit beta_gy beta_gx [aweight=w_ivw], lcolor("0 158 115") lwidth(medthick)), ///
       graphregion(color(white)) plotregion(color(white)) ///
       title("Mendelian Randomization: LDL-C SNPs vs. CAD Log-Odds") ///
       xtitle("SNP-Exposure Effect (beta_GX)") ytitle("SNP-Outcome Effect (beta_GY)") ///
       legend(order(1 "Valid SNPs (30)" 2 "Pleiotropic SNPs (5)" 3 "MR-Egger Fit"))
graph export "outputs/stata_figs/mod35_mr_scatter.svg", replace

* ------------------------------------------------------------------------------
* 3. DIFFERENCE-IN-DIFFERENCES (2x2, EVENT STUDY & STAGGERED TWFE)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod35_quasi_exp.csv", clear varnames(1) stringcols(2 9)
keep if dataset == "did_panel"
destring hospital_id quarter treat_2x2 post_2x2 rel_time ///
         y_did_clean y_did_pretrend cohort_g d_staggered y_did_staggered, replace

display as result _n "=== 3. DIFFERENCE-IN-DIFFERENCES & STAGGERED TWFE ==="

* Canonical 2x2 DiD with hospital-clustered SEs
regress y_did_clean i.treat_2x2##i.post_2x2, vce(cluster hospital_id)

* Event-study indicators (reference period: rel_time == -1)
gen byte es_m4 = (treat_2x2 == 1 & rel_time == -4)
gen byte es_m3 = (treat_2x2 == 1 & rel_time == -3)
gen byte es_m2 = (treat_2x2 == 1 & rel_time == -2)
gen byte es_p0 = (treat_2x2 == 1 & rel_time ==  0)
gen byte es_p1 = (treat_2x2 == 1 & rel_time ==  1)
gen byte es_p2 = (treat_2x2 == 1 & rel_time ==  2)
gen byte es_p3 = (treat_2x2 == 1 & rel_time ==  3)

* Parallel-trends clean outcome + joint pre-trend F-test
regress y_did_clean es_m4 es_m3 es_m2 es_p0 es_p1 es_p2 es_p3 i.hospital_id i.quarter
test es_m4 es_m3 es_m2

* Parallel-trends violation outcome + joint pre-trend F-test
regress y_did_pretrend es_m4 es_m3 es_m2 es_p0 es_p1 es_p2 es_p3 i.hospital_id i.quarter
test es_m4 es_m3 es_m2

* Staggered adoption: Naive TWFE (biased positive due to negative weights)
regress y_did_staggered d_staggered i.hospital_id i.quarter

* Cohort-specific clean ATTs vs. never-treated (cohort_g == 0)
gen byte post_early = (quarter >= 2)
gen byte trt_early  = (cohort_g == 2)
regress y_did_staggered i.trt_early##i.post_early if inlist(cohort_g, 0, 2)

gen byte post_late = (quarter >= 7)
gen byte trt_late  = (cohort_g == 7)
regress y_did_staggered i.trt_late##i.post_late if inlist(cohort_g, 0, 7)

* ------------------------------------------------------------------------------
* 4. SHARP REGRESSION DISCONTINUITY (LOCAL LINEAR & McCRARY DENSITY CHECK)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod35_quasi_exp.csv", clear varnames(1) stringcols(2 9)
keep if dataset == "rdd_cohort"
destring egfr run above y_rdd, replace

display as result _n "=== 4. SHARP RDD (CUTOFF eGFR = 30) ACROSS BANDWIDTHS ==="
foreach h in 5 10 15 25 {
    display as text "--- Bandwidth h = `h' ---"
    regress y_rdd c.run##i.above if abs(run) <= `h'
}

* Local quadratic specification check at h = 25
regress y_rdd (c.run c.run#c.run)##i.above if abs(run) <= 25

* Donut-hole sensitivity check (h = 10, excluding |run| < 1)
regress y_rdd c.run##i.above if abs(run) <= 10 & abs(run) >= 1

* McCrary-style local density check in [-5, +5]
count if run >= -5 & run < 0
local n_left = r(N)
count if run >= 0 & run <= 5
local n_right = r(N)
bitesti `=`n_left'+`n_right'' `n_right' 0.5

* RDD scatter + local linear fit (h = 10)
twoway (scatter y_rdd egfr if abs(run) <= 15, mcolor("150 150 150%35") msize(tiny)) ///
       (lfit y_rdd egfr if run >= -10 & run < 0, lcolor("0 114 178") lwidth(thick)) ///
       (lfit y_rdd egfr if run >= 0 & run <= 10, lcolor("213 94 0") lwidth(thick)), ///
       xline(30, lcolor(black) lpattern(dash)) ///
       graphregion(color(white)) plotregion(color(white)) ///
       title("Sharp RDD at eGFR = 30 Cutoff (Local Linear h = 10)") ///
       xtitle("Baseline eGFR (mL/min/1.73m^2)") ytitle("12-Month Systolic BP (mmHg)") ///
       legend(order(2 "Below Cutoff (Control)" 3 "At/Above Cutoff (SGLT2i)"))
graph export "outputs/stata_figs/mod35_rdd_cutoff.svg", replace
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "35-iv-mr-quasi-experiments","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
