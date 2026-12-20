* ==============================================================================
* Module 48: Diagnostic Accuracy Studies — Bias, Kinetics & Analytical Validation
* Standalone Stata 17/18 Verification Script
* Uses: probit, margins, nlcom, mcci, diagt-equivalent formulas, and Mata IPW
* Run from modules/48-diagnostic-accuracy-bias-kinetics/:
*   stata-mp -b do code/mod48.do
* ==============================================================================
version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Single-Gate vs. Two-Gate Spectrum Cohort + Paired Comparative Accuracy
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod48_diag_bias.csv", clear

display "=== 1A. Single-Gate Consecutive Cohort (n = 1000) ==="
tabulate index_a true_disease, col
quietly count if true_disease == 1 & index_a == 1
local sg_tp = r(N)
quietly count if true_disease == 1 & index_a == 0
local sg_fn = r(N)
quietly count if true_disease == 0 & index_a == 1
local sg_fp = r(N)
quietly count if true_disease == 0 & index_a == 0
local sg_tn = r(N)
local sg_se = `sg_tp' / (`sg_tp' + `sg_fn')
local sg_sp = `sg_tn' / (`sg_tn' + `sg_fp')
display "Single-Gate Se = " %6.4f `sg_se' "  Sp = " %6.4f `sg_sp' ///
        "  LR+ = " %6.3f (`sg_se' / (1 - `sg_sp')) ///
        "  LR- = " %6.4f ((1 - `sg_se') / `sg_sp')

display "=== 1B. Artificial Two-Gate Subset (Severe Cases + Healthy Controls) ==="
tabulate index_a true_disease if in_two_gate == 1, col
quietly count if in_two_gate == 1 & true_disease == 1 & index_a == 1
local tg_tp = r(N)
quietly count if in_two_gate == 1 & true_disease == 1 & index_a == 0
local tg_fn = r(N)
quietly count if in_two_gate == 1 & true_disease == 0 & index_a == 1
local tg_fp = r(N)
quietly count if in_two_gate == 1 & true_disease == 0 & index_a == 0
local tg_tn = r(N)
local tg_se = `tg_tp' / (`tg_tp' + `tg_fn')
local tg_sp = `tg_tn' / (`tg_tn' + `tg_fp')
display "Two-Gate    Se = " %6.4f `tg_se' "  Sp = " %6.4f `tg_sp' ///
        "  LR+ = " %6.3f (`tg_se' / (1 - `tg_sp')) ///
        "  LR- = " %6.4f ((1 - `tg_se') / `tg_sp')

display "=== 1C. Paired Comparative Accuracy (Index A vs Index B): mcci & rTPF/rFPF ==="
quietly count if true_disease == 1 & index_a == 1 & index_b == 1
local a1 = r(N)
quietly count if true_disease == 1 & index_a == 1 & index_b == 0
local b1 = r(N)
quietly count if true_disease == 1 & index_a == 0 & index_b == 1
local c1 = r(N)
quietly count if true_disease == 1 & index_a == 0 & index_b == 0
local d1 = r(N)
mcci `a1' `b1' `c1' `d1'
local rtpf = (`a1' + `b1') / (`a1' + `c1')
local se_lrtpf = sqrt((`b1' + `c1') / ((`a1' + `b1') * (`a1' + `c1')))
display "rTPF = " %6.4f `rtpf' "  95% CI [" %6.4f exp(ln(`rtpf') - 1.959964*`se_lrtpf') ", " ///
        %6.4f exp(ln(`rtpf') + 1.959964*`se_lrtpf') "]"

quietly count if true_disease == 0 & index_a == 1 & index_b == 1
local a0 = r(N)
quietly count if true_disease == 0 & index_a == 1 & index_b == 0
local b0 = r(N)
quietly count if true_disease == 0 & index_a == 0 & index_b == 1
local c0 = r(N)
quietly count if true_disease == 0 & index_a == 0 & index_b == 0
local d0 = r(N)
mcci `a0' `b0' `c0' `d0'
local rfpf = (`a0' + `b0') / (`a0' + `c0')
local se_lrfpf = sqrt((`b0' + `c0') / ((`a0' + `b0') * (`a0' + `c0')))
display "rFPF = " %6.4f `rfpf' "  95% CI [" %6.4f exp(ln(`rfpf') - 1.959964*`se_lrfpf') ", " ///
        %6.4f exp(ln(`rfpf') + 1.959964*`se_lrfpf') "]"

* ------------------------------------------------------------------------------
* 2. Partial & Differential Verification Cohort (n = 800) + Mata Begg-Greenes IPW
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod48_verification_bias.csv", clear
destring ref_pcr_culture, replace force

display "=== 2. Partial Verification Bias & Mata Begg-Greenes IPW ==="
tabulate index_pos verified, row
mata:
    idx = st_data(., "index_pos")
    ver = st_data(., "verified")
    ref = st_data(., "ref_pcr_culture")
    N   = rows(idx)
    p_t = mean(idx)

    m1  = sum((ver :== 1) :& (idx :== 1) :& (ref :== 1))
    n1  = sum((ver :== 1) :& (idx :== 1) :& (ref :== 0))
    m0  = sum((ver :== 1) :& (idx :== 0) :& (ref :== 1))
    n0  = sum((ver :== 1) :& (idx :== 0) :& (ref :== 0))

    naive_se = m1 / (m1 + m0)
    naive_sp = n0 / (n0 + n1)

    phi1    = m1 / (m1 + n1)
    phi0    = m0 / (m0 + n0)
    bg_prev = p_t * phi1 + (1 - p_t) * phi0
    bg_se   = (p_t * phi1) / bg_prev
    bg_sp   = ((1 - p_t) * (1 - phi0)) / (1 - bg_prev)

    bg_se_se = bg_se * (1 - bg_se) * sqrt((1 - phi1)/m1 + (1 - phi0)/m0 + 1/(N*p_t*(1 - p_t)))
    bg_sp_se = bg_sp * (1 - bg_sp) * sqrt(phi1/n1 + phi0/n0 + 1/(N*p_t*(1 - p_t)))

    printf("Naive Complete-Case : Se = %6.4f  Sp = %6.4f\n", naive_se, naive_sp)
    printf("Begg-Greenes IPW    : Se = %6.4f (SE %6.4f)  Sp = %6.4f (SE %6.4f)\n", bg_se, bg_se_se, bg_sp, bg_sp_se)
end

display "=== 2B. Differential Verification (Blended PCR + Clinical Follow-Up) ==="
tabulate index_pos ref_diff_composite, col

* ------------------------------------------------------------------------------
* 3. Indeterminate / "Trace" / Invalid Results Cohort (n = 600)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod48_indeterminate_trace.csv", clear
display "=== 3. 3x2 Intention-to-Diagnose Table (Indeterminate / Trace Handling) ==="
tabulate index_cat true_disease, col

* ------------------------------------------------------------------------------
* 4. Analytical Probit LoD Dilution Series (Saline vs Clinical Matrix)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod48_lod_probit.csv", clear

display "=== 4A. Probit LoD — Saline / Buffer Matrix ==="
probit detected log10_conc if matrix == "saline_buffer"
margins, at(log10_conc = (1.0 1.4 1.8 2.2 2.6 3.0 3.4 3.8))
nlcom (log10_c50: -_b[_cons]/_b[log10_conc]) ///
      (log10_c95: (invnormal(0.95) - _b[_cons])/_b[log10_conc]) ///
      (c95: 10^((invnormal(0.95) - _b[_cons])/_b[log10_conc]))

display "=== 4B. Probit LoD — Disease-Negative Clinical Matrix ==="
probit detected log10_conc if matrix == "clinical_matrix"
margins, at(log10_conc = (1.0 1.4 1.8 2.2 2.6 3.0 3.4 3.8))
nlcom (log10_c50: -_b[_cons]/_b[log10_conc]) ///
      (log10_c95: (invnormal(0.95) - _b[_cons])/_b[log10_conc]) ///
      (c95: 10^((invnormal(0.95) - _b[_cons])/_b[log10_conc]))
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "48-diagnostic-accuracy-bias-kinetics","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
