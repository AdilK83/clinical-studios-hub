* ==============================================================================
* Module 59: Non-Inferiority, Equivalence & Bioequivalence Trials
* Standalone Stata 17/18 Verification Script
* Run from: modules/59-noninferiority-equivalence-be/
* Command:  stata-mp -b do code/mod59.do
* ==============================================================================

version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

local csvfile "../../shared/dgp/mod59_ni_equivalence_be.csv"

* ------------------------------------------------------------------------------
* 1. FDA 95-95 Fixed-Margin Derivation (f = 0.50) from Historical Meta-Analysis
* ------------------------------------------------------------------------------
import delimited "`csvfile'", clear varnames(1) stringcols(_all)
keep if record_type == "historical_meta"
destring hist_rd_cp hist_se_cp, replace

gen double ivw_w = 1 / (hist_se_cp^2)
gen double w_rd  = ivw_w * hist_rd_cp
summarize ivw_w, meanonly
scalar sum_w = r(sum)
summarize w_rd, meanonly
scalar hist_rd_cp = r(sum) / sum_w
scalar hist_se_cp = sqrt(1 / sum_w)
scalar z975       = invnormal(0.975)
scalar f_pres     = 0.50
scalar m1_fixed   = hist_rd_cp - z975 * hist_se_cp
scalar m2_fixed   = (1 - f_pres) * m1_fixed

display "=== 1. FDA 95-95 FIXED-MARGIN DERIVATION ==="
display "Historical pooled RD (P - C): " %8.6f hist_rd_cp " (SE = " %8.6f hist_se_cp ")"
display "M1 (lower 95% CI bound):      " %8.6f m1_fixed
display "M2 (50% preserved margin):    " %8.6f m2_fixed

* ------------------------------------------------------------------------------
* 2. Active-Control NI Trial (n = 600): ITT, Naive PP & Causal IPW PP
* ------------------------------------------------------------------------------
import delimited "`csvfile'", clear varnames(1) stringcols(_all)
keep if record_type == "ni_trial"
destring adherent high_risk outcome_failure, replace
gen byte trt = (assigned_arm == "T")

* 2a. Intention-to-Treat (ITT)
summarize outcome_failure if trt == 1, meanonly
scalar pt_itt = r(mean)
scalar nt_itt = r(N)
summarize outcome_failure if trt == 0, meanonly
scalar pc_itt = r(mean)
scalar nc_itt = r(N)
scalar rd_itt = pt_itt - pc_itt
scalar se_itt = sqrt(pt_itt*(1-pt_itt)/nt_itt + pc_itt*(1-pc_itt)/nc_itt)
scalar ci_hi_itt = rd_itt + z975 * se_itt
scalar z_synth_itt = (rd_itt - (1 - f_pres)*hist_rd_cp) / ///
                     sqrt(se_itt^2 + ((1 - f_pres)*hist_se_cp)^2)

display "=== 2a. ITT ANALYSIS (DILUTED BY NON-ADHERENCE) ==="
display "ITT RD = " %8.6f rd_itt " | Upper 95% CI = " %8.6f ci_hi_itt ///
        " | Pass NI (< M2): " (ci_hi_itt < m2_fixed)
display "Synthesis Z (ITT) = " %8.4f z_synth_itt " | one-sided p = " %8.6f normal(z_synth_itt)

* 2b. Naive Per-Protocol (adherent == 1 only)
summarize outcome_failure if trt == 1 & adherent == 1, meanonly
scalar pt_pp = r(mean)
scalar nt_pp = r(N)
summarize outcome_failure if trt == 0 & adherent == 1, meanonly
scalar pc_pp = r(mean)
scalar nc_pp = r(N)
scalar rd_pp = pt_pp - pc_pp
scalar se_pp = sqrt(pt_pp*(1-pt_pp)/nt_pp + pc_pp*(1-pc_pp)/nc_pp)
scalar ci_hi_pp = rd_pp + z975 * se_pp

display "=== 2b. NAIVE PER-PROTOCOL ==="
display "Naive PP RD = " %8.6f rd_pp " | Upper 95% CI = " %8.6f ci_hi_pp ///
        " | Pass NI (< M2): " (ci_hi_pp < m2_fixed)

* 2c. Causal IPW Per-Protocol (saturated adherence model + robust linear risk diff)
logit adherent i.trt##i.high_risk, nolog
predict double p_adh, pr
gen double w_ipw = 1 / p_adh if adherent == 1
regress outcome_failure i.trt [pw = w_ipw] if adherent == 1, vce(robust)
scalar rd_ipw    = _b[1.trt]
scalar se_ipw    = _se[1.trt]
scalar ci_hi_ipw = rd_ipw + z975 * se_ipw
scalar z_synth_ipw = (rd_ipw - (1 - f_pres)*hist_rd_cp) / ///
                     sqrt(se_ipw^2 + ((1 - f_pres)*hist_se_cp)^2)

display "=== 2c. CAUSAL IPW PER-PROTOCOL ==="
display "IPW PP RD = " %8.6f rd_ipw " | Upper 95% CI = " %8.6f ci_hi_ipw ///
        " | Pass NI (< M2): " (ci_hi_ipw < m2_fixed)
display "Synthesis Z (IPW) = " %8.4f z_synth_ipw " | one-sided p = " %8.6f normal(z_synth_ipw)

* ------------------------------------------------------------------------------
* 3. Biocreep Historical Decay Loop (Mata Verification)
* ------------------------------------------------------------------------------
display "=== 3. BIOCREEP DECAY CHAIN (5 SEQUENTIAL NI TRIALS) ==="
mata:
delta0 = 0.24
retain = 0.75
for (g = 0; g <= 5; g++) {
    eff = delta0 * (retain^g)
    pct = 100 * (eff / delta0)
    printf("Gen %1.0f | Effect vs Placebo = %8.6f | Retained = %6.2f%%\n", g, eff, pct)
}
end

* ------------------------------------------------------------------------------
* 4. 2x2 Crossover Bioequivalence Study (n = 36, 72 obs): pkcross & regress
* ------------------------------------------------------------------------------
import delimited "`csvfile'", clear varnames(1) stringcols(_all)
keep if record_type == "be_crossover"
destring subject_id period ln_auc ln_cmax, replace
gen byte seq_num = (sequence == "TR") + 1
gen byte trt_num = (formulation == "T") + 1

display "=== 4a. BIOEQUIVALENCE: ln(AUC) ==="
pkcross ln_auc, sequence(seq_num) period(period) treatment(trt_num) id(subject_id)
regress ln_auc i.subject_id i.period i.trt_num
scalar d_auc  = _b[2.trt_num]
scalar se_auc = _se[2.trt_num]
scalar df_be  = e(df_r)
scalar t95    = invttail(df_be, 0.05)
scalar gmr_auc = exp(d_auc)
scalar lo_auc  = exp(d_auc - t95 * se_auc)
scalar hi_auc  = exp(d_auc + t95 * se_auc)
scalar p_lo_auc = ttail(df_be, (d_auc - ln(0.80)) / se_auc)
scalar p_hi_auc = ttail(df_be, (ln(1.25) - d_auc) / se_auc)
display "AUC  GMR = " %7.4f gmr_auc " | 90% CI = [" %7.4f lo_auc ", " %7.4f hi_auc "]" ///
        " | TOST p_max = " %8.6f max(p_lo_auc, p_hi_auc)

display "=== 4b. BIOEQUIVALENCE: ln(Cmax) ==="
pkcross ln_cmax, sequence(seq_num) period(period) treatment(trt_num) id(subject_id)
regress ln_cmax i.subject_id i.period i.trt_num
scalar d_cmax  = _b[2.trt_num]
scalar se_cmax = _se[2.trt_num]
scalar gmr_cmax = exp(d_cmax)
scalar lo_cmax  = exp(d_cmax - t95 * se_cmax)
scalar hi_cmax  = exp(d_cmax + t95 * se_cmax)
scalar p_lo_cmax = ttail(df_be, (d_cmax - ln(0.80)) / se_cmax)
scalar p_hi_cmax = ttail(df_be, (ln(1.25) - d_cmax) / se_cmax)
display "Cmax GMR = " %7.4f gmr_cmax " | 90% CI = [" %7.4f lo_cmax ", " %7.4f hi_cmax "]" ///
        " | TOST p_max = " %8.6f max(p_lo_cmax, p_hi_cmax)

log close
