* ==============================================================================
* Module 42: Categorical, Exact, Count, Ordinal (PO) & Composite Trial Endpoints
* Standalone Stata 17/18 Verification Script
* Run from modules/42-categorical-count-po-winratio/:
*     stata-mp -b do code/mod42.do
* ==============================================================================

version 17.0
clear all
set more off

cap mkdir "outputs"
log using "outputs/stata_log.txt", text replace

* ------------------------------------------------------------------------------
* 1. Small-Sample 2x2 Comparator (Pearson, Yates, N-1, Fisher, Mid-p)
* ------------------------------------------------------------------------------
di as txt "=== 1. Small-Sample 2x2 Trial Tables ==="
* n1 = n2 = 20: a=9, b=11, c=3, d=17
tabi 9 11 \ 3 17, chi2 exact
scalar t20_pearson_p = r(p)
scalar t20_fisher_p  = r(p_exact)
scalar t20_nm1_chi2  = (39/40) * r(chi2)
scalar t20_nm1_p     = chi2tail(1, t20_nm1_chi2)

* n1 = n2 = 35: a=14, b=21, c=6, d=29
tabi 14 21 \ 6 29, chi2 exact
scalar t35_pearson_p = r(p)
scalar t35_fisher_p  = r(p_exact)
scalar t35_nm1_chi2  = (69/70) * r(chi2)
scalar t35_nm1_p     = chi2tail(1, t35_nm1_chi2)

* ------------------------------------------------------------------------------
* 2. Paired Diagnostic Cohort (McNemar) & Stratified Hospital Cohort (CMH)
* ------------------------------------------------------------------------------
di as txt "=== 2A. Paired McNemar (n = 120) ==="
import delimited "../../shared/dgp/mod42_paired_mcnemar.csv", clear
mcc rapid_pos std_pos
scalar mcnemar_chi2    = r(chi2)
scalar mcnemar_p       = r(p)
scalar mcnemar_exact_p = r(p_exact)

di as txt "=== 2B. Stratified CMH & Breslow-Day (n = 500, 5 hospitals) ==="
import delimited "../../shared/dgp/mod42_stratified_cmh.csv", clear
cc outcome treatment, exact
scalar cmh_crude_or = r(or)

cc outcome treatment, by(hospital) bd
scalar cmh_common_or    = r(or)
scalar cmh_chi2         = r(chi2)
scalar cmh_p            = r(p)
scalar breslow_day_stat = r(chi2_bd)
scalar breslow_day_p    = r(p_bd)

* ------------------------------------------------------------------------------
* 3. Hospital CLABSI Count Models (Offset, Quasi-Poisson, Negative Binomial)
* ------------------------------------------------------------------------------
di as txt "=== 3. CLABSI Ward Count Models (n = 300) ==="
import delimited "../../shared/dgp/mod42_clabsi_counts.csv", clear

* Broken: Poisson omitting patient_days offset
poisson clabsi_count intervention icu, irr
scalar cnt_nooffset_irr = exp(_b[intervention])
scalar cnt_nooffset_se  = _se[intervention]

* Corrected: Poisson with exposure(patient_days)
poisson clabsi_count intervention icu, exposure(patient_days) irr
scalar cnt_pois_beta = _b[intervention]
scalar cnt_pois_irr  = exp(_b[intervention])
scalar cnt_pois_se   = _se[intervention]
scalar cnt_pois_ll   = e(ll)

* Quasi-Poisson via glm scale(x2)
glm clabsi_count intervention icu, family(poisson) link(log) exposure(patient_days) scale(x2)
scalar cnt_pois_pearson_phi = e(phi)
scalar cnt_qpois_se         = _se[intervention]

* Negative Binomial (NB2: Var = mu + alpha * mu^2)
nbreg clabsi_count intervention icu, exposure(patient_days) irr
scalar cnt_nb_beta      = _b[intervention]
scalar cnt_nb_irr       = exp(_b[intervention])
scalar cnt_nb_se        = _se[intervention]
scalar cnt_nb_alpha     = e(alpha)
scalar cnt_nb_ll        = e(ll)
scalar cnt_lrt_overdisp = 2 * (cnt_nb_ll - cnt_pois_ll)

* ------------------------------------------------------------------------------
* 4. Proportional Odds (ologit), Continuous orm Invariance & Crossing Trial
* ------------------------------------------------------------------------------
di as txt "=== 4A. Clean Shift Trial (N_T = 200, N_C = 200) ==="
import delimited "../../shared/dgp/mod42_cat_po_winratio.csv", clear
preserve
keep if cohort == "clean_shift"

* Note: Stata ologit models logit P(Y > j) = X*beta - cut_j (same beta sign!)
ologit y_ord arm, or
scalar po_clean_beta = _b[arm]
scalar po_clean_or   = exp(_b[arm])
scalar po_clean_se   = _se[arm]
scalar po_clean_a1   = -_b[/cut1]
scalar po_clean_a2   = -_b[/cut2]
scalar po_clean_a3   = -_b[/cut3]

ranksum y_ord, by(arm)
scalar po_clean_wmw_z2_exact = r(z)^2
restore

di as txt "=== 4B. Crossing-Effect Trade-Off Trial (N_T = 100, N_C = 100) ==="
preserve
keep if cohort == "crossing_tradeoff"
ologit y_ord arm, or
scalar cross_po_or = exp(_b[arm])
scalar cross_po_se = _se[arm]

* Mata exact pairwise Win Ratio, Win Odds, NTB & Utility-Weighted Delta U
mata:
    y = st_data(., "y_ord")
    a = st_data(., "arm")
    yt = select(y, a :== 1)
    yc = select(y, a :== 0)
    nt = rows(yt); nc = rows(yc); tot = nt * nc
    wins = 0; losses = 0; ties = 0
    for (i = 1; i <= nt; i++) {
        wins   = wins   + sum(yt[i] :< yc)
        losses = losses + sum(yt[i] :> yc)
        ties   = ties   + sum(yt[i] :== yc)
    }
    pw = wins / tot; pl = losses / tot; pt = ties / tot
    wr = pw / pl
    wo = (pw + 0.5 * pt) / (pl + 0.5 * pt)
    ntb = pw - pl
    st_numscalar("cross_pw", pw)
    st_numscalar("cross_pl", pl)
    st_numscalar("cross_pt", pt)
    st_numscalar("cross_wr", wr)
    st_numscalar("cross_wo", wo)
    st_numscalar("cross_ntb", ntb)

    u_std  = (10, 7, 3, 0)
    u_surv = (10, 9.5, 8.0, 0)
    du_std  = mean(u_std[yt :+ 1]')  - mean(u_std[yc :+ 1]')
    du_surv = mean(u_surv[yt :+ 1]') - mean(u_surv[yc :+ 1]')
    st_numscalar("cross_du_std", du_std)
    st_numscalar("cross_du_surv", du_surv)
end
restore

* ------------------------------------------------------------------------------
* 5. 3-Tier Heart Failure Composite (Death -> HF Hosp -> KCCQ >= 5 pt MCID)
* ------------------------------------------------------------------------------
di as txt "=== 5. 3-Tier Heart Failure Composite (N_T = 250, N_C = 250) ==="
import delimited "../../shared/dgp/mod42_hf_composite.csv", clear
mata:
    arm = st_data(., "arm")
    d   = st_data(., "death")
    dd  = st_data(., "death_day")
    h   = st_data(., "hf_hosp")
    hd  = st_data(., "hosp_day")
    k   = st_data(., "kccq_change")

    idx_t = selectindex(arm :== 1)
    idx_c = selectindex(arm :== 0)
    nt = rows(idx_t); nc = rows(idx_c); tot = nt * nc
    t1w = 0; t1l = 0; t1t = 0
    t2w = 0; t2l = 0; t3w = 0; t3l = 0

    for (i = 1; i <= nt; i++) {
        it = idx_t[i]
        for (j = 1; j <= nc; j++) {
            ic = idx_c[j]
            if (d[it] == 0 & d[ic] == 1) { t1w++; continue }
            if (d[it] == 1 & d[ic] == 0) { t1l++; continue }
            if (d[it] == 1 & d[ic] == 1) {
                if (dd[it] > dd[ic]) t1w++
                else if (dd[it] < dd[ic]) t1l++
                else t1t++
                continue
            }
            t1t++
            if (h[it] == 0 & h[ic] == 1) { t2w++; continue }
            if (h[it] == 1 & h[ic] == 0) { t2l++; continue }
            if (h[it] == 1 & h[ic] == 1) {
                if (hd[it] > hd[ic]) t2w++
                else if (hd[it] < hd[ic]) t2l++
                continue
            }
            if ((k[it] - k[ic]) >= 5.0) t3w++
            else if ((k[it] - k[ic]) <= -5.0) t3l++
        }
    }
    tw = t1w + t2w + t3w; tl = t1l + t2l + t3l; tt = tot - tw - tl
    pw = tw / tot; pl = tl / tot; pt = tt / tot
    st_numscalar("hf_t1_tie_pct", t1t / tot)
    st_numscalar("hf_wr", pw / pl)
    st_numscalar("hf_wo", (pw + 0.5 * pt) / (pl + 0.5 * pt))
    st_numscalar("hf_ntb", pw - pl)
    st_numscalar("hf_t3_share_of_wins", t3w / tw)
end

* Export parity JSON
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "t20_pearson_p": "'       %12.8f (t20_pearson_p)       "," _n
file write fh `"  "t20_fisher_p": "'        %12.8f (t20_fisher_p)        "," _n
file write fh `"  "t20_nm1_p": "'           %12.8f (t20_nm1_p)           "," _n
file write fh `"  "t35_pearson_p": "'       %12.8f (t35_pearson_p)       "," _n
file write fh `"  "t35_fisher_p": "'        %12.8f (t35_fisher_p)        "," _n
file write fh `"  "t35_nm1_p": "'           %12.8f (t35_nm1_p)           "," _n
file write fh `"  "mcnemar_chi2": "'        %12.8f (mcnemar_chi2)        "," _n
file write fh `"  "mcnemar_p": "'           %12.8f (mcnemar_p)           "," _n
file write fh `"  "mcnemar_exact_p": "'     %12.8f (mcnemar_exact_p)     "," _n
file write fh `"  "cmh_crude_or": "'        %12.8f (cmh_crude_or)        "," _n
file write fh `"  "cmh_common_or": "'       %12.8f (cmh_common_or)       "," _n
file write fh `"  "cmh_chi2": "'            %12.8f (cmh_chi2)            "," _n
file write fh `"  "cmh_p": "'               %12.8f (cmh_p)               "," _n
file write fh `"  "breslow_day_stat": "'    %12.8f (breslow_day_stat)    "," _n
file write fh `"  "breslow_day_p": "'       %12.8f (breslow_day_p)       "," _n
file write fh `"  "cnt_nooffset_irr": "'    %12.8f (cnt_nooffset_irr)    "," _n
file write fh `"  "cnt_pois_irr": "'        %12.8f (cnt_pois_irr)        "," _n
file write fh `"  "cnt_pois_se": "'         %12.8f (cnt_pois_se)         "," _n
file write fh `"  "cnt_pois_pearson_phi": "' %12.8f (cnt_pois_pearson_phi) "," _n
file write fh `"  "cnt_qpois_se": "'        %12.8f (cnt_qpois_se)        "," _n
file write fh `"  "cnt_nb_irr": "'          %12.8f (cnt_nb_irr)          "," _n
file write fh `"  "cnt_nb_se": "'           %12.8f (cnt_nb_se)           "," _n
file write fh `"  "cnt_nb_alpha": "'        %12.8f (cnt_nb_alpha)        "," _n
file write fh `"  "cnt_lrt_overdisp": "'    %12.8f (cnt_lrt_overdisp)    "," _n
file write fh `"  "po_clean_or": "'         %12.8f (po_clean_or)         "," _n
file write fh `"  "po_clean_se": "'         %12.8f (po_clean_se)         "," _n
file write fh `"  "cross_po_or": "'         %12.8f (cross_po_or)         "," _n
file write fh `"  "cross_wr": "'            %12.8f (cross_wr)            "," _n
file write fh `"  "cross_wo": "'            %12.8f (cross_wo)            "," _n
file write fh `"  "cross_ntb": "'           %12.8f (cross_ntb)           "," _n
file write fh `"  "cross_du_std": "'        %12.8f (cross_du_std)        "," _n
file write fh `"  "cross_du_surv": "'       %12.8f (cross_du_surv)       "," _n
file write fh `"  "hf_t1_tie_pct": "'       %12.8f (hf_t1_tie_pct)       "," _n
file write fh `"  "hf_wr": "'               %12.8f (hf_wr)               "," _n
file write fh `"  "hf_wo": "'               %12.8f (hf_wo)               "," _n
file write fh `"  "hf_ntb": "'              %12.8f (hf_ntb)              "," _n
file write fh `"  "hf_t3_share_of_wins": "' %12.8f (hf_t3_share_of_wins) _n
file write fh "}" _n
file close fh

log close
