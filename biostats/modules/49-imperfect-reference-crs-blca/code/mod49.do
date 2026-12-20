* ==============================================================================
* Module 49: Imperfect Reference Standards, Composite Reference Standards (CRS)
* & Bayesian Latent Class Analysis (BLCA)
* Standalone Stata 17/18 Verification Script
* ==============================================================================
version 17.0
clear all
set more off
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "49-imperfect-reference-crs-blca","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


cap log close
log using "outputs/stata_log.txt", text replace

display as result "=== Module 49: Imperfect Reference, CRS & BLCA Verification ==="

* ------------------------------------------------------------------------------
* 1. Cohort 1: Imperfect Single Reference (n = 1000)
* ------------------------------------------------------------------------------
import delimited using "../../shared/dgp/mod49_imperfect_ref.csv", clear varnames(1)

display as text "--- Cohort 1: True vs. Naive Apparent Accuracy ---"
qui count if t_idx == 1 & true_d == 1
local tp_true = r(N)
qui count if true_d == 1
local d1_tot = r(N)
qui count if t_idx == 0 & true_d == 0
local tn_true = r(N)
qui count if true_d == 0
local d0_tot = r(N)

qui count if t_idx == 1 & r_legacy == 1
local tp_app = r(N)
qui count if r_legacy == 1
local r1_tot = r(N)
qui count if t_idx == 0 & r_legacy == 0
local tn_app = r(N)
qui count if r_legacy == 0
local r0_tot = r(N)

display "True Index Se  = " %6.4f (`tp_true' / `d1_tot') ///
        " | True Index Sp  = " %6.4f (`tn_true' / `d0_tot')
display "Naive Index Se = " %6.4f (`tp_app' / `r1_tot') ///
        " | Naive Index Sp = " %6.4f (`tn_app' / `r0_tot')

* ------------------------------------------------------------------------------
* 2. Cohort 2: CRS (OR / AND / Incorporating) & Ordinal Tiers (n = 800)
* ------------------------------------------------------------------------------
import delimited using "../../shared/dgp/mod49_crs_blca.csv", clear varnames(1)

gen byte crs_or        = (t1_culture == 1 | t3_histology == 1 | t4_clinical_resp == 1)
gen byte crs_and       = (t1_culture == 1 & t3_histology == 1 & t4_clinical_resp == 1)
gen byte crs_inc       = (t1_culture == 1 | t2_xpert_ultra == 1 | t3_histology == 1 | t4_clinical_resp == 1)
gen byte crs_micro     = (t1_culture == 1 | t3_histology == 1)
gen byte crs_micro_inc = (t1_culture == 1 | t2_xpert_ultra == 1 | t3_histology == 1)

display as text "--- Cohort 2: CRS Rules & Incorporation Bias ---"
foreach ref in true_d t1_culture crs_or crs_and crs_inc crs_micro crs_micro_inc {
    qui count if t2_xpert_ultra == 1 & `ref' == 1
    local tp = r(N)
    qui count if `ref' == 1
    local pos = r(N)
    qui count if t2_xpert_ultra == 0 & `ref' == 0
    local tn = r(N)
    qui count if `ref' == 0
    local neg = r(N)
    display "T2 vs `ref': Se_app = " %6.4f (`tp'/`pos') " | Sp_app = " %6.4f (`tn'/`neg')
}

display as text "--- Cohort 2: Ordinal Xpert Ultra Tier PPV ---"
tabulate t2_tier, summarize(true_d)

* ------------------------------------------------------------------------------
* 3. Cohort 3: Discrepant-Resolution Trap (n = 1000)
* ------------------------------------------------------------------------------
import delimited using "../../shared/dgp/mod49_discrepant.csv", clear varnames(1)
gen byte d_resolved = cond(t_idx == r_ref, r_ref, t_tie)

display as text "--- Cohort 3: Discrepant Resolution Upward Bias ---"
foreach ref in true_d r_ref d_resolved {
    qui count if t_idx == 1 & `ref' == 1
    local tp = r(N)
    qui count if `ref' == 1
    local pos = r(N)
    qui count if t_idx == 0 & `ref' == 0
    local tn = r(N)
    qui count if `ref' == 0
    local neg = r(N)
    display "T_idx vs `ref': Se = " %6.4f (`tp'/`pos') " | Sp = " %6.4f (`tn'/`neg')
}

* ------------------------------------------------------------------------------
* 4. Cohort 4: Mata Hui-Walter (2x2) & Conditional-Dependence BLCA (3x3)
* ------------------------------------------------------------------------------
import delimited using "../../shared/dgp/mod49_blca_dep.csv", clear varnames(1)

mata:
void run_mod49_blca() {
    real colvector site, y1, y2, y3
    site = st_data(., "site")
    y1   = st_data(., "t1_culture")
    y2   = st_data(., "t2_xpert")
    y3   = st_data(., "t3_histology")

    // Aggregate 24 cell counts: s in 1..3, y1, y2, y3 in 0..1
    real matrix G
    G = J(24, 6, 0) // s, y1, y2, y3, qi, n
    real scalar row, s, a, b, c
    row = 0
    for (s = 1; s <= 3; s++) {
        for (a = 0; a <= 1; a++) {
            for (b = 0; b <= 1; b++) {
                for (c = 0; c <= 1; c++) {
                    row++
                    G[row, 1] = s
                    G[row, 2] = a
                    G[row, 3] = b
                    G[row, 4] = c
                    G[row, 5] = (a==1 & b==1 ? 1 : (a==1 & b==0 ? 2 : (a==0 & b==1 ? 3 : 4)))
                    G[row, 6] = sum((site :== s) :& (y1 :== a) :& (y2 :== b) :& (y3 :== c))
                }
            }
        }
    }

    // --- 4A. Conditional-Independence 3-test / 3-pop EM ---
    real rowvector p, se, sp
    p  = (0.20, 0.35, 0.55)
    se = (0.65, 0.80, 0.70)
    sp = (0.95, 0.92, 0.90)
    real scalar iter, prev_ll, ll, d1, d0
    real colvector l1, l0, tot, w
    prev_ll = -1e18
    for (iter = 1; iter <= 5000; iter++) {
        l1 = p[G[,1]]' :* (G[,2]:*se[1] + (1:-G[,2]):*(1-se[1])) ///
                       :* (G[,3]:*se[2] + (1:-G[,3]):*(1-se[2])) ///
                       :* (G[,4]:*se[3] + (1:-G[,4]):*(1-se[3]))
        l0 = (1 :- p[G[,1]]') :* (G[,2]:*(1-sp[1]) + (1:-G[,2]):*sp[1]) ///
                              :* (G[,3]:*(1-sp[2]) + (1:-G[,3]):*sp[2]) ///
                              :* (G[,4]:*(1-sp[3]) + (1:-G[,4]):*sp[3])
        tot = l1 + l0
        w   = l1 :/ tot
        ll  = sum(G[,6] :* ln(tot))
        if (abs(ll - prev_ll) < 1e-12) break
        prev_ll = ll
        for (s = 1; s <= 3; s++) {
            p[s] = sum((G[,1]:==s) :* G[,6] :* w) / sum((G[,1]:==s) :* G[,6])
        }
        d1 = sum(G[,6] :* w)
        d0 = sum(G[,6] :* (1 :- w))
        se[1] = sum((G[,2]:==1) :* G[,6] :* w) / d1
        se[2] = sum((G[,3]:==1) :* G[,6] :* w) / d1
        se[3] = sum((G[,4]:==1) :* G[,6] :* w) / d1
        sp[1] = sum((G[,2]:==0) :* G[,6] :* (1 :- w)) / d0
        sp[2] = sum((G[,3]:==0) :* G[,6] :* (1 :- w)) / d0
        sp[3] = sum((G[,4]:==0) :* G[,6] :* (1 :- w)) / d0
    }
    real scalar ll_indep
    ll_indep = ll
    printf("Indep BLCA: Se1=%6.4f Se2=%6.4f Se3=%6.4f | Sp1=%6.4f Sp2=%6.4f Sp3=%6.4f | LL=%9.4f\n", ///
           se[1], se[2], se[3], sp[1], sp[2], sp[3], ll_indep)

    // --- 4B. Conditional-Dependence 3-test / 3-pop EM (Fréchet-bounded q) ---
    real rowvector q
    real scalar se3, qi
    p   = (0.20, 0.35, 0.55)
    q   = (0.55, 0.10, 0.25, 0.10)
    se3 = 0.70
    sp  = (0.95, 0.92, 0.90)
    prev_ll = -1e18
    for (iter = 1; iter <= 5000; iter++) {
        l1 = p[G[,1]]' :* q[G[,5]]' :* (G[,4]:*se3 + (1:-G[,4]):*(1-se3))
        l0 = (1 :- p[G[,1]]') :* (G[,2]:*(1-sp[1]) + (1:-G[,2]):*sp[1]) ///
                              :* (G[,3]:*(1-sp[2]) + (1:-G[,3]):*sp[2]) ///
                              :* (G[,4]:*(1-sp[3]) + (1:-G[,4]):*sp[3])
        tot = l1 + l0
        w   = l1 :/ tot
        ll  = sum(G[,6] :* ln(tot))
        if (abs(ll - prev_ll) < 1e-12) break
        prev_ll = ll
        for (s = 1; s <= 3; s++) {
            p[s] = sum((G[,1]:==s) :* G[,6] :* w) / sum((G[,1]:==s) :* G[,6])
        }
        d1 = sum(G[,6] :* w)
        d0 = sum(G[,6] :* (1 :- w))
        for (qi = 1; qi <= 4; qi++) {
            q[qi] = sum((G[,5]:==qi) :* G[,6] :* w) / d1
        }
        se3   = sum((G[,4]:==1) :* G[,6] :* w) / d1
        sp[1] = sum((G[,2]:==0) :* G[,6] :* (1 :- w)) / d0
        sp[2] = sum((G[,3]:==0) :* G[,6] :* (1 :- w)) / d0
        sp[3] = sum((G[,4]:==0) :* G[,6] :* (1 :- w)) / d0
    }
    real scalar se1_d, se2_d, cov12, rho12, lrt
    se1_d = q[1] + q[2]
    se2_d = q[1] + q[3]
    cov12 = q[1] - se1_d * se2_d
    rho12 = cov12 / sqrt(se1_d * (1 - se1_d) * se2_d * (1 - se2_d))
    lrt   = 2 * (ll - ll_indep)
    printf("Dep   BLCA: Se1=%6.4f Se2=%6.4f Se3=%6.4f | rho12=%6.4f | LL=%9.4f | LRT=%6.3f\n", ///
           se1_d, se2_d, se3, rho12, ll, lrt)
}
run_mod49_blca()
end

log close
