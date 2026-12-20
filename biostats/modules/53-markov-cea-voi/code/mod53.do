* ==============================================================================
* Module 53 Stata 17/18 Verification Script
* Markov Models, Cost-Effectiveness Analysis (CEA) & Value of Information (EVPI)
* Run from modules/53-markov-cea-voi/:  stata-mp -b do code/mod53.do
* ==============================================================================
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod53_markov_cea.csv", clear

display as result "=== Module 53: 4-State Markov Cohort CEA & PSA/EVPI (Mata) ==="

mata:
void run_markov_row(real scalar p01, real scalar p02, real scalar p03,
                    real scalar p10, real scalar p11, real scalar p12, real scalar p13,
                    real scalar p20, real scalar p21, real scalar p22, real scalar p23,
                    real scalar c_init, real scalar c_well, real scalar c_rel, real scalar c_cmp,
                    real scalar u_well, real scalar u_rel, real scalar u_cmp,
                    real scalar horizon, real scalar disc, real scalar hcc,
                    real scalar total_c, real scalar total_e)
{
    real scalar p00, t, w, df
    real matrix P
    real rowvector s, c_vec, u_vec

    p00 = max((0, 1 - p01 - p02 - p03))
    P = (p00, p01, p02, p03 \
         p10, p11, p12, p13 \
         p20, p21, p22, p23 \
         0,   0,   0,   1)
    c_vec = (c_well, c_rel, c_cmp, 0)
    u_vec = (u_well, u_rel, u_cmp, 0)

    s = (1, 0, 0, 0)
    total_c = c_init
    total_e = 0

    for (t = 0; t <= horizon; t++) {
        if (hcc == 1) {
            w = (t == 0 | t == horizon) ? 0.5 : 1.0
        }
        else {
            w = (t == 0) ? 0.0 : 1.0
        }
        df = 1 / ((1 + disc)^t)
        total_c = total_c + w * df * (s * c_vec')
        total_e = total_e + w * df * (s * u_vec')
        if (t < horizon) {
            s = s * P
        }
    }
}

void mod53_verify()
{
    real matrix X, psa_c, psa_e, nmb
    real scalar n, i, k, horizon, disc, c1, e1, c2, e2, c3, e3
    real scalar icer21, icer32, icer31, wtp, evpi, best_val
    real rowvector wtps, wins, mean_nmb
    real colvector max_nmb

    X = st_data(., ("is_base_case", "p_well_relapse_base", "p_well_comp_base", "p_well_dead",
                    "rr_relapse_reflab", "rr_comp_reflab", "rr_relapse_poc", "rr_comp_poc",
                    "p_rel_well", "p_rel_rel", "p_rel_comp", "p_rel_dead",
                    "p_comp_well", "p_comp_rel", "p_comp_comp", "p_comp_dead",
                    "c_well_emp", "c_well_reflab", "c_well_poc", "c_relapse", "c_comp",
                    "c_init_emp", "c_init_reflab", "c_init_poc",
                    "u_well", "u_relapse", "u_comp"))
    horizon = 10
    disc    = 0.03

    // Row 1 is deterministic base case (is_base_case == 1)
    run_markov_row(X[1,2], X[1,3], X[1,4],
                   X[1,9], X[1,10], X[1,11], X[1,12],
                   X[1,13], X[1,14], X[1,15], X[1,16],
                   X[1,22], X[1,17], X[1,20], X[1,21],
                   X[1,25], X[1,26], X[1,27], horizon, disc, 1, c1, e1)

    run_markov_row(X[1,2]*X[1,5], X[1,3]*X[1,6], X[1,4],
                   X[1,9], X[1,10], X[1,11], X[1,12],
                   X[1,13], X[1,14], X[1,15], X[1,16],
                   X[1,23], X[1,18], X[1,20], X[1,21],
                   X[1,25], X[1,26], X[1,27], horizon, disc, 1, c2, e2)

    run_markov_row(X[1,2]*X[1,7], X[1,3]*X[1,8], X[1,4],
                   X[1,9], X[1,10], X[1,11], X[1,12],
                   X[1,13], X[1,14], X[1,15], X[1,16],
                   X[1,24], X[1,19], X[1,20], X[1,21],
                   X[1,25], X[1,26], X[1,27], horizon, disc, 1, c3, e3)

    icer21 = (c2 - c1) / (e2 - e1)
    icer32 = (c3 - c2) / (e3 - e2)
    icer31 = (c3 - c1) / (e3 - e1)

    printf("Base Case (3%% disc, HCC=1):\n")
    printf("  Empirical : Cost = %10.2f | QALYs = %8.4f\n", c1, e1)
    printf("  Ref Lab   : Cost = %10.2f | QALYs = %8.4f | ICER vs Emp = %10.2f\n", c2, e2, icer21)
    printf("  Rapid POC : Cost = %10.2f | QALYs = %8.4f | ICER vs Ref = %10.2f | Frontier vs Emp = %10.2f\n",
           c3, e3, icer32, icer31)
    printf("  Extendedly Dominated (Ref Lab): %g\n\n", (icer21 > icer32))

    // PSA Loop (rows 2..N)
    n = rows(X) - 1
    psa_c = J(n, 3, .)
    psa_e = J(n, 3, .)
    for (i = 1; i <= n; i++) {
        k = i + 1
        run_markov_row(X[k,2], X[k,3], X[k,4],
                       X[k,9], X[k,10], X[k,11], X[k,12],
                       X[k,13], X[k,14], X[k,15], X[k,16],
                       X[k,22], X[k,17], X[k,20], X[k,21],
                       X[k,25], X[k,26], X[k,27], horizon, disc, 1, c1, e1)
        run_markov_row(X[k,2]*X[k,5], X[k,3]*X[k,6], X[k,4],
                       X[k,9], X[k,10], X[k,11], X[k,12],
                       X[k,13], X[k,14], X[k,15], X[k,16],
                       X[k,23], X[k,18], X[k,20], X[k,21],
                       X[k,25], X[k,26], X[k,27], horizon, disc, 1, c2, e2)
        run_markov_row(X[k,2]*X[k,7], X[k,3]*X[k,8], X[k,4],
                       X[k,9], X[k,10], X[k,11], X[k,12],
                       X[k,13], X[k,14], X[k,15], X[k,16],
                       X[k,24], X[k,19], X[k,20], X[k,21],
                       X[k,25], X[k,26], X[k,27], horizon, disc, 1, c3, e3)
        psa_c[i, .] = (c1, c2, c3)
        psa_e[i, .] = (e1, e2, e3)
    }

    // CEAC & EVPI across WTP thresholds
    wtps = (10000, 15000, 20000, 25000, 50000)
    printf("PSA (M = %g) CEAC & EVPI:\n", n)
    for (k = 1; k <= cols(wtps); k++) {
        wtp = wtps[k]
        nmb = wtp * psa_e - psa_c
        max_nmb = rowmax(nmb)
        mean_nmb = mean(nmb)
        evpi = mean(max_nmb) - max(mean_nmb)
        wins = (mean(nmb[.,1] :== max_nmb), mean(nmb[.,2] :== max_nmb), mean(nmb[.,3] :== max_nmb))
        printf("  WTP = $%5.0f | CEAC: Emp=%5.3f Ref=%5.3f POC=%5.3f | EVPI = $%8.2f\n",
               wtp, wins[1], wins[2], wins[3], evpi)
    }
}

mod53_verify()
end
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "53-markov-cea-voi","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
