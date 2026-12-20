* ==============================================================================
* Module 31: Supervised ML Models — 3D Geometry, When/Where/Why & Black-Box XAI
* Standalone Stata 17/18 + Mata Verification Script
* Reads frozen DGP CSVs:
*   ../../shared/dgp/mod31_supervised_ml.csv
*   ../../shared/dgp/mod31_curse_dim.csv
* Run from modules/31-supervised-ml-3d-geometry/:
*   stata-mp -b do code/mod31.do
* ==============================================================================

version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

display "======================================================================"
display "Module 31: Stata / Mata Verification — 3D ML Geometry & XAI"
display "======================================================================"

* ------------------------------------------------------------------------------
* PART 1: Concentric Rings — Linear Failure, Newton GBDT & 3D Lifted SVM (Mata)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod31_supervised_ml.csv", clear varnames(1)
keep if cohort == "concentric"

display _n "--- 1A. Linear Logistic Regression Baseline on Concentric Rings ---"
logit y_ring lactate_z crp_z if split == "train", nolog
predict double p_lr, pr
gen byte yhat_lr = (p_lr >= 0.5)
quietly summarize yhat_lr if split == "test"
gen byte corr_lr = (yhat_lr == y_ring)
quietly summarize corr_lr if split == "test"
scalar con_logreg_test_acc = r(mean)
display "Concentric Linear LogReg Test Acc = " %8.6f con_logreg_test_acc

display _n "--- 1B. Mata: Newton GBDT Round-1 Split Gain, 3D Lifted SVM & RBF SVM ---"
mata:
    // Extract train and test matrices
    tr_idx = selectindex(st_sdata(., "split") :== "train")
    te_idx = selectindex(st_sdata(., "split") :== "test")
    X_all  = st_data(., ("lactate_z", "crp_z"))
    y_all  = st_data(., "y_ring")

    X_tr = X_all[tr_idx, .]; y_tr = y_all[tr_idx]
    X_te = X_all[te_idx, .]; y_te = y_all[te_idx]
    n_tr = rows(X_tr); n_te = rows(X_te)

    // Exact Newton GBDT Round-1 Root Split Gain & Leaf Weights (lambda=1, gamma=0.05)
    p0 = mean(y_tr)
    g  = J(n_tr, 1, p0) :- y_tr
    h  = J(n_tr, 1, p0 * (1 - p0))
    G_tot = sum(g); H_tot = sum(h)
    lam = 1.0; gam = 0.05
    parent_score = (G_tot^2) / (H_tot + lam)
    grid = -2.8 :+ 0.2 :* (0::28)

    best_gain = 0; best_wL = 0; best_wR = 0
    for (f = 1; f <= 2; f++) {
        for (k = 1; k <= rows(grid); k++) {
            thr = grid[k]
            is_l = (X_tr[., f] :<= thr)
            nl = sum(is_l)
            if (nl < 3 | (n_tr - nl) < 3) continue
            HL = sum(select(h, is_l)); HR = H_tot - HL
            if (HL < 1.0 | HR < 1.0) continue
            GL = sum(select(g, is_l)); GR = G_tot - GL
            gain = 0.5 * ((GL^2)/(HL + lam) + (GR^2)/(HR + lam) - parent_score) - gam
            if (gain > best_gain + 1e-12) {
                best_gain = gain
                best_wL   = -GL / (HL + lam)
                best_wR   = -GR / (HR + lam)
            }
        }
    }
    printf("GBDT m=1 Root Gain = %10.6f | w_L* = %10.6f | w_R* = %10.6f\n", best_gain, best_wL, best_wR)
    st_numscalar("con_gbdt_m1_root_gain", best_gain)
    st_numscalar("con_gbdt_m1_w_left",    best_wL)
    st_numscalar("con_gbdt_m1_w_right",   best_wR)

    // Helper: Bias-Augmented Dual Coordinate Ascent SVM (C=2.0, 80 sweeps)
    real colvector solve_svm_dual(real matrix K, real colvector ypm, real scalar C, real scalar sweeps) {
        real scalar n, sw, i, old_a, new_a, delta
        real matrix Q
        real colvector alpha, Qa
        n = rows(ypm)
        Q = (ypm * ypm') :* (K :+ 1.0)
        alpha = J(n, 1, 0)
        Qa    = J(n, 1, 0)
        for (sw = 1; sw <= sweeps; sw++) {
            for (i = 1; i <= n; i++) {
                old_a = alpha[i]
                new_a = old_a + (1.0 - Qa[i]) / Q[i, i]
                if (new_a < 0) new_a = 0
                else if (new_a > C) new_a = C
                delta = new_a - old_a
                if (delta != 0) {
                    alpha[i] = new_a
                    Qa = Qa :+ delta :* Q[., i]
                }
            }
        }
        return(alpha)
    }

    y_pm1 = (y_tr :== 1) :* 2 :- 1

    // Explicit 3D Lifted Linear SVM: phi(x1, x2) = (x1, x2, x1^2 + x2^2)
    phi_tr = (X_tr, rowsum(X_tr :^ 2))
    phi_te = (X_te, rowsum(X_te :^ 2))
    K_3d   = phi_tr * phi_tr'
    a_3d   = solve_svm_dual(K_3d, y_pm1, 2.0, 80)
    w_3d   = phi_tr' * (a_3d :* y_pm1)
    b_3d   = sum(a_3d :* y_pm1)
    margin_3d = 2.0 / sqrt(sum(w_3d :^ 2))
    sc_3d_te  = phi_te * w_3d :+ b_3d
    acc_3d    = mean((sc_3d_te :>= 0) :== (y_te :== 1))
    printf("Lifted 3D SVM: w = [%7.4f, %7.4f, %7.4f], b = %7.4f, margin = %7.4f, SV = %g, Test Acc = %8.6f\n",
           w_3d[1], w_3d[2], w_3d[3], b_3d, margin_3d, sum(a_3d :> 1e-6), acc_3d)
    st_numscalar("con_svm_lift3d_w3",       w_3d[3])
    st_numscalar("con_svm_lift3d_b",        b_3d)
    st_numscalar("con_svm_lift3d_margin",   margin_3d)
    st_numscalar("con_svm_lift3d_test_acc", acc_3d)

    // RBF Kernel Dual SVM (gamma = 0.5)
    K_rbf = J(n_tr, n_tr, 0)
    for (i = 1; i <= n_tr; i++) {
        diff = X_tr :- J(n_tr, 1, X_tr[i, .])
        K_rbf[i, .] = exp(-0.5 :* rowsum(diff :^ 2))'
    }
    a_rbf = solve_svm_dual(K_rbf, y_pm1, 2.0, 80)
    b_rbf = sum(a_rbf :* y_pm1)
    K_rbf_te = J(n_te, n_tr, 0)
    for (i = 1; i <= n_te; i++) {
        diff = X_tr :- J(n_tr, 1, X_te[i, .])
        K_rbf_te[i, .] = exp(-0.5 :* rowsum(diff :^ 2))'
    }
    sc_rbf_te = K_rbf_te * (a_rbf :* y_pm1) :+ b_rbf
    acc_rbf   = mean((sc_rbf_te :>= 0) :== (y_te :== 1))
    printf("RBF Kernel SVM: SV = %g, Test Acc = %8.6f\n", sum(a_rbf :> 1e-6), acc_rbf)
    st_numscalar("con_svm_rbf_test_acc", acc_rbf)
end

* ------------------------------------------------------------------------------
* PART 2: High-Dimensional Curse of Dimensionality (p = 2, 10, 50, 200)
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod31_curse_dim.csv", clear varnames(1)
display _n "--- 2. Curse of Dimensionality: Distance Concentration (d_max - d_min)/d_min ---"

mata:
    Z = st_data(., "z1..z200")
    n = rows(Z)
    dims = (2, 10, 50, 200)
    for (k = 1; k <= cols(dims); k++) {
        p = dims[k]
        Sub = Z[., 1..p]
        contrasts = J(n, 1, 0)
        for (i = 1; i <= n; i++) {
            diff = Sub :- J(n, 1, Sub[i, .])
            d = sqrt(rowsum(diff :^ 2))
            d[i] = .
            dmin = min(d)
            dmax = max(d)
            contrasts[i] = (dmax - dmin) / dmin
        }
        c_mean = mean(contrasts)
        printf("p = %3.0f | Mean Relative Contrast (d_max - d_min)/d_min = %10.6f\n", p, c_mean)
        st_numscalar(sprintf("hd_p%g_contrast", p), c_mean)
    }
end

* ------------------------------------------------------------------------------
* PART 3: Correlated Cohort — PDP vs. ALE & Exact 16-Coalition Shapley Values
* ------------------------------------------------------------------------------
import delimited "../../shared/dgp/mod31_supervised_ml.csv", clear varnames(1)
keep if cohort == "correlated"

correlate creatinine egfr
scalar cor_emp_corr_cr_egfr = r(rho)
display _n "--- 3. Correlated Cohort: corr(Cr, eGFR) = " %8.6f cor_emp_corr_cr_egfr " ---"

mata:
    tr_idx = selectindex(st_sdata(., "split") :== "train")
    te_idx = selectindex(st_sdata(., "split") :== "test")
    Raw = st_data(., ("creatinine", "egfr", "age", "sbp", "hba1c", "bmi"))
    y_all = st_data(., "y_risk")

    Raw_tr = Raw[tr_idx, .]; y_tr = y_all[tr_idx]
    Raw_te = Raw[te_idx, .]; y_te = y_all[te_idx]

    // Standardize using training mean and sample SD
    mu = mean(Raw_tr)
    sd = sqrt(diagonal(variance(Raw_tr)))'
    Z_tr = (Raw_tr :- mu) :/ sd
    Z_te = (Raw_te :- mu) :/ sd

    // 4-Feature Polynomial-Interaction Ridge Surrogate (lambda = 1.0)
    real matrix poly4_design(real matrix M) {
        real colvector c, e, a, s
        c = M[.,1]; e = M[.,2]; a = M[.,3]; s = M[.,4]
        return((J(rows(M), 1, 1), c, e, a, s,
                c:^2, e:^2, a:^2, s:^2,
                c:*e, c:*a, c:*s, e:*a, e:*s, a:*s))
    }

    X4_tr = Z_tr[., 1..4]; X4_te = Z_te[., 1..4]
    Phi_tr = poly4_design(X4_tr)
    P_mat  = I(15); P_mat[1,1] = 0
    b_poly = lusolve(Phi_tr' * Phi_tr + 1.0 :* P_mat, Phi_tr' * y_tr)
    printf("Poly4 interaction coef (Cr x eGFR) = %10.6f\n", b_poly[10])

    // Quantile edges (type-7 linear interpolation, K = 8 intervals)
    cr_sorted = sort(X4_tr[., 1], 1)
    ntr = rows(X4_tr)
    edges = J(9, 1, 0)
    for (k = 0; k <= 8; k++) {
        pos  = (k / 8.0) * (ntr - 1)
        lo   = floor(pos) + 1
        hi   = min((ntr, lo + 1))
        frac = pos - floor(pos)
        edges[k + 1] = cr_sorted[lo] + frac * (cr_sorted[hi] - cr_sorted[lo])
    }

    // 1D PDP & 1D ALE for Creatinine
    pdp_raw = J(9, 1, 0)
    for (k = 1; k <= 9; k++) {
        Xm = X4_tr; Xm[., 1] = J(ntr, 1, edges[k])
        pdp_raw[k] = mean(poly4_design(Xm) * b_poly)
    }
    ale_unc = J(9, 1, 0)
    cnt = J(8, 1, 0)
    for (k = 1; k <= 8; k++) {
        lo = edges[k]; hi = edges[k + 1]
        inb = (k == 1 ? (X4_tr[.,1] :>= lo :& X4_tr[.,1] :<= hi) : (X4_tr[.,1] :> lo :& X4_tr[.,1] :<= hi))
        idx_b = selectindex(inb)
        cnt[k] = rows(idx_b)
        Xhi = X4_tr[idx_b, .]; Xhi[., 1] = J(rows(idx_b), 1, hi)
        Xlo = X4_tr[idx_b, .]; Xlo[., 1] = J(rows(idx_b), 1, lo)
        ale_unc[k + 1] = ale_unc[k] + mean(poly4_design(Xhi) * b_poly - poly4_design(Xlo) * b_poly)
    }
    ale_m = sum(cnt :* 0.5 :* (ale_unc[1..8] + ale_unc[2..9])) / sum(cnt)
    pdp_m = sum(cnt :* 0.5 :* (pdp_raw[1..8] + pdp_raw[2..9])) / sum(cnt)
    pdp_c = pdp_raw :- pdp_m
    ale_c = ale_unc :- ale_m
    printf("PDP Creatinine (low -> high): %8.4f -> %8.4f\n", pdp_c[1], pdp_c[9])
    printf("ALE Creatinine (low -> high): %8.4f -> %8.4f | Max |PDP - ALE| = %8.4f\n",
           ale_c[1], ale_c[9], max(abs(pdp_c :- ale_c)))

    // Exact 2^4 = 16 Coalition Shapley Values for Highest-Creatinine Test Patient (Patient A)
    idx_pa = 1
    for (i = 2; i <= rows(X4_te); i++) {
        if (X4_te[i, 1] > X4_te[idx_pa, 1]) idx_pa = i
    }
    x_star = X4_te[idx_pa, .]
    v_cache = J(16, 1, 0)
    for (mask = 0; mask <= 15; mask++) {
        Xmix = X4_tr
        for (j = 0; j <= 3; j++) {
            if (mod(floor(mask / (2^j)), 2) == 1) {
                Xmix[., j + 1] = J(ntr, 1, x_star[j + 1])
            }
        }
        v_cache[mask + 1] = mean(poly4_design(Xmix) * b_poly)
    }
    fact = (1, 1, 2, 6, 24)
    phi  = J(4, 1, 0)
    for (j = 0; j <= 3; j++) {
        bit = 2^j
        for (mask = 0; mask <= 15; mask++) {
            if (mod(floor(mask / bit), 2) == 1) continue
            kbits = mod(mask,2) + mod(floor(mask/2),2) + mod(floor(mask/4),2) + mod(floor(mask/8),2)
            w = (fact[kbits + 1] * fact[4 - kbits]) / 24.0
            phi[j + 1] = phi[j + 1] + w * (v_cache[mask + bit + 1] - v_cache[mask + 1])
        }
    }
    base_v = v_cache[1]; pred_v = v_cache[16]
    eff_err = abs(sum(phi) - (pred_v - base_v))
    printf("Exact Shapley (Patient A): E[f(X)]=%8.4f -> f(x)=%8.4f | sum(phi)=%8.4f | eff_err=%e\n",
           base_v, pred_v, sum(phi), eff_err)
    printf("  phi_Cr=%8.4f | phi_eGFR=%8.4f | phi_Age=%8.4f | phi_SBP=%8.4f\n",
           phi[1], phi[2], phi[3], phi[4])
end
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "31-supervised-ml-3d-geometry","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
display _n "Module 31 Stata/Mata verification complete."
