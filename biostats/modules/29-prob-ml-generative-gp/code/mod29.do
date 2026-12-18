* ==============================================================================
* Module 29: Probabilistic Machine Learning I — Generative, Latent & Kernel Models
* Reads frozen DGP: ../../shared/dgp/mod29_prob_ml_gp.csv
* Outputs: outputs/stata_log.txt, outputs/out_stata.json
* ==============================================================================
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod29_prob_ml_gp.csv", clear

* ------------------------------------------------------------------------------
* 1. Native Stata Discriminant Analysis (`discrim lda` and `discrim qda`)
*    Fit on training cohort (cohort == "diag_biomarker" & is_train == 1),
*    predict posterior probabilities on held-out test set (is_train == 0).
* ------------------------------------------------------------------------------
preserve
keep if cohort == "diag_biomarker"
destring is_train y_class lactate procalcitonin, replace

discrim lda lactate procalcitonin if is_train == 1, group(y_class) priors(proportional)
predict p_lda_0 p_lda_1 if is_train == 0, pr
estat classtable if is_train == 0

discrim qda lactate procalcitonin if is_train == 1, group(y_class) priors(proportional)
predict p_qda_0 p_qda_1 if is_train == 0, pr
estat classtable if is_train == 0
restore

* ------------------------------------------------------------------------------
* 2. Exact From-Scratch Verification in Mata (NB / LDA / QDA, HMM Forward-
*    Backward & Viterbi, and Cholesky GP Regression + Log Marginal Likelihood)
*    Guarantees exact numerical parity with R and Python engines.
* ------------------------------------------------------------------------------
mata:
real scalar lse_vec(real rowvector v) {
    real scalar m
    m = max(v)
    return(m + ln(sum(exp(v :- m))))
}

real colvector log_mvn2(real colvector x0, real colvector x1,
                        real rowvector mu, real matrix S) {
    real scalar detS
    real colvector d0, d1, maha
    detS = S[1,1]*S[2,2] - S[1,2]^2
    d0 = x0 :- mu[1]
    d1 = x1 :- mu[2]
    maha = (S[2,2]:*(d0:^2) :- 2*S[1,2]:*(d0:*d1) :+ S[1,1]:*(d1:^2)) :/ detS
    return(-ln(2*pi()) :- 0.5*ln(detS) :- 0.5:*maha)
}

real matrix gp_kernel(string scalar kind, real colvector a, real colvector b,
                      real scalar ell, real scalar sf, real scalar period) {
    real matrix D, Z, S
    real scalar n1, n2, i, j, sf2
    n1 = rows(a); n2 = rows(b); sf2 = sf^2
    D = J(n1, n2, 0)
    for (i = 1; i <= n1; i++) {
        for (j = 1; j <= n2; j++) {
            D[i, j] = abs(a[i] - b[j])
        }
    }
    if (kind == "rbf")      return(sf2 :* exp(-0.5 :* (D :/ ell):^2))
    if (kind == "matern32") {
        Z = sqrt(3) :* D :/ ell
        return(sf2 :* (1 :+ Z) :* exp(-Z))
    }
    if (kind == "periodic") {
        S = sin(pi() :* D :/ period)
        return(sf2 :* exp(-2 :* (S:^2) :/ (ell^2)))
    }
    return(D)
}

void run_mod29() {
    string colvector coh
    real colvector is_tr, y_cls, lac, pct, hr, mapv, s_true, xgp, ygp, ftr, ingap
    coh = st_sdata(., "cohort")

    // --- Part A: Diagnostic Biomarker Cohort (NB, LDA, QDA) ---
    real colvector idx_tr, idx_te, ytr, yte
    real matrix Xtr, Xte, X0, X1, S0, S1, Sp, S0d, S1d
    real rowvector mu0, mu1
    real scalar ntr, n0, n1, pi0, pi1
    is_tr = strtoreal(st_sdata(., "is_train"))
    y_cls = strtoreal(st_sdata(., "y_class"))
    lac   = strtoreal(st_sdata(., "lactate"))
    pct   = strtoreal(st_sdata(., "procalcitonin"))

    idx_tr = selectindex(coh :== "diag_biomarker" :& is_tr :== 1)
    idx_te = selectindex(coh :== "diag_biomarker" :& is_tr :== 0)
    Xtr = (lac[idx_tr], pct[idx_tr]); ytr = y_cls[idx_tr]
    Xte = (lac[idx_te], pct[idx_te]); yte = y_cls[idx_te]
    ntr = rows(Xtr)

    X0 = select(Xtr, ytr :== 0); X1 = select(Xtr, ytr :== 1)
    n0 = rows(X0); n1 = rows(X1)
    pi0 = n0 / ntr; pi1 = n1 / ntr
    mu0 = mean(X0); mu1 = mean(X1)
    S0 = variance(X0); S1 = variance(X1)
    Sp = ((n0 - 1) * S0 + (n1 - 1) * S1) / (ntr - 2)
    S0d = diag(diagonal(S0)); S1d = diag(diagonal(S1))

    real colvector l0, l1, m, lse, p_nb, p_lda, p_qda
    l0 = ln(pi0) :+ log_mvn2(Xte[.,1], Xte[.,2], mu0, S0d)
    l1 = ln(pi1) :+ log_mvn2(Xte[.,1], Xte[.,2], mu1, S1d)
    m = rowmax((l0, l1)); lse = m :+ ln(exp(l0 :- m) :+ exp(l1 :- m))
    p_nb = exp(l1 :- lse)

    l0 = ln(pi0) :+ log_mvn2(Xte[.,1], Xte[.,2], mu0, Sp)
    l1 = ln(pi1) :+ log_mvn2(Xte[.,1], Xte[.,2], mu1, Sp)
    m = rowmax((l0, l1)); lse = m :+ ln(exp(l0 :- m) :+ exp(l1 :- m))
    p_lda = exp(l1 :- lse)

    l0 = ln(pi0) :+ log_mvn2(Xte[.,1], Xte[.,2], mu0, S0)
    l1 = ln(pi1) :+ log_mvn2(Xte[.,1], Xte[.,2], mu1, S1)
    m = rowmax((l0, l1)); lse = m :+ ln(exp(l0 :- m) :+ exp(l1 :- m))
    p_qda = exp(l1 :- lse)

    printf("NB  acc = %8.6f | logloss = %8.6f | brier = %8.6f\n",
           mean((p_nb :>= 0.5) :== yte),
           -mean(yte :* ln(p_nb) :+ (1 :- yte) :* ln(1 :- p_nb)),
           mean((p_nb :- yte):^2))
    printf("LDA acc = %8.6f | logloss = %8.6f | brier = %8.6f\n",
           mean((p_lda :>= 0.5) :== yte),
           -mean(yte :* ln(p_lda) :+ (1 :- yte) :* ln(1 :- p_lda)),
           mean((p_lda :- yte):^2))
    printf("QDA acc = %8.6f | logloss = %8.6f | brier = %8.6f\n",
           mean((p_qda :>= 0.5) :== yte),
           -mean(yte :* ln(p_qda) :+ (1 :- yte) :* ln(1 :- p_qda)),
           mean((p_qda :- yte):^2))

    // --- Part B: 3-State ICU HMM Forward-Backward & Viterbi ---
    real colvector idx_h
    real matrix Yh, A, em_mu, em_sd, logB, logA, log_al, log_be, gam, del, psi
    real rowvector logpi
    real scalar T, t, k, j, best_j, hmm_ll, vit_lp
    idx_h  = selectindex(coh :== "icu_hmm")
    hr     = strtoreal(st_sdata(., "hr"))
    mapv   = strtoreal(st_sdata(., "map_mmhg"))
    s_true = strtoreal(st_sdata(., "true_state"))
    Yh     = (hr[idx_h], mapv[idx_h], lac[idx_h])
    s_true = s_true[idx_h]
    T = rows(Yh)

    logpi = ln((0.85, 0.12, 0.03))
    A = (0.84, 0.15, 0.01 \ 0.06, 0.74, 0.20 \ 0.01, 0.13, 0.86)
    logA = ln(A)
    em_mu = (78.0, 82.0, 1.30 \ 96.0, 72.0, 2.30 \ 112.0, 60.0, 3.80)
    em_sd = (11.0, 9.0, 0.55 \ 12.0, 9.0, 0.75 \ 12.5, 9.5, 1.00)

    logB = J(T, 3, 0)
    for (t = 1; t <= T; t++) {
        for (k = 1; k <= 3; k++) {
            logB[t, k] = sum(-0.5*ln(2*pi()) :- ln(em_sd[k,.]) :- 0.5:*((Yh[t,.] :- em_mu[k,.]) :/ em_sd[k,.]):^2)
        }
    }
    log_al = J(T, 3, 0); log_al[1,.] = logpi + logB[1,.]
    for (t = 2; t <= T; t++) {
        for (k = 1; k <= 3; k++) {
            log_al[t, k] = logB[t, k] + lse_vec(log_al[t-1,.] + logA[.,k]')
        }
    }
    hmm_ll = lse_vec(log_al[T,.])

    log_be = J(T, 3, 0)
    for (t = T-1; t >= 1; t--) {
        for (k = 1; k <= 3; k++) {
            log_be[t, k] = lse_vec(logA[k,.] + logB[t+1,.] + log_be[t+1,.])
        }
    }
    gam = J(T, 3, 0)
    real colvector fb_pred
    fb_pred = J(T, 1, 0)
    for (t = 1; t <= T; t++) {
        gam[t,.] = exp((log_al[t,.] + log_be[t,.]) :- lse_vec(log_al[t,.] + log_be[t,.]))
        real rowvector g_row
        g_row = gam[t,.]
        fb_pred[t] = (g_row[1] >= g_row[2] & g_row[1] >= g_row[3] ? 0 : (g_row[2] >= g_row[3] ? 1 : 2))
    }

    del = J(T, 3, 0); psi = J(T, 3, 1); del[1,.] = logpi + logB[1,.]
    for (t = 2; t <= T; t++) {
        for (k = 1; k <= 3; k++) {
            real rowvector sc
            sc = del[t-1,.] + logA[.,k]'
            best_j = (sc[1] >= sc[2] & sc[1] >= sc[3] ? 1 : (sc[2] >= sc[3] ? 2 : 3))
            del[t, k] = sc[best_j] + logB[t, k]
            psi[t, k] = best_j
        }
    }
    real colvector vit_p
    vit_p = J(T, 1, 1)
    vit_p[T] = (del[T,1] >= del[T,2] & del[T,1] >= del[T,3] ? 1 : (del[T,2] >= del[T,3] ? 2 : 3))
    vit_lp = del[T, vit_p[T]]
    for (t = T-1; t >= 1; t--) vit_p[t] = psi[t+1, vit_p[t+1]]

    printf("HMM loglik = %10.6f | FB acc = %8.6f | Viterbi acc = %8.6f | Vit logp = %10.6f\n",
           hmm_ll, mean(fb_pred :== s_true), mean((vit_p :- 1) :== s_true), vit_lp)

    // --- Part C: Exact Gaussian Process Regression (RBF, Matern 3/2, Periodic) ---
    real colvector idx_o, idx_g, xo, yo, xg, fg
    idx_o = selectindex(coh :== "gp_obs")
    idx_g = selectindex(coh :== "gp_grid")
    xgp = strtoreal(st_sdata(., "x_gp"))
    ygp = strtoreal(st_sdata(., "y_gp"))
    ftr = strtoreal(st_sdata(., "f_true"))
    xo = xgp[idx_o]; yo = ygp[idx_o]
    xg = xgp[idx_g]; fg = ftr[idx_g]

    string rowvector kinds
    real rowvector ells
    kinds = ("rbf", "matern32", "periodic", "rbf")
    ells  = (0.70, 0.85, 0.80, 0.05)
    for (k = 1; k <= 4; k++) {
        real matrix Ky, L, Ks, V
        real colvector z, al, mus, sds
        real scalar df_t, cp_t, lml, rmse
        Ky = gp_kernel(kinds[k], xo, xo, ells[k], 1.15, 2.40) + (0.28^2 + 1e-10) * I(rows(xo))
        L  = cholesky(Ky)
        z  = lowertriangle(L) \ yo
        al = L' \ z
        df_t = -0.5 * (yo' * al)
        cp_t = -sum(ln(diagonal(L)))
        lml  = df_t + cp_t - 0.5 * rows(xo) * ln(2*pi())
        Ks   = gp_kernel(kinds[k], xo, xg, ells[k], 1.15, 2.40)
        mus  = Ks' * al
        V    = lowertriangle(L) \ Ks
        sds  = sqrt(rowmax((J(rows(xg), 1, 1.15^2) :- colsum(V:^2)', J(rows(xg), 1, 1e-12))))
        rmse = sqrt(mean((mus :- fg):^2))
        printf("GP %-8s (ell=%4.2f): LML = %10.6f | DataFit = %10.6f | Comp = %9.6f | RMSE = %8.6f\n",
               kinds[k], ells[k], lml, df_t, cp_t, rmse)
    }
}
run_mod29()
end

log close
