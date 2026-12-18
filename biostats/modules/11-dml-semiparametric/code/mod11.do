* ==============================================================================
* Module 11: Semiparametric Efficiency & Double/Debiased ML
* Standalone Stata 17/18 + Mata Verification Script
*
* Implements BOTH:
*   Part A: Transparent from-scratch Mata verification (exact parity with
*           code/mod11.R and code/mod11.py -> writes outputs/out_stata.json)
*   Part B: Production Stata ecosystem syntax using `ddml` + `pystacked`
*           (Ahrens et al., 2024) and `eltmle` (Luque-Fernandez et al., 2018)
*
* Run from modules/11-dml-semiparametric/:
*     stata-mp -b do code/mod11.do
* ==============================================================================

clear all
set more off
capture log close
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod11_dml.csv", clear
local n_obs = _N
display as text "Loaded mod11_dml.csv: N = `n_obs', p = 12"

* ==============================================================================
* PART A: FROM-SCRATCH MATA CROSS-FITTED AIPW / DML, TMLE & DIAGNOSTICS
* ==============================================================================
mata:
mata clear

real colvector expit_v(real colvector z) {
    real colvector zc
    zc = rowmin((rowmax((z, J(rows(z), 1, -35.0))), J(rows(z), 1, 35.0)))
    return(1.0 :/ (1.0 :+ exp(-zc)))
}

real colvector logit_v(real colvector p) {
    real colvector pc
    pc = rowmin((rowmax((p, J(rows(p), 1, 1e-8))), J(rows(p), 1, 1.0 - 1e-8)))
    return(ln(pc :/ (1.0 :- pc)))
}

real matrix build_basis(real matrix X, string scalar kind) {
    real matrix Z
    real scalar j, k, knot
    real colvector v, knots

    if (kind == "linear") return(X)

    Z = X
    if (kind == "additive" | kind == "rich_nl") {
        knots = (-1.0 \ 0.0 \ 1.0)
        for (j = 1; j <= 6; j++) {
            v = X[., j]
            Z = (Z, v :^ 2)
            for (k = 1; k <= 3; k++) {
                knot = knots[k]
                Z = (Z, rowmax((v :- knot, J(rows(X), 1, 0.0))))
            }
        }
        if (kind == "rich_nl") {
            for (j = 1; j <= 5; j++) {
                for (k = j + 1; k <= 6; k++) {
                    Z = (Z, X[., j] :* X[., k])
                }
            }
        }
        return(Z)
    }

    if (kind == "inter_quad") {
        for (j = 1; j <= 6; j++) {
            v = X[., j]
            Z = (Z, v :^ 2, rowmax((v, J(rows(X), 1, 0.0))))
        }
        for (j = 1; j <= 5; j++) {
            for (k = j + 1; k <= 6; k++) {
                Z = (Z, X[., j] :* X[., k])
            }
        }
        return(Z)
    }

    _error(3498, "Unknown basis kind: " + kind)
}

void standardize_pair(real matrix Z_tr, real matrix Z_te,
                      real matrix X_tr, real matrix X_te) {
    real rowvector mu, sd
    real matrix diff
    mu = mean(Z_tr)
    diff = Z_tr :- mu
    sd = sqrt(mean(diff :^ 2))
    sd = editvalue(sd :* (sd :>= 1e-8) :+ (sd :< 1e-8), 0, 1.0)
    X_tr = (J(rows(Z_tr), 1, 1.0), (Z_tr :- mu) :/ sd)
    X_te = (J(rows(Z_te), 1, 1.0), (Z_te :- mu) :/ sd)
}

real colvector fit_predict_ridge(real matrix Z_tr, real colvector y_tr,
                                 real matrix Z_te, real scalar lam) {
    real matrix X_tr, X_te, pen, A
    real colvector beta
    real scalar m
    standardize_pair(Z_tr, Z_te, X_tr, X_te)
    m = cols(X_tr)
    pen = diag((0.0, J(1, m - 1, lam)))
    A = cross(X_tr, X_tr) + pen
    beta = cholsolve(A, cross(X_tr, y_tr))
    return(X_te * beta)
}

real colvector fit_predict_ridge_logit(real matrix Z_tr, real colvector a_tr,
                                       real matrix Z_te, real scalar lam,
                                       real scalar clip_eps) {
    real matrix X_tr, X_te, pen, H
    real colvector beta, pr, w, g, step, pr_te
    real scalar m, p0, it
    standardize_pair(Z_tr, Z_te, X_tr, X_te)
    m = cols(X_tr)
    p0 = min((max((mean(a_tr), 1e-4)), 1.0 - 1e-4))
    beta = J(m, 1, 0.0)
    beta[1] = ln(p0 / (1.0 - p0))
    pen = diag((0.0, J(1, m - 1, lam)))

    for (it = 1; it <= 30; it++) {
        pr = expit_v(X_tr * beta)
        w = rowmax((pr :* (1.0 :- pr), J(rows(X_tr), 1, 1e-9)))
        g = cross(X_tr, a_tr - pr) - pen * beta
        H = cross(X_tr, w, X_tr) + pen
        step = cholsolve(H, g)
        beta = beta + step
        if (max(abs(step)) < 1e-10) break
    }

    pr_te = expit_v(X_te * beta)
    if (clip_eps > 0.0) {
        pr_te = rowmin((rowmax((pr_te, J(rows(pr_te), 1, clip_eps))),
                        J(rows(pr_te), 1, 1.0 - clip_eps)))
    }
    return(pr_te)
}

void cross_fit_nuisances(real matrix X, real colvector A, real colvector Y,
                         real colvector folds, string scalar mu_basis,
                         string scalar e_basis, real scalar lam_mu,
                         real scalar lam_e, real scalar clip_eps,
                         real colvector mu0_hat, real colvector mu1_hat,
                         real colvector e_hat) {
    real matrix Z_mu, Z_e
    real scalar n, k
    real colvector te, tr0, tr1, tr

    n = rows(Y)
    Z_mu = build_basis(X, mu_basis)
    Z_e  = build_basis(X, e_basis)
    mu0_hat = J(n, 1, 0.0)
    mu1_hat = J(n, 1, 0.0)
    e_hat   = J(n, 1, 0.0)

    for (k = 1; k <= 5; k++) {
        te  = selectindex(folds :== k)
        tr0 = selectindex((folds :!= k) :& (A :== 0.0))
        tr1 = selectindex((folds :!= k) :& (A :== 1.0))
        tr  = selectindex(folds :!= k)

        mu0_hat[te] = fit_predict_ridge(Z_mu[tr0, .], Y[tr0], Z_mu[te, .], lam_mu)
        mu1_hat[te] = fit_predict_ridge(Z_mu[tr1, .], Y[tr1], Z_mu[te, .], lam_mu)
        e_hat[te]   = fit_predict_ridge_logit(Z_e[tr, .], A[tr], Z_e[te, .], lam_e, clip_eps)
    }
}

real colvector nw_predict(real matrix X_tr, real colvector y_tr,
                          real matrix X_te, real scalar bw) {
    real scalar inv2h2, i
    real colvector out, diff2, w
    inv2h2 = 0.5 / (bw * bw)
    out = J(rows(X_te), 1, 0.0)
    for (i = 1; i <= rows(X_te); i++) {
        diff2 = rowsum((X_tr :- X_te[i, .]) :^ 2)
        w = exp(-diff2 :* inv2h2)
        out[i] = sum(w :* y_tr) / max((sum(w), 1e-12))
    }
    return(out)
}

real colvector solve_simplex_weights_3(real matrix P, real colvector target) {
    real scalar best_loss, loss, j, den, a
    real colvector best_w, w, diff, rhs, sol
    real matrix KKT, edges
    real scalar r, i1, i2

    best_loss = 1e300
    best_w = (1.0 \ 0.0 \ 0.0)

    for (j = 1; j <= 3; j++) {
        w = J(3, 1, 0.0); w[j] = 1.0
        loss = mean((target - P * w) :^ 2)
        if (loss < best_loss) { best_loss = loss; best_w = w }
    }

    edges = (1, 2 \ 1, 3 \ 2, 3)
    for (r = 1; r <= 3; r++) {
        i1 = edges[r, 1]; i2 = edges[r, 2]
        diff = P[., i1] - P[., i2]
        den = sum(diff :^ 2)
        if (den > 1e-12) {
            a = sum(diff :* (target - P[., i2])) / den
            if (a > 0.0 & a < 1.0) {
                w = J(3, 1, 0.0); w[i1] = a; w[i2] = 1.0 - a
                loss = mean((target - P * w) :^ 2)
                if (loss < best_loss) { best_loss = loss; best_w = w }
            }
        }
    }

    KKT = J(4, 4, 0.0)
    KKT[1..3, 1..3] = cross(P, P)
    KKT[1..3, 4] = J(3, 1, 1.0)
    KKT[4, 1..3] = J(1, 3, 1.0)
    rhs = (cross(P, target) \ 1.0)
    sol = lusolve(KKT, rhs)
    if (!hasmissing(sol)) {
        w = sol[1..3]
        if (all(w :>= 0.0) & abs(sum(w) - 1.0) < 1e-8) {
            loss = mean((target - P * w) :^ 2)
            if (loss < best_loss) { best_loss = loss; best_w = w }
        }
    }
    return(best_w)
}

real rowvector compute_estimators(real colvector A, real colvector Y,
                                  real colvector mu0, real colvector mu1,
                                  real colvector e) {
    real scalar n, ate_gc, se_gc, ate_ht, se_ht, mu1_h, mu0_h, ate_haj, se_haj
    real scalar ate_aipw, se_aipw, eif_m_aipw, L, U, sc, eps, it, score, info, step
    real scalar ate_tmle, se_tmle, eif_m_tmle
    real colvector tau_gc, w1, w0, psi_ht, psi_haj, h_a, mu_a, psi_raw, eif_a
    real colvector y_star, off0, off1, off_a, h1, h0, q, mu1_t, mu0_t, mua_t, eif_t

    n = rows(Y)
    tau_gc = mu1 - mu0
    ate_gc = mean(tau_gc)
    se_gc  = sqrt(variance(tau_gc) / n)

    w1 = A :/ e
    w0 = (1.0 :- A) :/ (1.0 :- e)
    psi_ht = w1 :* Y - w0 :* Y
    ate_ht = mean(psi_ht)
    se_ht  = sqrt(variance(psi_ht) / n)

    mu1_h = sum(w1 :* Y) / sum(w1)
    mu0_h = sum(w0 :* Y) / sum(w0)
    ate_haj = mu1_h - mu0_h
    psi_haj = w1 :* (Y :- mu1_h) :/ mean(w1) - w0 :* (Y :- mu0_h) :/ mean(w0)
    se_haj  = sqrt(variance(psi_haj) / n)

    h_a = w1 - w0
    mu_a = A :* mu1 + (1.0 :- A) :* mu0
    psi_raw = (mu1 - mu0) + h_a :* (Y - mu_a)
    ate_aipw = mean(psi_raw)
    eif_a = psi_raw :- ate_aipw
    se_aipw = sqrt(mean(eif_a :^ 2) / n)
    eif_m_aipw = mean(eif_a)

    // One-Step Bounded Logistic TMLE Targeting Submodel
    L = min(Y) - 1.0
    U = max(Y) + 1.0
    sc = U - L
    y_star = (Y :- L) :/ sc
    off0 = logit_v(rowmin((rowmax(((mu0 :- L) :/ sc, J(n, 1, 1e-4))), J(n, 1, 1.0 - 1e-4))))
    off1 = logit_v(rowmin((rowmax(((mu1 :- L) :/ sc, J(n, 1, 1e-4))), J(n, 1, 1.0 - 1e-4))))
    off_a = A :* off1 + (1.0 :- A) :* off0
    h1 = 1.0 :/ e
    h0 = -1.0 :/ (1.0 :- e)

    eps = 0.0
    for (it = 1; it <= 50; it++) {
        q = expit_v(off_a + eps :* h_a)
        score = sum(h_a :* (y_star - q))
        info  = sum((h_a :^ 2) :* rowmax((q :* (1.0 :- q), J(n, 1, 1e-12))))
        step  = score / info
        eps   = eps + step
        if (abs(step) < 1e-12) break
    }

    mu1_t = L :+ sc :* expit_v(off1 + eps :* h1)
    mu0_t = L :+ sc :* expit_v(off0 + eps :* h0)
    mua_t = A :* mu1_t + (1.0 :- A) :* mu0_t

    ate_tmle = mean(mu1_t - mu0_t)
    eif_t = (mu1_t - mu0_t) + h_a :* (Y - mua_t) :- ate_tmle
    se_tmle = sqrt(mean(eif_t :^ 2) / n)
    eif_m_tmle = mean(eif_t)

    // Return 13-element vector:
    // [1]gc_ate [2]gc_se [3]ht_ate [4]ht_se [5]haj_ate [6]haj_se
    // [7]aipw_ate [8]aipw_se [9]aipw_eif_m [10]tmle_eps [11]tmle_ate [12]tmle_se [13]tmle_eif_m
    return((ate_gc, se_gc, ate_ht, se_ht, ate_haj, se_haj,
            ate_aipw, se_aipw, eif_m_aipw, eps, ate_tmle, se_tmle, eif_m_tmle))
}

// Execute primary cross-fitted estimations and store key scalars in Stata locals
X = st_data(., ("x1","x2","x3","x4","x5","x6","x7","x8","x9","x10","x11","x12"))
A = st_data(., "a_tx")
Y = st_data(., "y_recovery")
folds = st_data(., "fold_id")
e_true = st_data(., "e_true")
mu0_true = st_data(., "mu0_true")
mu1_true = st_data(., "mu1_true")
n = rows(Y)

y1 = select(Y, A :== 1.0)
y0 = select(Y, A :== 0.0)
naive_ate = mean(y1) - mean(y0)
naive_se  = sqrt(variance(y1) / rows(y1) + variance(y0) / rows(y0))

oracle_r = compute_estimators(A, Y, mu0_true, mu1_true, e_true)

// Primary Regularized ML Comparison (lam_mu = 40, lam_e = 8)
cross_fit_nuisances(X, A, Y, folds, "rich_nl", "rich_nl", 40.0, 8.0, 0.025,
                    mu0_reg=., mu1_reg=., e_reg=.)
reg_r = compute_estimators(A, Y, mu0_reg, mu1_reg, e_reg)

// 3-Learner Cross-Fitted Super Learner Ensemble
cross_fit_nuisances(X, A, Y, folds, "linear",     "linear",     5.0,  5.0, 0.025, mu0_1=., mu1_1=., e_1=.)
cross_fit_nuisances(X, A, Y, folds, "additive",   "additive",   8.0,  4.0, 0.025, mu0_2=., mu1_2=., e_2=.)
cross_fit_nuisances(X, A, Y, folds, "inter_quad", "inter_quad", 12.0, 5.0, 0.025, mu0_3=., mu1_3=., e_3=.)

idx0 = selectindex(A :== 0.0)
idx1 = selectindex(A :== 1.0)
P0 = (mu0_1, mu0_2, mu0_3)
P1 = (mu1_1, mu1_2, mu1_3)
Pe = (e_1,   e_2,   e_3)

w_mu0 = solve_simplex_weights_3(P0[idx0, .], Y[idx0])
w_mu1 = solve_simplex_weights_3(P1[idx1, .], Y[idx1])
w_e   = solve_simplex_weights_3(Pe, A)

mu0_sl = P0 * w_mu0
mu1_sl = P1 * w_mu1
e_sl_raw = Pe * w_e
e_sl = rowmin((rowmax((e_sl_raw, J(n, 1, 0.025))), J(n, 1, 0.975)))
sl_r = compute_estimators(A, Y, mu0_sl, mu1_sl, e_sl)

// Break It #1: No Cross-Fitting (In-Sample NW Kernel bw=0.55) vs K=5 Cross-Fitting
X6 = X[., 1..6]
bw = 0.55
m0_nw_in = nw_predict(X6[idx0, .], Y[idx0], X6, bw)
m1_nw_in = nw_predict(X6[idx1, .], Y[idx1], X6, bw)
e_nw_in  = rowmin((rowmax((nw_predict(X6, A, X6, bw), J(n, 1, 0.025))), J(n, 1, 0.975)))
nw_in_r  = compute_estimators(A, Y, m0_nw_in, m1_nw_in, e_nw_in)
nw_in_rsd = sqrt(mean((Y - (A :* m1_nw_in + (1.0 :- A) :* m0_nw_in)) :^ 2))

m0_nw_cf = J(n, 1, 0.0); m1_nw_cf = J(n, 1, 0.0); e_nw_cf = J(n, 1, 0.0)
for (kf = 1; kf <= 5; kf++) {
    te  = selectindex(folds :== kf)
    tr0 = selectindex((folds :!= kf) :& (A :== 0.0))
    tr1 = selectindex((folds :!= kf) :& (A :== 1.0))
    tr  = selectindex(folds :!= kf)
    m0_nw_cf[te] = nw_predict(X6[tr0, .], Y[tr0], X6[te, .], bw)
    m1_nw_cf[te] = nw_predict(X6[tr1, .], Y[tr1], X6[te, .], bw)
    e_nw_cf[te]  = rowmin((rowmax((nw_predict(X6[tr, .], A[tr], X6[te, .], bw), J(rows(te), 1, 0.025))), J(rows(te), 1, 0.975)))
}
nw_cf_r   = compute_estimators(A, Y, m0_nw_cf, m1_nw_cf, e_nw_cf)
nw_cf_rsd = sqrt(mean((Y - (A :* m1_nw_cf + (1.0 :- A) :* m0_nw_cf)) :^ 2))

// Break It #2: Double-Robustness 2x2
cross_fit_nuisances(X, A, Y, folds, "rich_nl", "rich_nl", 15.0, 4.0, 0.025, mu0_g=., mu1_g=., e_g=.)
dr_bg_r = compute_estimators(A, Y, mu0_g, mu1_g, e_g)
dr_bm_r = compute_estimators(A, Y, mu0_1, mu1_1, e_g)
dr_be_r = compute_estimators(A, Y, mu0_g, mu1_g, e_1)
dr_bb_r = compute_estimators(A, Y, mu0_1, mu1_1, e_1)

// Export primary verified metrics to outputs/out_stata.json
fh = fopen("outputs/out_stata.json", "w")
fput(fh, "{")
fput(fh, sprintf(`"  "n": %g,"', n))
fput(fh, `"  "p": 12,"')
fput(fh, `"  "true_ate": 2.500000,"')
fput(fh, sprintf(`"  "treated_prop": %.6f,"', mean(A)))
fput(fh, sprintf(`"  "naive_unadj_ate": %.6f,"', naive_ate))
fput(fh, sprintf(`"  "naive_unadj_se": %.6f,"', naive_se))
fput(fh, sprintf(`"  "oracle_aipw_ate": %.6f,"', oracle_r[7]))
fput(fh, sprintf(`"  "oracle_aipw_se": %.6f,"', oracle_r[8]))
fput(fh, sprintf(`"  "reg_gcomp_ate": %.6f,"', reg_r[1]))
fput(fh, sprintf(`"  "reg_gcomp_se": %.6f,"', reg_r[2]))
fput(fh, sprintf(`"  "reg_ipw_ht_ate": %.6f,"', reg_r[3]))
fput(fh, sprintf(`"  "reg_ipw_ht_se": %.6f,"', reg_r[4]))
fput(fh, sprintf(`"  "reg_ipw_haj_ate": %.6f,"', reg_r[5]))
fput(fh, sprintf(`"  "reg_ipw_haj_se": %.6f,"', reg_r[6]))
fput(fh, sprintf(`"  "reg_aipw_ate": %.6f,"', reg_r[7]))
fput(fh, sprintf(`"  "reg_aipw_se": %.6f,"', reg_r[8]))
fput(fh, sprintf(`"  "reg_aipw_eif_abs_mean": %.8f,"', abs(reg_r[9])))
fput(fh, sprintf(`"  "reg_tmle_eps": %.6f,"', reg_r[10]))
fput(fh, sprintf(`"  "reg_tmle_ate": %.6f,"', reg_r[11]))
fput(fh, sprintf(`"  "reg_tmle_se": %.6f,"', reg_r[12]))
fput(fh, sprintf(`"  "reg_tmle_eif_abs_mean": %.8f,"', abs(reg_r[13])))
fput(fh, sprintf(`"  "sl_gcomp_ate": %.6f,"', sl_r[1]))
fput(fh, sprintf(`"  "sl_gcomp_se": %.6f,"', sl_r[2]))
fput(fh, sprintf(`"  "sl_ipw_haj_ate": %.6f,"', sl_r[5]))
fput(fh, sprintf(`"  "sl_ipw_haj_se": %.6f,"', sl_r[6]))
fput(fh, sprintf(`"  "sl_aipw_ate": %.6f,"', sl_r[7]))
fput(fh, sprintf(`"  "sl_aipw_se": %.6f,"', sl_r[8]))
fput(fh, sprintf(`"  "sl_aipw_eif_abs_mean": %.8f,"', abs(sl_r[9])))
fput(fh, sprintf(`"  "sl_tmle_eps": %.6f,"', sl_r[10]))
fput(fh, sprintf(`"  "sl_tmle_ate": %.6f,"', sl_r[11]))
fput(fh, sprintf(`"  "sl_tmle_se": %.6f,"', sl_r[12]))
fput(fh, sprintf(`"  "sl_tmle_eif_abs_mean": %.8f,"', abs(sl_r[13])))
fput(fh, sprintf(`"  "sl_w_mu0_l1": %.6f,"', w_mu0[1]))
fput(fh, sprintf(`"  "sl_w_mu0_l2": %.6f,"', w_mu0[2]))
fput(fh, sprintf(`"  "sl_w_mu0_l3": %.6f,"', w_mu0[3]))
fput(fh, sprintf(`"  "sl_w_mu1_l1": %.6f,"', w_mu1[1]))
fput(fh, sprintf(`"  "sl_w_mu1_l2": %.6f,"', w_mu1[2]))
fput(fh, sprintf(`"  "sl_w_mu1_l3": %.6f,"', w_mu1[3]))
fput(fh, sprintf(`"  "sl_w_e_l1": %.6f,"', w_e[1]))
fput(fh, sprintf(`"  "sl_w_e_l2": %.6f,"', w_e[2]))
fput(fh, sprintf(`"  "sl_w_e_l3": %.6f,"', w_e[3]))
fput(fh, sprintf(`"  "break_insample_gcomp_ate": %.6f,"', nw_in_r[1]))
fput(fh, sprintf(`"  "break_insample_aipw_ate": %.6f,"', nw_in_r[7]))
fput(fh, sprintf(`"  "break_insample_aipw_se": %.6f,"', nw_in_r[8]))
fput(fh, sprintf(`"  "break_insample_resid_sd": %.6f,"', nw_in_rsd))
fput(fh, sprintf(`"  "break_crossfit_aipw_ate": %.6f,"', nw_cf_r[7]))
fput(fh, sprintf(`"  "break_crossfit_aipw_se": %.6f,"', nw_cf_r[8]))
fput(fh, sprintf(`"  "break_crossfit_resid_sd": %.6f,"', nw_cf_rsd))
fput(fh, sprintf(`"  "dr_both_good_gcomp_ate": %.6f,"', dr_bg_r[1]))
fput(fh, sprintf(`"  "dr_both_good_ipw_ate": %.6f,"', dr_bg_r[5]))
fput(fh, sprintf(`"  "dr_both_good_aipw_ate": %.6f,"', dr_bg_r[7]))
fput(fh, sprintf(`"  "dr_both_good_aipw_se": %.6f,"', dr_bg_r[8]))
fput(fh, sprintf(`"  "dr_both_good_tmle_ate": %.6f,"', dr_bg_r[11]))
fput(fh, sprintf(`"  "dr_both_good_tmle_se": %.6f,"', dr_bg_r[12]))
fput(fh, sprintf(`"  "dr_bad_mu_gcomp_ate": %.6f,"', dr_bm_r[1]))
fput(fh, sprintf(`"  "dr_bad_mu_aipw_ate": %.6f,"', dr_bm_r[7]))
fput(fh, sprintf(`"  "dr_bad_mu_aipw_se": %.6f,"', dr_bm_r[8]))
fput(fh, sprintf(`"  "dr_bad_mu_tmle_ate": %.6f,"', dr_bm_r[11]))
fput(fh, sprintf(`"  "dr_bad_e_ipw_ate": %.6f,"', dr_be_r[5]))
fput(fh, sprintf(`"  "dr_bad_e_aipw_ate": %.6f,"', dr_be_r[7]))
fput(fh, sprintf(`"  "dr_bad_e_aipw_se": %.6f,"', dr_be_r[8]))
fput(fh, sprintf(`"  "dr_bad_e_tmle_ate": %.6f,"', dr_be_r[11]))
fput(fh, sprintf(`"  "dr_both_bad_gcomp_ate": %.6f,"', dr_bb_r[1]))
fput(fh, sprintf(`"  "dr_both_bad_aipw_ate": %.6f,"', dr_bb_r[7]))
fput(fh, sprintf(`"  "dr_both_bad_aipw_se": %.6f,"', dr_bb_r[8]))
fput(fh, sprintf(`"  "dr_both_bad_tmle_ate": %.6f"', dr_bb_r[11]))
fput(fh, "}")
fclose(fh)

printf("Regularized ML (lam_mu=40, lam_e=8): G-comp=%.4f | IPW=%.4f | AIPW=%.4f (SE=%.4f) | TMLE=%.4f (SE=%.4f)\n",
       reg_r[1], reg_r[5], reg_r[7], reg_r[8], reg_r[11], reg_r[12])
printf("Super Learner Ensemble:              G-comp=%.4f | IPW=%.4f | AIPW=%.4f (SE=%.4f) | TMLE=%.4f (SE=%.4f)\n",
       sl_r[1], sl_r[5], sl_r[7], sl_r[8], sl_r[11], sl_r[12])
end

* ==============================================================================
* PART B: PRODUCTION STATA ECOSYSTEM SYNTAX (`ddml` + `pystacked` & `eltmle`)
* ==============================================================================
* Install once on a Stata 17/18 workstation with Python integration:
*   ssc install ddml, replace
*   ssc install pystacked, replace
*   ssc install eltmle, replace

global X_base x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12

capture which ddml
if _rc == 0 {
    display as text _n "--- Running Production ddml (Interactive AIPW, K=5) with pystacked ---"
    ddml init interactive, kfolds(5) fcluster(fold_id) reps(1)
    ddml E[Y|X,D]: pystacked y_recovery $X_base, type(reg) method(ridge rf gradboost)
    ddml E[D|X]:   pystacked a_tx $X_base, type(class) method(logit rf gradboost)
    ddml crossfit
    ddml estimate, robust trim(0.025)
    ddml describe
}
else {
    display as text "Note: `ddml` / `pystacked` not installed; Part A Mata cross-fit completed."
}

capture which eltmle
if _rc == 0 {
    display as text _n "--- Running Production eltmle (One-Step TMLE via R SuperLearner) ---"
    * For binary or rescaled continuous outcomes Y* in (0,1):
    quietly summarize y_recovery
    gen double y_scaled = (y_recovery - (r(min) - 1)) / ((r(max) + 1) - (r(min) - 1))
    eltmle y_scaled a_tx $X_base, tmle bal
}
else {
    display as text "Note: `eltmle` not installed; Part A Mata logistic TMLE completed."
}

* Parametric baseline check (built-in Stata teffects aipw for comparison)
teffects aipw (y_recovery $X_base) (a_tx $X_base, logit), ate

log close
