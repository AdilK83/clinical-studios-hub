* ==============================================================================
* Module 30: Probabilistic Machine Learning II — Variational Inference & Uncertainty
* Reads frozen DGP: ../../shared/dgp/mod30_prob_ml_vi.csv
* Outputs: outputs/stata_log.txt, outputs/out_stata.json
* ==============================================================================
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod30_prob_ml_vi.csv", clear varnames(1)

* ------------------------------------------------------------------------------
* 1. Quick native Stata summaries on the two cohorts
* ------------------------------------------------------------------------------
display "=== Cohort 1: Correlated 2D Target (rho = 0.85, n = 500) ==="
correlate z1_corr z2_corr if cohort == "target_2d", covariance
summarize z1_corr z2_corr z1_bimod z2_bimod if cohort == "target_2d"

display "=== Cohort 2: Clinical Distribution-Shift Regression (n_train = 250, n_shift = 120) ==="
tabulate is_shift y_event if cohort == "shift_reg"

* ------------------------------------------------------------------------------
* 2. Exact From-Scratch Verification in Mata:
*    - Closed-form KL(q || p), KL(p || q), and 1 - rho^2 MFVI variance shrinkage
*    - Bimodal Forward-KL dead-zone ratio & Reverse-KL missed high-risk mass
*    - 5-member heteroscedastic spline-ridge ensemble + Laplace baseline
*    - Selective abstention (risk-coverage) curve across 0%-40% deferral
*    - Writes outputs/out_stata.json for check_parity.py
* ------------------------------------------------------------------------------
mata:

real matrix basis_mat(real colvector x, real rowvector centers, real scalar bw) {
    real scalar inv2bw2
    inv2bw2 = 1 / (2 * bw^2)
    return((J(rows(x), 1, 1), x, x:^2,
            exp(-((x :- centers[1]):^2) :* inv2bw2),
            exp(-((x :- centers[2]):^2) :* inv2bw2),
            exp(-((x :- centers[3]):^2) :* inv2bw2)))
}

real colvector log_mvn2d_vec(real colvector x0, real colvector x1,
                             real scalar m0, real scalar m1,
                             real scalar s00, real scalar s01, real scalar s11) {
    real scalar det_v
    real colvector d0, d1, maha
    det_v = s00 * s11 - s01^2
    d0 = x0 :- m0
    d1 = x1 :- m1
    maha = (s11 :* (d0:^2) :- 2 * s01 :* (d0 :* d1) :+ s00 :* (d1:^2)) :/ det_v
    return(-log(2 * pi()) :- 0.5 * log(det_v) :- 0.5 :* maha)
}

real scalar kl_mvn2d(real rowvector mq, real rowvector sq,
                     real rowvector mp, real rowvector sp) {
    real scalar det_q, det_p, ip00, ip01, ip11, tr_t, d0, d1, quad
    det_q = sq[1]*sq[3] - sq[2]^2
    det_p = sp[1]*sp[3] - sp[2]^2
    ip00 =  sp[3] / det_p
    ip01 = -sp[2] / det_p
    ip11 =  sp[1] / det_p
    tr_t = ip00*sq[1] + 2*ip01*sq[2] + ip11*sq[3]
    d0 = mp[1] - mq[1]
    d1 = mp[2] - mq[2]
    quad = ip00*d0^2 + 2*ip01*d0*d1 + ip11*d1^2
    return(0.5 * (tr_t + quad - 2 + log(det_p / det_q)))
}

real matrix ridge_S(real matrix X, real scalar lam, real colvector w, real scalar pen_int) {
    real matrix XtWX
    real colvector pen
    real scalar p
    p = cols(X)
    XtWX = (X :* w)' * X
    pen = J(p, 1, lam)
    if (pen_int == 0) pen[1] = 0
    XtWX = XtWX + diag(pen)
    return(luinv(XtWX))
}

real colvector pred_ale_lin(real colvector alpha, real colvector x) {
    real colvector lp
    lp = alpha[1] :+ alpha[2] :* x
    lp = rowmin((rowmax((lp, J(rows(lp), 1, -2.5))), J(rows(lp), 1, 3.0)))
    return(exp(lp))
}

real scalar auroc_exact(real colvector scores, real colvector labels) {
    real colvector pos, neg
    real scalar np, nn, i, j, wins
    pos = select(scores, labels :== 1)
    neg = select(scores, labels :== 0)
    np = rows(pos); nn = rows(neg)
    if (np == 0 | nn == 0) return(.)
    wins = 0
    for (i = 1; i <= np; i++) {
        for (j = 1; j <= nn; j++) {
            if (pos[i] > neg[j]) wins = wins + 1
            else if (pos[i] == neg[j]) wins = wins + 0.5
        }
    }
    return(wins / (np * nn))
}

real scalar joint_mfvi_cov(real scalar rho, real scalar alpha_lvl) {
    real scalar chi2_c, R, lam1, lam2, t_max, dt, i, t, rem, total
    chi2_c = -2 * log(1 - alpha_lvl)
    R = chi2_c * (1 - rho^2)
    lam1 = 1 + rho
    lam2 = 1 - rho
    t_max = sqrt(R / lam1)
    dt = t_max / 2000
    total = 0
    for (i = 1; i <= 2000; i++) {
        t = (i - 0.5) * dt
        rem = max(((R - lam1 * t^2) / lam2, 0))
        total = total + 2 * normalden(t) * (2 * normal(sqrt(rem)) - 1) * dt
    }
    return(total)
}

void run_mod30() {
    string colvector coh
    real colvector is_t2, is_sr, z1c, z2c, z1b, z2b, x_all, y_all, ev_all, sh_all
    coh    = st_sdata(., "cohort")
    is_t2  = (coh :== "target_2d")
    is_sr  = (coh :== "shift_reg")

    z1c    = select(st_data(., "z1_corr"),  is_t2)
    z2c    = select(st_data(., "z2_corr"),  is_t2)
    z1b    = select(st_data(., "z1_bimod"), is_t2)
    z2b    = select(st_data(., "z2_bimod"), is_t2)

    x_all  = select(st_data(., "x_biomarker"), is_sr)
    y_all  = select(st_data(., "y_severity"),  is_sr)
    ev_all = select(st_data(., "y_event"),     is_sr)
    sh_all = select(st_data(., "is_shift"),    is_sr)

    real scalar n_target, n_all, n_train, n_shift, z_crit
    n_target = rows(z1c)
    n_all    = rows(x_all)
    n_train  = sum(sh_all :== 0)
    n_shift  = sum(sh_all :== 1)
    z_crit   = invnormal(0.975)

    // --- PART 1: Correlated 2D Gaussian Target (rho = 0.85) ---
    real rowvector mu_true, sig_true, sig_mf, sig_fwd
    real scalar sd1, sd2, rho, det_t, v1_mf, v2_mf, var_ratio_mf_exact, var_ratio_fwd_exact
    mu_true  = (1.20, -0.60)
    sd1 = 1.00; sd2 = 1.25; rho = 0.85
    sig_true = (sd1^2, rho*sd1*sd2, sd2^2)
    det_t = sig_true[1]*sig_true[3] - sig_true[2]^2
    v1_mf = det_t / sig_true[3]
    v2_mf = det_t / sig_true[1]
    sig_mf  = (v1_mf, 0, v2_mf)
    sig_fwd = (sig_true[1], 0, sig_true[3])
    var_ratio_mf_exact  = v1_mf / sig_true[1]
    var_ratio_fwd_exact = sig_fwd[1] / sig_true[1]

    real scalar kl_fr_rev, kl_mf_rev, kl_mf_fwd, kl_fwd_fwd, kl_fwd_rev
    kl_fr_rev  = kl_mvn2d(mu_true, sig_true, mu_true, sig_true)
    kl_mf_rev  = kl_mvn2d(mu_true, sig_mf,   mu_true, sig_true)
    kl_mf_fwd  = kl_mvn2d(mu_true, sig_true, mu_true, sig_mf)
    kl_fwd_fwd = kl_mvn2d(mu_true, sig_true, mu_true, sig_fwd)
    kl_fwd_rev = kl_mvn2d(mu_true, sig_fwd,  mu_true, sig_true)

    real matrix S_emp
    real scalar rho_emp, var_ratio_mf_emp, mf_cov_ex, mf_cov_emp, fr_cov_emp
    S_emp = variance((z1c, z2c))
    rho_emp = S_emp[1,2] / sqrt(S_emp[1,1] * S_emp[2,2])
    var_ratio_mf_emp = (S_emp[1,1]*S_emp[2,2] - S_emp[1,2]^2) / (S_emp[1,1]*S_emp[2,2])
    mf_cov_ex  = 2*normal(z_crit * sqrt(1 - rho^2)) - 1
    mf_cov_emp = mean(abs(z1c :- mu_true[1]) :<= z_crit * sqrt(v1_mf))
    fr_cov_emp = mean(abs(z1c :- mu_true[1]) :<= z_crit * sd1)

    // Deterministic importance-weight diagnostics
    real scalar l00, l10, l11, ess_mf_frac, pareto_k_mf, m_tail
    real colvector u0, u1, q0, q1, log_r, w_mf, s_lr
    l00 = sqrt(sig_true[1])
    l10 = sig_true[2] / l00
    l11 = sqrt(sig_true[3] - l10^2)
    u0 = (z1c :- mu_true[1]) :/ l00
    u1 = ((z2c :- mu_true[2]) :- l10 :* u0) :/ l11
    q0 = mu_true[1] :+ sqrt(v1_mf) :* u0
    q1 = mu_true[2] :+ sqrt(v2_mf) :* u1
    log_r = log_mvn2d_vec(q0, q1, mu_true[1], mu_true[2], sig_true[1], sig_true[2], sig_true[3]) :-
            log_mvn2d_vec(q0, q1, mu_true[1], mu_true[2], v1_mf, 0, v2_mf)
    w_mf = exp(log_r :- max(log_r))
    ess_mf_frac = (sum(w_mf)^2 / sum(w_mf:^2)) / n_target
    s_lr = sort(log_r, 1)
    m_tail = max((round(0.20 * n_target), 10))
    pareto_k_mf = mean(s_lr[(n_target - m_tail + 1)..n_target] :- s_lr[n_target - m_tail])

    // --- PART 2: Asymmetric Bimodal Target ---
    real scalar w0_b, w1_b, d_m0, d_mix, dz_ratio, rev_hr, true_hr, emp_hr, emp_dz
    real rowvector mb0, mb1, sb0, sb1, mmix, dm0, dm1, smix
    w0_b = 0.65; w1_b = 0.35
    mb0 = (-1.80, -1.25); sb0 = (0.42,  0.16, 0.38)
    mb1 = ( 2.25,  1.95); sb1 = (0.58, -0.20, 0.50)
    mmix = w0_b :* mb0 :+ w1_b :* mb1
    dm0 = mb0 - mmix; dm1 = mb1 - mmix
    smix = (w0_b*(sb0[1]+dm0[1]^2) + w1_b*(sb1[1]+dm1[1]^2),
            w0_b*(sb0[2]+dm0[1]*dm0[2]) + w1_b*(sb1[2]+dm1[1]*dm1[2]),
            w0_b*(sb0[3]+dm0[2]^2) + w1_b*(sb1[3]+dm1[2]^2))
    d_m0  = w0_b*exp(log_mvn2d_vec(mb0[1], mb0[2], mb0[1], mb0[2], sb0[1], sb0[2], sb0[3])) +
            w1_b*exp(log_mvn2d_vec(mb0[1], mb0[2], mb1[1], mb1[2], sb1[1], sb1[2], sb1[3]))
    d_mix = w0_b*exp(log_mvn2d_vec(mmix[1], mmix[2], mb0[1], mb0[2], sb0[1], sb0[2], sb0[3])) +
            w1_b*exp(log_mvn2d_vec(mmix[1], mmix[2], mb1[1], mb1[2], sb1[1], sb1[2], sb1[3]))
    dz_ratio = d_m0 / d_mix
    rev_hr   = 1 - normal((0.5 - mb0[1]) / sqrt(sb0[1]))
    true_hr  = w0_b*(1 - normal((0.5 - mb0[1]) / sqrt(sb0[1]))) +
               w1_b*(1 - normal((0.5 - mb1[1]) / sqrt(sb1[1])))
    emp_hr   = mean(z1b :> 0.5)
    emp_dz   = mean((abs(z1b :- mmix[1]) :<= 0.6) :& (abs(z2b :- mmix[2]) :<= 0.6))

    // --- PART 3: Distribution-Shift Regression (Laplace + 5-Member Ensemble) ---
    real colvector x_tr, y_tr, res_i, z_var, alpha_lap, wt_lap, m_lap
    real matrix Phi_tr, S_init, S_var, S_lap, Phi_all
    real scalar LOG_CHI2
    LOG_CHI2 = 1.2703628454614782
    x_tr = select(x_all, sh_all :== 0)
    y_tr = select(y_all, sh_all :== 0)

    Phi_tr = basis_mat(x_tr, (-1.2, 0.0, 1.2), 0.85)
    S_init = ridge_S(Phi_tr, 0.25, J(n_train, 1, 1), 1)
    res_i  = y_tr - Phi_tr * (S_init * (Phi_tr' * y_tr))
    z_var  = log(rowmax((res_i:^2, J(n_train, 1, 0.02)))) :+ LOG_CHI2
    S_var  = ridge_S((J(n_train, 1, 1), x_tr), 1.0, J(n_train, 1, 1), 0)
    alpha_lap = S_var * ((J(n_train, 1, 1), x_tr)' * z_var)
    wt_lap = 1 :/ pred_ale_lin(alpha_lap, x_tr)
    S_lap  = ridge_S(Phi_tr, 0.25, wt_lap, 1)
    m_lap  = S_lap * ((Phi_tr :* wt_lap)' * y_tr)

    Phi_all = basis_mat(x_all, (-1.2, 0.0, 1.2), 0.85)
    real colvector lap_mu, lap_ale, lap_epi
    lap_mu  = Phi_all * m_lap
    lap_ale = pred_ale_lin(alpha_lap, x_all)
    lap_epi = rowsum((Phi_all * S_lap) :* Phi_all)

    // 5-Member Ensemble
    real rowvector ens_lams, ens_bws, c_m
    real matrix mu_mem, ale_mem, Phi_sub, S_m, S_am, S_wls, Phi_all_m
    real colvector idx0, keep_m, xs, ys, wm, rm, zm, am, wtm, wm_wls
    real scalar m, sc
    ens_lams = (0.08, 0.15, 0.25, 0.45, 0.80)
    ens_bws  = (0.70, 0.78, 0.86, 0.94, 1.02)
    mu_mem   = J(5, n_all, 0)
    ale_mem  = J(5, n_all, 0)
    idx0     = (0::(n_train - 1))

    for (m = 1; m <= 5; m++) {
        sc = 0.12 * ((m - 1) - 2)
        c_m = (-1.4 + sc, 0.0 + sc, 1.4 + sc)
        keep_m = (mod(idx0, 5) :!= (m - 1))
        xs = select(x_tr, keep_m)
        ys = select(y_tr, keep_m)
        Phi_sub = basis_mat(xs, c_m, ens_bws[m])
        S_m = ridge_S(Phi_sub, ens_lams[m], J(rows(xs), 1, 1), 1)
        wm  = S_m * (Phi_sub' * ys)
        rm  = ys - Phi_sub * wm
        zm  = log(rowmax((rm:^2, J(rows(xs), 1, 0.02)))) :+ LOG_CHI2
        S_am = ridge_S((J(rows(xs), 1, 1), xs), 1.0, J(rows(xs), 1, 1), 0)
        am   = S_am * ((J(rows(xs), 1, 1), xs)' * zm)
        wtm  = 1 :/ pred_ale_lin(am, xs)
        S_wls  = ridge_S(Phi_sub, ens_lams[m], wtm, 1)
        wm_wls = S_wls * ((Phi_sub :* wtm)' * ys)

        Phi_all_m = basis_mat(x_all, c_m, ens_bws[m])
        mu_mem[m, .]  = (Phi_all_m * wm_wls)'
        ale_mem[m, .] = pred_ale_lin(am, x_all)'
    }

    real colvector ens_mu, ens_ale, ens_epi, ens_tot, p_tot, p_ale
    ens_mu  = mean(mu_mem)'
    ens_ale = mean(ale_mem)'
    ens_epi = mean((mu_mem :- ens_mu'):^2)'
    ens_tot = ens_ale :+ ens_epi

    p_tot = 1 :- normal((1.8 :- ens_mu) :/ sqrt(ens_tot))
    p_ale = 1 :- normal((1.8 :- ens_mu) :/ sqrt(ens_ale))

    real scalar ale_id, epi_id, ale_ood, epi_ood, epi_ratio, epi_sh_id, epi_sh_ood
    real scalar l_epi_id, l_epi_ood, l_epi_ratio, id_rmse, ood_rmse
    real scalar id_cov_t, ood_cov_t, ood_cov_a, l_ood_cov, brier_t, brier_a
    ale_id    = mean(select(ens_ale, sh_all :== 0))
    epi_id    = mean(select(ens_epi, sh_all :== 0))
    ale_ood   = mean(select(ens_ale, sh_all :== 1))
    epi_ood   = mean(select(ens_epi, sh_all :== 1))
    epi_ratio = epi_ood / epi_id
    epi_sh_id  = epi_id  / (ale_id  + epi_id)
    epi_sh_ood = epi_ood / (ale_ood + epi_ood)

    l_epi_id    = mean(select(lap_epi, sh_all :== 0))
    l_epi_ood   = mean(select(lap_epi, sh_all :== 1))
    l_epi_ratio = l_epi_ood / l_epi_id

    id_rmse   = sqrt(mean((select(y_all, sh_all:==0) :- select(ens_mu, sh_all:==0)):^2))
    ood_rmse  = sqrt(mean((select(y_all, sh_all:==1) :- select(ens_mu, sh_all:==1)):^2))
    id_cov_t  = mean(abs(select(y_all, sh_all:==0) :- select(ens_mu, sh_all:==0)) :<= z_crit :* sqrt(select(ens_tot, sh_all:==0)))
    ood_cov_t = mean(abs(select(y_all, sh_all:==1) :- select(ens_mu, sh_all:==1)) :<= z_crit :* sqrt(select(ens_tot, sh_all:==1)))
    ood_cov_a = mean(abs(select(y_all, sh_all:==1) :- select(ens_mu, sh_all:==1)) :<= z_crit :* sqrt(select(ens_ale, sh_all:==1)))
    l_ood_cov = mean(abs(select(y_all, sh_all:==1) :- select(lap_mu, sh_all:==1)) :<= z_crit :* sqrt(select(lap_ale :+ lap_epi, sh_all:==1)))
    brier_t   = mean((select(p_tot, sh_all:==1) :- select(ev_all, sh_all:==1)):^2)
    brier_a   = mean((select(p_ale, sh_all:==1) :- select(ev_all, sh_all:==1)):^2)

    // --- PART 4: Risk-Coverage Curve ---
    real colvector ord
    ord = order((ens_epi, (1::n_all)), (1, 2))
    real rowvector abs_grid, rc_rmse, rc_brier, rc_auroc, rc_cov
    real scalar g, k_keep
    real colvector kept
    abs_grid = (0.00, 0.10, 0.20, 0.30, 0.40)
    rc_rmse = J(1, 5, 0); rc_brier = J(1, 5, 0); rc_auroc = J(1, 5, 0); rc_cov = J(1, 5, 0)
    for (g = 1; g <= 5; g++) {
        k_keep = round((1 - abs_grid[g]) * n_all)
        kept = ord[1..k_keep]
        rc_rmse[g]  = sqrt(mean((y_all[kept] :- ens_mu[kept]):^2))
        rc_brier[g] = mean((p_tot[kept] :- ev_all[kept]):^2)
        rc_auroc[g] = auroc_exact(p_tot[kept], ev_all[kept])
        rc_cov[g]   = mean(abs(y_all[kept] :- ens_mu[kept]) :<= z_crit :* sqrt(ens_tot[kept]))
    }

    // --- PART 5: Break It 1 ---
    real scalar br_vr90, br_sr90, br_mc90, br_jc90, br_mc93
    br_vr90 = 1 - 0.90^2
    br_sr90 = sqrt(br_vr90)
    br_mc90 = 2*normal(z_crit * br_sr90) - 1
    br_jc90 = joint_mfvi_cov(0.90, 0.95)
    br_mc93 = 2*normal(z_crit * sqrt(1 - 0.93^2)) - 1

    printf("MFVI var ratio exact = %8.6f (1 - rho^2 = %8.6f) | emp = %8.6f\n",
           var_ratio_mf_exact, 1 - rho^2, var_ratio_mf_emp)
    printf("KL(q_MF || p) = %8.6f | KL(p || q_FWD) = %8.6f | KL(q_FWD || p) = %8.6f\n",
           kl_mf_rev, kl_fwd_fwd, kl_fwd_rev)
    printf("Ensemble Epi Var: ID = %8.6f -> OOD = %8.6f (%.2fx)\n", epi_id, epi_ood, epi_ratio)
    printf("Risk-Coverage RMSE: 0%%=%.4f | 20%%=%.4f | 40%%=%.4f\n", rc_rmse[1], rc_rmse[3], rc_rmse[5])

    // Write outputs/out_stata.json for check_parity.py
    real scalar fh
    fh = fopen("outputs/out_stata.json", "w")
    fput(fh, "{")
    fput(fh, sprintf(`"  "n_target_2d": %g,"', n_target))
    fput(fh, sprintf(`"  "n_train_shift": %g,"', n_train))
    fput(fh, sprintf(`"  "n_ood_shift": %g,"', n_shift))
    fput(fh, sprintf(`"  "corr_rho_true": %10.6f,"', rho))
    fput(fh, sprintf(`"  "corr_rho_emp": %10.6f,"', rho_emp))
    fput(fh, sprintf(`"  "mfvi_v1_exact": %10.6f,"', v1_mf))
    fput(fh, sprintf(`"  "mfvi_v2_exact": %10.6f,"', v2_mf))
    fput(fh, sprintf(`"  "mfvi_var_ratio_exact": %10.6f,"', var_ratio_mf_exact))
    fput(fh, sprintf(`"  "mfvi_var_ratio_emp": %10.6f,"', var_ratio_mf_emp))
    fput(fh, sprintf(`"  "fwd_var_ratio_exact": %10.6f,"', var_ratio_fwd_exact))
    fput(fh, sprintf(`"  "kl_fullrank_rev": %10.6f,"', kl_fr_rev))
    fput(fh, sprintf(`"  "kl_mfvi_rev": %10.6f,"', kl_mf_rev))
    fput(fh, sprintf(`"  "kl_mfvi_fwd": %10.6f,"', kl_mf_fwd))
    fput(fh, sprintf(`"  "kl_fwd_fwd": %10.6f,"', kl_fwd_fwd))
    fput(fh, sprintf(`"  "kl_fwd_rev": %10.6f,"', kl_fwd_rev))
    fput(fh, sprintf(`"  "mfvi_cov95_exact_rho85": %10.6f,"', mf_cov_ex))
    fput(fh, sprintf(`"  "mfvi_cov95_emp_rho85": %10.6f,"', mf_cov_emp))
    fput(fh, sprintf(`"  "fullrank_cov95_emp_rho85": %10.6f,"', fr_cov_emp))
    fput(fh, sprintf(`"  "mfvi_is_ess_frac": %10.6f,"', ess_mf_frac))
    fput(fh, sprintf(`"  "mfvi_pareto_k_hill": %10.6f,"', pareto_k_mf))
    fput(fh, sprintf(`"  "bimod_fwd_mu1": %10.6f,"', mmix[1]))
    fput(fh, sprintf(`"  "bimod_fwd_mu2": %10.6f,"', mmix[2]))
    fput(fh, sprintf(`"  "bimod_fwd_var1": %10.6f,"', smix[1]))
    fput(fh, sprintf(`"  "bimod_fwd_var2": %10.6f,"', smix[3]))
    fput(fh, sprintf(`"  "bimod_deadzone_density_ratio": %10.6f,"', dz_ratio))
    fput(fh, sprintf(`"  "bimod_rev_mass_highrisk": %10.6f,"', rev_hr))
    fput(fh, sprintf(`"  "bimod_true_mass_highrisk": %10.6f,"', true_hr))
    fput(fh, sprintf(`"  "bimod_emp_mass_highrisk": %10.6f,"', emp_hr))
    fput(fh, sprintf(`"  "bimod_emp_deadzone_share": %10.6f,"', emp_dz))
    fput(fh, sprintf(`"  "ens_ale_var_id": %10.6f,"', ale_id))
    fput(fh, sprintf(`"  "ens_epi_var_id": %10.6f,"', epi_id))
    fput(fh, sprintf(`"  "ens_ale_var_ood": %10.6f,"', ale_ood))
    fput(fh, sprintf(`"  "ens_epi_var_ood": %10.6f,"', epi_ood))
    fput(fh, sprintf(`"  "ens_epi_ratio_ood_id": %10.6f,"', epi_ratio))
    fput(fh, sprintf(`"  "ens_epi_share_id": %10.6f,"', epi_sh_id))
    fput(fh, sprintf(`"  "ens_epi_share_ood": %10.6f,"', epi_sh_ood))
    fput(fh, sprintf(`"  "lap_epi_var_id": %10.6f,"', l_epi_id))
    fput(fh, sprintf(`"  "lap_epi_var_ood": %10.6f,"', l_epi_ood))
    fput(fh, sprintf(`"  "lap_epi_ratio_ood_id": %10.6f,"', l_epi_ratio))
    fput(fh, sprintf(`"  "ens_id_rmse": %10.6f,"', id_rmse))
    fput(fh, sprintf(`"  "ens_ood_rmse": %10.6f,"', ood_rmse))
    fput(fh, sprintf(`"  "ens_id_cov95_tot": %10.6f,"', id_cov_t))
    fput(fh, sprintf(`"  "ens_ood_cov95_tot": %10.6f,"', ood_cov_t))
    fput(fh, sprintf(`"  "ens_ood_cov95_ale_only": %10.6f,"', ood_cov_a))
    fput(fh, sprintf(`"  "lap_ood_cov95_tot": %10.6f,"', l_ood_cov))
    fput(fh, sprintf(`"  "ood_brier_tot": %10.6f,"', brier_t))
    fput(fh, sprintf(`"  "ood_brier_ale_only": %10.6f,"', brier_a))
    fput(fh, sprintf(`"  "rc_rmse_abs00": %10.6f,"', rc_rmse[1]))
    fput(fh, sprintf(`"  "rc_rmse_abs10": %10.6f,"', rc_rmse[2]))
    fput(fh, sprintf(`"  "rc_rmse_abs20": %10.6f,"', rc_rmse[3]))
    fput(fh, sprintf(`"  "rc_rmse_abs30": %10.6f,"', rc_rmse[4]))
    fput(fh, sprintf(`"  "rc_rmse_abs40": %10.6f,"', rc_rmse[5]))
    fput(fh, sprintf(`"  "rc_brier_abs00": %10.6f,"', rc_brier[1]))
    fput(fh, sprintf(`"  "rc_brier_abs20": %10.6f,"', rc_brier[3]))
    fput(fh, sprintf(`"  "rc_brier_abs40": %10.6f,"', rc_brier[5]))
    fput(fh, sprintf(`"  "rc_auroc_abs00": %10.6f,"', rc_auroc[1]))
    fput(fh, sprintf(`"  "rc_auroc_abs20": %10.6f,"', rc_auroc[3]))
    fput(fh, sprintf(`"  "rc_auroc_abs40": %10.6f,"', rc_auroc[5]))
    fput(fh, sprintf(`"  "rc_cov95_abs00": %10.6f,"', rc_cov[1]))
    fput(fh, sprintf(`"  "rc_cov95_abs30": %10.6f,"', rc_cov[4]))
    fput(fh, sprintf(`"  "rc_cov95_abs40": %10.6f,"', rc_cov[5]))
    fput(fh, sprintf(`"  "break_mfvi_var_ratio_rho90": %10.6f,"', br_vr90))
    fput(fh, sprintf(`"  "break_mfvi_sd_ratio_rho90": %10.6f,"', br_sr90))
    fput(fh, sprintf(`"  "break_mfvi_marg_cov95_rho90": %10.6f,"', br_mc90))
    fput(fh, sprintf(`"  "break_mfvi_joint_cov95_rho90": %10.6f,"', br_jc90))
    fput(fh, sprintf(`"  "break_mfvi_marg_cov95_rho93": %10.6f"', br_mc93))
    fput(fh, "}")
    fclose(fh)
}

run_mod30()
end

log close
