* ==============================================================================
* Module 14: Sensitivity Analysis, Calibration, Distribution Shift & HTE Policy
* Standalone Stata 17/18 + Mata Verification Script
* Reads:  ../../shared/dgp/mod14_sens_calib_hte.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
*
* Optional SSC packages demonstrated alongside built-in Stata/Mata parity code:
*   ssc install evalue
*   ssc install pmcalplot
*   ssc install dca
*
* pystata note (Stata 17+):
*   For Python-based causal forests (econml / grf) or conformal prediction
*   libraries (mapie) inside a Stata workflow, run `python query` and call
*   Python directly from Stata via `python:` blocks using `sfi.Data`.
* ==============================================================================

clear all
set more off
capture log close
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod14_sens_calib_hte.csv", clear
count
local N = r(N)

* ------------------------------------------------------------------------------
* 1. SENSITIVITY ANALYSIS: Manski Bounds, Modified Poisson RR, E-Value, OVB
* ------------------------------------------------------------------------------
qui summarize obs_treat
scalar p_a = r(mean)
qui count if obs_y_bin == 1 & obs_treat == 1
scalar p11 = r(N) / `N'
qui count if obs_y_bin == 1 & obs_treat == 0
scalar p10 = r(N) / `N'
scalar obs_rd_unadj = (p11 / p_a) - (p10 / (1 - p_a))
scalar obs_rr_unadj = (p11 / p_a) / (p10 / (1 - p_a))
scalar manski_ate_lo = p11 - p10 - p_a
scalar manski_ate_hi = p11 - p10 + (1 - p_a)
scalar manski_width  = manski_ate_hi - manski_ate_lo
scalar manski_mts_lo = obs_rd_unadj
scalar manski_mts_hi = manski_ate_hi

* Modified Poisson GLM with Huber-White sandwich SE (Zou 2004)
poisson obs_y_bin obs_treat obs_x1 obs_x2, vce(robust) irr
scalar b_tr = _b[obs_treat]
scalar s_tr = _se[obs_treat]
* Note: Stata vce(robust) multiplies HC0 by n/(n-1); exact HC0 matched in Mata below
scalar obs_adj_rr       = exp(b_tr)
scalar obs_adj_rr_ci_lo = exp(b_tr - 1.959964 * s_tr * sqrt((`N'-1)/`N'))
scalar obs_adj_rr_ci_hi = exp(b_tr + 1.959964 * s_tr * sqrt((`N'-1)/`N'))

scalar rr_star = cond(obs_adj_rr < 1, 1 / obs_adj_rr, obs_adj_rr)
scalar evalue_point = rr_star + sqrt(rr_star * (rr_star - 1))
scalar rr_ci_star = cond(obs_adj_rr_ci_hi < 1, 1 / obs_adj_rr_ci_hi, 1)
scalar evalue_ci = cond(obs_adj_rr_ci_hi < 1, rr_ci_star + sqrt(rr_ci_star * (rr_ci_star - 1)), 1)

* Optional SSC command cross-check (VanderWeele & Ding 2017):
*   evalue rr `=obs_adj_rr', ucl(`=obs_adj_rr_ci_hi')
capture noisily evalue rr `=obs_adj_rr', ucl(`=obs_adj_rr_ci_hi')

* Oracle Modified Poisson adjusting for unmeasured obs_u
poisson obs_y_bin obs_treat obs_x1 obs_x2 obs_u, vce(robust) irr
scalar obs_oracle_rr       = exp(_b[obs_treat])
scalar obs_oracle_rr_ci_lo = exp(_b[obs_treat] - 1.959964 * _se[obs_treat] * sqrt((`N'-1)/`N'))
scalar obs_oracle_rr_ci_hi = exp(_b[obs_treat] + 1.959964 * _se[obs_treat] * sqrt((`N'-1)/`N'))

* Cinelli-Hazlett (2020) OVB partial-R^2 sensitivity on continuous score obs_y_cont
regress obs_y_cont obs_treat obs_x1 obs_x2
scalar ovb_est = _b[obs_treat]
scalar ovb_se  = _se[obs_treat]
scalar ovb_t   = ovb_est / ovb_se
scalar df_ovb  = e(df_r)
scalar rss_y_dx = e(rss)
scalar ovb_r2_yd_x = (ovb_t^2) / (ovb_t^2 + df_ovb)
scalar fq = sqrt(ovb_r2_yd_x / (1 - ovb_r2_yd_x))
scalar ovb_rv_q = 0.5 * (sqrt(fq^4 + 4 * fq^2) - fq^2)
scalar f_qa = max(0, (abs(ovb_t) - 1.959964) / sqrt(df_ovb))
scalar ovb_rv_qa = 0.5 * (sqrt(f_qa^4 + 4 * f_qa^2) - f_qa^2)

regress obs_y_cont obs_treat obs_x1 obs_x2 obs_u
scalar ovb_oracle_est = _b[obs_treat]
scalar rss_y_dxu = e(rss)
scalar ovb_oracle_r2_yu_dx = (rss_y_dx - rss_y_dxu) / rss_y_dx

qui regress obs_treat obs_x1 obs_x2
scalar rss_d_x = e(rss)
qui regress obs_treat obs_x1 obs_x2 obs_u
scalar rss_d_xu = e(rss)
scalar ovb_oracle_r2_du_x = (rss_d_x - rss_d_xu) / rss_d_x
scalar ovb_bias_identity = ovb_se * sqrt((ovb_oracle_r2_yu_dx * ovb_oracle_r2_du_x / (1 - ovb_oracle_r2_du_x)) * df_ovb)
scalar ovb_bias_actual   = abs(ovb_est - ovb_oracle_est)

* ------------------------------------------------------------------------------
* 2. CALIBRATION, BRIER/MURPHY DECOMPOSITION, DISTRIBUTION SHIFT & DCA
* ------------------------------------------------------------------------------
logit sepsis_y age_z lactate_z sofa_z comorb_z if dev_role == "train", nolog
predict double p_sepsis, pr
gen double ell_sepsis = ln(p_sepsis / (1 - p_sepsis))

* Built-in Stata Brier & Sanders/Murphy calibration diagnostics
brier sepsis_y p_sepsis if dev_role == "test_A"
brier sepsis_y p_sepsis if dev_role == "test_B"

* Marginal risk predictions across hospital regimes via margins
margins, at(lactate_z=(-1 0 1 2))

* Cox calibration-in-the-large (intercept with offset) and calibration slope
logit sepsis_y if dev_role == "test_A", offset(ell_sepsis) nolog
scalar citl_A = _b[_cons]
logit sepsis_y if dev_role == "test_B", offset(ell_sepsis) nolog
scalar citl_B = _b[_cons]
logit sepsis_y ell_sepsis if dev_role == "test_A", nolog
scalar cslope_A = _b[ell_sepsis]
logit sepsis_y ell_sepsis if dev_role == "test_B", nolog
scalar cslope_B = _b[ell_sepsis]

* Recalibration on first 200 Hospital B patients (pid 1001..1200) -> eval on 1201..2000
logit sepsis_y ell_sepsis if hospital == 1 & patient_id <= 1200, nolog
gen double p_sepsis_rec = invlogit(_b[_cons] + _b[ell_sepsis] * ell_sepsis)

* Optional SSC calibration plot and Decision Curve Analysis (SVG export)
capture noisily pmcalplot p_sepsis sepsis_y if dev_role == "test_B", ci
capture noisily graph export "outputs/stata_figs/mod14_calplot_B.svg", replace
capture noisily dca sepsis_y p_sepsis p_sepsis_rec if hospital == 1 & patient_id > 1200, ///
    xstop(0.75) smooth
capture noisily graph export "outputs/stata_figs/mod14_dca_B.svg", replace

* Split Conformal Prediction on continuous severity score sev_y (alpha = 0.10)
regress sev_y age_z lactate_z sofa_z comorb_z if dev_role == "train"
predict double sev_hat, xb
gen double abs_res = abs(sev_y - sev_hat)

* ------------------------------------------------------------------------------
* 3. MATA EXACT ENGINE: Murphy Decomposition, Conformal, S/T/X/R/DR CATE, Qini
* ------------------------------------------------------------------------------
mata:
    // Helper: Ridge solve (unpenalized intercept col 1)
    real colvector ridge_fit(real matrix X, real colvector y, real scalar lam) {
        real matrix XtX
        real scalar p, j
        p = cols(X)
        XtX = cross(X, X)
        for (j = 2; j <= p; j++) XtX[j, j] = XtX[j, j] + lam
        return(invsym(XtX) * cross(X, y))
    }

    // Helper: Exact pairwise AUROC
    real scalar calc_auroc(real colvector y, real colvector s) {
        real colvector pos, neg
        real scalar i, j, wins
        pos = select(s, y :== 1)
        neg = select(s, y :== 0)
        wins = 0
        for (i = 1; i <= rows(pos); i++) {
            wins = wins + sum(pos[i] :> neg) + 0.5 * sum(pos[i] :== neg)
        }
        return(wins / (rows(pos) * rows(neg)))
    }

    // Helper: Fixed 10-bin Murphy decomposition + ECE + log-loss
    real rowvector calc_murphy(real colvector y, real colvector p) {
        real scalar n, ybar, brier, ll, rel, res, ece, unc, k, nk, fk, ok
        real colvector pc, bins, idx
        n = rows(y)
        ybar = mean(y)
        brier = mean((y :- p):^2)
        pc = rowmin((rowmax((p, J(n,1,1e-12))), J(n,1,1-1e-12)))
        ll = -mean(y :* ln(pc) :+ (1 :- y) :* ln(1 :- pc))
        bins = rowmin((floor(p :* 10), J(n,1,9)))
        rel = 0; res = 0; ece = 0
        for (k = 0; k <= 9; k++) {
            idx = selectindex(bins :== k)
            nk = rows(idx)
            if (nk == 0) continue
            fk = mean(p[idx])
            ok = mean(y[idx])
            rel = rel + (nk / n) * (fk - ok)^2
            res = res + (nk / n) * (ok - ybar)^2
            ece = ece + (nk / n) * abs(fk - ok)
        }
        unc = ybar * (1 - ybar)
        return((ybar, mean(p), brier, rel - res + unc, rel, res, unc, ece, ll))
    }

    // Load cohort vectors
    pid    = st_data(., "patient_id")
    hosp   = st_data(., "hospital")
    sepy   = st_data(., "sepsis_y")
    psep   = st_data(., "p_sepsis")
    prec   = st_data(., "p_sepsis_rec")
    ares   = st_data(., "abs_res")

    i_cal  = selectindex(pid :> 600 :& pid :<= 800)
    i_teA  = selectindex(pid :> 800 :& pid :<= 1000)
    i_teB  = selectindex(pid :> 1000)
    i_evB  = selectindex(pid :> 1200)

    mA = calc_murphy(sepy[i_teA], psep[i_teA])
    mB = calc_murphy(sepy[i_teB], psep[i_teB])
    mBr = calc_murphy(sepy[i_evB], psep[i_evB])
    mBc = calc_murphy(sepy[i_evB], prec[i_evB])

    st_numscalar("sepsis_prev_A", mA[1]);   st_numscalar("sepsis_prev_B", mB[1])
    st_numscalar("sepsis_mean_p_A", mA[2]); st_numscalar("sepsis_mean_p_B", mB[2])
    st_numscalar("auroc_A", calc_auroc(sepy[i_teA], psep[i_teA]))
    st_numscalar("auroc_B", calc_auroc(sepy[i_teB], psep[i_teB]))
    st_numscalar("brier_A", mA[3]);         st_numscalar("brier_B", mB[3])
    st_numscalar("brier_bin_A", mA[4]);     st_numscalar("brier_bin_B", mB[4])
    st_numscalar("murphy_rel_A", mA[5]);    st_numscalar("murphy_res_A", mA[6]); st_numscalar("murphy_unc_A", mA[7])
    st_numscalar("murphy_rel_B", mB[5]);    st_numscalar("murphy_res_B", mB[6]); st_numscalar("murphy_unc_B", mB[7])
    st_numscalar("ece_A", mA[8]);           st_numscalar("ece_B", mB[8])
    st_numscalar("logloss_A", mA[9]);       st_numscalar("logloss_B", mB[9])
    st_numscalar("auroc_B_eval_raw", calc_auroc(sepy[i_evB], psep[i_evB]))
    st_numscalar("auroc_B_eval_rec", calc_auroc(sepy[i_evB], prec[i_evB]))
    st_numscalar("brier_B_eval_raw", mBr[3]); st_numscalar("brier_B_eval_rec", mBc[3])
    st_numscalar("murphy_rel_B_eval_raw", mBr[5]); st_numscalar("murphy_rel_B_eval_rec", mBc[5])
    st_numscalar("ece_B_eval_raw", mBr[8]); st_numscalar("ece_B_eval_rec", mBc[8])

    // DCA net benefit at pt = 0.35 on eval_B
    pt = 0.35
    yeB = sepy[i_evB]; prB = psep[i_evB]; pcB = prec[i_evB]; neB = rows(yeB)
    st_numscalar("dca_nb_B_raw_35", sum(prB :>= pt :& yeB :== 1)/neB - (sum(prB :>= pt :& yeB :== 0)/neB)*(pt/(1-pt)))
    st_numscalar("dca_nb_B_rec_35", sum(pcB :>= pt :& yeB :== 1)/neB - (sum(pcB :>= pt :& yeB :== 0)/neB)*(pt/(1-pt)))
    st_numscalar("dca_nb_B_all_35", mean(yeB) - (1 - mean(yeB))*(pt/(1-pt)))

    // Split conformal quantile at k = ceil((200 + 1) * 0.90) = 181
    s_cal = sort(ares[i_cal], 1)
    q90 = s_cal[ceil((rows(s_cal) + 1) * 0.90)]
    st_numscalar("conf_q90", q90)
    st_numscalar("conf_width90", 2 * q90)
    st_numscalar("conf_cov_A", mean(ares[i_teA] :<= q90))
    st_numscalar("conf_cov_B", mean(ares[i_teB] :<= q90))

    // HTE / CATE Meta-Learners (S, T, X, R, DR) on honest train (pid<=1000) / eval (pid>1000)
    xb  = st_data(., "x_bio")
    xl  = st_data(., "x_lvef")
    xr  = st_data(., "x_renal")
    w   = st_data(., "rct_w")
    y   = st_data(., "rct_y")
    tau = st_data(., "true_tau")

    Phi = (J(rows(y), 1, 1), xb, xl, xr, xb:^2, xl:^2, xb :* xl)
    i_tr = selectindex(pid :<= 1000)
    i_ev = selectindex(pid :> 1000)
    Phi_tr = Phi[i_tr, .]; y_tr = y[i_tr]; w_tr = w[i_tr]; pid_tr = pid[i_tr]
    Phi_ev = Phi[i_ev, .]; y_ev = y[i_ev]; w_ev = w[i_ev]; tau_ev = tau[i_ev]; pid_ev = pid[i_ev]
    lam = 5.0

    // Overall RCT ATE
    p1r = mean(select(y, w :== 1)); p0r = mean(select(y, w :== 0))
    n1r = sum(w :== 1); n0r = sum(w :== 0)
    st_numscalar("rct_ate_all", p1r - p0r)
    st_numscalar("rct_se_all", sqrt(p1r*(1-p1r)/n1r + p0r*(1-p0r)/n0r))
    st_numscalar("rct_true_ate", mean(tau))
    st_numscalar("rct_true_tau_min", min(tau))
    st_numscalar("rct_true_tau_max", max(tau))

    // S-Learner
    Xs_tr = (Phi_tr, w_tr, Phi_tr[., 2..7] :* w_tr)
    bs = ridge_fit(Xs_tr, y_tr, lam)
    tau_s = bs[8] :+ Phi_ev[., 2..7] * bs[9..14]

    // T-Learner & X-Learner
    t1 = selectindex(w_tr :== 1); t0 = selectindex(w_tr :== 0)
    bt1 = ridge_fit(Phi_tr[t1, .], y_tr[t1], lam)
    bt0 = ridge_fit(Phi_tr[t0, .], y_tr[t0], lam)
    tau_t = Phi_ev * (bt1 - bt0)

    d1_imp = y_tr[t1] - Phi_tr[t1, .] * bt0
    d0_imp = Phi_tr[t0, .] * bt1 - y_tr[t0]
    bx1 = ridge_fit(Phi_tr[t1, .], d1_imp, lam)
    bx0 = ridge_fit(Phi_tr[t0, .], d0_imp, lam)
    etr = mean(w_tr)
    tau_x = etr * (Phi_ev * bx0) + (1 - etr) * (Phi_ev * bx1)

    // 2-fold deterministic cross-fitting on train (pid <= 500 vs > 500)
    m_cf = J(rows(y_tr), 1, 0); e_cf = J(rows(y_tr), 1, 0)
    u1_cf = J(rows(y_tr), 1, 0); u0_cf = J(rows(y_tr), 1, 0)
    for (fold = 0; fold <= 1; fold++) {
        fi = selectindex((pid_tr :> 500) :!= fold)
        vi = selectindex((pid_tr :> 500) :== fold)
        bm = ridge_fit(Phi_tr[fi, .], y_tr[fi], lam)
        ef = mean(w_tr[fi])
        f1 = select(fi, w_tr[fi] :== 1); f0 = select(fi, w_tr[fi] :== 0)
        b1f = ridge_fit(Phi_tr[f1, .], y_tr[f1], lam)
        b0f = ridge_fit(Phi_tr[f0, .], y_tr[f0], lam)
        m_cf[vi] = Phi_tr[vi, .] * bm
        e_cf[vi] = J(rows(vi), 1, ef)
        u1_cf[vi] = Phi_tr[vi, .] * b1f
        u0_cf[vi] = Phi_tr[vi, .] * b0f
    }

    // R-Learner & DR-Learner
    yt = y_tr - m_cf; wt = w_tr - e_cf
    br = ridge_fit(Phi_tr :* wt, yt, lam)
    tau_r = Phi_ev * br

    psi_dr = (u1_cf - u0_cf) + (w_tr :* (y_tr - u1_cf)) :/ e_cf - ((1 :- w_tr) :* (y_tr - u0_cf)) :/ (1 :- e_cf)
    bdr = ridge_fit(Phi_tr, psi_dr, lam)
    tau_dr = Phi_ev * bdr

    st_numscalar("pehe_s",  sqrt(mean((tau_s  - tau_ev):^2)))
    st_numscalar("pehe_t",  sqrt(mean((tau_t  - tau_ev):^2)))
    st_numscalar("pehe_x",  sqrt(mean((tau_x  - tau_ev):^2)))
    st_numscalar("pehe_r",  sqrt(mean((tau_r  - tau_ev):^2)))
    st_numscalar("pehe_dr", sqrt(mean((tau_dr - tau_ev):^2)))

    // Qini & AUTOC on eval
    real rowvector qini_autoc(real colvector yv, real colvector wv, real colvector th, real colvector pv) {
        real scalar nn, eh, ah
        real colvector gam, ord, cg, rk, tk, qk
        nn = rows(yv); eh = mean(wv)
        gam = (wv :* yv) :/ eh - ((1 :- wv) :* yv) :/ (1 - eh)
        ah = mean(gam)
        ord = order((-th, pv), (1, 2))
        cg = runningsum(gam[ord])
        rk = (1::nn)
        tk = (cg :/ rk) :- ah
        qk = (cg :/ nn) :- (rk :/ nn) :* ah
        return((mean(qk), mean(tk)))
    }

    qaR = qini_autoc(y_ev, w_ev, tau_r, pid_ev)
    qaD = qini_autoc(y_ev, w_ev, tau_dr, pid_ev)
    qaO = qini_autoc(y_ev, w_ev, tau_ev, pid_ev)
    st_numscalar("qini_r", qaR[1]);      st_numscalar("autoc_r", qaR[2])
    st_numscalar("qini_dr", qaD[1]);     st_numscalar("autoc_dr", qaD[2])
    st_numscalar("qini_oracle", qaO[1]); st_numscalar("autoc_oracle", qaO[2])

    // Policy learning (treat iff tau_r > 0)
    eev = mean(w_ev)
    pir = (tau_r :> 0)
    v_none = mean(select(y_ev, w_ev :== 0))
    v_all  = mean(select(y_ev, w_ev :== 1))
    v_cate = mean((pir :* w_ev :* y_ev :/ eev) + ((1 :- pir) :* (1 :- w_ev) :* y_ev :/ (1 - eev)))
    st_numscalar("policy_treat_frac", mean(pir))
    st_numscalar("policy_val_none", v_none)
    st_numscalar("policy_val_all", v_all)
    st_numscalar("policy_val_cate", v_cate)
    st_numscalar("policy_gain_vs_all", v_cate - v_all)

    // Honest tertiles on eval
    ord_asc = order((tau_r, pid_ev), (1, 2))
    bi = ord_asc[1..333]; ti = ord_asc[(rows(ord_asc)-332)..rows(ord_asc)]
    st_numscalar("honest_bot_tertile_ate", mean(select(y_ev[bi], w_ev[bi] :== 1)) - mean(select(y_ev[bi], w_ev[bi] :== 0)))
    st_numscalar("honest_top_tertile_ate", mean(select(y_ev[ti], w_ev[ti] :== 1)) - mean(select(y_ev[ti], w_ev[ti] :== 0)))

    // Break-It: 12 unadjusted noise subgroup tests on train -> evaluate cherry-picked winner on eval
    best_j = 1; best_p = 2.0; best_tr_diff = 0.0; n_sig = 0
    for (j = 1; j <= 12; j++) {
        zn = st_data(., "z_noise" + strofreal(j))
        s1 = selectindex(pid :<= 1000 :& zn :== 1 :& w :== 1)
        s0 = selectindex(pid :<= 1000 :& zn :== 1 :& w :== 0)
        m1 = mean(y[s1]); m0 = mean(y[s0])
        dfj = m1 - m0
        sej = sqrt(m1*(1-m1)/rows(s1) + m0*(1-m0)/rows(s0))
        pvj = 2 * normal(-abs(dfj / sej))
        if (pvj < 0.05) n_sig = n_sig + 1
        if (pvj < best_p) {
            best_p = pvj; best_j = j; best_tr_diff = dfj
        }
    }
    zb = st_data(., "z_noise" + strofreal(best_j))
    e1 = selectindex(pid :> 1000 :& zb :== 1 :& w :== 1)
    e0 = selectindex(pid :> 1000 :& zb :== 1 :& w :== 0)
    em1 = mean(y[e1]); em0 = mean(y[e0])
    ediff = em1 - em0
    ese = sqrt(em1*(1-em1)/rows(e1) + em0*(1-em0)/rows(e0))
    st_numscalar("break_n_sig_noise_tr", n_sig)
    st_numscalar("break_best_noise_idx", best_j)
    st_numscalar("break_train_diff", best_tr_diff)
    st_numscalar("break_train_p", best_p)
    st_numscalar("break_eval_diff", ediff)
    st_numscalar("break_eval_p", 2 * normal(-abs(ediff / ese)))
end

* Write parity JSON outputs/out_stata.json
file open fh using "outputs/out_stata.json", write replace
file write fh "{" _n
file write fh `"  "n": `N',"' _n
file write fh `"  "obs_rd_unadj": `=string(obs_rd_unadj, "%12.6f")',"' _n
file write fh `"  "obs_rr_unadj": `=string(obs_rr_unadj, "%12.6f")',"' _n
file write fh `"  "manski_ate_lo": `=string(manski_ate_lo, "%12.6f")',"' _n
file write fh `"  "manski_ate_hi": `=string(manski_ate_hi, "%12.6f")',"' _n
file write fh `"  "manski_width": `=string(manski_width, "%12.6f")',"' _n
file write fh `"  "manski_mts_lo": `=string(manski_mts_lo, "%12.6f")',"' _n
file write fh `"  "manski_mts_hi": `=string(manski_mts_hi, "%12.6f")',"' _n
file write fh `"  "obs_adj_rr": `=string(obs_adj_rr, "%12.6f")',"' _n
file write fh `"  "obs_adj_rr_ci_lo": `=string(obs_adj_rr_ci_lo, "%12.6f")',"' _n
file write fh `"  "obs_adj_rr_ci_hi": `=string(obs_adj_rr_ci_hi, "%12.6f")',"' _n
file write fh `"  "evalue_point": `=string(evalue_point, "%12.6f")',"' _n
file write fh `"  "evalue_ci": `=string(evalue_ci, "%12.6f")',"' _n
file write fh `"  "obs_oracle_rr": `=string(obs_oracle_rr, "%12.6f")',"' _n
file write fh `"  "obs_oracle_rr_ci_lo": `=string(obs_oracle_rr_ci_lo, "%12.6f")',"' _n
file write fh `"  "obs_oracle_rr_ci_hi": `=string(obs_oracle_rr_ci_hi, "%12.6f")',"' _n
file write fh `"  "ovb_est": `=string(ovb_est, "%12.6f")',"' _n
file write fh `"  "ovb_se": `=string(ovb_se, "%12.6f")',"' _n
file write fh `"  "ovb_t": `=string(ovb_t, "%12.6f")',"' _n
file write fh `"  "ovb_r2_yd_x": `=string(ovb_r2_yd_x, "%12.6f")',"' _n
file write fh `"  "ovb_rv_q": `=string(ovb_rv_q, "%12.6f")',"' _n
file write fh `"  "ovb_rv_qa": `=string(ovb_rv_qa, "%12.6f")',"' _n
file write fh `"  "ovb_oracle_est": `=string(ovb_oracle_est, "%12.6f")',"' _n
file write fh `"  "ovb_oracle_r2_du_x": `=string(ovb_oracle_r2_du_x, "%12.6f")',"' _n
file write fh `"  "ovb_oracle_r2_yu_dx": `=string(ovb_oracle_r2_yu_dx, "%12.6f")',"' _n
file write fh `"  "ovb_bias_identity": `=string(ovb_bias_identity, "%12.6f")',"' _n
file write fh `"  "ovb_bias_actual": `=string(ovb_bias_actual, "%12.6f")',"' _n
file write fh `"  "sepsis_prev_A": `=string(sepsis_prev_A, "%12.6f")',"' _n
file write fh `"  "sepsis_prev_B": `=string(sepsis_prev_B, "%12.6f")',"' _n
file write fh `"  "sepsis_mean_p_A": `=string(sepsis_mean_p_A, "%12.6f")',"' _n
file write fh `"  "sepsis_mean_p_B": `=string(sepsis_mean_p_B, "%12.6f")',"' _n
file write fh `"  "auroc_A": `=string(auroc_A, "%12.6f")',"' _n
file write fh `"  "auroc_B": `=string(auroc_B, "%12.6f")',"' _n
file write fh `"  "brier_A": `=string(brier_A, "%12.6f")',"' _n
file write fh `"  "brier_B": `=string(brier_B, "%12.6f")',"' _n
file write fh `"  "brier_bin_A": `=string(brier_bin_A, "%12.6f")',"' _n
file write fh `"  "brier_bin_B": `=string(brier_bin_B, "%12.6f")',"' _n
file write fh `"  "murphy_rel_A": `=string(murphy_rel_A, "%12.6f")',"' _n
file write fh `"  "murphy_res_A": `=string(murphy_res_A, "%12.6f")',"' _n
file write fh `"  "murphy_unc_A": `=string(murphy_unc_A, "%12.6f")',"' _n
file write fh `"  "murphy_rel_B": `=string(murphy_rel_B, "%12.6f")',"' _n
file write fh `"  "murphy_res_B": `=string(murphy_res_B, "%12.6f")',"' _n
file write fh `"  "murphy_unc_B": `=string(murphy_unc_B, "%12.6f")',"' _n
file write fh `"  "ece_A": `=string(ece_A, "%12.6f")',"' _n
file write fh `"  "ece_B": `=string(ece_B, "%12.6f")',"' _n
file write fh `"  "logloss_A": `=string(logloss_A, "%12.6f")',"' _n
file write fh `"  "logloss_B": `=string(logloss_B, "%12.6f")',"' _n
file write fh `"  "citl_A": `=string(citl_A, "%12.6f")',"' _n
file write fh `"  "citl_B": `=string(citl_B, "%12.6f")',"' _n
file write fh `"  "cslope_A": `=string(cslope_A, "%12.6f")',"' _n
file write fh `"  "cslope_B": `=string(cslope_B, "%12.6f")',"' _n
file write fh `"  "auroc_B_eval_raw": `=string(auroc_B_eval_raw, "%12.6f")',"' _n
file write fh `"  "auroc_B_eval_rec": `=string(auroc_B_eval_rec, "%12.6f")',"' _n
file write fh `"  "brier_B_eval_raw": `=string(brier_B_eval_raw, "%12.6f")',"' _n
file write fh `"  "brier_B_eval_rec": `=string(brier_B_eval_rec, "%12.6f")',"' _n
file write fh `"  "murphy_rel_B_eval_raw": `=string(murphy_rel_B_eval_raw, "%12.6f")',"' _n
file write fh `"  "murphy_rel_B_eval_rec": `=string(murphy_rel_B_eval_rec, "%12.6f")',"' _n
file write fh `"  "ece_B_eval_raw": `=string(ece_B_eval_raw, "%12.6f")',"' _n
file write fh `"  "ece_B_eval_rec": `=string(ece_B_eval_rec, "%12.6f")',"' _n
file write fh `"  "dca_nb_B_raw_35": `=string(dca_nb_B_raw_35, "%12.6f")',"' _n
file write fh `"  "dca_nb_B_rec_35": `=string(dca_nb_B_rec_35, "%12.6f")',"' _n
file write fh `"  "dca_nb_B_all_35": `=string(dca_nb_B_all_35, "%12.6f")',"' _n
file write fh `"  "conf_q90": `=string(conf_q90, "%12.6f")',"' _n
file write fh `"  "conf_width90": `=string(conf_width90, "%12.6f")',"' _n
file write fh `"  "conf_cov_A": `=string(conf_cov_A, "%12.6f")',"' _n
file write fh `"  "conf_cov_B": `=string(conf_cov_B, "%12.6f")',"' _n
file write fh `"  "rct_ate_all": `=string(rct_ate_all, "%12.6f")',"' _n
file write fh `"  "rct_se_all": `=string(rct_se_all, "%12.6f")',"' _n
file write fh `"  "rct_true_ate": `=string(rct_true_ate, "%12.6f")',"' _n
file write fh `"  "rct_true_tau_min": `=string(rct_true_tau_min, "%12.6f")',"' _n
file write fh `"  "rct_true_tau_max": `=string(rct_true_tau_max, "%12.6f")',"' _n
file write fh `"  "pehe_s": `=string(pehe_s, "%12.6f")',"' _n
file write fh `"  "pehe_t": `=string(pehe_t, "%12.6f")',"' _n
file write fh `"  "pehe_x": `=string(pehe_x, "%12.6f")',"' _n
file write fh `"  "pehe_r": `=string(pehe_r, "%12.6f")',"' _n
file write fh `"  "pehe_dr": `=string(pehe_dr, "%12.6f")',"' _n
file write fh `"  "qini_r": `=string(qini_r, "%12.6f")',"' _n
file write fh `"  "autoc_r": `=string(autoc_r, "%12.6f")',"' _n
file write fh `"  "qini_dr": `=string(qini_dr, "%12.6f")',"' _n
file write fh `"  "autoc_dr": `=string(autoc_dr, "%12.6f")',"' _n
file write fh `"  "qini_oracle": `=string(qini_oracle, "%12.6f")',"' _n
file write fh `"  "autoc_oracle": `=string(autoc_oracle, "%12.6f")',"' _n
file write fh `"  "policy_treat_frac": `=string(policy_treat_frac, "%12.6f")',"' _n
file write fh `"  "policy_val_none": `=string(policy_val_none, "%12.6f")',"' _n
file write fh `"  "policy_val_all": `=string(policy_val_all, "%12.6f")',"' _n
file write fh `"  "policy_val_cate": `=string(policy_val_cate, "%12.6f")',"' _n
file write fh `"  "policy_gain_vs_all": `=string(policy_gain_vs_all, "%12.6f")',"' _n
file write fh `"  "honest_bot_tertile_ate": `=string(honest_bot_tertile_ate, "%12.6f")',"' _n
file write fh `"  "honest_top_tertile_ate": `=string(honest_top_tertile_ate, "%12.6f")',"' _n
file write fh `"  "break_n_sig_noise_tr": `=break_n_sig_noise_tr',"' _n
file write fh `"  "break_best_noise_idx": `=break_best_noise_idx',"' _n
file write fh `"  "break_train_diff": `=string(break_train_diff, "%12.6f")',"' _n
file write fh `"  "break_train_p": `=string(break_train_p, "%12.6f")',"' _n
file write fh `"  "break_eval_diff": `=string(break_eval_diff, "%12.6f")',"' _n
file write fh `"  "break_eval_p": `=string(break_eval_p, "%12.6f")"' _n
file write fh "}" _n
file close fh

log close
