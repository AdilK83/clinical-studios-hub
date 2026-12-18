* ==============================================================================
* Module 21: Deep Learning Foundations for Clinical Data
* Standalone Stata 17/18 + Mata Verification Script
* Reads:  ../../shared/dgp/mod21_deep_learning.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
*
* Note on Stata + PyTorch/Python interoperability (Stata 17+):
*   Built-in Mata implements exact 2-layer ReLU MLP matrix backpropagation,
*   scaled dot-product self-attention, and Newton-Raphson temperature scaling
*   with zero external dependencies. For large clinical neural networks, Stata 17+
*   supports `python:` blocks via `sfi.Data` to call PyTorch directly.
* ==============================================================================

clear all
set more off
capture log close
cap mkdir "outputs"
cap mkdir "outputs/stata_figs"
log using "outputs/stata_log.txt", text replace

import delimited "../../shared/dgp/mod21_deep_learning.csv", clear
count

* ------------------------------------------------------------------------------
* 1. LINEAR OLS & HARRELL'S 4-KNOT RESTRICTED CUBIC SPLINE (CURVE BENCHMARK)
* ------------------------------------------------------------------------------
gen double tp1 = max(0, x_bio - (-1.65))^3
gen double tp2 = max(0, x_bio - (-0.45))^3
gen double tp3 = max(0, x_bio - ( 0.45))^3
gen double tp4 = max(0, x_bio - ( 1.65))^3
scalar denom_rcs = (1.65 - (-1.65))^2
gen double rcs_s1 = (tp1 - tp3 * (1.65 - (-1.65)) / (1.65 - 0.45) + tp4 * (0.45 - (-1.65)) / (1.65 - 0.45)) / denom_rcs
gen double rcs_s2 = (tp2 - tp3 * (1.65 - (-0.45)) / (1.65 - 0.45) + tp4 * (0.45 - (-0.45)) / (1.65 - 0.45)) / denom_rcs

regress y_obs x_bio if curve_split == "train"
predict double yhat_ols, xb

regress y_obs x_bio rcs_s1 rcs_s2 if curve_split == "train"
predict double yhat_rcs, xb

* ------------------------------------------------------------------------------
* 2. TEMPERATURE SCALING VIA ZERO-INTERCEPT LOGIT (EXACT NEWTON-RAPHSON)
* ------------------------------------------------------------------------------
logit calib_y nn_logit_z if calib_split == "val", nocons nolog
scalar alpha_opt = _b[nn_logit_z]
scalar cal_opt_T = 1 / alpha_opt
display "Optimal Temperature T* = " %9.6f cal_opt_T

gen double p_pre   = invlogit(nn_logit_z)
gen double p_post  = invlogit(nn_logit_z / cal_opt_T)
gen double p_break = invlogit(nn_logit_z / 0.4)

roctab calib_y p_pre  if calib_split == "test"
scalar cal_pre_auroc = r(area)
roctab calib_y p_post if calib_split == "test"
scalar cal_post_auroc = r(area)
roctab calib_y p_break if calib_split == "test"
scalar cal_break_auroc = r(area)

* ------------------------------------------------------------------------------
* 3. MATA: 2-LAYER ReLU MLP BACKPROP, SELF-ATTENTION (d_k=4, 64) & JSON EXPORT
* ------------------------------------------------------------------------------
mata:
void run_mod21_mata() {
    // Load curve train/test vectors
    st_view(x_tr=., ., "x_bio", "curve_tr_mask")
    st_view(y_tr=., ., "y_obs", "curve_tr_mask")
    st_view(x_te=., ., "x_bio", "curve_te_mask")
    st_view(y_te=., ., "y_obs", "curve_te_mask")
    st_view(ols_tr=., ., "yhat_ols", "curve_tr_mask")
    st_view(ols_te=., ., "yhat_ols", "curve_te_mask")
    st_view(rcs_tr=., ., "yhat_rcs", "curve_tr_mask")
    st_view(rcs_te=., ., "yhat_rcs", "curve_te_mask")

    n_tr = rows(x_tr)
    ols_mse_train = mean((y_tr :- ols_tr):^2)
    ols_mse_test  = mean((y_te :- ols_te):^2)
    ols_r2_test   = 1 - sum((y_te :- ols_te):^2) / sum((y_te :- mean(y_te)):^2)

    rcs_mse_train = mean((y_tr :- rcs_tr):^2)
    rcs_mse_test  = mean((y_te :- rcs_te):^2)
    rcs_r2_test   = 1 - sum((y_te :- rcs_te):^2) / sum((y_te :- mean(y_te)):^2)

    // 2-Layer ReLU MLP (1 -> 8 -> 1), shared fixed initial weights
    W1 = (-1.20, -0.95, -0.75, -0.50, 0.50, 0.75, 0.95, 1.25)
    b1 = (-1.40, -0.60,  0.15,  0.65, 0.65, 0.15, -0.55, -1.35)
    W2 = ( 0.35 \  0.30 \ 0.25 \ 0.20 \ 0.20 \ 0.25 \ 0.35 \ 0.45)
    b2 = -0.30
    lr = 0.04

    mlp_init_mse_train = .
    mlp_init_grad_w1_norm = .
    mlp_init_grad_w2_norm = .

    for (ep = 1; ep <= 1500; ep++) {
        Z1   = (x_tr * W1) :+ b1
        A1   = Z1 :* (Z1 :> 0)
        yhat = (A1 * W2) :+ b2
        loss = mean((yhat :- y_tr):^2)

        d2      = (2 / n_tr) :* (yhat :- y_tr)
        grad_W2 = A1' * d2
        grad_b2 = sum(d2)
        d1      = (d2 * W2') :* (Z1 :> 0)
        grad_W1 = x_tr' * d1
        grad_b1 = colsum(d1)

        if (ep == 1) {
            mlp_init_mse_train    = loss
            mlp_init_grad_w1_norm = sqrt(sum(grad_W1:^2))
            mlp_init_grad_w2_norm = sqrt(sum(grad_W2:^2))
        }
        W1 = W1 :- lr :* grad_W1
        b1 = b1 :- lr :* grad_b1
        W2 = W2 :- lr :* grad_W2
        b2 = b2 -  lr *  grad_b2
    }

    Z1_tr = (x_tr * W1) :+ b1
    mlp_pred_tr = ((Z1_tr :* (Z1_tr :> 0)) * W2) :+ b2
    Z1_te = (x_te * W1) :+ b1
    mlp_pred_te = ((Z1_te :* (Z1_te :> 0)) * W2) :+ b2

    mlp_final_mse_train  = mean((y_tr :- mlp_pred_tr):^2)
    mlp_final_mse_test   = mean((y_te :- mlp_pred_te):^2)
    mlp_final_r2_test    = 1 - sum((y_te :- mlp_pred_te):^2) / sum((y_te :- mean(y_te)):^2)
    mlp_vs_rcs_rmse_test = sqrt(mean((rcs_te :- mlp_pred_te):^2))

    // Store MLP test predictions for SVG plot
    st_store(., "yhat_mlp", "curve_te_mask", mlp_pred_te)

    // ------------------------------------------------------------------
    // Scaled Dot-Product Self-Attention (d_k = 4 and d_k = 64)
    // ------------------------------------------------------------------
    st_view(X_icu=., ., ("icu_hr_z", "icu_map_z", "icu_lactate_z", "icu_spo2_z"), "icu_mask")
    W_Q = ( 0.28, -0.14,  0.21, -0.10 \
           -0.18,  0.32, -0.14,  0.18 \
            0.25, -0.21,  0.34, -0.19 \
           -0.16,  0.19, -0.18,  0.30)
    W_K = ( 0.26, -0.12,  0.23, -0.09 \
           -0.19,  0.30, -0.16,  0.19 \
            0.28, -0.18,  0.32, -0.21 \
           -0.14,  0.21, -0.16,  0.28)
    W_V = ( 0.60,  0.10,  0.30, -0.20 \
           -0.40,  0.70, -0.20,  0.30 \
            0.50, -0.30,  0.80, -0.40 \
           -0.20,  0.40, -0.30,  0.70)

    Q4 = X_icu * W_Q
    K4 = X_icu * W_K
    V4 = X_icu * W_V

    // Helper inline computation for scaled & unscaled
    r4_sc = attn_eval(Q4, K4, V4, 1)
    r4_un = attn_eval(Q4, K4, V4, 0)

    // High-dimensional d_k = 64 stress test
    Q64 = J(6, 64, 0); K64 = J(6, 64, 0); V64 = J(6, 64, 0)
    s2 = sqrt(2)
    for (t = 1; t <= 6; t++) {
        for (j = 1; j <= 64; j++) {
            cx = mod(j - 1, 4) + 1
            Q64[t, j] = s2 * sin(0.7 * t + 0.31 * j + 0.5 * X_icu[t, cx])
            K64[t, j] = s2 * cos(0.7 * t + 0.31 * j - 0.5 * X_icu[t, cx])
            V64[t, j] = sin(0.4 * t + 0.19 * j)
        }
    }
    r64_sc = attn_eval(Q64, K64, V64, 1)
    r64_un = attn_eval(Q64, K64, V64, 0)

    // Calibration metrics on val & test
    st_view(z_val=., ., "nn_logit_z", "cal_val_mask")
    st_view(y_val=., ., "calib_y",    "cal_val_mask")
    st_view(z_tst=., ., "nn_logit_z", "cal_tst_mask")
    st_view(y_tst=., ., "calib_y",    "cal_tst_mask")

    T_opt = st_numscalar("cal_opt_T")
    p_pre   = invlogit(z_tst)
    p_post  = invlogit(z_tst :/ T_opt)
    p_break = invlogit(z_tst :/ 0.4)

    cal_val_pre_nll  = bin_nll(z_val, y_val, 1.0)
    cal_val_post_nll = bin_nll(z_val, y_val, T_opt)
    cal_pre_nll      = bin_nll(z_tst, y_tst, 1.0)
    cal_post_nll     = bin_nll(z_tst, y_tst, T_opt)
    cal_break_nll    = bin_nll(z_tst, y_tst, 0.4)
    cal_pre_brier    = mean((p_pre   :- y_tst):^2)
    cal_post_brier   = mean((p_post  :- y_tst):^2)
    cal_break_brier  = mean((p_break :- y_tst):^2)
    cal_pre_ece      = calc_ece(p_pre,   y_tst)
    cal_post_ece     = calc_ece(p_post,  y_tst)
    cal_break_ece    = calc_ece(p_break, y_tst)

    hi_sel = selectindex(p_pre :>= 0.90)
    cal_pre_hi_pred = mean(p_pre[hi_sel])
    cal_pre_hi_obs  = mean(y_tst[hi_sel])

    // Write outputs/out_stata.json
    fh = fopen("outputs/out_stata.json", "w")
    fput(fh, "{")
    fput(fh, `"  "_module": "21-deep-learning-foundations","')
    fput(fh, `"  "_engine": "stata","')
    fput(fh, sprintf(`"  "ols_mse_train": %.6f,"', ols_mse_train))
    fput(fh, sprintf(`"  "ols_mse_test": %.6f,"', ols_mse_test))
    fput(fh, sprintf(`"  "ols_r2_test": %.6f,"', ols_r2_test))
    fput(fh, sprintf(`"  "rcs_mse_train": %.6f,"', rcs_mse_train))
    fput(fh, sprintf(`"  "rcs_mse_test": %.6f,"', rcs_mse_test))
    fput(fh, sprintf(`"  "rcs_r2_test": %.6f,"', rcs_r2_test))
    fput(fh, sprintf(`"  "mlp_init_mse_train": %.6f,"', mlp_init_mse_train))
    fput(fh, sprintf(`"  "mlp_init_grad_w1_norm": %.6f,"', mlp_init_grad_w1_norm))
    fput(fh, sprintf(`"  "mlp_init_grad_w2_norm": %.6f,"', mlp_init_grad_w2_norm))
    fput(fh, sprintf(`"  "mlp_final_mse_train": %.6f,"', mlp_final_mse_train))
    fput(fh, sprintf(`"  "mlp_final_mse_test": %.6f,"', mlp_final_mse_test))
    fput(fh, sprintf(`"  "mlp_final_r2_test": %.6f,"', mlp_final_r2_test))
    fput(fh, sprintf(`"  "mlp_vs_rcs_rmse_test": %.6f,"', mlp_vs_rcs_rmse_test))
    fput(fh, sprintf(`"  "attn_dk4_scaled_w66": %.6f,"', r4_sc[1]))
    fput(fh, sprintf(`"  "attn_dk4_scaled_w61": %.6f,"', r4_sc[2]))
    fput(fh, sprintf(`"  "attn_dk4_unscaled_w66": %.6f,"', r4_un[1]))
    fput(fh, sprintf(`"  "attn_dk4_unscaled_w61": %.6f,"', r4_un[2]))
    fput(fh, sprintf(`"  "attn_dk4_scaled_entropy_t6": %.6f,"', r4_sc[3]))
    fput(fh, sprintf(`"  "attn_dk4_unscaled_entropy_t6": %.6f,"', r4_un[3]))
    fput(fh, sprintf(`"  "attn_dk4_scaled_grad_q_norm": %.6f,"', r4_sc[7]))
    fput(fh, sprintf(`"  "attn_dk4_unscaled_grad_q_norm": %.6f,"', r4_un[7]))
    fput(fh, sprintf(`"  "attn_dk64_scaled_max_w": %.6f,"', r64_sc[5]))
    fput(fh, sprintf(`"  "attn_dk64_unscaled_max_w": %.6f,"', r64_un[5]))
    fput(fh, sprintf(`"  "attn_dk64_scaled_entropy_mean": %.6f,"', r64_sc[4]))
    fput(fh, sprintf(`"  "attn_dk64_unscaled_entropy_mean": %.6f,"', r64_un[4]))
    fput(fh, sprintf(`"  "attn_dk64_scaled_grad_s_norm": %.6f,"', r64_sc[6]))
    fput(fh, sprintf(`"  "attn_dk64_unscaled_grad_s_norm": %.6f,"', r64_un[6]))
    fput(fh, sprintf(`"  "attn_dk64_scaled_grad_q_norm": %.6f,"', r64_sc[7]))
    fput(fh, sprintf(`"  "attn_dk64_unscaled_grad_q_norm": %.6f,"', r64_un[7]))
    fput(fh, sprintf(`"  "cal_opt_T": %.6f,"', T_opt))
    fput(fh, sprintf(`"  "cal_val_pre_nll": %.6f,"', cal_val_pre_nll))
    fput(fh, sprintf(`"  "cal_val_post_nll": %.6f,"', cal_val_post_nll))
    fput(fh, sprintf(`"  "cal_pre_nll": %.6f,"', cal_pre_nll))
    fput(fh, sprintf(`"  "cal_post_nll": %.6f,"', cal_post_nll))
    fput(fh, sprintf(`"  "cal_break_nll": %.6f,"', cal_break_nll))
    fput(fh, sprintf(`"  "cal_pre_brier": %.6f,"', cal_pre_brier))
    fput(fh, sprintf(`"  "cal_post_brier": %.6f,"', cal_post_brier))
    fput(fh, sprintf(`"  "cal_break_brier": %.6f,"', cal_break_brier))
    fput(fh, sprintf(`"  "cal_pre_ece": %.6f,"', cal_pre_ece))
    fput(fh, sprintf(`"  "cal_post_ece": %.6f,"', cal_post_ece))
    fput(fh, sprintf(`"  "cal_break_ece": %.6f,"', cal_break_ece))
    fput(fh, sprintf(`"  "cal_pre_auroc": %.6f,"', st_numscalar("cal_pre_auroc")))
    fput(fh, sprintf(`"  "cal_post_auroc": %.6f,"', st_numscalar("cal_post_auroc")))
    fput(fh, sprintf(`"  "cal_break_auroc": %.6f,"', st_numscalar("cal_break_auroc")))
    fput(fh, sprintf(`"  "cal_pre_hi_pred": %.6f,"', cal_pre_hi_pred))
    fput(fh, sprintf(`"  "cal_pre_hi_obs": %.6f"', cal_pre_hi_obs))
    fput(fh, "}")
    fclose(fh)
}

real rowvector attn_eval(real matrix Q, real matrix K, real matrix V, real scalar do_scale) {
    real scalar dk, sc, i
    dk = cols(Q)
    sc = (do_scale ? 1 / sqrt(dk) : 1)
    S  = (Q * K') :* sc
    A  = J(rows(S), cols(S), 0)
    for (i = 1; i <= rows(S); i++) {
        r = S[i, .] :- max(S[i, .])
        e = exp(r)
        A[i, .] = e :/ sum(e)
    }
    O   = A * V
    G_O = O :- V
    G_A = G_O * V'
    rd  = rowsum(G_A :* A)
    G_S = A :* (G_A :- rd)
    G_Q = (G_S * K) :* sc

    ent = J(rows(A), 1, 0)
    mw  = J(rows(A), 1, 0)
    for (i = 1; i <= rows(A); i++) {
        p = A[i, .]
        ent[i] = -sum(p :* ln(rowmax((p' , J(cols(p), 1, 1e-15)))'))
        mw[i]  = max(p)
    }
    return((A[6,6], A[6,1], ent[6], mean(ent), mean(mw), sqrt(sum(G_S:^2)), sqrt(sum(G_Q:^2))))
}

real scalar bin_nll(real colvector z, real colvector y, real scalar T) {
    p = invlogit(z :/ T)
    p = rowmin((rowmax((p, J(rows(p), 1, 1e-15))), J(rows(p), 1, 1 - 1e-15)))
    return(mean(-(y :* ln(p) :+ (1 :- y) :* ln(1 :- p))))
}

real scalar calc_ece(real colvector p, real colvector y) {
    real scalar ece, b, lo, hi, n
    n = rows(y); ece = 0
    for (b = 0; b <= 9; b++) {
        lo = b / 10; hi = (b + 1) / 10
        idx = (b == 9 ? selectindex((p :>= lo) :& (p :<= hi)) : selectindex((p :>= lo) :& (p :< hi)))
        if (rows(idx) > 0) {
            ece = ece + (rows(idx) / n) * abs(mean(p[idx]) - mean(y[idx]))
        }
    }
    return(ece)
}
end

gen byte curve_tr_mask = (curve_split == "train")
gen byte curve_te_mask = (curve_split == "test")
gen byte icu_mask      = (icu_row == 1)
gen byte cal_val_mask  = (calib_split == "val")
gen byte cal_tst_mask  = (calib_split == "test")
gen double yhat_mlp = .

mata: run_mod21_mata()

* Export Okabe-Ito publication SVG comparing MLP vs Harrell's RCS on held-out test
twoway (scatter y_obs x_bio if curve_te_mask, mcolor("148 163 184") msize(small)) ///
       (line yhat_rcs x_bio if curve_te_mask, sort lcolor("0 114 178") lwidth(medthick)) ///
       (line yhat_mlp x_bio if curve_te_mask, sort lcolor("213 94 0") lpattern(dash) lwidth(medthick)), ///
       graphregion(color(white)) plotregion(color(white)) ///
       xtitle("Standardized Serum Potassium (z)") ytitle("30-Day Arrhythmia Risk Score") ///
       legend(order(1 "Test Patients" 2 "Harrell 4-Knot RCS" 3 "2-Layer ReLU MLP") region(lcolor(none))) ///
       title("Piecewise-Linear ReLU MLP vs. Harrell RCS Spline")
graph export "outputs/stata_figs/mod21_mlp_vs_rcs.svg", replace

log close
