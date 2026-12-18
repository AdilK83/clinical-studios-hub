* ==============================================================================
* Module 04: Vector & Matrix Derivations of Regression & ML Models (Stata + Mata)
* Standalone verification script for Stata 17/18
* Run from modules/04-matrix-ml-regression/:
*     stata-mp -b do code/mod04.do
* Reads:  ../../shared/dgp/mod04_matrix_ml.csv
* Writes: outputs/stata_log.txt, outputs/out_stata.json, outputs/stata_figs/*.svg
* ==============================================================================

version 17.0
clear all
set more off
capture log close
log using "outputs/stata_log.txt", text replace

capture mkdir "outputs/stata_figs"

* 1. Load frozen DGP dataset
import delimited "../../shared/dgp/mod04_matrix_ml.csv", clear
describe
summarize age bmi egfr crp lactate sbp comorb tx y_cont y_bin

* 2. Standard Stata commands (cross-check against Mata from-scratch derivations)
regress y_cont age bmi egfr crp lactate sbp comorb tx
estat vif

* Standardize predictors for Ridge, Lasso, Logistic IRLS, and PCA/SVD
foreach v in age bmi egfr crp lactate sbp comorb tx {
    qui summarize `v'
    gen double z_`v' = (`v' - r(mean)) / r(sd)
}

* Logistic regression (standardized predictors)
logit y_bin z_age z_bmi z_egfr z_crp z_lactate z_sbp z_comorb z_tx, nolog

* Unadjusted Log-Binomial GLM for treatment RR
glm y_bin tx, family(binomial) link(log) eform nolog

* Full-covariate Log-Binomial GLM (demonstrates boundary convergence risk)
capture noisily glm y_bin z_age z_bmi z_egfr z_crp z_lactate z_sbp z_comorb z_tx, ///
    family(binomial) link(log) iterate(30) nolog

* 3. From-scratch Mata matrix derivations (OLS, Hat, Ridge, Lasso, IRLS, SVD/PCA)
mata:
    X_raw = st_data(., ("age", "bmi", "egfr", "crp", "lactate", "sbp", "comorb", "tx"))
    y     = st_data(., "y_cont")
    y_bin = st_data(., "y_bin")
    n = rows(X_raw)
    p = cols(X_raw)

    // Intercept-augmented raw X
    X = J(n, 1, 1), X_raw

    // Standardized Z (sample SD denominator n-1) and centered y
    col_means = mean(X_raw)
    col_sds   = sqrt(diagonal(variance(X_raw)))'
    Z = (X_raw :- col_means) :/ col_sds
    y_c = y :- mean(y)

    // Correlation matrix & VIFs
    R_zz = cross(Z, Z) / (n - 1)
    vifs = diagonal(invsym(R_zz))

    // SVD & Condition numbers
    fullsvd(X, U_X=., s_X=., Vt_X=.)
    fullsvd(Z, U_Z=., d_Z=., Vt_Z=.)
    kappa_X_raw = s_X[1] / s_X[rows(s_X)]
    kappa_Z     = d_Z[1] / d_Z[rows(d_Z)]

    // OLS from scratch: beta_hat = (X'X)^-1 X'y
    XtX_inv  = invsym(cross(X, X))
    beta_ols = XtX_inv * cross(X, y)
    H        = X * XtX_inv * X'
    resid    = y - H * y
    hat_trace        = trace(H)
    hat_idemp_err    = max(abs(H * H - H))
    hat_sym_err      = max(abs(H' - H))
    hat_orthog_err   = max(abs(X' * resid))
    h_diag           = diagonal(H)
    hat_max_leverage = max(h_diag)
    ols_rss          = cross(resid, resid)
    ols_sigma2       = ols_rss / (n - p - 1)
    ols_r2           = 1 - ols_rss / cross(y_c, y_c)
    cooks_d          = (resid:^2 :/ ((p + 1) * ols_sigma2)) :* (h_diag :/ ((1 :- h_diag):^2))
    ols_max_cooksd   = max(cooks_d)

    // Standardized OLS
    beta_ols_z    = invsym(cross(Z, Z)) * cross(Z, y_c)
    ols_z_l2_norm = sqrt(sum(beta_ols_z:^2))

    // Ridge (lambda = 50)
    lam_ridge      = 50.0
    beta_ridge_z   = invsym(cross(Z, Z) + lam_ridge * I(p)) * cross(Z, y_c)
    beta_ridge_svd = Vt_Z' * ((d_Z :/ (d_Z:^2 :+ lam_ridge)) :* (U_Z' * y_c))
    ridge_svd_diff = max(abs(beta_ridge_z - beta_ridge_svd))
    ridge_df       = sum((d_Z:^2) :/ (d_Z:^2 :+ lam_ridge))
    ridge_z_l2     = sqrt(sum(beta_ridge_z:^2))

    // Lasso via Coordinate Descent (lambda = 40)
    lam_lasso    = 40.0
    beta_lasso_z = J(p, 1, 0)
    z_col_sq     = colsum(Z:^2)'
    r_curr       = y_c
    for (it = 1; it <= 5000; it++) {
        beta_prev = beta_lasso_z
        for (j = 1; j <= p; j++) {
            r_part = r_curr + Z[., j] * beta_lasso_z[j]
            rho_j  = cross(Z[., j], r_part)
            if (rho_j > lam_lasso)       new_bj = (rho_j - lam_lasso) / z_col_sq[j]
            else if (rho_j < -lam_lasso) new_bj = (rho_j + lam_lasso) / z_col_sq[j]
            else                         new_bj = 0.0
            r_curr = r_part - Z[., j] * new_bj
            beta_lasso_z[j] = new_bj
        }
        if (max(abs(beta_lasso_z - beta_prev)) < 1e-11) break
    }
    lasso_nz = sum(abs(beta_lasso_z) :> 1e-8)
    lasso_l1 = sum(abs(beta_lasso_z))

    // Logistic Regression via Newton-Raphson / IRLS on [1, Z]
    X_std      = J(n, 1, 1), Z
    beta_logit = J(p + 1, 1, 0)
    logit_iters = 0
    for (it = 1; it <= 100; it++) {
        eta   = X_std * beta_logit
        mu    = 1 :/ (1 :+ exp(-eta))
        w     = rowmax((mu :* (1 :- mu), J(n, 1, 1e-12)))
        F_inf = cross(X_std, w, X_std)
        score = cross(X_std, y_bin - mu)
        step  = lusolve(F_inf, score)
        beta_logit = beta_logit + step
        logit_iters = it
        if (max(abs(step)) < 1e-10) break
    }
    mu_fin = 1 :/ (1 :+ exp(-(X_std * beta_logit)))
    w_fin  = mu_fin :* (1 :- mu_fin)
    logit_ll = sum(y_bin :* ln(mu_fin) + (1 :- y_bin) :* ln(1 :- mu_fin))
    logit_se = sqrt(diagonal(invsym(cross(X_std, w_fin, X_std))))

    // PCA / SVD variance explained
    eigvals = (d_Z:^2) / (n - 1)
    evr     = eigvals / sum(eigvals)
    pca_r2_err = sqrt(sum(d_Z[3..p]:^2) / sum(d_Z:^2))

    // Break It: Near-collinearity injection (kappa > 1000)
    z_proxy = -0.999 * Z[., 3] + 0.001 * Z[., 1] + 0.0015 * sin(1::n)
    z_proxy = (z_proxy :- mean(z_proxy)) / sqrt(variance(z_proxy))
    Z_bad   = Z, z_proxy
    fullsvd(Z_bad, U_b=., d_bad=., Vt_b=.)
    break_kappa = d_bad[1] / d_bad[rows(d_bad)]
    ZtZ_bad_inv = invsym(cross(Z_bad, Z_bad))
    beta_ols_b  = ZtZ_bad_inv * cross(Z_bad, y_c)
    resid_b     = y_c - Z_bad * beta_ols_b
    s2_b        = cross(resid_b, resid_b) / (n - (p + 1) - 1)
    se_ols_b    = sqrt(diagonal(ZtZ_bad_inv) * s2_b)
    beta_rid_b  = invsym(cross(Z_bad, Z_bad) + lam_ridge * I(p + 1)) * cross(Z_bad, y_c)

    // Unadjusted Log-Binomial RR for treatment
    tx = X_raw[., 8]
    risk_tx1 = mean(select(y_bin, tx :== 1))
    risk_tx0 = mean(select(y_bin, tx :== 0))
    rr_tx    = risk_tx1 / risk_tx0

    // Write outputs/out_stata.json for check_parity.py
    fh = fopen("outputs/out_stata.json", "w")
    fput(fh, "{")
    fput(fh, sprintf("  \"n\": %g,", n))
    fput(fh, sprintf("  \"p\": %g,", p))
    fput(fh, sprintf("  \"y_cont_mean\": %12.6f,", mean(y)))
    fput(fh, sprintf("  \"y_cont_sd\": %12.6f,", sqrt(variance(y))))
    fput(fh, sprintf("  \"y_bin_prev\": %12.6f,", mean(y_bin)))
    fput(fh, sprintf("  \"corr_crp_lactate\": %12.6f,", R_zz[4, 5]))
    fput(fh, sprintf("  \"corr_age_egfr\": %12.6f,", R_zz[1, 3]))
    fput(fh, sprintf("  \"kappa_X_raw\": %12.4f,", kappa_X_raw))
    fput(fh, sprintf("  \"kappa_Z\": %12.6f,", kappa_Z))
    fput(fh, sprintf("  \"vif_age\": %12.6f,", vifs[1]))
    fput(fh, sprintf("  \"vif_egfr\": %12.6f,", vifs[3]))
    fput(fh, sprintf("  \"vif_crp\": %12.6f,", vifs[4]))
    fput(fh, sprintf("  \"vif_lactate\": %12.6f,", vifs[5]))
    fput(fh, sprintf("  \"vif_max\": %12.6f,", max(vifs)))
    fput(fh, sprintf("  \"ols_intercept\": %12.6f,", beta_ols[1]))
    fput(fh, sprintf("  \"ols_age\": %12.6f,", beta_ols[2]))
    fput(fh, sprintf("  \"ols_bmi\": %12.6f,", beta_ols[3]))
    fput(fh, sprintf("  \"ols_egfr\": %12.6f,", beta_ols[4]))
    fput(fh, sprintf("  \"ols_crp\": %12.6f,", beta_ols[5]))
    fput(fh, sprintf("  \"ols_lactate\": %12.6f,", beta_ols[6]))
    fput(fh, sprintf("  \"ols_sbp\": %12.6f,", beta_ols[7]))
    fput(fh, sprintf("  \"ols_comorb\": %12.6f,", beta_ols[8]))
    fput(fh, sprintf("  \"ols_tx\": %12.6f,", beta_ols[9]))
    fput(fh, sprintf("  \"hat_trace\": %12.6f,", hat_trace))
    fput(fh, sprintf("  \"hat_idemp_err\": %12.8f,", hat_idemp_err))
    fput(fh, sprintf("  \"hat_sym_err\": %12.8f,", hat_sym_err))
    fput(fh, sprintf("  \"hat_orthog_err\": %12.8f,", hat_orthog_err))
    fput(fh, sprintf("  \"hat_max_leverage\": %12.6f,", hat_max_leverage))
    fput(fh, sprintf("  \"ols_rss\": %12.6f,", ols_rss))
    fput(fh, sprintf("  \"ols_sigma2\": %12.6f,", ols_sigma2))
    fput(fh, sprintf("  \"ols_r2\": %12.6f,", ols_r2))
    fput(fh, sprintf("  \"ols_max_cooksd\": %12.6f,", ols_max_cooksd))
    fput(fh, sprintf("  \"ols_z_age\": %12.6f,", beta_ols_z[1]))
    fput(fh, sprintf("  \"ols_z_egfr\": %12.6f,", beta_ols_z[3]))
    fput(fh, sprintf("  \"ols_z_crp\": %12.6f,", beta_ols_z[4]))
    fput(fh, sprintf("  \"ols_z_lactate\": %12.6f,", beta_ols_z[5]))
    fput(fh, sprintf("  \"ols_z_tx\": %12.6f,", beta_ols_z[8]))
    fput(fh, sprintf("  \"ols_z_l2_norm\": %12.6f,", ols_z_l2_norm))
    fput(fh, sprintf("  \"ridge_z_age\": %12.6f,", beta_ridge_z[1]))
    fput(fh, sprintf("  \"ridge_z_egfr\": %12.6f,", beta_ridge_z[3]))
    fput(fh, sprintf("  \"ridge_z_crp\": %12.6f,", beta_ridge_z[4]))
    fput(fh, sprintf("  \"ridge_z_lactate\": %12.6f,", beta_ridge_z[5]))
    fput(fh, sprintf("  \"ridge_z_tx\": %12.6f,", beta_ridge_z[8]))
    fput(fh, sprintf("  \"ridge_z_l2_norm\": %12.6f,", ridge_z_l2))
    fput(fh, sprintf("  \"ridge_df\": %12.6f,", ridge_df))
    fput(fh, sprintf("  \"ridge_svd_max_diff\": %12.8f,", ridge_svd_diff))
    fput(fh, sprintf("  \"lasso_z_age\": %12.6f,", beta_lasso_z[1]))
    fput(fh, sprintf("  \"lasso_z_bmi\": %12.6f,", beta_lasso_z[2]))
    fput(fh, sprintf("  \"lasso_z_egfr\": %12.6f,", beta_lasso_z[3]))
    fput(fh, sprintf("  \"lasso_z_crp\": %12.6f,", beta_lasso_z[4]))
    fput(fh, sprintf("  \"lasso_z_lactate\": %12.6f,", beta_lasso_z[5]))
    fput(fh, sprintf("  \"lasso_z_sbp\": %12.6f,", beta_lasso_z[6]))
    fput(fh, sprintf("  \"lasso_z_comorb\": %12.6f,", beta_lasso_z[7]))
    fput(fh, sprintf("  \"lasso_z_tx\": %12.6f,", beta_lasso_z[8]))
    fput(fh, sprintf("  \"lasso_nonzero_count\": %g,", lasso_nz))
    fput(fh, sprintf("  \"lasso_z_l1_norm\": %12.6f,", lasso_l1))
    fput(fh, sprintf("  \"logit_iters\": %g,", logit_iters))
    fput(fh, sprintf("  \"logit_intercept\": %12.6f,", beta_logit[1]))
    fput(fh, sprintf("  \"logit_z_age\": %12.6f,", beta_logit[2]))
    fput(fh, sprintf("  \"logit_z_egfr\": %12.6f,", beta_logit[4]))
    fput(fh, sprintf("  \"logit_z_crp\": %12.6f,", beta_logit[5]))
    fput(fh, sprintf("  \"logit_z_lactate\": %12.6f,", beta_logit[6]))
    fput(fh, sprintf("  \"logit_z_tx\": %12.6f,", beta_logit[9]))
    fput(fh, sprintf("  \"logit_se_tx\": %12.6f,", logit_se[9]))
    fput(fh, sprintf("  \"logit_loglik\": %12.6f,", logit_ll))
    fput(fh, sprintf("  \"logit_max_prob\": %12.6f,", max(mu_fin)))
    fput(fh, sprintf("  \"logbin_risk_tx1\": %12.6f,", risk_tx1))
    fput(fh, sprintf("  \"logbin_risk_tx0\": %12.6f,", risk_tx0))
    fput(fh, sprintf("  \"logbin_rr_tx\": %12.6f,", rr_tx))
    fput(fh, sprintf("  \"logbin_log_rr_tx\": %12.6f,", ln(rr_tx)))
    fput(fh, sprintf("  \"svd_d1\": %12.6f,", d_Z[1]))
    fput(fh, sprintf("  \"svd_d2\": %12.6f,", d_Z[2]))
    fput(fh, sprintf("  \"svd_d8\": %12.6f,", d_Z[p]))
    fput(fh, sprintf("  \"pca_evr_pc1\": %12.6f,", evr[1]))
    fput(fh, sprintf("  \"pca_evr_pc2\": %12.6f,", evr[2]))
    fput(fh, sprintf("  \"pca_evr_pc3\": %12.6f,", evr[3]))
    fput(fh, sprintf("  \"pca_cum_pc3\": %12.6f,", sum(evr[1..3])))
    fput(fh, sprintf("  \"pca_rank2_rel_err\": %12.6f,", pca_r2_err))
    fput(fh, sprintf("  \"break_kappa_Z_bad\": %12.4f,", break_kappa))
    fput(fh, sprintf("  \"break_ols_egfr_coef\": %12.6f,", beta_ols_b[3]))
    fput(fh, sprintf("  \"break_ols_proxy_coef\": %12.6f,", beta_ols_b[p + 1]))
    fput(fh, sprintf("  \"break_ols_egfr_se\": %12.6f,", se_ols_b[3]))
    fput(fh, sprintf("  \"break_ridge_egfr_coef\": %12.6f,", beta_rid_b[3]))
    fput(fh, sprintf("  \"break_ridge_proxy_coef\": %12.6f", beta_rid_b[p + 1]))
    fput(fh, "}")
    fclose(fh)
end

* 4. Diagnostic plot (Leverage vs. Squared Residuals, Okabe-Ito white theme)
qui regress y_cont age bmi egfr crp lactate sbp comorb tx
predict double hat_h, leverage
predict double cooks_d, cooksd
twoway (scatter cooks_d hat_h, mcolor("0 114 178%65") msize(small)), ///
    graphregion(color(white)) plotregion(color(white)) ///
    title("OLS Leverage vs. Cook's Distance (n = 400)", color(black)) ///
    xtitle("Leverage h_ii") ytitle("Cook's Distance D_i")
graph export "outputs/stata_figs/mod04_leverage_cooksd.svg", replace

log close
exit, clear
