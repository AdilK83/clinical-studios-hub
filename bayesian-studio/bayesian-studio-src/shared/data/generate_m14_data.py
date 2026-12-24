#!/usr/bin/env python3
"""
Generate deterministic seed-2026 clinical regression benchmark & PSIS-LOO matrices
for Bayesian Studio Module 14: Overfitting, PSIS-LOO & Stacking.

Outputs:
  1. bayesian-studio-src/shared/data/bayes_m14_psis_loo.csv
     Tidy 90-patient clinical benchmark with covariates, outcome, model predictions,
     pointwise lppd, WAIC, PSIS-LOO elpd_i, p_loo_i, Pareto-k, and exact refit LOO
     across 4 candidate models (M1..M4).
  2. bayesian-studio-src/shared/data/bayes_m14_loglik_s1000.csv
     Pre-computed pointwise log-likelihood matrices (S = 1000 posterior draws x n = 90
     patients) for M1, M2, M3, M4 (4,000 rows).
  3. Prints verified summary statistics (elpd_loo, SE, delta_elpd, p_loo, WAIC,
     Pareto-k diagnostics, exact refit LOO for outlier i=47, stacking weights,
     and outlier-magnitude sweep 0..7 SD) for embedding in Module 14.

Uses pure Python standard library (zero external dependencies) with deterministic
seed 2026.
"""

import csv
import json
import math
import os
import random

SEED = 2026
N = 90
S = 1000
OUTLIER_IDX = 46  # 0-indexed -> Patient i = 47 (1-indexed)
NU_T = 4.0        # Student-t degrees of freedom for M4 (robust heavy-tailed)

HERE = os.path.dirname(os.path.abspath(__file__))
BENCHMARK_CSV = os.path.join(HERE, "bayes_m14_psis_loo.csv")
LOGLIK_CSV = os.path.join(HERE, "bayes_m14_loglik_s1000.csv")


# ---------------------------------------------------------------------------
# Basic linear algebra (pure Python, small matrices p <= 10)
# ---------------------------------------------------------------------------
def mat_T(A):
    return [list(row) for row in zip(*A)]


def mat_mul(A, B):
    m, k = len(A), len(A[0])
    n = len(B[0])
    out = [[0.0] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a == 0.0:
                continue
            Bt = B[t]
            for j in range(n):
                oi[j] += a * Bt[j]
    return out


def mat_vec(A, v):
    return [sum(a * x for a, x in zip(row, v)) for row in A]


def cholesky(A):
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                val = A[i][i] - s
                if val <= 1e-12:
                    val = 1e-12
                L[i][j] = math.sqrt(val)
            else:
                L[i][j] = (A[i][j] - s) / L[j][j]
    return L


def solve_spd(A, b):
    """Solve A x = b for symmetric positive definite A via Cholesky."""
    n = len(A)
    L = cholesky(A)
    y = [0.0] * n
    for i in range(n):
        y[i] = (b[i] - sum(L[i][k] * y[k] for k in range(i))) / L[i][i]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (y[i] - sum(L[k][i] * x[k] for k in range(i + 1, n))) / L[i][i]
    return x


def invert_spd(A):
    n = len(A)
    inv = [[0.0] * n for _ in range(n)]
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        col = solve_spd(A, e)
        for i in range(n):
            inv[i][j] = col[i]
    return inv


# ---------------------------------------------------------------------------
# Feature design matrices for M1, M2, M3, M4
# ---------------------------------------------------------------------------
def build_X(xs, zs, model_name):
    X = []
    for x, z in zip(xs, zs):
        if model_name == "M1":
            # Parsimonious Linear (2 predictors: severity_z, age_z)
            X.append([1.0, x, z])
        elif model_name in ("M2", "M4"):
            # True Nonlinear (quadratic severity_z + age_z)
            X.append([1.0, x, x * x, z])
        elif model_name == "M3":
            # Overfitted High-Degree Polynomial (8 predictors: x..x^7 + x^3*z + z -> 8 polynomial/interaction predictors)
            # Raw unregularized basis -> chases training noise & explodes out-of-sample (Runge phenomenon)
            X.append([
                1.0,
                x,
                x ** 2,
                x ** 3,
                x ** 4,
                x ** 5,
                x ** 6,
                x ** 7,
                x ** 8,
                z,
                x * z,
                (x ** 2) * z,
                (x ** 3) * z,
                (x ** 4) * z,
            ])
        else:
            raise ValueError(model_name)
    return X


# ---------------------------------------------------------------------------
# Exact conjugate Bayesian Normal linear regression sampler
# ---------------------------------------------------------------------------
def sample_normal_lm(X, y, rng, n_draws=S, prior_prec=0.1, a0=2.0, b0=1.0):
    """
    Conjugate Normal-Inverse-Gamma posterior:
      beta | sigma^2 ~ N(0, sigma^2 * prior_prec^-1 I)
      sigma^2 ~ InvGamma(a0, b0)
    Returns list of (beta_vec, sigma) tuples.
    """
    n = len(y)
    p = len(X[0])
    Xt = mat_T(X)
    XtX = mat_mul(Xt, X)
    for j in range(p):
        XtX[j][j] += prior_prec
    Xty = mat_vec(Xt, y)

    V_post = invert_spd(XtX)
    L_post = cholesky(V_post)
    m_post = mat_vec(V_post, Xty)

    # Residual sum of squares + prior quadratic form
    yTy = sum(yi * yi for yi in y)
    mT_XtX_m = sum(m_post[j] * Xty[j] for j in range(p))
    a_post = a0 + 0.5 * n
    b_post = b0 + 0.5 * max(1e-9, yTy - mT_XtX_m)

    draws = []
    for _ in range(n_draws):
        # sigma^2 ~ InvGamma(a_post, b_post) => 1/sigma^2 ~ Gamma(a_post, rate=b_post)
        prec = rng.gammavariate(a_post, 1.0 / b_post)
        sigma2 = 1.0 / prec
        sigma = math.sqrt(sigma2)
        z = [rng.gauss(0.0, 1.0) for _ in range(p)]
        Lz = mat_vec(L_post, z)
        beta = [m_post[j] + sigma * Lz[j] for j in range(p)]
        draws.append((beta, sigma))
    return draws


# ---------------------------------------------------------------------------
# Gibbs sampler for Bayesian Student-t regression (scale mixture of Normals)
# ---------------------------------------------------------------------------
def sample_student_t_lm(X, y, rng, nu=NU_T, n_draws=S, burn=300, thin=2,
                        prior_prec=0.1, a0=2.0, b0=1.0):
    """
    Student-t(nu, X beta, sigma) represented as:
      y_i | beta, sigma, lambda_i ~ N(x_i^T beta, sigma^2 / lambda_i)
      lambda_i ~ Gamma(nu/2, rate=nu/2)
    Exact blocked Gibbs updates for (beta, sigma^2) and lambda_i.
    """
    n = len(y)
    p = len(X[0])
    lam = [1.0] * n
    total_iters = burn + n_draws * thin
    draws = []

    for it in range(total_iters):
        # Build weighted Xt W X and Xt W y
        XtWX = [[0.0] * p for _ in range(p)]
        XtWy = [0.0] * p
        for i in range(n):
            wi = lam[i]
            xi = X[i]
            yi = y[i]
            for j in range(p):
                wxj = wi * xi[j]
                XtWy[j] += wxj * yi
                for k in range(j, p):
                    XtWX[j][k] += wxj * xi[k]
        for j in range(p):
            XtWX[j][j] += prior_prec
            for k in range(j):
                XtWX[j][k] = XtWX[k][j]

        V_post = invert_spd(XtWX)
        L_post = cholesky(V_post)
        m_post = mat_vec(V_post, XtWy)

        yTWy = sum(lam[i] * y[i] * y[i] for i in range(n))
        quad = sum(m_post[j] * XtWy[j] for j in range(p))
        a_post = a0 + 0.5 * n
        b_post = b0 + 0.5 * max(1e-9, yTWy - quad)

        prec = rng.gammavariate(a_post, 1.0 / b_post)
        sigma2 = 1.0 / prec
        sigma = math.sqrt(sigma2)
        z = [rng.gauss(0.0, 1.0) for _ in range(p)]
        Lz = mat_vec(L_post, z)
        beta = [m_post[j] + sigma * Lz[j] for j in range(p)]

        # Update lambda_i | beta, sigma, y_i ~ Gamma((nu+1)/2, rate=(nu + r_i^2/sigma^2)/2)
        shape_lam = 0.5 * (nu + 1.0)
        for i in range(n):
            mu_i = sum(X[i][j] * beta[j] for j in range(p))
            r2 = ((y[i] - mu_i) ** 2) / sigma2
            rate_lam = 0.5 * (nu + r2)
            lam[i] = rng.gammavariate(shape_lam, 1.0 / rate_lam)

        if it >= burn and (it - burn) % thin == 0:
            draws.append((beta, sigma))

    return draws


# ---------------------------------------------------------------------------
# Log-likelihood evaluation
# ---------------------------------------------------------------------------
LOG_2PI = math.log(2.0 * math.pi)


def log_normal_pdf(y, mu, sigma):
    z = (y - mu) / sigma
    return -0.5 * LOG_2PI - math.log(sigma) - 0.5 * z * z


def log_student_t_pdf(y, mu, sigma, nu=NU_T):
    c = (
        math.lgamma(0.5 * (nu + 1.0))
        - math.lgamma(0.5 * nu)
        - 0.5 * math.log(nu * math.pi)
        - math.log(sigma)
    )
    z = (y - mu) / sigma
    return c - 0.5 * (nu + 1.0) * math.log(1.0 + (z * z) / nu)


def compute_log_lik_matrix(X, y, draws, family="normal", nu=NU_T):
    """Returns S x N matrix of pointwise log p(y_i | theta^(s))."""
    ll = []
    for beta, sigma in draws:
        row = []
        for i in range(len(y)):
            mu_i = sum(X[i][j] * beta[j] for j in range(len(beta)))
            if family == "normal":
                row.append(log_normal_pdf(y[i], mu_i, sigma))
            else:
                row.append(log_student_t_pdf(y[i], mu_i, sigma, nu=nu))
        ll.append(row)
    return ll


def logsumexp(vals):
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


# ---------------------------------------------------------------------------
# PSIS-LOO (Vehtari, Gelman, Gabry 2017; Zhang & Stephens 2009 GPD fit)
# ---------------------------------------------------------------------------
def gpdfit_zhang_stephens(x):
    """
    Empirical Bayes GPD fit (Zhang & Stephens 2009) using Vehtari et al. (2015, 2024)
    sign convention: positive k indicates heavy tail (k >= 0.7 -> unreliable PSIS).
    x: sorted positive tail exceedances (length M).
    Returns (k, sigma).
    """
    n = len(x)
    if n < 5:
        return 0.0, 1.0
    m = 30 + int(math.sqrt(n))
    # Prior parameters from Zhang & Stephens (2009) / Vehtari loo::gpdfit
    x_star = x[int(n / 4 + 0.5) - 1]
    if x_star <= 0.0:
        x_star = max(1e-12, x[-1] * 0.1)
    x_max = x[-1]
    if x_max <= 0.0:
        return 0.0, 1.0

    # Grid of b (theta in Zhang & Stephens, where b = -k_vehtari / sigma < 1/x_max)
    bs = []
    for j in range(1, m + 1):
        val = (1.0 / x_max) + (1.0 - math.sqrt(m / (j - 0.5))) / (3.0 * x_star)
        bs.append(val)

    # Profile log-likelihood at each b
    l_b = []
    for b in bs:
        logs = []
        valid = True
        for xi in x:
            arg = 1.0 - b * xi
            if arg <= 0.0:
                valid = False
                break
            logs.append(math.log(arg))
        if not valid:
            l_b.append(-1e30)
            continue
        # In Vehtari's sign convention: k_vehtari = -mean(log(1 - b * x))?
        # Wait: for heavy tail (k_vehtari > 0), b < 0 => 1 - b*x > 1 => log(1 - b*x) > 0.
        # So k_vehtari = +mean(log(1 - b * x)), and sigma = -k_vehtari / b > 0!
        k_v = sum(logs) / n
        if abs(b) < 1e-12 or abs(k_v) < 1e-12:
            l_b.append(-1e30)
            continue
        sig_v = -k_v / b
        if sig_v <= 0.0:
            l_b.append(-1e30)
            continue
        # GPD profile log-likelihood: -n * (log(sigma) + 1 + k_vehtari)
        ll = -n * (math.log(sig_v) + 1.0 + k_v)
        l_b.append(ll)

    l_max = max(l_b)
    w = [math.exp(v - l_max) for v in l_b]
    w_sum = sum(w)
    b_hat = sum(wi * bi for wi, bi in zip(w, bs)) / w_sum

    # Vehtari k_hat > 0 for heavy tails
    k_hat = sum(math.log(max(1e-15, 1.0 - b_hat * xi)) for xi in x) / n
    sigma_hat = -k_hat / b_hat if abs(b_hat) > 1e-12 else 1.0

    # Weakly informative prior shrinkage toward k = 0.5 (Vehtari et al. 2015/2024)
    prior_n = 10.0
    k_shrunk = (n * k_hat + prior_n * 0.5) / (n + prior_n)
    return k_shrunk, max(1e-12, sigma_hat)


def psis_loo_pointwise(ll_col):
    """
    Compute PSIS-LOO elpd_i, pareto_k, lppd_i, p_loo_i, waic_i, p_waic_i
    for a single observation's S-length log-likelihood vector.
    """
    s_len = len(ll_col)
    # In-sample lppd_i = log(mean(exp(ll_col)))
    lppd_i = logsumexp(ll_col) - math.log(s_len)

    # WAIC_2 variance term: p_waic_i = Var_s(ll_col)
    mean_ll = sum(ll_col) / s_len
    p_waic_i = sum((v - mean_ll) ** 2 for v in ll_col) / (s_len - 1)
    elpd_waic_i = lppd_i - p_waic_i

    # Raw log importance ratios: log r_s = -ll_s, shifted by max for stability
    log_r = [-v for v in ll_col]
    max_lr = max(log_r)
    lw = [v - max_lr for v in log_r]

    # Sort indices ascending
    order = sorted(range(s_len), key=lambda idx: lw[idx])
    M = min(int(math.ceil(0.2 * s_len)), int(math.ceil(3.0 * math.sqrt(s_len))))
    M = max(10, min(M, s_len - 2))

    # Threshold u is the (S - M)-th largest value (0-indexed: s_len - M - 1)
    cutoff_idx = s_len - M - 1
    u = lw[order[cutoff_idx]]

    # Exceedances on linear scale: exp(lw) - exp(u)
    exp_u = math.exp(u)
    tail_exceed = [math.exp(lw[order[s_len - M + j]]) - exp_u for j in range(M)]
    # Ensure strictly positive for numerical stability
    tail_exceed = [max(1e-15, v) for v in tail_exceed]

    k_hat, sigma_hat = gpdfit_zhang_stephens(tail_exceed)

    # Replace tail log-weights with expected GPD order statistics (Vehtari et al.)
    lw_smooth = list(lw)
    if k_hat > -1.0:
        for j in range(M):
            p_j = (j + 0.5) / M
            if abs(k_hat) < 1e-6:
                q_j = -sigma_hat * math.log(1.0 - p_j)
            else:
                q_j = (sigma_hat / k_hat) * ((1.0 - p_j) ** (-k_hat) - 1.0)
            w_smooth = exp_u + max(1e-15, q_j)
            lw_smooth[order[s_len - M + j]] = math.log(w_smooth)

    # Truncate smoothed log-weights at max(lw) = 0.0 to stabilize extreme k
    lw_smooth = [min(v, 0.0) for v in lw_smooth]

    # Normalized PSIS-LOO predictive density:
    # elpd_loo_i = log( sum_s w_s * p(y_i | theta_s) / sum_s w_s )
    #            = logsumexp(lw_smooth + ll_col) - logsumexp(lw_smooth)
    num = logsumexp([lw_smooth[s] + ll_col[s] for s in range(s_len)])
    den = logsumexp(lw_smooth)
    elpd_loo_i = num - den
    p_loo_i = lppd_i - elpd_loo_i

    return {
        "lppd_i": lppd_i,
        "elpd_loo_i": elpd_loo_i,
        "p_loo_i": p_loo_i,
        "elpd_waic_i": elpd_waic_i,
        "p_waic_i": p_waic_i,
        "pareto_k": k_hat,
    }


def evaluate_model(ll_mat):
    n_obs = len(ll_mat[0])
    pts = []
    for i in range(n_obs):
        col = [row[i] for row in ll_mat]
        pts.append(psis_loo_pointwise(col))
    lppd = sum(p["lppd_i"] for p in pts)
    elpd_loo = sum(p["elpd_loo_i"] for p in pts)
    p_loo = sum(p["p_loo_i"] for p in pts)
    elpd_waic = sum(p["elpd_waic_i"] for p in pts)
    p_waic = sum(p["p_waic_i"] for p in pts)
    mean_elpd = elpd_loo / n_obs
    se_elpd = math.sqrt(n_obs * sum((p["elpd_loo_i"] - mean_elpd) ** 2 for p in pts) / (n_obs - 1))
    return {
        "pointwise": pts,
        "lppd": lppd,
        "elpd_loo": elpd_loo,
        "se_elpd": se_elpd,
        "p_loo": p_loo,
        "elpd_waic": elpd_waic,
        "p_waic": p_waic,
        "k_vals": [p["pareto_k"] for p in pts],
    }


# ---------------------------------------------------------------------------
# Bayesian Stacking (Yao et al. 2018) via projected gradient ascent on simplex
# ---------------------------------------------------------------------------
def project_simplex(v):
    """Euclidean projection onto the probability simplex."""
    n = len(v)
    u = sorted(v, reverse=True)
    cssv = 0.0
    rho = -1
    for i in range(n):
        cssv += u[i]
        t = (cssv - 1.0) / (i + 1)
        if u[i] - t > 0:
            rho = i
    theta = (sum(u[: rho + 1]) - 1.0) / (rho + 1)
    return [max(0.0, vi - theta) for vi in v]


def compute_stacking_weights(elpd_matrix):
    """
    elpd_matrix: K x N list of pointwise elpd_loo_i values.
    Maximizes sum_i log( sum_k w_k * exp(elpd_{k,i}) ) over simplex.
    """
    K = len(elpd_matrix)
    n_obs = len(elpd_matrix[0])
    # Shift each observation i by max_k elpd_{k,i} for numerical stability
    P = [[0.0] * K for _ in range(n_obs)]
    for i in range(n_obs):
        m_i = max(elpd_matrix[k][i] for k in range(K))
        for k in range(K):
            P[i][k] = math.exp(elpd_matrix[k][i] - m_i)

    w = [1.0 / K] * K
    lr = 0.05
    for step in range(4000):
        grad = [0.0] * K
        for i in range(n_obs):
            denom = sum(w[k] * P[i][k] for k in range(K)) + 1e-15
            for k in range(K):
                grad[k] += P[i][k] / denom
        # Normalize step
        step_size = lr / (1.0 + 0.002 * step)
        w_new = project_simplex([w[k] + step_size * grad[k] / n_obs for k in range(K)])
        if sum(abs(w_new[k] - w[k]) for k in range(K)) < 1e-10:
            w = w_new
            break
        w = w_new
    return w


# ---------------------------------------------------------------------------
# Exact brute-force refit LOO for a single held-out observation i
# ---------------------------------------------------------------------------
def exact_refit_loo_i(xs, zs, y, model_name, holdout_idx, seed_offset=100):
    rng = random.Random(SEED + seed_offset)
    xs_sub = [xs[j] for j in range(len(y)) if j != holdout_idx]
    zs_sub = [zs[j] for j in range(len(y)) if j != holdout_idx]
    y_sub = [y[j] for j in range(len(y)) if j != holdout_idx]
    X_sub = build_X(xs_sub, zs_sub, model_name)
    X_hold = build_X([xs[holdout_idx]], [zs[holdout_idx]], model_name)[0]

    if model_name == "M4":
        draws = sample_student_t_lm(X_sub, y_sub, rng, nu=NU_T, n_draws=S)
        lls = [
            log_student_t_pdf(
                y[holdout_idx],
                sum(X_hold[j] * b[j] for j in range(len(b))),
                sig,
                nu=NU_T,
            )
            for b, sig in draws
        ]
    else:
        draws = sample_normal_lm(X_sub, y_sub, rng, n_draws=S)
        lls = [
            log_normal_pdf(
                y[holdout_idx],
                sum(X_hold[j] * b[j] for j in range(len(b))),
                sig,
            )
            for b, sig in draws
        ]
    return logsumexp(lls) - math.log(len(lls))


def main():
    rng = random.Random(SEED)

    # 1. Generate n = 90 clinical ICU sepsis patients
    xs = []
    zs = []
    y_clean = []
    sigma_true = 0.65
    for i in range(N):
        # Standardized baseline organ dysfunction score in ~[-2.0, 2.0]
        x = rng.gauss(0.0, 0.95)
        x = max(-2.1, min(2.1, x))
        z = rng.gauss(0.0, 1.0)
        mu = 2.0 + 1.40 * x - 0.65 * (x * x) + 0.55 * z
        eps = rng.gauss(0.0, sigma_true)
        xs.append(round(x, 4))
        zs.append(round(z, 4))
        y_clean.append(round(mu + eps, 4))

    # Set Patient 47 (index 46) as an influential clinical outlier (+6.0 SD)
    # Placed at interior-high leverage (x = 1.35, z = 1.65) so M2 Normal gets k47 > 0.9,
    # M4 Student-t tames it to k47 < 0.35, and M3 high-degree poly cannot isolate it
    # without blowing up out-of-sample variance on neighboring high-x patients.
    xs[OUTLIER_IDX] = 1.35
    zs[OUTLIER_IDX] = 1.65
    mu_47 = 2.0 + 1.40 * xs[OUTLIER_IDX] - 0.65 * (xs[OUTLIER_IDX] ** 2) + 0.55 * zs[OUTLIER_IDX]
    y = list(y_clean)
    y[OUTLIER_IDX] = round(mu_47 + 6.0 * sigma_true, 4)

    # 2. Fit all 4 models and compute log-likelihood matrices
    models = ["M1", "M2", "M3", "M4"]
    results = {}
    ll_mats = {}
    y_hats = {}

    for m_idx, m in enumerate(models):
        X = build_X(xs, zs, m)
        m_rng = random.Random(SEED + 10 + m_idx)
        p_prec = 1e-5 if m == "M3" else 0.1
        if m == "M4":
            draws = sample_student_t_lm(X, y, m_rng, nu=NU_T, n_draws=S, prior_prec=p_prec)
            ll_mat = compute_log_lik_matrix(X, y, draws, family="student_t", nu=NU_T)
        else:
            draws = sample_normal_lm(X, y, m_rng, n_draws=S, prior_prec=p_prec)
            ll_mat = compute_log_lik_matrix(X, y, draws, family="normal")

        # Posterior mean predictions
        p = len(X[0])
        beta_mean = [sum(d[0][j] for d in draws) / S for j in range(p)]
        y_hats[m] = [sum(X[i][j] * beta_mean[j] for j in range(p)) for i in range(N)]

        ll_mats[m] = ll_mat
        results[m] = evaluate_model(ll_mat)

    # 3. Compute exact brute-force refit LOO for outlier Patient 47 across all 4 models
    exact_47 = {}
    for m_idx, m in enumerate(models):
        exact_47[m] = exact_refit_loo_i(xs, zs, y, m, OUTLIER_IDX, seed_offset=500 + m_idx)

    # 4. Compute Bayesian stacking weights
    elpd_mat = [[p["elpd_loo_i"] for p in results[m]["pointwise"]] for m in models]
    stack_w = compute_stacking_weights(elpd_mat)

    # 5. Compute Delta elpd +/- SE relative to best model (M4)
    best_m = max(models, key=lambda m: results[m]["elpd_loo"])
    best_pts = [p["elpd_loo_i"] for p in results[best_m]["pointwise"]]
    deltas = {}
    for m in models:
        pts_m = [p["elpd_loo_i"] for p in results[m]["pointwise"]]
        diffs = [pts_m[i] - best_pts[i] for i in range(N)]
        d_sum = sum(diffs)
        d_mean = d_sum / N
        se_diff = math.sqrt(N * sum((d - d_mean) ** 2 for d in diffs) / (N - 1)) if m != best_m else 0.0
        deltas[m] = (d_sum, se_diff)

    # 6. Compute R^2 (in-sample) for each model
    y_bar = sum(y) / N
    ss_tot = sum((yi - y_bar) ** 2 for yi in y)
    r2_map = {}
    for m in models:
        ss_res = sum((y[i] - y_hats[m][i]) ** 2 for i in range(N))
        r2_map[m] = 1.0 - ss_res / ss_tot

    # 7. Write tidy benchmark CSV (bayes_m14_psis_loo.csv)
    fieldnames = [
        "patient_id", "severity_z", "age_z", "y_biomarker", "is_outlier",
        "yhat_m1", "yhat_m2", "yhat_m3", "yhat_m4",
        "lppd_m1", "elpd_loo_m1", "p_loo_m1", "pareto_k_m1",
        "lppd_m2", "elpd_loo_m2", "p_loo_m2", "pareto_k_m2",
        "lppd_m3", "elpd_loo_m3", "p_loo_m3", "pareto_k_m3",
        "lppd_m4", "elpd_loo_m4", "p_loo_m4", "pareto_k_m4",
    ]
    with open(BENCHMARK_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for i in range(N):
            row = {
                "patient_id": i + 1,
                "severity_z": f"{xs[i]:.4f}",
                "age_z": f"{zs[i]:.4f}",
                "y_biomarker": f"{y[i]:.4f}",
                "is_outlier": 1 if i == OUTLIER_IDX else 0,
            }
            for m in models:
                ml = m.lower()
                pt = results[m]["pointwise"][i]
                row[f"yhat_{ml}"] = f"{y_hats[m][i]:.4f}"
                row[f"lppd_{ml}"] = f"{pt['lppd_i']:.5f}"
                row[f"elpd_loo_{ml}"] = f"{pt['elpd_loo_i']:.5f}"
                row[f"p_loo_{ml}"] = f"{pt['p_loo_i']:.5f}"
                row[f"pareto_k_{ml}"] = f"{pt['pareto_k']:.4f}"
            writer.writerow(row)

    # 8. Write pre-computed S = 1000 pointwise log-likelihood matrix CSV
    ll_header = ["model", "draw"] + [f"p{i+1}" for i in range(N)]
    with open(LOGLIK_CSV, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(ll_header)
        for m in models:
            mat = ll_mats[m]
            for s_idx in range(S):
                writer.writerow([m, s_idx + 1] + [f"{v:.4f}" for v in mat[s_idx]])

    # 9. Outlier magnitude sweep (0 to 7 SD in 0.5 SD steps) for Stage 1 Hero interactive
    sweep = []
    for step in range(15):
        mag = step * 0.5
        y_sw = list(y)
        y_sw[OUTLIER_IDX] = round(mu_47 + mag * sigma_true, 4)

        X2 = build_X(xs, zs, "M2")
        d2 = sample_normal_lm(X2, y_sw, random.Random(SEED + 200 + step), n_draws=S)
        ll2 = compute_log_lik_matrix(X2, y_sw, d2, family="normal")
        res2 = evaluate_model(ll2)

        d4 = sample_student_t_lm(X2, y_sw, random.Random(SEED + 300 + step), nu=NU_T, n_draws=S)
        ll4 = compute_log_lik_matrix(X2, y_sw, d4, family="student_t", nu=NU_T)
        res4 = evaluate_model(ll4)

        sweep.append({
            "sd": mag,
            "k47_m2": round(res2["k_vals"][OUTLIER_IDX], 3),
            "k47_m4": round(res4["k_vals"][OUTLIER_IDX], 3),
            "elpd_m2": round(res2["elpd_loo"], 2),
            "elpd_m4": round(res4["elpd_loo"], 2),
            "max_k_m2": round(max(res2["k_vals"]), 3),
            "max_k_m4": round(max(res4["k_vals"]), 3),
        })

    # 10. Print verification summary
    print("=== MODULE 14 VERIFICATION SUMMARY (SEED 2026) ===")
    print(f"Best model by PSIS-LOO: {best_m}")
    for idx, m in enumerate(models):
        r = results[m]
        d_elpd, se_d = deltas[m]
        k47 = r["k_vals"][OUTLIER_IDX]
        n_bad = sum(1 for kv in r["k_vals"] if kv >= 0.7)
        n_warn = sum(1 for kv in r["k_vals"] if 0.5 <= kv < 0.7)
        print(
            f"{m}: R2={r2_map[m]:.3f} | lppd={r['lppd']:7.2f} | "
            f"elpd_loo={r['elpd_loo']:7.2f} (SE={r['se_elpd']:5.2f}) | "
            f"delta={d_elpd:+6.2f} +/- {se_d:5.2f} | p_loo={r['p_loo']:5.2f} | "
            f"WAIC_elpd={r['elpd_waic']:7.2f} | k47={k47:.3f} (exact47={exact_47[m]:.3f}, psis47={r['pointwise'][OUTLIER_IDX]['elpd_loo_i']:.3f}) | "
            f"k>=0.7: {n_bad}, 0.5<=k<0.7: {n_warn} | stack_w={stack_w[idx]:.3f}"
        )
    print("\n=== OUTLIER SWEEP (Patient 47: 0 to 7 SD) ===")
    for row in sweep:
        print(row)

    # Save compact JSON summary in scratch or stdout for embedding
    summary_payload = {
        "n": N,
        "S": S,
        "outlier_id": OUTLIER_IDX + 1,
        "models": {},
        "k_m2": [round(v, 4) for v in results["M2"]["k_vals"]],
        "k_m4": [round(v, 4) for v in results["M4"]["k_vals"]],
        "sweep": sweep,
    }
    for idx, m in enumerate(models):
        r = results[m]
        d_elpd, se_d = deltas[m]
        summary_payload["models"][m] = {
            "r2": round(r2_map[m], 4),
            "lppd": round(r["lppd"], 2),
            "elpd_loo": round(r["elpd_loo"], 2),
            "se_elpd": round(r["se_elpd"], 2),
            "delta_elpd": round(d_elpd, 2),
            "se_diff": round(se_d, 2),
            "p_loo": round(r["p_loo"], 2),
            "elpd_waic": round(r["elpd_waic"], 2),
            "p_waic": round(r["p_waic"], 2),
            "k47": round(r["k_vals"][OUTLIER_IDX], 3),
            "psis47": round(r["pointwise"][OUTLIER_IDX]["elpd_loo_i"], 3),
            "exact47": round(exact_47[m], 3),
            "stack_w": round(stack_w[idx], 4),
            "n_k_gt_07": sum(1 for kv in r["k_vals"] if kv >= 0.7),
            "n_k_05_07": sum(1 for kv in r["k_vals"] if 0.5 <= kv < 0.7),
        }
    print("\n=== JSON PAYLOAD ===")
    print(json.dumps(summary_payload))


if __name__ == "__main__":
    main()
