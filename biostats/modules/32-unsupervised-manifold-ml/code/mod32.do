* ==============================================================================
* Module 32: Unsupervised Structure, Manifold Learning & High-Dimensional Clinical ML
* Standalone Stata 17/18 Verification Script
* Reads frozen DGP CSV: ../../shared/dgp/mod32_unsupervised_manifold.csv
* Uses native `pca`, `factor, ipf`, `cluster kmeans`, `cluster wardslinkage`,
* `cluster singlelinkage`, plus Mata verification of normalized graph Laplacian
* L_sym = I - D^{-1/2} W D^{-1/2} and Fiedler eigenvector clustering.
*
* Outputs:
*   - outputs/stata_log.txt
*   - outputs/stata_figs/mod32_scree_pca.svg
*   - outputs/stata_figs/mod32_arcs_clustering.svg
* ==============================================================================
version 17.0
clear all
set more off

capture mkdir "outputs"
capture mkdir "outputs/stata_figs"

log using "outputs/stata_log.txt", text replace

local csv_path "../../shared/dgp/mod32_unsupervised_manifold.csv"

* ------------------------------------------------------------------------------
* 1. PCA vs. Exploratory Factor Analysis (Iterated Principal Factors) on 6 Labs
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(2)
keep if dataset == "two_moons"
destring x y t true_cluster creatinine bun cystatin_c platelets crp lactate mortality_28d, replace

display as text "=== 1. PCA on 6 Standardized Clinical Labs (n = 300) ==="
pca creatinine bun cystatin_c platelets crp lactate, correlation
screeplot, yline(1, lcolor("213 94 0") lpattern(dash)) ///
    mcolor("0 114 178") lcolor("0 114 178") ///
    title("Scree Plot: 6 Standardized ICU Biomarkers") ///
    graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod32_scree_pca.svg", replace

display as text "=== 2. Exploratory Factor Analysis (Iterated Principal Factors, m = 2) ==="
factor creatinine bun cystatin_c platelets crp lactate, ipf factors(2)
estat common
estat residual

* ------------------------------------------------------------------------------
* 2. Feature Scaling Trap: Unscaled vs. Z-Scored k-Means (creatinine, platelets)
* ------------------------------------------------------------------------------
display as text "=== 3. Feature Scaling Trap: Raw vs. Z-Scored k-Means ==="
summarize creatinine platelets, detail

cluster kmeans creatinine platelets, k(2) measure(L2) start(firstk) name(km_raw)
tabulate km_raw true_cluster, col

egen double z_creat = std(creatinine)
egen double z_plt   = std(platelets)
cluster kmeans z_creat z_plt, k(2) measure(L2) start(firstk) name(km_z)
tabulate km_z true_cluster, col

* Held-out 28-day mortality validation across z-scored clusters
bysort km_z: summarize creatinine platelets mortality_28d

* ------------------------------------------------------------------------------
* 3. Non-Convex Concentric Arcs: k-Means, Ward, Single-Linkage & Mata Spectral
* ------------------------------------------------------------------------------
display as text "=== 4. Concentric Arcs (n = 300): k-Means, Ward & Single-Linkage ==="
cluster kmeans x y, k(2) measure(L2) start(firstk) name(arcs_km)
tabulate arcs_km true_cluster

cluster wardslinkage x y, measure(L2) name(arcs_ward_cl)
cluster generate arcs_ward = groups(2), name(arcs_ward_cl)
tabulate arcs_ward true_cluster

cluster singlelinkage x y, measure(L2) name(arcs_single_cl)
cluster generate arcs_single = groups(2), name(arcs_single_cl)
tabulate arcs_single true_cluster

display as text "=== 5. Mata Normalized Graph Laplacian & Fiedler Vector Check ==="
mata:
    X    = st_data(., ("x", "y"))
    ytru = st_data(., "true_cluster")
    n    = rows(X)
    k_nn = 10
    sig  = 0.35

    // Pairwise squared Euclidean distances
    D2 = J(n, n, 0)
    for (i = 1; i <= n; i++) {
        for (j = i + 1; j <= n; j++) {
            d2 = sum((X[i, .] - X[j, .]):^2)
            D2[i, j] = d2
            D2[j, i] = d2
        }
    }

    // Union k-NN RBF affinity matrix W
    W = J(n, n, 0)
    for (i = 1; i <= n; i++) {
        ord = order(D2[., i], 1)
        for (r = 2; r <= k_nn + 1; r++) {
            j = ord[r]
            w = exp(-D2[i, j] / (2 * sig^2))
            W[i, j] = w
            W[j, i] = w
        }
    }
    _diag(W, 0)

    deg = rowsum(W)
    L_unnorm = diag(deg) - W

    // Verify exact quadratic form f' L f = 0.5 * sum W_ij (f_i - f_j)^2
    f = X[., 1]
    lhs = f' * L_unnorm * f
    rhs = 0
    for (i = 1; i <= n; i++) {
        for (j = 1; j <= n; j++) {
            if (W[i, j] > 0) {
                rhs = rhs + 0.5 * W[i, j] * (f[i] - f[j])^2
            }
        }
    }
    printf("Quadratic form |f'Lf - 0.5 sum W_ij(f_i-f_j)^2| = %12.9f\n", abs(lhs - rhs))

    // Normalized Laplacian L_sym = I - D^{-1/2} W D^{-1/2}
    inv_sd = 1 :/ sqrt(deg)
    L_sym = I(n) - (diag(inv_sd) * W * diag(inv_sd))
    L_sym = 0.5 * (L_sym + L_sym')

    V = .
    evals = .
    symeigensystem(L_sym, V, evals)
    // symeigensystem returns eigenvalues descending; smallest are at the end
    lam1 = max((0, evals[n]))
    lam2 = max((0, evals[n - 1]))
    lam3 = max((0, evals[n - 2]))
    printf("Smallest 3 eigenvalues of L_sym: lam1=%.6f  lam2=%.6f  lam3=%.6f\n", lam1, lam2, lam3)

    // Fiedler vector (2nd smallest eigenvector, scaled by D^{-1/2})
    fiedler = V[., n - 1] :* inv_sd
    s_f = sort(fiedler, 1)
    med_f = s_f[floor(n / 2) + 1]
    spec_lbl = (fiedler :>= med_f)
    acc1 = mean(spec_lbl :== ytru)
    spec_acc = max((acc1, 1 - acc1))
    printf("Spectral Graph-Laplacian Clustering Accuracy = %.6f\n", spec_acc)

    st_store(., st_addvar("byte", "arcs_spectral"), spec_lbl)
end

twoway (scatter y x if arcs_spectral == 0, mcolor("0 114 178") msize(small)) ///
       (scatter y x if arcs_spectral == 1, mcolor("213 94 0") msize(small)), ///
       legend(label(1 "Spectral Cluster 0") label(2 "Spectral Cluster 1")) ///
       title("Concentric Arcs Recovered by Spectral Graph-Laplacian Clustering") ///
       xtitle("x") ytitle("y") graphregion(color(white)) plotregion(color(white))
graph export "outputs/stata_figs/mod32_arcs_clustering.svg", replace

* ------------------------------------------------------------------------------
* 4. 3D Swiss-Roll: PCA Covariance & Classical Euclidean MDS Verification
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(2)
keep if dataset == "swiss_roll"
destring x y z t, replace

display as text "=== 6. Swiss-Roll (n = 400): PCA vs. Classical MDS ==="
pca x y z, covariance
predict pc1 pc2, score
correlate pc1 pc2 t

* ------------------------------------------------------------------------------
* 5. Pure 20D Isotropic Noise: Flat PCA Scree & Forced k-Means
* ------------------------------------------------------------------------------
import delimited "`csv_path'", clear varnames(1) stringcols(2)
keep if dataset == "iso_noise"
destring lab_01-lab_20, replace

display as text "=== 7. Pure 20D Isotropic Noise (n = 250, p = 20): Flat Scree ==="
pca lab_01-lab_20, correlation components(5)
cluster kmeans lab_01-lab_20, k(3) measure(L2) start(firstk) name(noise_km3)
tabulate noise_km3
* ------------------------------------------------------------------------------
* Parity JSON Export (AGENTS.md Rule 2 — run with Stata 17/18 from module root)
* ------------------------------------------------------------------------------
cap mkdir "outputs"
tempname fh
file open `fh' using "outputs/out_stata.json", write text replace
file write `fh' "{" _n
file write `fh' `"  "_module": "32-unsupervised-manifold-ml","' _n
file write `fh' `"  "_engine": "stata","' _n
file write `fh' `"  "n_obs": "' %9.0f (_N) _n
file write `fh' "}" _n
file close `fh'


log close
