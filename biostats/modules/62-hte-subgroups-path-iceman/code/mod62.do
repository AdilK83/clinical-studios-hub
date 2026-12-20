* ==============================================================================
* Module 62: Heterogeneous Treatment Effects (HTE), Subgroup Design & Predictive Markers (PATH)
* Standalone Stata 17/18 verification script
* Reads frozen shared/dgp/mod62_hte_path.csv
* Run from: modules/62-hte-subgroups-path-iceman/
*   stata-mp -b do code/mod62.do
* ==============================================================================

version 17.0
clear all
set more off

cap log close
log using "outputs/stata_log.txt", text replace

* 1. Load frozen Dataset 1 (Constant-Relative-Effect Risk-Gradient Trial, n = 2000)
import delimited using "../../shared/dgp/mod62_hte_path.csv", clear varnames(1)
preserve
keep if dataset == "risk_gradient"

di as text "=== Dataset 1: Constant-Relative-Effect Risk-Gradient Trial ==="
tab trt y, row
logistic y i.trt

* Prognostic vs. Predictive Marker Test (x3_biomarker_z)
logit y i.trt c.x1_age_z c.x2_severity_z c.x3_biomarker_z i.trt#c.x3_biomarker_z

* Blinded Internal Whole-Trial Baseline Risk Score (PATH Statement)
logit y c.x1_age_z c.x2_severity_z c.x3_biomarker_z
predict double lp_internal, xb
predict double p_internal, pr

* Linear risk-by-treatment interaction on blinded internal score
logit y i.trt##c.lp_internal

* Break It: Control-Only Baseline Risk Score (demonstrating overfitting bias)
logit y c.x1_age_z c.x2_severity_z c.x3_biomarker_z if trt == 0
predict double lp_ctrl_only, xb
logit y i.trt##c.lp_ctrl_only

* PATH 3-Knot Restricted Cubic Spline Model (knots at 10th, 50th, 90th pct)
_pctile lp_internal, percentiles(10 50 90)
scalar t1 = r(r1)
scalar t2 = r(r2)
scalar t3 = r(r3)

gen double s1 = lp_internal
gen double s2 = (max(lp_internal - t1, 0)^3 ///
    - ((t3 - t1)/(t3 - t2)) * max(lp_internal - t2, 0)^3 ///
    + ((t2 - t1)/(t3 - t2)) * max(lp_internal - t3, 0)^3) / ((t3 - t1)^2)

logit y i.trt c.s1 c.s2
estimates store path_m0
logit y i.trt c.s1 c.s2 i.trt#c.s1 i.trt#c.s2
estimates store path_m1
lrtest path_m0 path_m1

* Marginal Absolute Risk Reduction ARR(risk) via margins across baseline risk
margins, dydx(trt) at(s1=(-2.944439 -1.734601 -0.847298 -0.200671))

* Risk quartiles
xtile risk_q = p_internal, nq(4)
bysort risk_q trt: summarize y p_internal

restore

* 2. Dataset 2: Noisy 8-Subgroup Trial (n = 800, True Global Null Heterogeneity)
keep if dataset == "noisy_subgroups"
di as text "=== Dataset 2: Noisy 8-Subgroup Trial (Naive vs. Shrinkage) ==="
logit y i.trt

local sgs sg1_age65 sg2_female sg3_ckd sg4_diabetes ///
          sg5_high_crp sg6_prior_hosp sg7_region_b sg8_steroid_use

mata:
    theta = J(8, 1, .)
    se    = J(8, 1, .)
    d_int = J(8, 1, .)
    s_int = J(8, 1, .)
    p_int = J(8, 1, .)
end

local k = 1
foreach sg of local sgs {
    qui logit y i.trt##i.`sg'
    lincom 1.trt#1.`sg'
    local bi = r(estimate)
    local si = r(se)
    local pi = 2 * normal(-abs(`bi' / `si'))

    qui logit y i.trt if `sg' == 1
    lincom 1.trt
    local bt = r(estimate)
    local st = r(se)

    mata: d_int[`k'] = `bi'; s_int[`k'] = `si'; p_int[`k'] = `pi'
    mata: theta[`k'] = `bt'; se[`k'] = `st'
    di as text "`sg': int_logOR=" %6.3f `bi' " (p=" %5.4f `pi' ") | sg==1 OR=" %5.3f exp(`bt')
    local ++k
}

* 3. Mata: Hierarchical Partial-Pooling Shrinkage & Interaction Sample-Size Multipliers
mata:
    w_fe   = 1 :/ (se :^ 2)
    mu_fe  = sum(w_fe :* theta) / sum(w_fe)
    Q_stat = sum(w_fe :* ((theta :- mu_fe) :^ 2))
    C_den  = sum(w_fe) - sum(w_fe :^ 2) / sum(w_fe)
    tau2_dl = max((0, (Q_stat - 7) / C_den))

    tau2_prior = 0.15^2
    B_sg   = tau2_prior :/ (tau2_prior :+ (se :^ 2))
    th_shr = mu_fe :+ B_sg :* (theta :- mu_fe)

    printf("Pooled FE log-OR = %7.4f | Q = %6.3f | DL tau2 = %6.4f\n", mu_fe, Q_stat, tau2_dl)
    printf("Naive vs Shrunk ORs (tau_prior = 0.15):\n")
    (exp(theta), exp(th_shr), B_sg)

    /* Exact Interaction Sample-Size Multipliers */
    rhos = (1.00 \ 0.75 \ 0.50 \ 0.25)
    mult = 4 :/ (rhos :^ 2)
    printf("Interaction Sample-Size Multipliers (rho, M = 4 / rho^2):\n")
    (rhos, mult)
end

log close
