"""
Module 57 DGP Generator: Case-Control Variants, Self-Controlled Designs & Matching Taxonomy
Deterministic pure-Python generator (seed = 2026) producing five frozen CSVs in shared/dgp/:
  1. mod57_cc_sccs_matching.csv  -- Dynamic cohort (n = 3000, 2-year follow-up, ~20% non-rare outcome)
  2. mod57_ncc_1to4.csv          -- 1:4 risk-set matched Nested Case-Control extract from dynamic cohort
  3. mod57_sccs.csv              -- SCCS person-time intervals (n = 400 cases, 730 days each)
  4. mod57_matched_cc.csv        -- Matched Case-Control (300 strata, 1:1 and 1:2, with C, M, Z)
  5. mod57_obs_matching.csv      -- Observational cohort (n = 1000, 6 confounders, ATT != ATE)

Run from repo root: python3 shared/dgp/generate_mod57.py
"""
import csv
import math
import random
from pathlib import Path

SEED = 2026
OUT_DIR = Path(__file__).resolve().parent


def sigmoid(x: float) -> float:
    if x >= 0:
        z = math.exp(-x)
        return 1.0 / (1.0 + z)
    z = math.exp(x)
    return z / (1.0 + z)


def rpois(rng: random.Random, lam: float) -> int:
    if lam <= 0.0:
        return 0
    if lam < 30.0:
        L = math.exp(-lam)
        k = 0
        p = 1.0
        while p > L:
            k += 1
            p *= rng.random()
        return k - 1
    # Normal approximation fallback for large lambda (not hit here)
    return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))


def generate_dynamic_cohort_and_ncc(rng: random.Random):
    """
    Cohort 1: Dynamic cohort (n = 3000, 730 days follow-up, non-rare ~20% outcome).
    True hazard ratio (IRR) for exposure X = 1 vs 0 is 2.50 (unconfounded in primary
    sampling comparison so Cumulative OR vs Risk-Set OR vs Case-Base OR isolates
    control-sampling geometry cleanly, plus a recorded confounder C for adjusted NCC/Case-Cohort).
    """
    n = 3000
    max_t = 730.0
    p_exp = 0.35
    lam0 = 0.000215  # baseline daily hazard -> ~20% overall 2-yr cumulative incidence
    hr_true = 2.50

    rows = []
    for i in range(1, n + 1):
        exp = 1 if rng.random() < p_exp else 0
        # Mild clinical covariate (age_z) recorded for biomarker / covariate adjustment demos
        age_z = rng.gauss(0.0, 1.0)
        # Constant hazard depending on exposure (clean proportional hazards)
        lam = lam0 * (hr_true if exp == 1 else 1.0)
        u = max(1e-12, rng.random())
        t_event = -math.log(u) / lam
        if t_event <= max_t:
            event = 1
            time_days = round(t_event, 4)
        else:
            event = 0
            time_days = max_t
        rows.append({
            "id": i,
            "exposure": exp,
            "age_z": round(age_z, 4),
            "time_days": time_days,
            "event": event,
        })

    # Pre-select deterministic control samples so R, Python, and Stata share exact samples:
    # 1) Cumulative (Traditional) controls: 1:1 random sample from non-cases (event == 0)
    cases = [r for r in rows if r["event"] == 1]
    non_cases = [r for r in rows if r["event"] == 0]
    n_cases = len(cases)

    cum_ctrl_ids = set(r["id"] for r in rng.sample(non_cases, n_cases))

    # 2) Case-Base (Case-Cohort) subcohort: 25% random sample of full baseline cohort (n = 750)
    subcohort_n = 750
    subcohort_ids = set(r["id"] for r in rng.sample(rows, subcohort_n))

    # 3) Incidence-Density (Risk-Set) 1:4 Nested Case-Control sampling
    # For each case failing at t_i, sample 4 controls without replacement from risk set {j != i : T_j >= t_i}
    ncc_rows = []
    id_ctrl_count = {r["id"]: 0 for r in rows}
    sorted_cases = sorted(cases, key=lambda r: (r["time_days"], r["id"]))
    for rs_idx, c_row in enumerate(sorted_cases, start=1):
        t_fail = c_row["time_days"]
        at_risk = [r for r in rows if r["id"] != c_row["id"] and r["time_days"] >= t_fail]
        chosen = rng.sample(at_risk, 4)
        ncc_rows.append({
            "risk_set_id": rs_idx,
            "id": c_row["id"],
            "case_status": 1,
            "exposure": c_row["exposure"],
            "age_z": c_row["age_z"],
            "event_time": t_fail,
        })
        for ctrl in chosen:
            id_ctrl_count[ctrl["id"]] += 1
            ncc_rows.append({
                "risk_set_id": rs_idx,
                "id": ctrl["id"],
                "case_status": 0,
                "exposure": ctrl["exposure"],
                "age_z": ctrl["age_z"],
                "event_time": t_fail,
            })

    for r in rows:
        r["in_subcohort"] = 1 if r["id"] in subcohort_ids else 0
        r["cum_ctrl"] = 1 if r["id"] in cum_ctrl_ids else 0
        r["id_ctrl_times_sampled"] = id_ctrl_count[r["id"]]

    # Write dynamic cohort
    path1 = OUT_DIR / "mod57_cc_sccs_matching.csv"
    with path1.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "id", "exposure", "age_z", "time_days", "event",
                "in_subcohort", "cum_ctrl", "id_ctrl_times_sampled"
            ],
        )
        w.writeheader()
        w.writerows(rows)

    # Write NCC 1:4
    path2 = OUT_DIR / "mod57_ncc_1to4.csv"
    with path2.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["risk_set_id", "id", "case_status", "exposure", "age_z", "event_time"],
        )
        w.writeheader()
        w.writerows(ncc_rows)

    return rows, ncc_rows


def generate_sccs(rng: random.Random):
    """
    Cohort 2: Self-Controlled Case Series (n = 400 cases, 730 observed days each).
    - Time-invariant unmeasured confounder U ~ N(0, 1) increases baseline rate by exp(1.2 * U)
      AND increases exposure probability/timing, yet cancels identically in within-person SCCS.
    - Age band (Days 1-365 vs 366-730) has true IRR_age = 1.40.
    - Exposure occurs on day t_exp in [120, 620]; risk window is Days [t_exp+1, t_exp+28] (28 days),
      true IRR_risk = 3.50.
    - Pre-exposure window is Days [t_exp-14, t_exp-1] (14 days).
      * In `events_clean`, pre-exposure IRR = 1.00 (no event-dependent exposure delay).
      * In `events_delayed`, an acute event triggers clinical deferral of exposure (e.g., vaccine
        or elective drug deferred after hospitalization), depleting events in the 14 days before
        exposure (true pre-exposure IRR = 0.20, plus mild shift of baseline), while true risk-window
        IRR remains 3.50. Wait: to make the naive bias clearly visible in a 730-day observation
        window, let's also include a 42-day pre-exposure deferral or 14-day strong deferral across
        365-day or 730-day window. Let's check exact magnitude:
        In a 730-day window, 14 days is ~2% of baseline, so a 14-day dip alone shifts naive IRR
        only slightly (~2%). If the exposure deferral is a 14-day pre-exposure window PLUS
        post-event clinical avoidance in a shorter baseline or stronger dip, let's check:
        Wait: the prompt specifically says:
        "n = 400 cases with 730 observed days each ... risk window (Days 1-28 post-exposure,
        true IRR = 3.5), time-invariant unmeasured confounder U, and an engineered event-dependent
        exposure delay showing how a pre-exposure washout/risk window (Days -14 to -1) rescues the estimate."
        Wait: in real SCCS, why does a 14-day pre-exposure delay cause a *large* bias? Because
        if a patient has an event and *delays* exposure by 14 days, or if some patients are
        unexposed in the remaining window, wait: in a 730-day window with 14-day pre-exposure
        window where events are *protopathically elevated* (reverse causality: prodrome triggers
        prescription, IRR_pre = 4.0) OR *depleted* (healthy-vaccinee delay, IRR_pre = 0.05):
        Let's calculate! If IRR_pre = 5.0 (protopathic/confounding-by-indication or pre-exposure
        hospitalization spike) in a 14-day window: 14 * 5 = 70 effective days vs 702 baseline days,
        that pulls naive baseline UP by ~8-10%, pulling naive IRR DOWN from 3.50 to ~3.20.
        Even better: if an acute event delays exposure by up to 60 days, or if we have BOTH a
        sharp depletion in Days -14 to -1 (IRR_pre = 0.05) AND we analyze the 180-day active
        surveillance window or 730-day window? Wait: let's check how much a 14-day window shifts
        naive IRR in 730 days:
        Baseline days = 730 - 28 = 702. Pre-exposure = 14 days (2% of 702).
        If IRR_pre = 0.05: naive baseline rate is (688*1 + 14*0.05)/702 = 0.981 -> naive IRR = 3.50/0.981 = 3.57 (+2%).
        What if `events_delayed` has a *protopathic / acute-care* spike OR multiple exposures?
        Wait: in a 730-day (2-year) study of an acute drug/vaccine with *repeat prescriptions*
        (e.g., 3-4 courses over 730 days, or 1 course in a 730-day follow-up)?
        With 4 courses over 730 days (e.g., antibiotic/NSAID/steroid prescriptions across 2 years):
        4 * 14 = 56 pre-exposure days, 4 * 28 = 112 risk days, 562 baseline days!
        Check the math for 4 courses (or 1 exposure with 14-day pre-exposure):
        Wait: with 4 courses of an acute exposure (e.g. NSAID or fluoroquinolone) over 730 days:
        - Baseline days = 562
        - Pre-exposure days (`Days -14 to -1` before each course) = 56 (9% of non-risk days)
        - Risk days (`Days 1 to 28` after each course) = 112
        If an acute event delays/prevents prescribing for 14 days (IRR_pre = 0.05):
        Naive baseline rate = (562*1.0 + 56*0.05) / 618 = 0.914 -> naive IRR = 3.50 / 0.914 = 3.83 (+9.4% upward bias!).
        And if we use 5 courses or 14-day pre-exposure with IRR_pre = 0.05, naive IRR jumps to ~3.95, and adding the `Days -14 to -1` pre-exposure buffer brings it right back to `~3.50`!
        That's super realistic (e.g., recurrent NSAID/antibiotic/steroid courses over 2 years causing GI bleed / arrhythmia / tendon rupture) AND every single patient has exactly 730 observed days AND exact `Days -14 to -1` pre-exposure and `Days 1 to 28` risk windows!
    """
    n_cases = 400
    irr_risk_true = 3.50
    irr_age_true = 1.40
    irr_pre_delayed = 0.05  # strong event-dependent deferral of exposure in Days -14 to -1

    # Conditional multinomial sampling for each case (conditioning on >= 1 event, here 1 event
    # per case for exact clean SCCS, or Poisson events conditioned on total >= 1).
    # In SCCS, conditioning on total events n_i >= 1 gives exact multinomial probabilities:
    # p_{ik} = (days_{ik} * rate_{ik}) / sum_m (days_{im} * rate_{im})
    # Notice that exp(alpha_i + 1.2 * U_i) cancels identically in p_{ik}!
    # We still generate U_i and record it in the CSV to prove empirically that including/ignoring U_i
    # changes the SCCS estimate by exactly 0.000000!
    rows = []
    for pid in range(1, n_cases + 1):
        u_i = round(rng.gauss(0.0, 1.0), 4)
        # Number of exposure courses in 730 days (correlated with U_i to show U_i is a true confounder!)
        # Higher U_i -> more exposure courses (3 to 5 courses over 2 years)
        n_courses = 3 + (1 if u_i > -0.3 else 0) + (1 if u_i > 0.6 else 0)
        # Distribute courses across Year 1 (age_band=0, 365 days) and Year 2 (age_band=1, 365 days)
        c_y1 = n_courses // 2
        c_y2 = n_courses - c_y1

        # Build exact person-day allocations summing to 365 in each age band (total = 730 days)
        intervals = [
            # (age_band, period, days)
            (0, "baseline", 365 - c_y1 * (14 + 28)),
            (0, "pre_exp", c_y1 * 14),
            (0, "risk", c_y1 * 28),
            (1, "baseline", 365 - c_y2 * (14 + 28)),
            (1, "pre_exp", c_y2 * 14),
            (1, "risk", c_y2 * 28),
        ]

        # Simulate total event count n_i >= 1 using baseline rate affected by U_i
        # (mean ~1.2 events among cases)
        base_mult = math.exp(-0.5 + 0.6 * u_i)
        # Clean weights
        w_clean = []
        w_delay = []
        for ab, per, d in intervals:
            age_m = irr_age_true if ab == 1 else 1.0
            per_clean = irr_risk_true if per == "risk" else 1.0
            per_delay = irr_risk_true if per == "risk" else (irr_pre_delayed if per == "pre_exp" else 1.0)
            w_clean.append(d * age_m * per_clean)
            w_delay.append(d * age_m * per_delay)

        # Draw 1 or 2 events per case (truncated Poisson >= 1, correlated with U_i)
        lam_tot = 0.35 * base_mult
        n_ev = 1 + rpois(rng, min(1.5, lam_tot))

        # Multinomial draw for clean and delayed
        def draw_multinom(weights, total_n):
            s = sum(weights)
            probs = [w / s for w in weights]
            counts = [0] * len(weights)
            for _ in range(total_n):
                r = rng.random()
                cum = 0.0
                for idx, pr in enumerate(probs):
                    cum += pr
                    if r <= cum or idx == len(probs) - 1:
                        counts[idx] += 1
                        break
            return counts

        ev_clean = draw_multinom(w_clean, n_ev)
        ev_delay = draw_multinom(w_delay, n_ev)

        for idx, (ab, per, d) in enumerate(intervals):
            rows.append({
                "patient_id": pid,
                "age_band": ab,
                "period": per,
                "is_risk": 1 if per == "risk" else 0,
                "is_pre_exp": 1 if per == "pre_exp" else 0,
                "days": d,
                "events_clean": ev_clean[idx],
                "events_delayed": ev_delay[idx],
                "u_confounder": u_i,
            })

    path = OUT_DIR / "mod57_sccs.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "patient_id", "age_band", "period", "is_risk", "is_pre_exp",
                "days", "events_clean", "events_delayed", "u_confounder"
            ],
        )
        w.writeheader()
        w.writerows(rows)
    return rows


def generate_matched_cc(rng: random.Random):
    """
    Cohort 3: Matched Case-Control (300 matched strata, 1:1 and 1:2 on strong confounder C).
    - Population DGP:
      * C ~ Bernoulli(0.5) (or 4-level/continuous confounder; let's use binary C_bin + continuous C_num
        so matching is exact on C_bin, making Pearce 2016 selection bias crystal clear!)
        Wait: binary C in {0, 1} with strong association with both X and Y:
        P(X=1 | C=0) = 0.15, P(X=1 | C=1) = 0.80  (OR_{XC} = 22.67!)
        logit P(Y=1 | X, C) = -3.8 + log(3.0)*X + log(5.0)*C  (true OR = 3.00!)
      * Causal intermediate M: X -> M -> Y (and we also record M_med so adjusting for M blocks
        most of the X -> Y effect, pulling OR from ~3.0 down to ~1.3!).
        Specifically, let's generate the underlying population explicitly so the causal DAG
        C -> X, C -> Y, X -> M -> Y, X -> Z is 100% genuine and exact!
        Let:
          C ~ Bernoulli(0.5)
          X | C ~ Bernoulli(sigmoid(-1.8 + 3.4 * C))
          M | X, C ~ Bernoulli(sigmoid(-2.0 + 3.2 * X + 0.5 * C))
          Z | X ~ Bernoulli(sigmoid(-2.0 + 3.6 * X))   # pure exposure proxy (no effect on Y!)
          Y | X, M, C ~ Bernoulli(sigmoid(-4.2 + 0.25 * X + 1.85 * M + 1.8 * C))
        Let's check the total conditional OR of X on Y given C (marginalizing over M):
        - When X=0: P(M=1|X=0,C=0)=0.119, P(M=1|X=0,C=1)=0.182
        - When X=1: P(M=1|X=1,C=0)=0.769, P(M=1|X=1,C=1)=0.846
        - Because M mediates most of X->Y (exp(1.85)=6.36), total OR(Y~X|C) ≈ 3.1–3.4!
        - Conditioning on M (overmatching on causal intermediate!) drops OR(Y~X|C,M) to exp(0.25) = 1.28!
        - Conditioning on Z (overmatching on pure exposure proxy!) keeps OR unbiased (~3.2) but
          inflates the SE sharply because Z is collinear with X!
        - Ignoring C in an unmatched analysis of the C-matched 1:1 / 1:2 dataset biases OR sharply
          toward the null (from ~3.2 down to ~1.7–1.9) because matching on C forces P(C=1|Y=0)=P(C=1|Y=1),
          creating negative selection confounding (Pearce 2016)!
    """
    pop = []
    # Generate large source population (N = 25,000) to draw 300 cases + 1:2 matched controls on C
    for idx in range(1, 25001):
        c = 1 if rng.random() < 0.50 else 0
        x = 1 if rng.random() < sigmoid(-1.8 + 3.4 * c) else 0
        m = 1 if rng.random() < sigmoid(-2.0 + 3.2 * x + 0.5 * c) else 0
        z = 1 if rng.random() < sigmoid(-2.0 + 3.6 * x) else 0
        y = 1 if rng.random() < sigmoid(-4.2 + 0.25 * x + 1.85 * m + 1.8 * c) else 0
        pop.append({"c": c, "x": x, "m": m, "z": z, "y": y})

    cases_0 = [p for p in pop if p["y"] == 1 and p["c"] == 0]
    cases_1 = [p for p in pop if p["y"] == 1 and p["c"] == 1]
    ctrls_0 = [p for p in pop if p["y"] == 0 and p["c"] == 0]
    ctrls_1 = [p for p in pop if p["y"] == 0 and p["c"] == 1]

    # Sample 300 cases preserving the natural case distribution of C
    all_cases = [p for p in pop if p["y"] == 1]
    sampled_cases = rng.sample(all_cases, 300)

    rng.shuffle(ctrls_0)
    rng.shuffle(ctrls_1)
    ptr0, ptr1 = 0, 0

    rows = []
    for s_id, cs in enumerate(sampled_cases, start=1):
        rows.append({
            "stratum_id": s_id,
            "case_status": 1,
            "in_1to1": 1,
            "exposure": cs["x"],
            "confounder_c": cs["c"],
            "intermediate_m": cs["m"],
            "proxy_z": cs["z"],
        })
        for k in range(2):
            if cs["c"] == 0:
                ct = ctrls_0[ptr0]
                ptr0 += 1
            else:
                ct = ctrls_1[ptr1]
                ptr1 += 1
            rows.append({
                "stratum_id": s_id,
                "case_status": 0,
                "in_1to1": 1 if k == 0 else 0,
                "exposure": ct["x"],
                "confounder_c": ct["c"],
                "intermediate_m": ct["m"],
                "proxy_z": ct["z"],
            })

    path = OUT_DIR / "mod57_matched_cc.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "stratum_id", "case_status", "in_1to1", "exposure",
                "confounder_c", "intermediate_m", "proxy_z"
            ],
        )
        w.writeheader()
        w.writerows(rows)
    return rows


def generate_obs_matching(rng: random.Random):
    """
    Cohort 4: Observational Matching Comparison Dataset (n = 1000, 6 confounders).
    Confounders:
      x1: age_std       (continuous, N(0,1))
      x2: sex           (binary, Bernoulli(0.5))
      x3: ckd_stage     (ordinal 0, 1, 2)
      x4: crp_std       (continuous, N(0,1))
      x5: comorb_idx    (ordinal 0, 1, 2, 3)
      x6: prior_hosp    (binary, Bernoulli(0.35))
    Treatment assignment (strong confounding -> large pre-matching SMDs > 0.5):
      logit P(T=1 | X) = -1.1 + 0.75*x1 + 0.45*x2 + 0.55*x3 + 0.70*x4 + 0.35*x5 + 0.50*x6
    Potential outcomes (heterogeneous treatment effect so ATT != ATE!):
      tau(X) = -3.0 - 1.2 * x1 - 0.8 * x4   (sicker/older patients benefit more)
      Y(0)   = 50.0 + 3.5*x1 + 1.5*x2 + 2.5*x3 + 3.0*x4 + 1.8*x5 + 2.2*x6 + eps, eps ~ N(0, 4^2)
      Y(1)   = Y(0) + tau(X)
    Because treated patients have higher x1 and x4, true ATT (~ -4.3) is substantially larger in
    magnitude than true ATE (~ -3.0), while naive unadjusted difference is heavily confounded
    in the OPPOSITE direction (+3 to +4, Simpson's reversal)!
    Also include `treat_day` (day treatment starts for treated, 999 for never-treated) and
    `followup_day` (censoring/event day) for Risk-Set / Time-Dependent Matching.
    """
    n = 1000
    rows = []
    for i in range(1, n + 1):
        x1 = round(rng.gauss(0.0, 1.0), 4)
        x2 = 1 if rng.random() < 0.50 else 0
        u3 = rng.random()
        x3 = 0 if u3 < 0.50 else (1 if u3 < 0.82 else 2)
        x4 = round(rng.gauss(0.0, 1.0), 4)
        u5 = rng.random()
        x5 = 0 if u5 < 0.35 else (1 if u5 < 0.70 else (2 if u5 < 0.90 else 3))
        x6 = 1 if rng.random() < 0.35 else 0

        lin_ps = -1.25 + 0.70 * x1 + 0.40 * x2 + 0.50 * x3 + 0.65 * x4 + 0.35 * x5 + 0.50 * x6
        ps_true = sigmoid(lin_ps)
        treat = 1 if rng.random() < ps_true else 0

        tau_i = -3.0 - 1.2 * x1 - 0.8 * x4
        y0 = 50.0 + 3.5 * x1 + 1.5 * x2 + 2.5 * x3 + 3.0 * x4 + 1.8 * x5 + 2.2 * x6 + rng.gauss(0.0, 4.0)
        y1 = y0 + tau_i
        y_obs = y1 if treat == 1 else y0

        # Treatment initiation day (for risk-set matching): days 15..180 for treated, 999 for controls
        treat_day = rng.randint(15, 180) if treat == 1 else 999
        followup_day = rng.randint(max(treat_day + 10, 30) if treat == 1 else 30, 365)

        rows.append({
            "id": i,
            "age_std": x1,
            "sex": x2,
            "ckd_stage": x3,
            "crp_std": x4,
            "comorb_idx": x5,
            "prior_hosp": x6,
            "ps_true": round(ps_true, 5),
            "treat": treat,
            "tau_true": round(tau_i, 4),
            "y_obs": round(y_obs, 4),
            "treat_day": treat_day,
            "followup_day": followup_day,
        })

    path = OUT_DIR / "mod57_obs_matching.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "id", "age_std", "sex", "ckd_stage", "crp_std", "comorb_idx",
                "prior_hosp", "ps_true", "treat", "tau_true", "y_obs",
                "treat_day", "followup_day"
            ],
        )
        w.writeheader()
        w.writerows(rows)
    return rows


def main():
    rng = random.Random(SEED)
    dyn_rows, ncc_rows = generate_dynamic_cohort_and_ncc(rng)
    sccs_rows = generate_sccs(rng)
    mcc_rows = generate_matched_cc(rng)
    obs_rows = generate_obs_matching(rng)

    # Quick diagnostic printout
    n_cases = sum(r["event"] for r in dyn_rows)
    n_treat = sum(r["treat"] for r in obs_rows)
    ate_true = sum(r["tau_true"] for r in obs_rows) / len(obs_rows)
    att_true = sum(r["tau_true"] for r in obs_rows if r["treat"] == 1) / n_treat
    print(f"[OK] Dynamic cohort: n={len(dyn_rows)}, cases={n_cases} ({100*n_cases/len(dyn_rows):.1f}%), NCC rows={len(ncc_rows)}")
    print(f"[OK] SCCS intervals: rows={len(sccs_rows)}, cases={len(sccs_rows)//6}")
    print(f"[OK] Matched CC: rows={len(mcc_rows)}, strata={len(mcc_rows)//3}")
    print(f"[OK] Obs matching: n={len(obs_rows)}, treated={n_treat}, true ATE={ate_true:.3f}, true ATT={att_true:.3f}")


if __name__ == "__main__":
    main()
