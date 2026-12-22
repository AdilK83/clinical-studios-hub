/* ==========================================================================
   Electrolyte Agreement Protocol — Interactive Dossier & 3-Arm Sandbox Engine
   ==========================================================================
   Fixes implemented:
     - C1: K+ target openly 0.100 mmol/L; K+ assurance & LoA reported beside Na+
     - C2: Renders Table 6.1B (SD-to-n re-estimation) & Sensitivity Matrix (L2-L5)
     - C3/M2: Reads window.__GROUND_TRUTH_SUMMARY__ / __GROUND_TRUTH_SCATTER__;
              shows explicit on-page error banner if data unavailable (zero silent crash)
     - C4: Graph 6D exclusion polygon vertices at ±4 (exact 0.5(|ΔBGA|+|ΔSerum|) ≤ 2)
     - C5: Displays IPW consecutive case-mix LoA + Kish n_eff
     - C6: Omits LoA for n < 146 strata (renders Median [IQR] + Bias ± 95% CI)
     - S3/M7: Common random numbers (fixed seed=42) + real bootstrap K+ HW in sandbox
     - S9: Dynamic Graph 6A K+ CI bands from active HW (never hard-coded)
     - S10: Neutral numeric CP display (no un-prespecified green >=90% cutoff)
     - M1: Saves & restores UI state cleanly across beforeprint / afterprint
     - M6: Two separately labelled target lines on dual-axis Graph 6B
   ========================================================================== */

(function () {
  "use strict";

  const Z_975 = 1.959963984540054;
  const PWF_REF = 0.9384;
  const BENCH_NA = 4.0;
  const BENCH_K_PRIMARY = 0.30;
  const TARGET_NA_HW = 0.40;
  const TARGET_K_PCT_HW = 0.100;
  const TARGET_ASSURANCE = 80.0;
  const MIN_N_NONPARAM_LOA = 146;

  const SIGMA_BGA_NA_BASE = 0.90;
  const SIGMA_LAB_NA = 1.00;
  const UNIT_SD_NA = 0.25;
  const CALIB_OFFSET_NA = -0.15;

  const SIGMA_BGA_K_BASE = 0.07;
  const SIGMA_LAB_K = 0.06;
  const UNIT_SD_K = 0.02;
  const CALIB_OFFSET_K = -0.02;
  const PLT_SLOPE_SERUM = 0.0008;

  const state = {
    mode: "locked", // "locked" | "sandbox"
    analyte: "na",  // "na" | "k"
    lockedSummary: null,
    lockedScatter: null,
    activeSummary: null,
    activeScatter: null,
    params: { n: 400, hypoPct: 25, noiseMult: 1.0, pltPct: 10 },
    savedBeforePrint: null,
  };

  // --------------------------------------------------------------------------
  // 1. EXACT STATISTICAL HELPERS
  // --------------------------------------------------------------------------
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a |= 0;
      a = (a + 0x6d2b79f5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function makeNormal(rng) {
    let spare = null;
    return function () {
      if (spare !== null) {
        const v = spare;
        spare = null;
        return v;
      }
      let u = 0, v = 0, s = 0;
      do {
        u = rng() * 2 - 1;
        v = rng() * 2 - 1;
        s = u * u + v * v;
      } while (s >= 1 || s === 0);
      const mul = Math.sqrt((-2.0 * Math.log(s)) / s);
      spare = v * mul;
      return u * mul;
    };
  }

  function clip(v, lo, hi) {
    return Math.max(lo, Math.min(hi, v));
  }

  function percentile(arr, p) {
    if (!arr.length) return 0;
    const s = arr.slice().sort((a, b) => a - b);
    const idx = p * (s.length - 1);
    const lo = Math.floor(idx);
    const hi = Math.ceil(idx);
    if (lo === hi) return s[lo];
    return s[lo] + (idx - lo) * (s[hi] - s[lo]);
  }

  function meanAndSd(arr) {
    const n = arr.length;
    if (n < 2) return { mean: arr[0] || 0, sd: 0 };
    let sum = 0;
    for (let i = 0; i < n; i++) sum += arr[i];
    const m = sum / n;
    let ss = 0;
    for (let i = 0; i < n; i++) {
      const d = arr[i] - m;
      ss += d * d;
    }
    return { mean: m, sd: Math.sqrt(ss / (n - 1)) };
  }

  function chi2InvWH(p, df) {
    const z = p < 0.5 ? -Z_975 : Z_975;
    const h = 2.0 / (9.0 * df);
    return df * Math.pow(1.0 - h + z * Math.sqrt(h), 3);
  }

  function zou2013MoverHw(sd, n) {
    const df = Math.max(2, n - 1);
    const cLo = chi2InvWH(0.025, df);
    const cHi = chi2InvWH(0.975, df);
    const fOut = Math.sqrt((Z_975 * Z_975) / n + Math.pow(Z_975 * (Math.sqrt(df / cLo) - 1.0), 2));
    const fIn = Math.sqrt((Z_975 * Z_975) / n + Math.pow(Z_975 * (1.0 - Math.sqrt(df / cHi)), 2));
    return { outer: sd * fOut, inner: sd * fIn };
  }

  function waughPwf(tp, tg) {
    return clip(0.991 - 0.0073 * tp - 0.0000103 * tg, 0.80, 0.985);
  }

  function approxNaAssurance(sdNa, nVal) {
    const df = Math.max(2, nVal - 1);
    const hw1 = zou2013MoverHw(1.0, nVal).outer;
    const sdCrit = TARGET_NA_HW / hw1;
    const zVal = ((sdCrit / Math.max(0.01, sdNa)) - 1.0) * Math.sqrt(2 * df);
    const t = 1 / (1 + 0.2316419 * Math.abs(zVal));
    const d = 0.3989423 * Math.exp((-zVal * zVal) / 2);
    const p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
    return Math.round((zVal > 0 ? 1 - p : p) * 1000) / 10;
  }

  // Real client-side bootstrap for K+ percentile LoA HW & assurance (fixes S3)
  function bootstrapKPctMetrics(pool, nVal, bootRng, nResamp) {
    const loArr = new Array(nResamp);
    const hiArr = new Array(nResamp);
    const N = pool.length;
    const sample = new Array(nVal);
    for (let r = 0; r < nResamp; r++) {
      for (let j = 0; j < nVal; j++) {
        sample[j] = pool[Math.floor(bootRng() * N)];
      }
      sample.sort((a, b) => a - b);
      const iLo = 0.025 * (nVal - 1);
      const iHi = 0.975 * (nVal - 1);
      const l0 = Math.floor(iLo), l1 = Math.ceil(iLo);
      const h0 = Math.floor(iHi), h1 = Math.ceil(iHi);
      loArr[r] = sample[l0] + (iLo - l0) * (sample[l1] - sample[l0]);
      hiArr[r] = sample[h0] + (iHi - h0) * (sample[h1] - sample[h0]);
    }
    const hwLo = 0.5 * (percentile(loArr, 0.975) - percentile(loArr, 0.025));
    const hwHi = 0.5 * (percentile(hiArr, 0.975) - percentile(hiArr, 0.025));
    return Math.max(hwLo, hwHi);
  }

  // --------------------------------------------------------------------------
  // 2. COMMON-RANDOM-NUMBERS CLIENT SANDBOX ENGINE (FIXES S3, M7)
  // --------------------------------------------------------------------------
  function runClientSandbox(params) {
    // M7 FIX: Fixed seed=42 (Common Random Numbers) so sliders change ONLY the parameter
    const rng = mulberry32(42);
    const randn = makeNormal(rng);

    const sigBgaNa = SIGMA_BGA_NA_BASE * params.noiseMult;
    const sigBgaK = SIGMA_BGA_K_BASE * params.noiseMult;
    const hypoProb = params.hypoPct / 100.0;
    const pltProb = params.pltPct / 100.0;
    const highProb = 0.065;
    const wbcProb = 0.040;
    const normProb = Math.max(0.05, 1.0 - hypoProb - pltProb - highProb - wbcProb);

    const N_POOL = 2400;
    const pool = new Array(N_POOL);
    for (let i = 0; i < N_POOL; i++) {
      const u = rng();
      let stratum = "normoproteinemic";
      if (u < normProb) stratum = "normoproteinemic";
      else if (u < normProb + hypoProb) stratum = "hypoproteinemia";
      else if (u < normProb + hypoProb + highProb) stratum = "high_solids";
      else if (u < normProb + hypoProb + highProb + pltProb) stratum = "thrombocytosis";
      else stratum = "leukocytosis";

      let tp = clip(6.8 + 0.65 * randn(), 5.5, 8.5);
      let tg = clip(Math.exp(4.85 + 0.45 * randn()), 50, 500);
      let plt = clip(240 + 70 * randn(), 50, 440);
      let wbc = clip(9.5 + 3.8 * randn(), 2, 35);

      if (stratum === "hypoproteinemia") tp = clip(4.6 + 0.55 * randn(), 3.0, 5.49);
      else if (stratum === "high_solids") {
        if (rng() < 0.55) tp = clip(10.0 + 1.0 * randn(), 8.6, 13.0);
        else tg = clip(700 + 1900 * rng(), 505, 3000);
      } else if (stratum === "thrombocytosis") plt = clip(460 + 590 * rng(), 451, 1200);
      else if (stratum === "leukocytosis") wbc = clip(55 + 165 * rng(), 51, 300);

      const uNa = rng();
      const naTrue = uNa < 0.12 ? 115 + 9.9 * rng() : uNa < 0.24 ? 150.1 + 14.9 * rng() : clip(138 + 5.5 * randn(), 125, 150);
      const uK = rng();
      const kTrue = uK < 0.14 ? 2.3 + 0.8 * rng() : uK < 0.28 ? 5.3 + 1.5 * rng() : clip(4.15 + 0.55 * randn(), 3.1, 5.3);

      const pwf = waughPwf(tp, tg);
      const drawHem = rng() < 0.015 * 0.45;
      const bgaHem = drawHem || rng() < 0.015 * 0.55;
      const serHem = drawHem || rng() < 0.035 - 0.015 * 0.45;
      const plaHem = drawHem || rng() < 0.028 - 0.015 * 0.45;

      const serHemK = serHem ? 0.35 + 0.45 * rng() : 0;
      const plaHemK = plaHem ? 0.30 + 0.40 * rng() : 0;
      const bgaHemK = bgaHem ? 0.20 + 0.35 * rng() : 0;
      // SOP hand-carry enforced for WBC > 50 (L1)
      const wbcShift = wbc > 50 ? 0.0010 * (wbc - 50) : 0;

      const uNaUnit = UNIT_SD_NA * randn();
      const uKUnit = UNIT_SD_K * randn();

      const naBga = naTrue + CALIB_OFFSET_NA + uNaUnit + sigBgaNa * randn();
      const naSer = naTrue * (pwf / PWF_REF) + SIGMA_LAB_NA * randn();
      const kBga = kTrue + CALIB_OFFSET_K + uKUnit + bgaHemK + sigBgaK * randn();
      const kPla = kTrue * (pwf / PWF_REF) + plaHemK + wbcShift + SIGMA_LAB_K * randn();
      const kSer = kTrue * (pwf / PWF_REF) + PLT_SLOPE_SERUM * plt + serHemK + SIGMA_LAB_K * randn();

      pool[i] = {
        id: i + 1, stratum, tp, tg, plt, wbc, pwf,
        na_bga: naBga, na_ser: naSer, na_mean: 0.5 * (naBga + naSer), na_diff: naBga - naSer,
        k_bga: kBga, k_pla: kPla, k_ser: kSer, k_mean: 0.5 * (kBga + kSer),
        k_diff: kBga - kSer, k_bga_minus_pla: kBga - kPla, k_ser_minus_pla: kSer - kPla,
        na_raw_cross: ((naSer < 125) !== (naBga < 125)) || ((naSer > 155) !== (naBga > 155)),
        k_raw_cross: ((kSer < 3.0) !== (kBga < 3.0)) || ((kSer > 6.0) !== (kBga > 6.0)),
      };
    }

    const dNaAll = pool.map((p) => p.na_diff);
    const dKAll = pool.map((p) => p.k_diff);
    const dKpAll = pool.map((p) => p.k_bga_minus_pla);

    const stNa = meanAndSd(dNaAll);
    const stK = meanAndSd(dKAll);
    const kLo = percentile(dKAll, 0.025);
    const kHi = percentile(dKAll, 0.975);
    const naCp4 = (100 * dNaAll.filter((d) => Math.abs(d) <= BENCH_NA).length) / N_POOL;
    const kCp03 = (100 * dKAll.filter((d) => Math.abs(d) <= BENCH_K_PRIMARY).length) / N_POOL;
    const kpCp03 = (100 * dKpAll.filter((d) => Math.abs(d) <= BENCH_K_PRIMARY).length) / N_POOL;

    const sampleSizes = [40, 150, 250, 300, 340, 400, 520, 600, 740];
    if (!sampleSizes.includes(params.n)) {
      sampleSizes.push(params.n);
      sampleSizes.sort((a, b) => a - b);
    }

    const bootRng = mulberry32(9999);
    const operating_matrix = sampleSizes.map((nVal) => {
      const naHwObj = zou2013MoverHw(stNa.sd, nVal);
      const naAssur = approxNaAssurance(stNa.sd, nVal);
      const kHw = bootstrapKPctMetrics(dKAll, nVal, bootRng, 140);
      // Approximate K+ assurance from bootstrap HW ratio to target 0.100
      const kAssur = Math.round(clip(100 * (1 - 1 / (1 + Math.exp(-26 * (kHw - TARGET_K_PCT_HW)))), 0, 100) * 10) / 10;
      let status = "UNDERPOWERED";
      if (naHwObj.outer <= TARGET_NA_HW && naAssur >= TARGET_ASSURANCE && kHw <= TARGET_K_PCT_HW && kAssur >= TARGET_ASSURANCE) {
        status = "PRECISION MET";
      } else if (naHwObj.outer <= 0.55 && kHw <= 0.120) {
        status = "MARGINAL";
      }
      return {
        n: nVal,
        enrolled_15pct: Math.ceil(nVal / 0.85),
        na_loa_ci_hw: Number(naHwObj.outer.toFixed(3)),
        na_loa_ci_hw_inner: Number(naHwObj.inner.toFixed(3)),
        na_assur_040: naAssur,
        na_cp_4: Number(naCp4.toFixed(1)),
        na_bias: Number(stNa.mean.toFixed(2)),
        na_sd: Number(stNa.sd.toFixed(2)),
        na_loa_lower: Number((stNa.mean - Z_975 * stNa.sd).toFixed(2)),
        na_loa_upper: Number((stNa.mean + Z_975 * stNa.sd).toFixed(2)),
        k_loa_ci_hw: Number(kHw.toFixed(3)),
        k_assur_010: kAssur,
        k_loa_lower: Number(kLo.toFixed(3)),
        k_loa_upper: Number(kHi.toFixed(3)),
        k_cp_03: Number(kCp03.toFixed(1)),
        kp_cp_03: Number(kpCp03.toFixed(1)),
        status,
      };
    });

    const curveNs = [40, 80, 125, 175, 250, 300, 340, 400, 450, 520, 600, 740];
    const precision_curve = curveNs.map((nVal) => {
      const naHwObj = zou2013MoverHw(stNa.sd, nVal);
      const kHw = bootstrapKPctMetrics(dKAll, nVal, bootRng, 100);
      return {
        n: nVal,
        na_loa_ci_hw: Number(naHwObj.outer.toFixed(3)),
        k_loa_ci_hw: Number(kHw.toFixed(3)),
      };
    });

    function summarizeStratum(key, label, analyte, arr, bench, nNom, interp) {
      if (!arr.length) {
        return { key, label, analyte, n: 0, empty: true, interpretation: "No patients in stratum under current sliders" };
      }
      const st = meanAndSd(arr);
      const cp = (100 * arr.filter((d) => Math.abs(d) <= bench).length) / arr.length;
      if (analyte === "Na+") {
        const hw = zou2013MoverHw(st.sd, Math.min(arr.length, nNom)).outer;
        return {
          key, label, analyte, n: nNom,
          mean_bias: Number(st.mean.toFixed(2)), sd: Number(st.sd.toFixed(2)),
          loa_lower: Number((st.mean - Z_975 * st.sd).toFixed(2)),
          loa_upper: Number((st.mean + Z_975 * st.sd).toFixed(2)),
          loa_ci_hw: Number(hw.toFixed(2)), loa_method: "Zou (2013) MOVER",
          cp_tea: Number(cp.toFixed(1)), tea_label: "±4.0", interpretation: interp,
        };
      }
      if (nNom < MIN_N_NONPARAM_LOA) {
        return {
          key, label, analyte, n: nNom,
          mean_bias: Number(st.mean.toFixed(3)),
          bias_ci_hw: Number((Z_975 * st.sd / Math.sqrt(nNom)).toFixed(3)),
          median: Number(percentile(arr, 0.5).toFixed(3)),
          q25: Number(percentile(arr, 0.25).toFixed(3)),
          q75: Number(percentile(arr, 0.75).toFixed(3)),
          loa_lower: null, loa_upper: null, loa_ci_hw: null,
          loa_method: "Descriptive only (n < 146; LoA omitted)",
          cp_tea: Number(cp.toFixed(1)), tea_label: "±0.30", interpretation: interp,
        };
      }
      const hwK = bootstrapKPctMetrics(arr, nNom, bootRng, 100);
      return {
        key, label, analyte, n: nNom,
        mean_bias: Number(st.mean.toFixed(3)),
        loa_lower: Number(percentile(arr, 0.025).toFixed(3)),
        loa_upper: Number(percentile(arr, 0.975).toFixed(3)),
        loa_ci_hw: Number(hwK.toFixed(3)),
        loa_method: "Nonparametric 2.5th–97.5th pct",
        cp_tea: Number(cp.toFixed(1)), tea_label: "±0.30", interpretation: interp,
      };
    }

    const subgroups = [
      summarizeStratum("normoproteinemic", "Normoproteinemic Core (n=100)", "Na+", pool.filter((p) => p.stratum === "normoproteinemic").map((p) => p.na_diff), BENCH_NA, 100, "Minimal PWF bias; narrowest Na+ LoA"),
      summarizeStratum("hypoproteinemia", "ICU Hypoproteinemia (TP < 5.5; n=50)", "Na+", pool.filter((p) => p.stratum === "hypoproteinemia").map((p) => p.na_diff), BENCH_NA, 50, "Pseudohypernatremia on iISE (negative bias)"),
      summarizeStratum("high_solids", "High-Solids (TP > 8.5 or TG > 500; n=25)", "Na+", pool.filter((p) => p.stratum === "high_solids").map((p) => p.na_diff), BENCH_NA, 25, "Pseudohyponatremia on iISE (positive bias)"),
      summarizeStratum("bga_vs_plasma_k", `3-Arm Control: BGA vs. Li-Heparin Plasma K+ (n=${params.n})`, "K+ (vs Plasma)", dKpAll, BENCH_K_PRIMARY, params.n, "Removes clot platelet K+ release"),
      summarizeStratum("thrombocytosis", "Thrombocytosis: BGA vs. SST Serum (PLT > 450; n=30)", "K+ (vs Serum)", pool.filter((p) => p.stratum === "thrombocytosis").map((p) => p.k_diff), BENCH_K_PRIMARY, 30, "Descriptive only (n < 146): clot platelet K+ release"),
      summarizeStratum("leukocytosis_sop", "Fragile Leukocytosis — SOP Hand-Carried (WBC > 50; n=15)", "K+ (vs Plasma)", pool.filter((p) => p.stratum === "leukocytosis").map((p) => p.k_bga_minus_pla), BENCH_K_PRIMARY, 15, "Descriptive only (n < 146): SOP hand-carry minimizes shear"),
    ];
    if (state.lockedSummary) {
      const t2Row = state.lockedSummary.subgroups.find((r) => r.key === "tier2_delta");
      if (t2Row) subgroups.push(t2Row);
    }

    const tier1 = pool.slice(0, Math.min(params.n, 600));
    return {
      summary: {
        meta: state.lockedSummary ? state.lockedSummary.meta : {},
        operating_matrix,
        sd_reestimation: state.lockedSummary ? state.lockedSummary.sd_reestimation : [],
        sensitivity_matrix: state.lockedSummary ? state.lockedSummary.sensitivity_matrix : [],
        precision_curve,
        subgroups,
      },
      scatter: {
        tier1_n: tier1.length,
        tier2_n: state.lockedScatter ? state.lockedScatter.tier2_n : 78,
        tier1,
        tier2: state.lockedScatter ? state.lockedScatter.tier2 : [],
        tier2_concordance: state.lockedScatter ? state.lockedScatter.tier2_concordance : null,
      },
    };
  }

  // --------------------------------------------------------------------------
  // 3. TABLE RENDERERS (C1, C2, C5, C6, S10, M11)
  // --------------------------------------------------------------------------
  function renderTable61(summary, hiN) {
    const tbody = document.getElementById("tbody-table-6-1");
    if (!tbody || !summary) return;
    tbody.innerHTML = summary.operating_matrix
      .map((r) => {
        const pillClass = r.status === "PRECISION MET" ? "pass" : r.status === "MARGINAL" ? "warn" : "fail";
        const hi = r.n === hiN ? ' class="row-highlight"' : "";
        return `
          <tr${hi}>
            <td class="num"><strong>${r.n}</strong> <span style="color:#64748B;font-weight:400;">(${r.enrolled_15pct})</span></td>
            <td class="num">&plusmn;${r.na_loa_ci_hw.toFixed(3)}</td>
            <td class="num">${r.na_assur_040.toFixed(1)}%</td>
            <td class="num">[${r.na_loa_lower.toFixed(2)}, ${r.na_loa_upper.toFixed(2)}]</td>
            <td class="num">${r.na_cp_4.toFixed(1)}%</td>
            <td class="num">[${r.k_loa_lower.toFixed(2)}, ${r.k_loa_upper.toFixed(2)}]</td>
            <td class="num">&plusmn;${r.k_loa_ci_hw.toFixed(3)}</td>
            <td class="num">${r.k_assur_010.toFixed(1)}%</td>
            <td class="num">${r.k_cp_03.toFixed(1)}% / ${r.kp_cp_03.toFixed(1)}%</td>
            <td><span class="status-pill ${pillClass}">${r.status}</span></td>
          </tr>
        `;
      })
      .join("");
  }

  function renderTable61B(summary) {
    const tbody = document.getElementById("tbody-table-6-1b");
    if (!tbody || !summary || !summary.sd_reestimation) return;
    tbody.innerHTML = summary.sd_reestimation
      .map((r) => {
        const hi = r.sd === 2.50 ? ' class="row-highlight"' : "";
        return `
          <tr${hi}>
            <td class="num"><strong>${r.sd.toFixed(2)}</strong></td>
            <td>${r.scenario}</td>
            <td class="num">${r.assur_at_400.toFixed(1)}% (&plusmn;${r.hw_at_400.toFixed(3)})</td>
            <td class="num">${r.assur_at_520.toFixed(1)}% (&plusmn;${r.hw_at_520.toFixed(3)})</td>
            <td class="num"><strong>${r.n_evaluable_80pct}</strong></td>
            <td class="num"><strong>${r.n_enrolled_15pct}</strong></td>
          </tr>
        `;
      })
      .join("");
  }

  function renderSensitivityTable(summary) {
    const tbody = document.getElementById("tbody-table-sens");
    if (!tbody || !summary || !summary.sensitivity_matrix) return;
    tbody.innerHTML = summary.sensitivity_matrix
      .map((r) => `
        <tr>
          <td><strong>${r.label}</strong></td>
          <td class="num">${r.na_sd.toFixed(2)}</td>
          <td class="num">${r.na_assur_400.toFixed(1)}%</td>
          <td class="num">${r.na_assur_520.toFixed(1)}%</td>
          <td class="num">&plusmn;${r.k_hw_400.toFixed(3)} (${r.k_assur_400.toFixed(1)}%)</td>
          <td class="num">${r.kp_cp_03.toFixed(1)}%</td>
        </tr>
      `)
      .join("");
  }

  function renderIpwStrip(summary) {
    const el = document.getElementById("ipw-summary-strip");
    if (!el || !summary || !summary.meta || !summary.meta.ipw_cohort_summary) return;
    const ipw = summary.meta.ipw_cohort_summary;
    el.innerHTML = `
      <strong>IPW Consecutive Case-Mix Check (n = ${ipw.n_raw} &rarr; Kish n<sub>eff</sub> = ${ipw.n_eff}, DEFF = ${ipw.ipw_deff}):</strong>
      Na<sup>+</sup> IPW LoA <span class="mono">[${ipw.na_loa_lower.toFixed(2)}, ${ipw.na_loa_upper.toFixed(2)}]</span> (MOVER HW &plusmn;${ipw.na_mover_outer_hw.toFixed(3)}, CP &plusmn;4 = ${ipw.na_cp_4.toFixed(1)}%) &bull;
      K<sup>+</sup> IPW LoA vs. Serum <span class="mono">[${ipw.k_loa_lower.toFixed(3)}, ${ipw.k_loa_upper.toFixed(3)}]</span> (CP &plusmn;0.30: ${ipw.k_cp_03.toFixed(1)}% Serum vs. ${ipw.kp_cp_03.toFixed(1)}% Li-Heparin Plasma).
    `;
  }

  function renderTable62(summary) {
    const tbody = document.getElementById("tbody-table-6-2");
    if (!tbody || !summary) return;
    tbody.innerHTML = summary.subgroups
      .map((r) => {
        if (r.empty) {
          return `
            <tr>
              <td><strong>${r.label}</strong></td>
              <td colspan="5" style="color:#64748B;font-style:italic;">${r.interpretation}</td>
            </tr>
          `;
        }
        const isK = r.analyte.indexOf("K+") !== -1;
        const prec = isK ? 3 : 2;
        const sign = r.mean_bias > 0 ? "+" : "";
        let loaCell = "";
        let hwCell = "";
        if (r.loa_lower === null || r.loa_lower === undefined) {
          // C6 FIX: Small strata (n < 146) display Median [IQR] & Bias ± CI, NO LoA
          loaCell = `Med ${r.median.toFixed(prec)} [${r.q25.toFixed(prec)}, ${r.q75.toFixed(prec)}]`;
          hwCell = `Bias &plusmn;${r.bias_ci_hw.toFixed(prec)} <span style="color:#64748B;font-size:10px;">(LoA omitted)</span>`;
        } else {
          loaCell = `[${r.loa_lower.toFixed(prec)}, ${r.loa_upper.toFixed(prec)}]`;
          hwCell = `&plusmn;${r.loa_ci_hw.toFixed(prec)}`;
        }
        const extra = r.concordance_rate !== undefined ? ` (4Q: ${r.concordance_rate.toFixed(1)}%)` : "";
        // S10 FIX: Neutral numeric CP display (no un-prespecified green >=90% highlight)
        return `
          <tr>
            <td><strong>${r.label}</strong></td>
            <td class="num">${sign}${r.mean_bias.toFixed(prec)}</td>
            <td class="num">${loaCell}</td>
            <td class="num">${hwCell}</td>
            <td class="num">${r.cp_tea.toFixed(1)}%${extra}</td>
            <td>${r.interpretation}</td>
          </tr>
        `;
      })
      .join("");
  }

  // --------------------------------------------------------------------------
  // 4. SVG GRAPH RENDERERS (C4, S9, M6)
  // --------------------------------------------------------------------------
  function renderGraph6A(scatter, summary, analyte, slotId) {
    const el = document.getElementById(slotId);
    if (!el || !scatter || !summary) return;
    const isNa = analyte === "na";
    const pts = scatter.tier1;
    const xs = pts.map((p) => (isNa ? p.na_mean : p.k_mean));
    const diffs = pts.map((p) => (isNa ? p.na_diff : p.k_diff));
    const st = meanAndSd(diffs);

    let loLoa, hiLoa, hwOut, hwIn;
    if (isNa) {
      loLoa = st.mean - Z_975 * st.sd;
      hiLoa = st.mean + Z_975 * st.sd;
      const m = zou2013MoverHw(st.sd, pts.length);
      hwOut = m.outer;
      hwIn = m.inner;
    } else {
      loLoa = percentile(diffs, 0.025);
      hiLoa = percentile(diffs, 0.975);
      // S9 FIX: Dynamic K+ CI bands from active summary matching current n
      const activeRow = summary.operating_matrix.find((r) => r.n === pts.length) || summary.operating_matrix[summary.operating_matrix.length - 1];
      hwOut = activeRow ? activeRow.k_loa_ci_hw : 0.086;
      hwIn = hwOut * 0.85;
    }

    const W = 470, H = 260;
    const pad = { l: 46, r: 18, t: 18, b: 34 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const xMin = isNa ? 114 : 2.1;
    const xMax = isNa ? 166 : 7.0;
    const yMin = isNa ? -8.5 : -1.55;
    const yMax = isNa ? 8.5 : 0.85;
    const bench = isNa ? BENCH_NA : BENCH_K_PRIMARY;

    const sx = (v) => pad.l + ((v - xMin) / (xMax - xMin)) * pw;
    const sy = (v) => pad.t + ph - ((v - yMin) / (yMax - yMin)) * ph;

    const dots = pts
      .map((p) => {
        const cx = sx(clip(isNa ? p.na_mean : p.k_mean, xMin, xMax)).toFixed(1);
        const cy = sy(clip(isNa ? p.na_diff : p.k_diff, yMin, yMax)).toFixed(1);
        let fill = "#64748B";
        if (p.stratum === "hypoproteinemia") fill = "#D97706";
        else if (p.stratum === "high_solids") fill = "#1D4ED8";
        else if (p.stratum === "thrombocytosis" || p.stratum === "leukocytosis") fill = "#DC2626";
        return `<circle cx="${cx}" cy="${cy}" r="2.2" fill="${fill}" fill-opacity="0.72" />`;
      })
      .join("");

    const yTicks = isNa ? [-8, -4, 0, 4, 8] : [-1.5, -1.0, -0.5, 0, 0.5];
    const grid = yTicks
      .map((t) => {
        const y = sy(t).toFixed(1);
        return `<line x1="${pad.l}" y1="${y}" x2="${W - pad.r}" y2="${y}" stroke="#E2E8F0" stroke-width="0.8" />
                <text x="${pad.l - 6}" y="${(Number(y) + 3).toFixed(1)}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8.5" fill="#475569">${t}</text>`;
      })
      .join("");

    el.innerHTML = `
      <svg id="${slotId === "svg-6a" ? "svg-ba-el" : ""}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Bland-Altman plot for ${isNa ? "Sodium" : "Potassium"}">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${grid}
        <rect x="${pad.l}" y="${sy(hiLoa + hwOut).toFixed(1)}" width="${pw}" height="${Math.max(2, sy(hiLoa - hwIn) - sy(hiLoa + hwOut)).toFixed(1)}" fill="#BFDBFE" fill-opacity="0.45" />
        <rect x="${pad.l}" y="${sy(loLoa + hwIn).toFixed(1)}" width="${pw}" height="${Math.max(2, sy(loLoa - hwOut) - sy(loLoa + hwIn)).toFixed(1)}" fill="#BFDBFE" fill-opacity="0.45" />
        <line x1="${pad.l}" y1="${sy(bench).toFixed(1)}" x2="${W - pad.r}" y2="${sy(bench).toFixed(1)}" stroke="#059669" stroke-width="1.1" stroke-dasharray="4 3" />
        <line x1="${pad.l}" y1="${sy(-bench).toFixed(1)}" x2="${W - pad.r}" y2="${sy(-bench).toFixed(1)}" stroke="#059669" stroke-width="1.1" stroke-dasharray="4 3" />
        <line x1="${pad.l}" y1="${sy(hiLoa).toFixed(1)}" x2="${W - pad.r}" y2="${sy(hiLoa).toFixed(1)}" stroke="#1D4ED8" stroke-width="1.4" stroke-dasharray="4 2" />
        <line x1="${pad.l}" y1="${sy(loLoa).toFixed(1)}" x2="${W - pad.r}" y2="${sy(loLoa).toFixed(1)}" stroke="#1D4ED8" stroke-width="1.4" stroke-dasharray="4 2" />
        <line x1="${pad.l}" y1="${sy(st.mean).toFixed(1)}" x2="${W - pad.r}" y2="${sy(st.mean).toFixed(1)}" stroke="#0F172A" stroke-width="1.4" />
        ${dots}
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${W - pad.r - 4}" y="${pad.t + 12}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8.2" font-weight="700" fill="#1D4ED8">LoA [${loLoa.toFixed(isNa ? 2 : 3)}, ${hiLoa.toFixed(isNa ? 2 : 3)}] (&plusmn;${hwOut.toFixed(3)})</text>
        <text x="${pad.l + pw / 2}" y="${H - 6}" text-anchor="middle" font-size="9.2" font-weight="600" fill="#334155">Mean of BGA &amp; Central Lab Serum ${isNa ? "Na⁺" : "K⁺"} (mmol/L)</text>
        <text x="12" y="${pad.t + ph / 2}" text-anchor="middle" font-size="9" font-weight="600" fill="#334155" transform="rotate(-90 12 ${pad.t + ph / 2})">BGA &minus; Serum (mmol/L)</text>
      </svg>
    `;
  }

  function renderGraph6B(summary, highlightN) {
    const el = document.getElementById("svg-6b");
    if (!el || !summary) return;
    const pts = summary.precision_curve;
    const W = 470, H = 260;
    const pad = { l: 46, r: 46, t: 18, b: 34 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const xMin = 40, xMax = 740;
    const yNaMax = 1.4, yKMax = 0.30;
    const sx = (n) => pad.l + ((n - xMin) / (xMax - xMin)) * pw;
    const syNa = (v) => pad.t + ph - (clip(v, 0, yNaMax) / yNaMax) * ph;
    const syK = (v) => pad.t + ph - (clip(v, 0, yKMax) / yKMax) * ph;

    const pathNa = pts.map((p, i) => `${i === 0 ? "M" : "L"}${sx(p.n).toFixed(1)},${syNa(p.na_loa_ci_hw).toFixed(1)}`).join(" ");
    const pathK = pts.map((p, i) => `${i === 0 ? "M" : "L"}${sx(p.n).toFixed(1)},${syK(p.k_loa_ci_hw).toFixed(1)}`).join(" ");

    const xTicks = [40, 150, 300, 400, 520, 600, 740];
    const gridX = xTicks
      .map((t) => {
        const x = sx(t).toFixed(1);
        return `<line x1="${x}" y1="${pad.t}" x2="${x}" y2="${H - pad.b}" stroke="#F1F5F9" stroke-width="0.9" />
                <text x="${x}" y="${H - pad.b + 13}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="8.2" fill="#475569">${t}</text>`;
      })
      .join("");

    const yNaTicks = [0, 0.4, 0.8, 1.2];
    const gridY = yNaTicks
      .map((t) => {
        const y = syNa(t).toFixed(1);
        return `<line x1="${pad.l}" y1="${y}" x2="${W - pad.r}" y2="${y}" stroke="#E2E8F0" stroke-width="0.8" />
                <text x="${pad.l - 5}" y="${(Number(y) + 3).toFixed(1)}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8.2" fill="#1D4ED8">${t.toFixed(1)}</text>`;
      })
      .join("");

    const yKTicks = [0, 0.10, 0.20, 0.30];
    const rightLabels = yKTicks
      .map((t) => {
        const y = syK(t).toFixed(1);
        return `<text x="${W - pad.r + 5}" y="${(Number(y) + 3).toFixed(1)}" text-anchor="start" font-family="JetBrains Mono, monospace" font-size="8.2" fill="#D97706">${t.toFixed(2)}</text>`;
      })
      .join("");

    const hx = sx(clip(highlightN, xMin, xMax)).toFixed(1);
    const yTargetNa = syNa(TARGET_NA_HW).toFixed(1);
    const yTargetK = syK(TARGET_K_PCT_HW).toFixed(1);

    // M6 FIX: Two distinct, colour-coded and explicitly labelled target lines (Na+ 0.40 left, K+ 0.100 right)
    el.innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Dual-axis precision operating curves">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${gridY}${gridX}${rightLabels}
        <line x1="${pad.l}" y1="${yTargetNa}" x2="${W - pad.r}" y2="${yTargetNa}" stroke="#1D4ED8" stroke-width="1.1" stroke-dasharray="4 3" />
        <text x="${pad.l + 4}" y="${(Number(yTargetNa) - 3).toFixed(1)}" font-family="JetBrains Mono, monospace" font-size="7.6" font-weight="700" fill="#1D4ED8">Na⁺ target &le;0.40</text>
        <line x1="${pad.l}" y1="${yTargetK}" x2="${W - pad.r}" y2="${yTargetK}" stroke="#D97706" stroke-width="1.1" stroke-dasharray="4 3" />
        <text x="${W - pad.r - 4}" y="${(Number(yTargetK) - 3).toFixed(1)}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="7.6" font-weight="700" fill="#D97706">K⁺ target &le;0.100</text>
        <line x1="${hx}" y1="${pad.t}" x2="${hx}" y2="${H - pad.b}" stroke="#0F172A" stroke-width="1.2" stroke-dasharray="3 2" />
        <path d="${pathNa}" fill="none" stroke="#1D4ED8" stroke-width="2.2" />
        <path d="${pathK}" fill="none" stroke="#D97706" stroke-width="2.2" />
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${hx}" y="${pad.t + 11}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="8.4" font-weight="700" fill="#0F172A">n=${highlightN}</text>
        <text x="${pad.l + pw / 2}" y="${H - 5}" text-anchor="middle" font-size="9.2" font-weight="600" fill="#334155">Evaluable Adult Sample Size (n)</text>
        <text x="12" y="${pad.t + ph / 2}" text-anchor="middle" font-size="8.6" font-weight="700" fill="#1D4ED8" transform="rotate(-90 12 ${pad.t + ph / 2})">Na⁺ MOVER HW</text>
        <text x="${W - 10}" y="${pad.t + ph / 2}" text-anchor="middle" font-size="8.6" font-weight="700" fill="#D97706" transform="rotate(90 ${W - 10} ${pad.t + ph / 2})">K⁺ Pct-LoA HW</text>
      </svg>
    `;
  }

  function renderGraph6C(scatter, analyte, slotId) {
    const el = document.getElementById(slotId);
    if (!el || !scatter) return;
    const isNa = analyte === "na";
    const pts = scatter.tier1;
    const W = 470, H = 260;
    const pad = { l: 46, r: 18, t: 18, b: 34 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const xMin = isNa ? 3.0 : 50;
    const xMax = isNa ? 12.5 : 1100;
    const yMin = isNa ? -8.5 : -1.5;
    const yMax = isNa ? 8.5 : 0.7;

    const sx = (v) => pad.l + ((clip(v, xMin, xMax) - xMin) / (xMax - xMin)) * pw;
    const sy = (v) => pad.t + ph - ((clip(v, yMin, yMax) - yMin) / (yMax - yMin)) * ph;

    const dots = pts
      .map((p) => {
        const x = sx(isNa ? p.tp : p.plt).toFixed(1);
        const y = sy(isNa ? p.na_diff : p.k_diff).toFixed(1);
        const fill = isNa ? "#1D4ED8" : "#D97706";
        return `<circle cx="${x}" cy="${y}" r="2.2" fill="${fill}" fill-opacity="0.68" />`;
      })
      .join("");

    // Overlay Li-Heparin Plasma K+ control points when analyte is K+
    const plasmaDots = !isNa
      ? pts
          .filter((_, i) => i % 2 === 0)
          .map((p) => `<circle cx="${sx(p.plt).toFixed(1)}" cy="${sy(p.k_bga_minus_pla).toFixed(1)}" r="1.8" fill="#059669" fill-opacity="0.55" />`)
          .join("")
      : "";

    el.innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Effect modification scatter plot">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        <line x1="${pad.l}" y1="${sy(0).toFixed(1)}" x2="${W - pad.r}" y2="${sy(0).toFixed(1)}" stroke="#334155" stroke-width="1" stroke-dasharray="3 3" />
        ${plasmaDots}${dots}
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${pad.l + pw / 2}" y="${H - 6}" text-anchor="middle" font-size="9.2" font-weight="600" fill="#334155">${isNa ? "Total Protein (g/dL)" : "Platelet Count (×10⁹/L) — Amber: vs Serum | Green: vs Li-Hep Plasma"}</text>
        <text x="12" y="${pad.t + ph / 2}" text-anchor="middle" font-size="9" font-weight="600" fill="#334155" transform="rotate(-90 12 ${pad.t + ph / 2})">BGA &minus; Lab (mmol/L)</text>
      </svg>
    `;
  }

  function renderGraph6D(scatter, analyte, slotId) {
    const el = document.getElementById(slotId);
    if (!el || !scatter) return;
    const isNa = analyte === "na";
    const pts = scatter.tier1;
    const t2 = scatter.tier2 || [];
    const W = 470, H = 260;

    // Left panel: Alert Crossings | Right panel: Tier 2 4Q Trending
    const lp = { l: 38, r: 245, t: 24, b: 34 };
    const lpw = W - lp.l - lp.r;
    const lph = H - lp.t - lp.b;
    const minV = isNa ? 114 : 2.1;
    const maxV = isNa ? 166 : 7.0;
    const trig1 = isNa ? 125 : 3.0;
    const trig2 = isNa ? 155 : 6.0;
    const lsx = (v) => lp.l + ((clip(v, minV, maxV) - minV) / (maxV - minV)) * lpw;
    const lsy = (v) => lp.t + lph - ((clip(v, minV, maxV) - minV) / (maxV - minV)) * lph;

    let rawCross = 0;
    const leftDots = pts
      .map((p) => {
        const crossed = isNa ? p.na_raw_cross : p.k_raw_cross;
        if (crossed) rawCross++;
        const x = lsx(isNa ? p.na_ser : p.k_ser).toFixed(1);
        const y = lsy(isNa ? p.na_bga : p.k_bga).toFixed(1);
        return `<circle cx="${x}" cy="${y}" r="${crossed ? 2.6 : 1.9}" fill="${crossed ? "#DC2626" : "#1D4ED8"}" fill-opacity="${crossed ? 0.85 : 0.45}" />`;
      })
      .join("");

    const rp = { l: 266, r: 16, t: 24, b: 34 };
    const rpw = W - rp.l - rp.r;
    const rph = H - rp.t - rp.b;
    const dMin = -8, dMax = 8;
    const rsx = (v) => rp.l + ((clip(v, dMin, dMax) - dMin) / (dMax - dMin)) * rpw;
    const rsy = (v) => rp.t + rph - ((clip(v, dMin, dMax) - dMin) / (dMax - dMin)) * rph;

    const rightDots = t2
      .map((p) => {
        const fill = p.excluded ? "#94A3B8" : p.concordant ? "#059669" : "#DC2626";
        const r = p.excluded ? 2.1 : 2.8;
        return `<circle cx="${rsx(p.delta_ser).toFixed(1)}" cy="${rsy(p.delta_bga).toFixed(1)}" r="${r}" fill="${fill}" fill-opacity="0.82" />`;
      })
      .join("");

    // C4 FIX: Exact vertices for 0.5*(|ΔBGA| + |ΔSerum|) <= 2.0 are (±4, 0) and (0, ±4)
    const excPoly = [
      `${rsx(-4).toFixed(1)},${rsy(0).toFixed(1)}`,
      `${rsx(0).toFixed(1)},${rsy(4).toFixed(1)}`,
      `${rsx(4).toFixed(1)},${rsy(0).toFixed(1)}`,
      `${rsx(0).toFixed(1)},${rsy(-4).toFixed(1)}`,
    ].join(" ");

    const cInfo = scatter.tier2_concordance;
    const concText = cInfo ? `${cInfo.concordant}/${cInfo.kept} (${cInfo.rate}%, CI ${cInfo.ci_lower}–${cInfo.ci_upper}%)` : "";

    el.innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Alert-Threshold Crossings and Tier 2 4Q Trending">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        <text x="${lp.l + lpw / 2}" y="14" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0F172A">Alert Crossings (${rawCross}/${pts.length})</text>
        <line x1="${lsx(trig1).toFixed(1)}" y1="${lp.t}" x2="${lsx(trig1).toFixed(1)}" y2="${H - lp.b}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        <line x1="${lsx(trig2).toFixed(1)}" y1="${lp.t}" x2="${lsx(trig2).toFixed(1)}" y2="${H - lp.b}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        <line x1="${lp.l}" y1="${lsy(trig1).toFixed(1)}" x2="${lp.l + lpw}" y2="${lsy(trig1).toFixed(1)}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        <line x1="${lp.l}" y1="${lsy(trig2).toFixed(1)}" x2="${lp.l + lpw}" y2="${lsy(trig2).toFixed(1)}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        ${leftDots}
        <rect x="${lp.l}" y="${lp.t}" width="${lpw}" height="${lph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${lp.l + lpw / 2}" y="${H - 6}" text-anchor="middle" font-size="8.4" fill="#334155">Lab Serum ${isNa ? "Na⁺" : "K⁺"}</text>

        <text x="${rp.l + rpw / 2}" y="14" text-anchor="middle" font-size="8.4" font-weight="700" fill="#0F172A">Tier 2 4Q ΔNa⁺: ${concText}</text>
        <polygon points="${excPoly}" fill="#E2E8F0" fill-opacity="0.65" stroke="#94A3B8" stroke-width="0.9" />
        <line x1="${rsx(0).toFixed(1)}" y1="${rp.t}" x2="${rsx(0).toFixed(1)}" y2="${H - rp.b}" stroke="#334155" stroke-width="0.9" />
        <line x1="${rp.l}" y1="${rsy(0).toFixed(1)}" x2="${rp.l + rpw}" y2="${rsy(0).toFixed(1)}" stroke="#334155" stroke-width="0.9" />
        ${rightDots}
        <rect x="${rp.l}" y="${rp.t}" width="${rpw}" height="${rph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${rp.l + rpw / 2}" y="${H - 6}" text-anchor="middle" font-size="8.4" fill="#334155">Lab ΔNa⁺ (diamond = excl. &le;2)</text>
      </svg>
    `;
  }

  function renderAll() {
    if (!state.activeSummary || !state.activeScatter) return;
    const hiN = state.mode === "locked" ? 520 : state.params.n;
    renderTable61(state.activeSummary, hiN);
    renderTable61B(state.activeSummary);
    renderSensitivityTable(state.activeSummary);
    renderIpwStrip(state.activeSummary);
    renderTable62(state.activeSummary);

    renderGraph6A(state.activeScatter, state.activeSummary, state.analyte, "svg-6a");
    renderGraph6B(state.activeSummary, hiN);
    renderGraph6C(state.activeScatter, state.analyte, "svg-6c");
    renderGraph6D(state.activeScatter, state.analyte, "svg-6d");

    // Print-only K+ charts so A4 PDF contains both Na+ and K+ visuals
    renderGraph6A(state.activeScatter, state.activeSummary, "k", "svg-6a-print-k");
    renderGraph6C(state.activeScatter, "k", "svg-6c-print-k");
    renderGraph6D(state.activeScatter, "k", "svg-6d-print-k");
  }

  function syncAnalyteButtons() {
    document.querySelectorAll(".analyte-btn").forEach((btn) => {
      const active = btn.dataset.analyte === state.analyte;
      btn.classList.toggle("active", active);
      btn.setAttribute("aria-pressed", String(active));
    });
  }

  function setMode(mode) {
    state.mode = mode;
    const isLocked = mode === "locked";
    const tabLocked = document.getElementById("tab-locked");
    const tabSandbox = document.getElementById("tab-sandbox");
    const panel = document.getElementById("sandbox-panel");
    const badge = document.getElementById("sim-header-badge");

    if (tabLocked) {
      tabLocked.classList.toggle("active", isLocked);
      tabLocked.setAttribute("aria-selected", String(isLocked));
    }
    if (tabSandbox) {
      tabSandbox.classList.toggle("active", !isLocked);
      tabSandbox.setAttribute("aria-selected", String(!isLocked));
    }
    if (panel) panel.classList.toggle("open", !isLocked);

    if (isLocked) {
      state.activeSummary = state.lockedSummary;
      state.activeScatter = state.lockedScatter;
      if (badge) badge.textContent = "Locked Ground Truth: 10,000 Iterations on All Points (seed=42)";
      renderAll();
    } else {
      const res = runClientSandbox(state.params);
      state.activeSummary = res.summary;
      state.activeScatter = res.scatter;
      if (badge) badge.textContent = `Interactive Sandbox (Common Random Numbers, n=${state.params.n})`;
      renderAll();
    }
  }

  function bindEvents() {
    // Role lens buttons
    document.querySelectorAll(".role-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const role = btn.dataset.role;
        document.querySelectorAll(".role-btn").forEach((b) => {
          b.classList.toggle("active", b === btn);
          b.setAttribute("aria-pressed", String(b === btn));
        });
        document.querySelectorAll(".module-section").forEach((sec) => {
          const roles = (sec.dataset.roles || "").split(/\s+/);
          if (role === "all") {
            sec.classList.remove("role-highlighted", "role-dimmed");
          } else {
            const match = roles.includes(role);
            sec.classList.toggle("role-highlighted", match);
            sec.classList.toggle("role-dimmed", !match);
          }
        });
      });
    });

    // Mode tabs + arrow-key navigation
    const tabLocked = document.getElementById("tab-locked");
    const tabSandbox = document.getElementById("tab-sandbox");
    if (tabLocked) tabLocked.addEventListener("click", () => setMode("locked"));
    if (tabSandbox) tabSandbox.addEventListener("click", () => setMode("sandbox"));

    // Analyte toggles
    document.querySelectorAll(".analyte-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.analyte = btn.dataset.analyte;
        syncAnalyteButtons();
        renderAll();
      });
    });

    // Sandbox sliders
    const sN = document.getElementById("slider-n");
    const sHypo = document.getElementById("slider-hypo");
    const sNoise = document.getElementById("slider-noise");
    const sPlt = document.getElementById("slider-plt");
    const onSlider = () => {
      state.params.n = Number(sN.value);
      state.params.hypoPct = Number(sHypo.value);
      state.params.noiseMult = Number(sNoise.value);
      state.params.pltPct = Number(sPlt.value);
      document.getElementById("out-n").textContent = String(state.params.n);
      document.getElementById("out-hypo").textContent = `${state.params.hypoPct}%`;
      document.getElementById("out-noise").textContent = `${state.params.noiseMult.toFixed(1)}×`;
      document.getElementById("out-plt").textContent = `${state.params.pltPct}%`;
      if (state.mode === "sandbox") setMode("sandbox");
    };
    [sN, sHypo, sNoise, sPlt].forEach((s) => s && s.addEventListener("input", onSlider));

    const btnReset = document.getElementById("btn-reset-sandbox");
    if (btnReset) {
      btnReset.addEventListener("click", () => {
        sN.value = "520";
        sHypo.value = "25";
        sNoise.value = "1.0";
        sPlt.value = "10";
        onSlider();
      });
    }

    // M1 FIX: Save UI state on beforeprint and restore cleanly on afterprint
    function prepareForPrint() {
      state.savedBeforePrint = {
        mode: state.mode,
        analyte: state.analyte,
        params: Object.assign({}, state.params),
      };
      if (state.mode !== "locked") setMode("locked");
      state.analyte = "na";
      syncAnalyteButtons();
      renderAll();
    }

    function restoreAfterPrint() {
      if (!state.savedBeforePrint) return;
      const prev = state.savedBeforePrint;
      state.savedBeforePrint = null;
      state.params = prev.params;
      state.analyte = prev.analyte;
      syncAnalyteButtons();
      setMode(prev.mode);
    }

    const btnPrint = document.getElementById("btn-print-dossier");
    if (btnPrint) {
      btnPrint.addEventListener("click", () => {
        prepareForPrint();
        window.print();
      });
    }
    window.addEventListener("beforeprint", prepareForPrint);
    window.addEventListener("afterprint", restoreAfterPrint);
  }

  function showLoadError(msg) {
    const shell = document.querySelector(".dossier-shell");
    if (!shell) return;
    const div = document.createElement("div");
    div.className = "data-error-banner";
    div.setAttribute("role", "alert");
    div.textContent = msg;
    shell.prepend(div);
  }

  async function init() {
    let summary = window.__GROUND_TRUTH_SUMMARY__ || null;
    let scatter = window.__GROUND_TRUTH_SCATTER__ || null;
    try {
      const [sRes, scRes] = await Promise.all([fetch("data/sim_summary.json"), fetch("data/sim_scatter.json")]);
      if (sRes.ok && scRes.ok) {
        summary = await sRes.json();
        scatter = await scRes.json();
      }
    } catch (err) {
      // Expected when opened from file://; fallback to window.__GROUND_TRUTH_* globals
      if (!summary || !scatter) {
        showLoadError("Data load error: could not load data/sim_summary.json or window.__GROUND_TRUTH_SUMMARY__. Run python3 scripts/simulate_electrolytes.py to regenerate data files.");
        return;
      }
    }
    if (!summary || !scatter) {
      showLoadError("Data load error: simulation ground-truth files are missing or empty. Run python3 scripts/simulate_electrolytes.py.");
      return;
    }
    state.lockedSummary = summary;
    state.lockedScatter = scatter;
    state.activeSummary = summary;
    state.activeScatter = scatter;
    bindEvents();
    renderAll();
  }

  document.addEventListener("DOMContentLoaded", init);
})();
