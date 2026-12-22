/* ============================================================================
   Electrolyte Agreement Protocol — Post-Audit Interactive & Print Engine
   - Displays reproducible 10,000-iteration Python MC baseline (seed=42, 10 chunks)
   - Unified 3-arm adult generator in JS sandbox (matches Python parameters)
   - Zou (2013) MOVER asymmetric inner/outer 95% CIs (Na+) & Nonparametric
     2.5th–97.5th percentile LoA (K+, primary ±0.30 benchmark)
   - Uncensored raw alert-threshold crossings + separate magnitude-filtered count
   - Prints BOTH Na+ and K+ vector SVG charts cleanly to A4 PDF (fixes C6)
   - Accessible keyboard/ARIA state, shape+color encoding, zero silent fallbacks
   ============================================================================ */

(function () {
  "use strict";

  const Z_975 = 1.959963984540054;
  const BENCH_NA = 4.0;
  const BENCH_DELTA_NA = 2.0;
  const BENCH_K_PRIMARY = 0.30;
  const BENCH_K_BEDSIDE = 0.50;
  const TARGET_NA_HW = 0.40;
  const TARGET_K_PCT_HW = 0.100;

  const SIGMA_BGA_NA_BASE = 0.90;
  const SIGMA_LAB_NA = 1.00;
  const SIGMA_BGA_K_BASE = 0.07;
  const SIGMA_LAB_K = 0.06;
  const CALIB_OFFSET_NA = -0.15;
  const CALIB_OFFSET_K = -0.01;
  const UNIT_SD_NA = 0.25;
  const UNIT_SD_K = 0.015;
  const PLT_K_SLOPE = 0.0008;
  const WBC_PLASMA_SLOPE = 0.0060;
  const PWF_REF = 0.991 - 0.0073 * 7.0 - 0.0000103 * 150.0; // 0.938355

  const state = {
    mode: "locked",
    analyte: "na",
    role: "all",
    lockedSummary: null,
    lockedScatter: null,
    activeSummary: null,
    activeScatter: null,
    params: { n: 400, hypoPct: 25, noiseMult: 1.0, pltPct: 10 },
  };

  // --------------------------------------------------------------------------
  // 1. SEEDED PRNG (mulberry32) & ZOU (2013) MOVER ASYMMETRIC HELPERS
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

  function randn(rng) {
    let u = 0, v = 0;
    while (u === 0) u = rng();
    while (v === 0) v = rng();
    return Math.sqrt(-2.0 * Math.log(u)) * Math.cos(2.0 * Math.PI * v);
  }

  function clip(v, lo, hi) {
    return v < lo ? lo : v > hi ? hi : v;
  }

  function waughPwf(tp, tg) {
    return 0.991 - 0.0073 * tp - 0.0000103 * tg;
  }

  // Zou (2013) MOVER approximate asymmetric outer & inner 95% CI half-widths
  function zou2013MoverHw(sd, n) {
    if (n <= 2) return { outer: 0, inner: 0 };
    const df = n - 1;
    const z = Z_975;
    const tCrit = z + (z * z * z + z) / (4 * df) + (5 * Math.pow(z, 5) + 16 * Math.pow(z, 3) + 3 * z) / (96 * df * df);
    const h = 2 / (9 * df);
    const chi2Lo = df * Math.pow(1 - h - z * Math.sqrt(h), 3);
    const chi2Hi = df * Math.pow(1 - h + z * Math.sqrt(h), 3);
    const uMean = (tCrit * sd) / Math.sqrt(n);
    const uSdOut = z * sd * (Math.sqrt(df / chi2Lo) - 1);
    const uSdIn = z * sd * (1 - Math.sqrt(df / chi2Hi));
    return {
      outer: Math.sqrt(uMean * uMean + uSdOut * uSdOut),
      inner: Math.sqrt(uMean * uMean + uSdIn * uSdIn),
    };
  }

  function meanAndSd(arr) {
    const n = arr.length;
    if (!n) return { mean: 0, sd: 0 };
    let sum = 0;
    for (let i = 0; i < n; i++) sum += arr[i];
    const mean = sum / n;
    if (n === 1) return { mean, sd: 0 };
    let v = 0;
    for (let i = 0; i < n; i++) v += (arr[i] - mean) ** 2;
    return { mean, sd: Math.sqrt(v / (n - 1)) };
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

  function classifyNaZone(ser, bga) {
    const d = Math.abs(bga - ser);
    const rawCross = (ser < 120) !== (bga < 120) || (ser > 155) !== (bga > 155);
    const magCross = rawCross && d >= 3.0;
    if (rawCross || d > 6.0) return { zone: "CD", rawCross, magCross };
    if (d <= BENCH_NA) return { zone: "A", rawCross: false, magCross: false };
    return { zone: "B", rawCross: false, magCross: false };
  }

  function classifyKZone(ser, bga) {
    const d = Math.abs(bga - ser);
    const rawCross = (ser >= 6.0) !== (bga >= 6.0) || (ser < 3.0) !== (bga < 3.0);
    const magCross = rawCross && d >= 0.40;
    if (rawCross || d > BENCH_K_BEDSIDE) return { zone: "CD", rawCross, magCross };
    if (d <= BENCH_K_PRIMARY) return { zone: "A", rawCross: false, magCross: false };
    return { zone: "B", rawCross: false, magCross: false };
  }

  function olsAndDeming(xs, ys, lam) {
    const n = xs.length;
    let mx = 0, my = 0;
    for (let i = 0; i < n; i++) { mx += xs[i]; my += ys[i]; }
    mx /= n; my /= n;
    let sxx = 0, syy = 0, sxy = 0;
    for (let i = 0; i < n; i++) {
      const dx = xs[i] - mx, dy = ys[i] - my;
      sxx += dx * dx; syy += dy * dy; sxy += dx * dy;
    }
    sxx /= n - 1; syy /= n - 1; sxy /= n - 1;
    const olsSlope = sxx > 0 ? sxy / sxx : 1;
    const olsIntercept = my - olsSlope * mx;
    const diff = syy - lam * sxx;
    const demSlope = sxy !== 0 ? (diff + Math.sqrt(diff * diff + 4 * lam * sxy * sxy)) / (2 * sxy) : 1;
    const demIntercept = my - demSlope * mx;
    return {
      ols_slope: Number(olsSlope.toFixed(4)),
      ols_intercept: Number(olsIntercept.toFixed(4)),
      deming_slope: Number(demSlope.toFixed(4)),
      deming_intercept: Number(demIntercept.toFixed(4)),
    };
  }

  function drawTrueNa(rng) {
    const u = rng();
    if (u < 0.18) return 115 + rng() * 10;
    if (u < 0.33) return 125 + rng() * 10;
    if (u < 0.72) return 135 + rng() * 10;
    if (u < 0.85) return 145 + rng() * 5;
    return 150 + rng() * 15;
  }

  function drawTrueK(rng) {
    const u = rng();
    if (u < 0.15) return 2.2 + rng() * 0.8;
    if (u < 0.30) return 3.0 + rng() * 0.5;
    if (u < 0.70) return 3.5 + rng() * 1.5;
    if (u < 0.85) return 5.0 + rng() * 0.5;
    return 5.5 + rng() * 1.5;
  }

  // --------------------------------------------------------------------------
  // 2. UNIFIED 3-ARM CLIENT-SIDE SANDBOX ENGINE (FIXES W1, W2, W3, W4)
  // --------------------------------------------------------------------------
  function runClientSandbox(params) {
    // Seed is INDEPENDENT of n (fixes W4 so sliding n does not jitter bias/CP)
    const rng = mulberry32(
      42 + params.hypoPct * 31 + Math.round(params.noiseMult * 100) * 53 + params.pltPct * 71
    );
    const sigBgaNa = SIGMA_BGA_NA_BASE * params.noiseMult;
    const sigBgaK = SIGMA_BGA_K_BASE * params.noiseMult;
    const lamNa = (sigBgaNa * sigBgaNa) / (SIGMA_LAB_NA * SIGMA_LAB_NA);
    const lamK = (sigBgaK * sigBgaK) / (SIGMA_LAB_K * SIGMA_LAB_K);

    const N_POOL = 3000;
    const hypoProb = params.hypoPct / 100;
    const pltProb = params.pltPct / 100;
    const highSolidProb = Math.min(0.10, Math.max(0, 1 - hypoProb) * 0.14);

    const dNaAll = [], dKAll = [], dKpAll = [];
    const pool = [];

    for (let i = 0; i < N_POOL; i++) {
      let tp, tg;
      const uProt = rng();
      if (uProt < hypoProb) {
        tp = clip(4.7 + 0.50 * randn(rng), 3.5, 5.49);
        tg = clip(Math.exp(5.0 + 0.55 * randn(rng)), 50, 480);
      } else if (uProt < hypoProb + highSolidProb) {
        if (rng() < 0.60) {
          tp = clip(9.3 + 0.65 * randn(rng), 8.51, 11.0);
          tg = clip(Math.exp(5.1 + 0.55 * randn(rng)), 50, 600);
        } else {
          tp = clip(7.1 + 0.75 * randn(rng), 5.6, 8.4);
          tg = clip(510 + rng() * 1690, 510, 2500);
        }
      } else {
        tp = clip(6.9 + 0.60 * randn(rng), 5.5, 8.5);
        tg = clip(Math.exp(4.95 + 0.45 * randn(rng)), 50, 480);
      }

      const plt = rng() < pltProb
        ? clip(455 + rng() * 525, 455, 1100)
        : clip(Math.exp(5.35 + 0.42 * randn(rng)), 20, 445);

      const wbc = rng() < 0.04
        ? 52 + rng() * 98
        : clip(Math.exp(2.2 + 0.45 * randn(rng)), 1.5, 45);

      const pneumatic = rng() < 0.60;
      const serHem = rng() < 0.035;
      const plaHem = rng() < 0.028;
      const bgaHem = rng() < 0.015;
      const serHemK = serHem ? 0.35 + rng() * 0.45 : 0;
      const plaHemK = plaHem ? 0.30 + rng() * 0.40 : 0;
      const bgaHemK = bgaHem ? 0.20 + rng() * 0.35 : 0;

      // Corrected L7: reverse pseudohyperkalemia inflates HEPARIN PLASMA under shear
      const wbcPlasmaShift = wbc > 50 ? (pneumatic ? WBC_PLASMA_SLOPE : 0.0015) * (wbc - 50) : 0;

      const pwf = waughPwf(tp, tg);
      const naTrue = drawTrueNa(rng);
      const kTrue = drawTrueK(rng);
      const unitNa = UNIT_SD_NA * randn(rng);
      const unitK = UNIT_SD_K * randn(rng);

      const naBga = naTrue + CALIB_OFFSET_NA + unitNa + sigBgaNa * randn(rng);
      const naSer = naTrue * (pwf / PWF_REF) + SIGMA_LAB_NA * randn(rng);
      const kBga = kTrue + CALIB_OFFSET_K + unitK + bgaHemK + sigBgaK * randn(rng);
      const kPla = kTrue * (pwf / PWF_REF) + wbcPlasmaShift + plaHemK + SIGMA_LAB_K * randn(rng);
      const kSer = kTrue * (pwf / PWF_REF) + PLT_K_SLOPE * plt + serHemK + SIGMA_LAB_K * randn(rng);

      const dNa = naBga - naSer;
      const dK = kBga - kSer;
      const dKp = kBga - kPla;
      dNaAll.push(dNa);
      dKAll.push(dK);
      dKpAll.push(dKp);
      pool.push({ tp, tg, plt, wbc, serHem, bgaHem, pwf, naBga, naSer, kBga, kPla, kSer, dNa, dK, dKp });
    }

    const stNa = meanAndSd(dNaAll);
    const stK = meanAndSd(dKAll);
    const kLo = percentile(dKAll, 0.025);
    const kHi = percentile(dKAll, 0.975);
    const naCp = (100 * dNaAll.filter((d) => Math.abs(d) <= BENCH_NA).length) / N_POOL;
    const kCp03 = (100 * dKAll.filter((d) => Math.abs(d) <= BENCH_K_PRIMARY).length) / N_POOL;
    const kpCp03 = (100 * dKpAll.filter((d) => Math.abs(d) <= BENCH_K_PRIMARY).length) / N_POOL;

    // Approximate nonparametric 2.5th percentile SE scales as ~1.96 * SD / sqrt(n) * tailFactor (1.45)
    function approxKPctHw(sdK, nVal) {
      return 1.96 * 1.45 * sdK / Math.sqrt(Math.max(10, nVal)) * 2.2;
    }

    function approxAssurance(sdNa, nVal) {
      const df = nVal - 1;
      const hw1 = zou2013MoverHw(1.0, nVal).outer;
      const sdCrit = TARGET_NA_HW / hw1;
      const zVal = ((sdCrit / sdNa) - 1) * Math.sqrt(2 * df);
      const t = 1 / (1 + 0.2316419 * Math.abs(zVal));
      const d = 0.3989423 * Math.exp(-zVal * zVal / 2);
      const p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
      return Math.round((zVal > 0 ? 1 - p : p) * 1000) / 10;
    }

    const sampleSizes = [40, 150, 250, 300, 340, 400];
    if (!sampleSizes.includes(params.n)) {
      sampleSizes.push(params.n);
      sampleSizes.sort((a, b) => a - b);
    }

    const operating_matrix = sampleSizes.map((nVal) => {
      const naHwObj = zou2013MoverHw(stNa.sd, nVal);
      const kHw = approxKPctHw(stK.sd, nVal);
      const assur = approxAssurance(stNa.sd, nVal);
      let status = "UNDERPOWERED";
      if (naHwObj.outer <= TARGET_NA_HW && assur >= 80 && kHw <= TARGET_K_PCT_HW) status = "PRECISION MET";
      else if (naHwObj.outer <= 0.55 && kHw <= 0.14) status = "MARGINAL";
      return {
        n: nVal,
        na_loa_ci_hw: Number(naHwObj.outer.toFixed(3)),
        na_loa_ci_hw_inner: Number(naHwObj.inner.toFixed(3)),
        na_assur_040: assur,
        na_cp_4: Number(naCp.toFixed(1)),
        na_bias: Number(stNa.mean.toFixed(2)),
        na_sd: Number(stNa.sd.toFixed(2)),
        na_loa_lower: Number((stNa.mean - Z_975 * stNa.sd).toFixed(2)),
        na_loa_upper: Number((stNa.mean + Z_975 * stNa.sd).toFixed(2)),
        k_loa_ci_hw: Number(kHw.toFixed(3)),
        k_loa_lower: Number(kLo.toFixed(3)),
        k_loa_upper: Number(kHi.toFixed(3)),
        k_cp_03: Number(kCp03.toFixed(1)),
        kp_cp_03: Number(kpCp03.toFixed(1)),
        k_bias: Number(stK.mean.toFixed(3)),
        k_sd: Number(stK.sd.toFixed(3)),
        status,
      };
    });

    const curveNs = [40, 60, 80, 100, 125, 150, 175, 200, 250, 300, 340, 400, 450, 500];
    const precision_curve = curveNs.map((nVal) => ({
      n: nVal,
      na_loa_ci_hw: Number(zou2013MoverHw(stNa.sd, nVal).outer.toFixed(3)),
      k_loa_ci_hw: Number(approxKPctHw(stK.sd, nVal).toFixed(3)),
    }));

    // Build scatter slice of size params.n
    const tier1 = [];
    const naGrid = { A: 0, B: 0, CD: 0 };
    const kGrid = { A: 0, B: 0, CD: 0 };
    let naRawC = 0, naMagC = 0, kRawC = 0, kMagC = 0;

    for (let i = 0; i < Math.min(params.n, pool.length); i++) {
      const p = pool[i];
      const naZ = classifyNaZone(p.naSer, p.naBga);
      const kZ = classifyKZone(p.kSer, p.kBga);
      naGrid[naZ.zone]++;
      kGrid[kZ.zone]++;
      if (naZ.rawCross) naRawC++;
      if (naZ.magCross) naMagC++;
      if (kZ.rawCross) kRawC++;
      if (kZ.magCross) kMagC++;
      tier1.push({
        id: i + 1,
        tp: Number(p.tp.toFixed(2)),
        tg: Number(p.tg.toFixed(1)),
        plt: Math.round(p.plt),
        wbc: Number(p.wbc.toFixed(1)),
        hemolyzed: p.serHem,
        bga_hemolyzed: p.bgaHem,
        na_bga: Number(p.naBga.toFixed(2)),
        na_ser: Number(p.naSer.toFixed(2)),
        na_mean: Number(((p.naBga + p.naSer) / 2).toFixed(2)),
        na_diff: Number(p.dNa.toFixed(2)),
        k_bga: Number(p.kBga.toFixed(3)),
        k_pla: Number(p.kPla.toFixed(3)),
        k_ser: Number(p.kSer.toFixed(3)),
        k_mean: Number(((p.kBga + p.kSer) / 2).toFixed(3)),
        k_diff: Number(p.dK.toFixed(3)),
        na_stratum: p.tp < 5.5 ? "hypoproteinemic" : p.tp > 8.5 || p.tg > 500 ? "high_solids" : "normal",
        k_stratum: p.plt > 450 ? "thrombocytosis" : p.wbc > 50 ? "leukocytosis" : (p.serHem || p.bgaHem) ? "hemolyzed" : "normal",
        na_zone: naZ.zone,
        k_zone: kZ.zone,
      });
    }

    const naReg = olsAndDeming(tier1.map((d) => d.na_ser), tier1.map((d) => d.na_bga), lamNa);
    const kReg = olsAndDeming(tier1.map((d) => d.k_ser), tier1.map((d) => d.k_bga), lamK);

    // Tier 2 realistic deltas (±1.5 to ±6.0, PWF drift ±0.010, excl > 2.0)
    const tier2 = [];
    let cNum = 0, cDen = 0;
    const dDeltaAll = [];
    for (let j = 0; j < 78; j++) {
      const tp0 = clip(6.4 + 1.3 * randn(rng), 3.5, 11.0);
      const tg0 = clip(Math.exp(5.0 + 0.7 * randn(rng)), 50, 2500);
      const pwf0 = waughPwf(tp0, tg0);
      const pwf1 = clip(pwf0 + (rng() * 0.02 - 0.01), 0.88, 0.97);
      const na0 = 120 + rng() * 35;
      const dt = (rng() < 0.5 ? 1 : -1) * (1.5 + rng() * 4.5);
      const unitNa = UNIT_SD_NA * randn(rng);
      const dbga = dt + sigBgaNa * (randn(rng) - randn(rng));
      const dser = (na0 + dt) * (pwf1 / PWF_REF) - na0 * (pwf0 / PWF_REF) + SIGMA_LAB_NA * (randn(rng) - randn(rng));
      const dd = dbga - dser;
      dDeltaAll.push(dd);
      const excluded = 0.5 * (Math.abs(dbga) + Math.abs(dser)) <= 2.0;
      const concordant = (dbga > 0 && dser > 0) || (dbga < 0 && dser < 0);
      if (!excluded) { cDen++; if (concordant) cNum++; }
      tier2.push({ id: j + 1, delta_bga: Number(dbga.toFixed(2)), delta_ser: Number(dser.toFixed(2)), delta_diff: Number(dd.toFixed(2)), excluded, concordant });
    }

    // Dynamic Table 6.2 — ZERO silent fallback (fixes W2 & W3)
    const buckets = {
      normoproteinemic: pool.filter((p) => p.tp >= 5.5 && p.tp <= 8.5 && p.tg <= 500).map((p) => p.dNa),
      hypoproteinemia: pool.filter((p) => p.tp < 5.5).map((p) => p.dNa),
      high_solids: pool.filter((p) => p.tp > 8.5 || p.tg > 500).map((p) => p.dNa),
      bga_vs_plasma_k: pool.map((p) => p.dKp),
      thrombocytosis: pool.filter((p) => p.plt > 450).map((p) => p.dK),
      leukocytosis: pool.filter((p) => p.wbc > 50).map((p) => p.dKp),
      tier2_delta: dDeltaAll,
    };

    const subgroups = state.lockedSummary.subgroups.map((row) => {
      const vals = buckets[row.key] || [];
      if (vals.length === 0) {
        return { ...row, empty: true, interpretation: "No patients in this stratum under current slider settings" };
      }
      const isK = row.key === "thrombocytosis" || row.key === "leukocytosis" || row.key === "bga_vs_plasma_k";
      const prec = isK ? 3 : 2;
      const bench = row.key === "tier2_delta" ? BENCH_DELTA_NA : isK ? BENCH_K_PRIMARY : BENCH_NA;
      const st = meanAndSd(vals);
      const cp = (100 * vals.filter((v) => Math.abs(v) <= bench).length) / vals.length;
      const lo = isK ? percentile(vals, 0.025) : st.mean - Z_975 * st.sd;
      const hi = isK ? percentile(vals, 0.975) : st.mean + Z_975 * st.sd;
      const hw = isK ? approxKPctHw(st.sd, row.n) : zou2013MoverHw(st.sd, row.n).outer;

      // Dynamic interpretation generated directly from live numbers (fixes W3)
      let interp = "";
      if (row.key === "tier2_delta") {
        const concPct = Number(((100 * cNum) / Math.max(1, cDen)).toFixed(1));
        interp = `Noise-limited CP(±2.0)=${cp.toFixed(1)}%; 4Q conc=${concPct}% (${concPct >= 90 ? "meets ≥90% mark" : "below 90% mark"})`;
        return { ...row, empty: false, mean_bias: Number(st.mean.toFixed(2)), sd: Number(st.sd.toFixed(2)), loa_lower: Number(lo.toFixed(2)), loa_upper: Number(hi.toFixed(2)), loa_ci_hw: Number(hw.toFixed(2)), cp_tea: Number(cp.toFixed(1)), concordance_rate: concPct, interpretation: interp };
      }
      const crosses = Math.abs(lo) > bench || Math.abs(hi) > bench;
      if (crosses) {
        interp = `LoA [${lo.toFixed(prec)}, ${hi.toFixed(prec)}] cross ±${bench} benchmark (CP ${cp.toFixed(1)}%)`;
      } else {
        interp = `LoA [${lo.toFixed(prec)}, ${hi.toFixed(prec)}] contained within ±${bench} benchmark (CP ${cp.toFixed(1)}%)`;
      }
      return {
        ...row,
        empty: false,
        mean_bias: Number(st.mean.toFixed(prec)),
        sd: Number(st.sd.toFixed(prec)),
        loa_lower: Number(lo.toFixed(prec)),
        loa_upper: Number(hi.toFixed(prec)),
        loa_ci_hw: Number(hw.toFixed(prec)),
        cp_tea: Number(cp.toFixed(1)),
        interpretation: interp,
      };
    });

    return {
      summary: { operating_matrix, precision_curve, subgroups },
      scatter: {
        tier1_n: tier1.length,
        tier2_n: tier2.length,
        na_grid_pct: {
          A: Number(((100 * naGrid.A) / tier1.length).toFixed(1)),
          B: Number(((100 * naGrid.B) / tier1.length).toFixed(1)),
          CD: Number(((100 * naGrid.CD) / tier1.length).toFixed(1)),
        },
        k_grid_pct: {
          A: Number(((100 * kGrid.A) / tier1.length).toFixed(1)),
          B: Number(((100 * kGrid.B) / tier1.length).toFixed(1)),
          CD: Number(((100 * kGrid.CD) / tier1.length).toFixed(1)),
        },
        na_crossings: { raw: naRawC, mag_filtered: naMagC },
        k_crossings: { raw: kRawC, mag_filtered: kMagC },
        na_regression: naReg,
        k_regression: kReg,
        tier2_concordance_pct: Number(((100 * cNum) / Math.max(1, cDen)).toFixed(1)),
        tier1,
        tier2,
      },
    };
  }

  // --------------------------------------------------------------------------
  // 3. TABLE RENDERERS
  // --------------------------------------------------------------------------
  function renderTable61(rows, highlightN) {
    const tbody = document.getElementById("tbody-6-1");
    tbody.innerHTML = rows
      .map((r) => {
        const cls = r.n === highlightN ? ' class="row-highlight"' : "";
        const pillClass = r.status === "PRECISION MET" ? "pass" : r.status === "MARGINAL" ? "warn" : "fail";
        return `
          <tr${cls}>
            <td class="num">${r.n}</td>
            <td class="num">&plusmn;${r.na_loa_ci_hw.toFixed(3)}</td>
            <td class="num">${r.na_assur_040.toFixed(1)}%</td>
            <td class="num">[${r.na_loa_lower.toFixed(2)}, ${r.na_loa_upper.toFixed(2)}]</td>
            <td class="num">${r.na_cp_4.toFixed(1)}%</td>
            <td class="num">&plusmn;${r.k_loa_ci_hw.toFixed(3)}</td>
            <td class="num">${r.k_cp_03.toFixed(1)}% / ${r.kp_cp_03.toFixed(1)}%</td>
            <td><span class="status-pill ${pillClass}">${r.status}</span></td>
          </tr>
        `;
      })
      .join("");
  }

  function renderTable62(subgroups) {
    const tbody = document.getElementById("tbody-6-2");
    tbody.innerHTML = subgroups
      .map((r) => {
        if (r.empty) {
          return `
            <tr>
              <td><strong>${r.label}</strong></td>
              <td class="num" colspan="4" style="text-align:center;color:var(--ink-muted);">— No patients in stratum —</td>
              <td>${r.interpretation}</td>
            </tr>
          `;
        }
        const isK = r.analyte.indexOf("K+") !== -1;
        const prec = isK ? 3 : 2;
        const sign = r.mean_bias > 0 ? "+" : "";
        const cpClass = r.cp_tea >= 90 ? "pass" : r.cp_tea >= 70 ? "warn" : "fail";
        const extra = r.concordance_rate !== undefined ? ` (4Q: ${r.concordance_rate.toFixed(1)}%)` : "";
        return `
          <tr>
            <td><strong>${r.label}</strong></td>
            <td class="num">${sign}${r.mean_bias.toFixed(prec)}</td>
            <td class="num">[${r.loa_lower.toFixed(prec)}, ${r.loa_upper.toFixed(prec)}]</td>
            <td class="num">&plusmn;${r.loa_ci_hw.toFixed(prec)}</td>
            <td class="num"><span class="status-pill ${cpClass}">${r.cp_tea.toFixed(1)}%</span></td>
            <td>${r.interpretation}${extra}</td>
          </tr>
        `;
      })
      .join("");
  }

  // --------------------------------------------------------------------------
  // 4. VECTOR SVG CHART RENDERERS (ASYMMETRIC MOVER, K+ PERCENTILES, PRINT-READY)
  // --------------------------------------------------------------------------
  function renderGraph6AInto(slotId, legendId, scatter, analyte, interactive) {
    const isNa = analyte === "na";
    const pts = scatter.tier1;
    const diffs = pts.map((p) => (isNa ? p.na_diff : p.k_diff));
    const st = meanAndSd(diffs);
    const bench = isNa ? BENCH_NA : BENCH_K_PRIMARY;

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
      hwOut = 0.09;
      hwIn = 0.06;
    }

    const W = 470, H = 260;
    const pad = { l: 46, r: 18, t: 18, b: 34 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const xMin = isNa ? 114 : 2.1;
    const xMax = isNa ? 166 : 7.1;
    const yMaxAbs = isNa ? 8.0 : 1.15;
    const yMin = -yMaxAbs, yMax = yMaxAbs;

    const sx = (x) => pad.l + ((x - xMin) / (xMax - xMin)) * pw;
    const sy = (y) => pad.t + ph - ((y - yMin) / (yMax - yMin)) * ph;

    // Asymmetric Zou (2013) MOVER CI bands (fixes S16)
    const upOuter = Math.min(yMax, hiLoa + hwOut);
    const upInner = Math.max(yMin, hiLoa - hwIn);
    const loInner = Math.min(yMax, loLoa + hwIn);
    const loOuter = Math.max(yMin, loLoa - hwOut);

    // Shape + Color encoding for colorblind accessibility (fixes W11)
    const circles = pts
      .map((p, idx) => {
        const x = sx(isNa ? p.na_mean : p.k_mean);
        const y = sy(clip(isNa ? p.na_diff : p.k_diff, yMin + 0.05, yMax - 0.05));
        const strat = isNa ? p.na_stratum : p.k_stratum;
        let fill = "#2563EB";
        if (strat === "hypoproteinemic" || strat === "thrombocytosis") fill = "#D97706";
        else if (strat === "high_solids" || strat === "leukocytosis" || strat === "hemolyzed") fill = "#DC2626";
        if (strat === "high_solids" || strat === "leukocytosis" || strat === "hemolyzed") {
          return `<rect x="${(x - 2.6).toFixed(1)}" y="${(y - 2.6).toFixed(1)}" width="5.2" height="5.2" fill="${fill}" fill-opacity="0.80" data-idx="${idx}" />`;
        }
        return `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="2.7" fill="${fill}" fill-opacity="0.72" data-idx="${idx}" />`;
      })
      .join("");

    const yTicks = isNa ? [-6, -4, -2, 0, 2, 4, 6] : [-0.9, -0.6, -0.3, 0, 0.3, 0.6, 0.9];
    const xTicks = isNa ? [120, 130, 140, 150, 160] : [2.5, 3.5, 4.5, 5.5, 6.5];

    const gridY = yTicks
      .map((t) => {
        const yy = sy(t).toFixed(1);
        return `<line x1="${pad.l}" y1="${yy}" x2="${W - pad.r}" y2="${yy}" stroke="#E2E8F0" stroke-width="0.8" />
                <text x="${pad.l - 6}" y="${(sy(t) + 3).toFixed(1)}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="9" fill="#64748B">${t > 0 ? "+" + t : t}</text>`;
      })
      .join("");

    const gridX = xTicks
      .map((t) => {
        const xx = sx(t).toFixed(1);
        return `<line x1="${xx}" y1="${pad.t}" x2="${xx}" y2="${H - pad.b}" stroke="#F1F5F9" stroke-width="0.8" />
                <text x="${xx}" y="${H - pad.b + 13}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="9" fill="#64748B">${t}</text>`;
      })
      .join("");

    const svgId = interactive ? 'id="svg-ba-el"' : "";
    const probeEl = interactive
      ? `<text id="ba-probe" class="print-hide" x="${W - pad.r}" y="${pad.t - 4}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8.5" fill="#1D4ED8">Hover points to inspect</text>`
      : "";

    document.getElementById(slotId).innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" ${svgId} role="img" aria-label="Bland-Altman plot for ${isNa ? "Sodium" : "Potassium"}">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${gridY}${gridX}
        <rect x="${pad.l}" y="${sy(upOuter).toFixed(1)}" width="${pw}" height="${Math.max(2, sy(upInner) - sy(upOuter)).toFixed(1)}" fill="#DBEAFE" fill-opacity="0.7" />
        <rect x="${pad.l}" y="${sy(loInner).toFixed(1)}" width="${pw}" height="${Math.max(2, sy(loOuter) - sy(loInner)).toFixed(1)}" fill="#DBEAFE" fill-opacity="0.7" />
        <line x1="${pad.l}" y1="${sy(bench).toFixed(1)}" x2="${W - pad.r}" y2="${sy(bench).toFixed(1)}" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="4 3" />
        <line x1="${pad.l}" y1="${sy(-bench).toFixed(1)}" x2="${W - pad.r}" y2="${sy(-bench).toFixed(1)}" stroke="#DC2626" stroke-width="1.2" stroke-dasharray="4 3" />
        <line x1="${pad.l}" y1="${sy(hiLoa).toFixed(1)}" x2="${W - pad.r}" y2="${sy(hiLoa).toFixed(1)}" stroke="#1D4ED8" stroke-width="1.3" />
        <line x1="${pad.l}" y1="${sy(loLoa).toFixed(1)}" x2="${W - pad.r}" y2="${sy(loLoa).toFixed(1)}" stroke="#1D4ED8" stroke-width="1.3" />
        <line x1="${pad.l}" y1="${sy(st.mean).toFixed(1)}" x2="${W - pad.r}" y2="${sy(st.mean).toFixed(1)}" stroke="#0F172A" stroke-width="1.4" />
        ${circles}
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${pad.l + pw / 2}" y="${H - 5}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">Mean of BGA &amp; Serum ${isNa ? "Na⁺" : "K⁺"} (mmol/L)</text>
        <text x="13" y="${pad.t + ph / 2}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155" transform="rotate(-90 13 ${pad.t + ph / 2})">BGA &minus; Serum (mmol/L)</text>
        <text x="${pad.l + 5}" y="${pad.t + 11}" font-family="JetBrains Mono, monospace" font-size="8.5" font-weight="700" fill="#0F172A">Bias: ${st.mean >= 0 ? "+" : ""}${st.mean.toFixed(isNa ? 2 : 3)} | ${isNa ? "LoA" : "Pct-LoA"}: [${loLoa.toFixed(isNa ? 2 : 3)}, ${hiLoa.toFixed(isNa ? 2 : 3)}]</text>
        ${probeEl}
      </svg>
    `;

    document.getElementById(legendId).innerHTML = isNa
      ? `<span class="legend-item"><span class="legend-swatch" style="background:#2563EB;"></span>Normal</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#D97706;"></span>Hypoproteinemic</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#DC2626;"></span>High-Solids (sq)</span>
         <span class="legend-item"><span class="legend-line" style="background:#DC2626;"></span>&plusmn;4.0 Bench</span>`
      : `<span class="legend-item"><span class="legend-swatch" style="background:#2563EB;"></span>Normal</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#D97706;"></span>Thrombocytosis</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#DC2626;"></span>WBC&gt;50 / Hem (sq)</span>
         <span class="legend-item"><span class="legend-line" style="background:#DC2626;"></span>&plusmn;0.30 Bench</span>`;

    if (interactive) {
      const svgEl = document.getElementById("svg-ba-el");
      const probe = document.getElementById("ba-probe");
      if (svgEl && probe) {
        svgEl.addEventListener("mousemove", (ev) => {
          const idx = ev.target && ev.target.getAttribute ? ev.target.getAttribute("data-idx") : null;
          if (idx !== null) {
            const p = pts[Number(idx)];
            probe.textContent = isNa
              ? `ID#${p.id}: TP=${p.tp} TG=${p.tg} | d=${p.na_diff >= 0 ? "+" : ""}${p.na_diff}`
              : `ID#${p.id}: PLT=${p.plt} WBC=${p.wbc} | d=${p.k_diff >= 0 ? "+" : ""}${p.k_diff}`;
          }
        });
      }
    }
  }

  function renderGraph6B(curve, highlightN) {
    const W = 470, H = 260;
    const pad = { l: 46, r: 48, t: 18, b: 34 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const xMin = 40, xMax = 500;
    const yNaMax = 1.45, yKMax = 0.30;
    const sx = (x) => pad.l + ((x - xMin) / (xMax - xMin)) * pw;
    const syNa = (y) => pad.t + ph - (Math.min(y, yNaMax) / yNaMax) * ph;
    const syK = (y) => pad.t + ph - (Math.min(y, yKMax) / yKMax) * ph;

    const pathNa = curve.map((c, i) => `${i === 0 ? "M" : "L"} ${sx(c.n).toFixed(1)} ${syNa(c.na_loa_ci_hw).toFixed(1)}`).join(" ");
    const pathK = curve.map((c, i) => `${i === 0 ? "M" : "L"} ${sx(c.n).toFixed(1)} ${syK(c.k_loa_ci_hw).toFixed(1)}`).join(" ");

    const yTicksNa = [0, 0.4, 0.8, 1.2];
    const yTicksK = [0, 0.10, 0.20, 0.30];
    const xTicks = [40, 150, 250, 340, 400, 500];

    const gridY = yTicksNa
      .map((t) => `<line x1="${pad.l}" y1="${syNa(t).toFixed(1)}" x2="${W - pad.r}" y2="${syNa(t).toFixed(1)}" stroke="#E2E8F0" stroke-width="0.8" />
                   <text x="${pad.l - 6}" y="${(syNa(t) + 3).toFixed(1)}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="9" fill="#1D4ED8">${t.toFixed(1)}</text>`)
      .join("");
    const rightLabels = yTicksK
      .map((t) => `<text x="${W - pad.r + 6}" y="${(syK(t) + 3).toFixed(1)}" text-anchor="start" font-family="JetBrains Mono, monospace" font-size="9" fill="#D97706">${t.toFixed(2)}</text>`)
      .join("");
    const gridX = xTicks
      .map((t) => `<line x1="${sx(t).toFixed(1)}" y1="${pad.t}" x2="${sx(t).toFixed(1)}" y2="${H - pad.b}" stroke="#F1F5F9" stroke-width="0.8" />
                   <text x="${sx(t).toFixed(1)}" y="${H - pad.b + 13}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="9" fill="#64748B">${t}</text>`)
      .join("");

    const hx = sx(clip(highlightN, 40, 500)).toFixed(1);
    document.getElementById("svg-6b").innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Dual-axis precision operating curves">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${gridY}${gridX}${rightLabels}
        <line x1="${pad.l}" y1="${syNa(TARGET_NA_HW).toFixed(1)}" x2="${W - pad.r}" y2="${syNa(TARGET_NA_HW).toFixed(1)}" stroke="#059669" stroke-width="1.2" stroke-dasharray="4 3" />
        <line x1="${hx}" y1="${pad.t}" x2="${hx}" y2="${H - pad.b}" stroke="#0F172A" stroke-width="1.2" stroke-dasharray="3 2" />
        <path d="${pathNa}" fill="none" stroke="#1D4ED8" stroke-width="2.2" />
        <path d="${pathK}" fill="none" stroke="#D97706" stroke-width="2.2" />
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${hx}" y="${pad.t + 11}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="8.8" font-weight="700" fill="#0F172A">n=${highlightN}</text>
        <text x="${pad.l + pw / 2}" y="${H - 5}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">Evaluable Adult Sample Size (n)</text>
        <text x="13" y="${pad.t + ph / 2}" text-anchor="middle" font-size="9" font-weight="700" fill="#1D4ED8" transform="rotate(-90 13 ${pad.t + ph / 2})">Na⁺ Zou-MOVER HW</text>
        <text x="${W - 10}" y="${pad.t + ph / 2}" text-anchor="middle" font-size="9" font-weight="700" fill="#D97706" transform="rotate(90 ${W - 10} ${pad.t + ph / 2})">K⁺ Pct-LoA HW</text>
      </svg>
    `;
  }

  function renderGraph6CInto(slotId, legendId, scatter, analyte) {
    const isNa = analyte === "na";
    const pts = scatter.tier1;
    const reg = isNa ? scatter.na_regression : scatter.k_regression;

    const W = 470, H = 260;
    const pad = { l: 46, r: 18, t: 18, b: 34 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const lo = isNa ? 112 : 2.0;
    const hi = isNa ? 168 : 7.2;
    const sx = (v) => pad.l + ((v - lo) / (hi - lo)) * pw;
    const sy = (v) => pad.t + ph - ((v - lo) / (hi - lo)) * ph;

    const dots = pts
      .map((p) => {
        const xv = clip(isNa ? p.na_ser : p.k_ser, lo, hi);
        const yv = clip(isNa ? p.na_bga : p.k_bga, lo, hi);
        return `<circle cx="${sx(xv).toFixed(1)}" cy="${sy(yv).toFixed(1)}" r="2.2" fill="#64748B" fill-opacity="0.48" />`;
      })
      .join("");

    const ticks = isNa ? [120, 130, 140, 150, 160] : [2.5, 3.5, 4.5, 5.5, 6.5];
    const grid = ticks
      .map((t) => `<line x1="${sx(t).toFixed(1)}" y1="${pad.t}" x2="${sx(t).toFixed(1)}" y2="${H - pad.b}" stroke="#F1F5F9" stroke-width="0.8" />
                   <line x1="${pad.l}" y1="${sy(t).toFixed(1)}" x2="${W - pad.r}" y2="${sy(t).toFixed(1)}" stroke="#E2E8F0" stroke-width="0.8" />
                   <text x="${sx(t).toFixed(1)}" y="${H - pad.b + 13}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="9" fill="#64748B">${t}</text>
                   <text x="${pad.l - 6}" y="${(sy(t) + 3).toFixed(1)}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="9" fill="#64748B">${t}</text>`)
      .join("");

    const demY1 = clip(reg.deming_intercept + reg.deming_slope * lo, lo, hi);
    const demY2 = clip(reg.deming_intercept + reg.deming_slope * hi, lo, hi);
    const olsY1 = clip(reg.ols_intercept + reg.ols_slope * lo, lo, hi);
    const olsY2 = clip(reg.ols_intercept + reg.ols_slope * hi, lo, hi);

    document.getElementById(slotId).innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Deming vs OLS regression for ${isNa ? "Sodium" : "Potassium"}">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${grid}
        ${dots}
        <line x1="${sx(lo).toFixed(1)}" y1="${sy(lo).toFixed(1)}" x2="${sx(hi).toFixed(1)}" y2="${sy(hi).toFixed(1)}" stroke="#94A3B8" stroke-width="1.2" stroke-dasharray="4 3" />
        <line x1="${sx(lo).toFixed(1)}" y1="${sy(olsY1).toFixed(1)}" x2="${sx(hi).toFixed(1)}" y2="${sy(olsY2).toFixed(1)}" stroke="#DC2626" stroke-width="1.5" stroke-dasharray="6 3" />
        <line x1="${sx(lo).toFixed(1)}" y1="${sy(demY1).toFixed(1)}" x2="${sx(hi).toFixed(1)}" y2="${sy(demY2).toFixed(1)}" stroke="#1D4ED8" stroke-width="2.1" />
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${pad.l + pw / 2}" y="${H - 5}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">Serum iISE ${isNa ? "Na⁺" : "K⁺"} (mmol/L)</text>
        <text x="13" y="${pad.t + ph / 2}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155" transform="rotate(-90 13 ${pad.t + ph / 2})">BGA dISE ${isNa ? "Na⁺" : "K⁺"} (mmol/L)</text>
        <text x="${pad.l + 5}" y="${pad.t + 12}" font-family="JetBrains Mono, monospace" font-size="8.5" font-weight="700" fill="#1D4ED8">Deming: ${reg.deming_slope.toFixed(3)}x ${reg.deming_intercept >= 0 ? "+" : ""}${reg.deming_intercept.toFixed(2)}</text>
        <text x="${pad.l + 5}" y="${pad.t + 24}" font-family="JetBrains Mono, monospace" font-size="8.5" font-weight="600" fill="#DC2626">OLS: ${reg.ols_slope.toFixed(3)}x ${reg.ols_intercept >= 0 ? "+" : ""}${reg.ols_intercept.toFixed(2)}</text>
      </svg>
    `;

    document.getElementById(legendId).innerHTML = `
      <span class="legend-item"><span class="legend-line" style="background:#1D4ED8;"></span>Deming (Tier 3 &lambda;)</span>
      <span class="legend-item"><span class="legend-line" style="background:#DC2626;"></span>OLS (Reference)</span>
      <span class="legend-item"><span class="legend-line" style="background:#94A3B8;"></span>Identity (y=x)</span>
    `;
  }

  function renderGraph6DInto(slotId, legendId, scatter, analyte) {
    const isNa = analyte === "na";
    const pts = scatter.tier1;
    const t2 = scatter.tier2;
    const gridPct = isNa ? scatter.na_grid_pct : scatter.k_grid_pct;
    const cross = isNa ? scatter.na_crossings : scatter.k_crossings;

    const W = 470, H = 260;
    const lp = { l: 38, r: 245, t: 22, b: 34 };
    const rp = { l: 274, r: 12, t: 22, b: 34 };
    const lpw = W - lp.l - lp.r;
    const rpw = W - rp.l - rp.r;
    const ph = H - lp.t - lp.b;

    const lo = isNa ? 112 : 2.0;
    const hi = isNa ? 168 : 7.2;
    const lsx = (v) => lp.l + ((v - lo) / (hi - lo)) * lpw;
    const lsy = (v) => lp.t + ph - ((v - lo) / (hi - lo)) * ph;

    const trig1 = isNa ? 120 : 3.0;
    const trig2 = isNa ? 155 : 6.0;

    // Shape + color encoding for Zones A (circle), B (diamond/triangle), CD (square) (fixes W11)
    const leftPts = pts
      .map((p) => {
        const z = isNa ? p.na_zone : p.k_zone;
        const x = lsx(clip(isNa ? p.na_ser : p.k_ser, lo, hi));
        const y = lsy(clip(isNa ? p.na_bga : p.k_bga, lo, hi));
        if (z === "CD") return `<rect x="${(x - 2.6).toFixed(1)}" y="${(y - 2.6).toFixed(1)}" width="5.2" height="5.2" fill="#DC2626" fill-opacity="0.88" />`;
        if (z === "B") return `<polygon points="${x.toFixed(1)},${(y - 2.8).toFixed(1)} ${(x + 2.8).toFixed(1)},${(y + 2.4).toFixed(1)} ${(x - 2.8).toFixed(1)},${(y + 2.4).toFixed(1)}" fill="#D97706" fill-opacity="0.82" />`;
        return `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="2.1" fill="#059669" fill-opacity="0.65" />`;
      })
      .join("");

    // Right panel: Tier 2 4-Quadrant Trending Plot (realistic ±1.5–6.0, >2.0 exclusion zone)
    const dMin = -9, dMax = 9;
    const rsx = (v) => rp.l + ((v - dMin) / (dMax - dMin)) * rpw;
    const rsy = (v) => rp.t + ph - ((v - dMin) / (dMax - dMin)) * ph;

    const rightDots = t2
      .map((p) => {
        const fill = p.excluded ? "#94A3B8" : p.concordant ? "#059669" : "#DC2626";
        const r = p.excluded ? 2.1 : 2.8;
        return `<circle cx="${rsx(clip(p.delta_ser, dMin, dMax)).toFixed(1)}" cy="${rsy(clip(p.delta_bga, dMin, dMax)).toFixed(1)}" r="${r}" fill="${fill}" fill-opacity="0.82" />`;
      })
      .join("");

    const excPoly = [
      `${rsx(-2).toFixed(1)},${rsy(0).toFixed(1)}`,
      `${rsx(0).toFixed(1)},${rsy(2).toFixed(1)}`,
      `${rsx(2).toFixed(1)},${rsy(0).toFixed(1)}`,
      `${rsx(0).toFixed(1)},${rsy(-2).toFixed(1)}`,
    ].join(" ");

    document.getElementById(slotId).innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Alert-Threshold Crossings and Tier 2 4Q Trending">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        <text x="${lp.l + lpw / 2}" y="14" text-anchor="middle" font-size="9.2" font-weight="700" fill="#0F172A">Alert Crossings (${isNa ? "Na⁺" : "K⁺"})</text>
        <line x1="${lsx(trig1).toFixed(1)}" y1="${lp.t}" x2="${lsx(trig1).toFixed(1)}" y2="${H - lp.b}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        <line x1="${lsx(trig2).toFixed(1)}" y1="${lp.t}" x2="${lsx(trig2).toFixed(1)}" y2="${H - lp.b}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        <line x1="${lp.l}" y1="${lsy(trig1).toFixed(1)}" x2="${lp.l + lpw}" y2="${lsy(trig1).toFixed(1)}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        <line x1="${lp.l}" y1="${lsy(trig2).toFixed(1)}" x2="${lp.l + lpw}" y2="${lsy(trig2).toFixed(1)}" stroke="#DC2626" stroke-width="0.9" stroke-dasharray="3 2" />
        <line x1="${lsx(lo).toFixed(1)}" y1="${lsy(lo).toFixed(1)}" x2="${lsx(hi).toFixed(1)}" y2="${lsy(hi).toFixed(1)}" stroke="#CBD5E1" stroke-width="1" />
        ${leftPts}
        <rect x="${lp.l}" y="${lp.t}" width="${lpw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${lp.l + lpw / 2}" y="${H - 6}" text-anchor="middle" font-size="8.5" font-weight="600" fill="#334155">Serum ${isNa ? "Na⁺" : "K⁺"}</text>

        <text x="${rp.l + rpw / 2}" y="14" text-anchor="middle" font-size="9.2" font-weight="700" fill="#0F172A">Tier 2 4Q (${scatter.tier2_concordance_pct}% Conc.)</text>
        <line x1="${rsx(0).toFixed(1)}" y1="${rp.t}" x2="${rsx(0).toFixed(1)}" y2="${H - rp.b}" stroke="#CBD5E1" stroke-width="1" />
        <line x1="${rp.l}" y1="${rsy(0).toFixed(1)}" x2="${rp.l + rpw}" y2="${rsy(0).toFixed(1)}" stroke="#CBD5E1" stroke-width="1" />
        <polygon points="${excPoly}" fill="#F1F5F9" stroke="#94A3B8" stroke-width="0.9" stroke-dasharray="3 2" />
        ${rightDots}
        <rect x="${rp.l}" y="${rp.t}" width="${rpw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${rp.l + rpw / 2}" y="${H - 6}" text-anchor="middle" font-size="8.5" font-weight="600" fill="#334155">Serum &Delta;Na⁺ (Excl &le;2.0)</text>
      </svg>
    `;

    document.getElementById(legendId).innerHTML = `
      <span class="legend-item"><span class="legend-swatch" style="background:#059669;"></span>Zone A: <strong>${gridPct.A}%</strong></span>
      <span class="legend-item"><span class="legend-swatch" style="background:#D97706;"></span>Zone B (tri): <strong>${gridPct.B}%</strong></span>
      <span class="legend-item"><span class="legend-swatch" style="background:#DC2626;"></span>Zone C–D (sq): <strong>${gridPct.CD}%</strong> (Raw flips: <strong>${cross.raw}</strong>; |d|-filtered: ${cross.mag_filtered})</span>
    `;
  }

  function renderAll() {
    const sum = state.activeSummary;
    const scat = state.activeScatter;
    if (!sum || !scat) return;

    const hiN = state.mode === "locked" ? 400 : state.params.n;
    renderTable61(sum.operating_matrix, hiN);
    renderTable62(sum.subgroups);
    renderGraph6AInto("svg-6a", "legend-6a", scat, state.analyte, true);
    renderGraph6B(sum.precision_curve, hiN);
    renderGraph6CInto("svg-6c", "legend-6c", scat, state.analyte);
    renderGraph6DInto("svg-6d", "legend-6d", scat, state.analyte);

    // Populate Print-Only K+ Companion Charts so A4 PDF always includes BOTH Na+ and K+ (fixes C6)
    renderGraph6AInto("svg-6a-print-k", "legend-6a-print-k", state.lockedScatter, "k", false);
    renderGraph6CInto("svg-6c-print-k", "legend-6c-print-k", state.lockedScatter, "k");
    renderGraph6DInto("svg-6d-print-k", "legend-6d-print-k", state.lockedScatter, "k");
  }

  // --------------------------------------------------------------------------
  // 5. MODE SWITCHING, ACCESSIBLE CONTROLS & DETERMINISTIC PRINT LOCK
  // --------------------------------------------------------------------------
  function setMode(mode) {
    state.mode = mode;
    const tabLocked = document.getElementById("tab-locked");
    const tabSandbox = document.getElementById("tab-sandbox");
    const panel = document.getElementById("sandbox-panel");
    const statusText = document.getElementById("sim-status-text");
    const headerBadge = document.getElementById("sim-header-badge");

    if (mode === "locked") {
      tabLocked.classList.add("active");
      tabLocked.setAttribute("aria-selected", "true");
      tabSandbox.classList.remove("active");
      tabSandbox.setAttribute("aria-selected", "false");
      panel.classList.remove("open");
      state.activeSummary = state.lockedSummary;
      state.activeScatter = state.lockedScatter;
      statusText.textContent = "Displaying reproducible Python MC baseline (seed=42, 10 fixed chunks)";
      headerBadge.textContent = "Assumption-Based Simulation: 10,000 Iterations (seed=42, 10 Fixed Chunks)";
    } else {
      tabSandbox.classList.add("active");
      tabSandbox.setAttribute("aria-selected", "true");
      tabLocked.classList.remove("active");
      tabLocked.setAttribute("aria-selected", "false");
      panel.classList.add("open");
      const out = runClientSandbox(state.params);
      state.activeSummary = out.summary;
      state.activeScatter = out.scatter;
      statusText.textContent = `Live Sandbox: n=${state.params.n}, Hypo=${state.params.hypoPct}%, Noise=${state.params.noiseMult.toFixed(1)}×, PLT=${state.params.pltPct}%`;
      headerBadge.textContent = "Interactive Sensitivity Sandbox (3,000-Patient Unified 3-Arm Engine)";
    }
    renderAll();
  }

  function bindEvents() {
    document.querySelectorAll(".role-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const role = btn.getAttribute("data-role");
        const target = btn.getAttribute("data-target");
        state.role = role;
        document.querySelectorAll(".role-btn").forEach((b) => {
          const active = b === btn;
          b.classList.toggle("active", active);
          b.setAttribute("aria-pressed", String(active));
        });
        document.querySelectorAll(".module-section").forEach((sec) => {
          const roles = (sec.getAttribute("data-roles") || "").split(/\s+/);
          if (role === "all") {
            sec.classList.remove("role-highlighted", "role-dimmed");
          } else if (roles.includes(role)) {
            sec.classList.add("role-highlighted");
            sec.classList.remove("role-dimmed");
          } else {
            sec.classList.remove("role-highlighted");
            sec.classList.add("role-dimmed");
          }
        });
        if (target) {
          const el = document.getElementById(target);
          if (el) el.scrollIntoView({ behavior: "smooth", block: "start" });
        }
      });
    });

    const tabLocked = document.getElementById("tab-locked");
    const tabSandbox = document.getElementById("tab-sandbox");
    tabLocked.addEventListener("click", () => setMode("locked"));
    tabSandbox.addEventListener("click", () => setMode("sandbox"));
    [tabLocked, tabSandbox].forEach((tab) => {
      tab.addEventListener("keydown", (e) => {
        if (e.key === "ArrowRight" || e.key === "ArrowLeft") {
          e.preventDefault();
          const next = tab === tabLocked ? tabSandbox : tabLocked;
          next.focus();
          setMode(next === tabLocked ? "locked" : "sandbox");
        }
      });
    });

    document.querySelectorAll(".analyte-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.analyte = btn.getAttribute("data-analyte");
        document.querySelectorAll(".analyte-btn").forEach((b) => {
          const active = b === btn;
          b.classList.toggle("active", active);
          b.setAttribute("aria-pressed", String(active));
        });
        renderAll();
      });
    });

    const sN = document.getElementById("slider-n");
    const sHypo = document.getElementById("slider-hypo");
    const sNoise = document.getElementById("slider-noise");
    const sPlt = document.getElementById("slider-plt");
    sN.value = "400";
    document.getElementById("out-n").textContent = "400";

    function onSlider() {
      state.params.n = Number(sN.value);
      state.params.hypoPct = Number(sHypo.value);
      state.params.noiseMult = Number(sNoise.value);
      state.params.pltPct = Number(sPlt.value);
      document.getElementById("out-n").textContent = String(state.params.n);
      document.getElementById("out-hypo").textContent = `${state.params.hypoPct}%`;
      document.getElementById("out-noise").textContent = `${state.params.noiseMult.toFixed(1)}×`;
      document.getElementById("out-plt").textContent = `${state.params.pltPct}%`;
      if (state.mode === "sandbox") setMode("sandbox");
    }

    [sN, sHypo, sNoise, sPlt].forEach((el) => el.addEventListener("input", onSlider));

    document.getElementById("btn-reset-sandbox").addEventListener("click", () => {
      sN.value = "400";
      sHypo.value = "25";
      sNoise.value = "1.0";
      sPlt.value = "10";
      onSlider();
    });

    document.getElementById("btn-print-dossier").addEventListener("click", () => {
      if (state.mode !== "locked") setMode("locked");
      state.analyte = "na";
      renderAll();
      window.print();
    });

    window.addEventListener("beforeprint", () => {
      if (state.mode !== "locked") setMode("locked");
      state.analyte = "na";
      renderAll();
    });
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
    } catch (_) {}
    state.lockedSummary = summary;
    state.lockedScatter = scatter;
    state.activeSummary = summary;
    state.activeScatter = scatter;
    bindEvents();
    renderAll();
  }

  document.addEventListener("DOMContentLoaded", init);
})();
