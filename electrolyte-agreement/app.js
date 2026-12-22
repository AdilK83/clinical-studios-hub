/* ==========================================================================
   Electrolyte Agreement Protocol Blueprint (v2.1 Post-Audit)
   - Binds locked 10,000-iteration Python ground truth (Lu 2016 MOVER, seed=42)
   - Client-side seeded mulberry32 PRNG (3,000-patient live cohort engine)
   - Collision-avoided right-margin Bland-Altman labels + hover data probe
   - True dual Y-axis Graph 6B (Na+ left, K+ right aligned at 0.40 / 0.050)
   - Clinical Action-Threshold Matrix + Critchley (2010) 4Q Trending
   - Deterministic A4 Print Lock (beforeprint / afterprint)
   ========================================================================== */

(function () {
  "use strict";

  // --------------------------------------------------------------------------
  // 1. CONSTANTS (EXACT POST-AUDIT BIOPHYSICAL MODEL)
  // --------------------------------------------------------------------------
  const SIGMA_BGA_NA_BASE = 0.90;
  const SIGMA_SER_NA = 1.00;
  const SIGMA_BGA_K_BASE = 0.07;
  const SIGMA_SER_K = 0.06;
  const PLT_K_SLOPE = 0.0008;
  const WBC_K_SLOPE = 0.0060;
  const TEA_NA = 4.0;
  const TEA_DELTA_NA = 2.0;
  const TEA_K_CLIA = 0.30;
  const TEA_K_BEDSIDE = 0.50;
  const Z_975 = 1.959963984540054;
  const PWF_REF = 0.991 - 0.0073 * 7.0 - 0.0000103 * 150.0; // 0.938355

  const DEFAULT_PARAMS = {
    n: 340,
    hypoPct: 25,
    noiseMult: 1.0,
    pltPct: 15,
  };

  let groundTruthSummary = null;
  let groundTruthScatter = null;
  let currentMode = "locked";
  let currentAnalyte = "na";
  let sandboxParams = { ...DEFAULT_PARAMS };
  let prePrintMode = null;

  // --------------------------------------------------------------------------
  // 2. SEEDED PRNG (mulberry32) & EXACT LU (2016) MOVER HELPERS
  // --------------------------------------------------------------------------
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a |= 0;
      a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function randNormal(rng, mean, sd) {
    let u = 0;
    let v = 0;
    while (u === 0) u = rng();
    while (v === 0) v = rng();
    const z = Math.sqrt(-2.0 * Math.log(u)) * Math.cos(2.0 * Math.PI * v);
    return mean + sd * z;
  }

  function clip(v, lo, hi) {
    return v < lo ? lo : v > hi ? hi : v;
  }

  function waughPwf(tp, tg) {
    return 0.991 - 0.0073 * tp - 0.0000103 * tg;
  }

  function loaCiHalfWidthLu2016(sd, n) {
    if (n <= 2) return 0;
    const df = n - 1;
    const z = Z_975;
    const tCrit = z + (z ** 3 + z) / (4 * df) + (5 * z ** 5 + 16 * z ** 3 + 3 * z) / (96 * df * df);
    const h = 2.0 / (9.0 * df);
    const chi2Lo = df * Math.pow(1.0 - h - z * Math.sqrt(h), 3);
    const uMean = (tCrit * sd) / Math.sqrt(n);
    const uSd = z * sd * (Math.sqrt(df / chi2Lo) - 1.0);
    return Math.sqrt(uMean * uMean + uSd * uSd);
  }

  function meanAndSd(arr) {
    const n = arr.length;
    if (n === 0) return { mean: 0, sd: 0 };
    let sum = 0;
    for (let i = 0; i < n; i++) sum += arr[i];
    const mean = sum / n;
    if (n === 1) return { mean, sd: 0 };
    let sq = 0;
    for (let i = 0; i < n; i++) {
      const d = arr[i] - mean;
      sq += d * d;
    }
    return { mean, sd: Math.sqrt(sq / (n - 1)) };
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

  function classifyNaAction(ser, bga) {
    const d = Math.abs(bga - ser);
    const flip =
      ((ser < 120) !== (bga < 120) && d >= 3.0) ||
      ((ser > 155) !== (bga > 155) && d >= 3.0);
    if (d <= TEA_NA && !flip) return "A";
    if (d <= 6.0 && !flip) return "B";
    return "CD";
  }

  function classifyKAction(ser, bga) {
    const d = Math.abs(bga - ser);
    const flip =
      ((ser >= 6.0) !== (bga >= 6.0) && d >= 0.40) ||
      ((ser < 3.0) !== (bga < 3.0) && d >= 0.40);
    if (d <= TEA_K_BEDSIDE && !flip) return "A";
    if (d <= 0.80 && !flip) return "B";
    return "CD";
  }

  function olsAndDeming(xs, ys, lam) {
    const n = xs.length;
    let mx = 0, my = 0;
    for (let i = 0; i < n; i++) {
      mx += xs[i];
      my += ys[i];
    }
    mx /= n;
    my /= n;
    let sxx = 0, syy = 0, sxy = 0;
    for (let i = 0; i < n; i++) {
      const dx = xs[i] - mx;
      const dy = ys[i] - my;
      sxx += dx * dx;
      syy += dy * dy;
      sxy += dx * dy;
    }
    sxx /= (n - 1);
    syy /= (n - 1);
    sxy /= (n - 1);

    const olsSlope = sxx > 0 ? sxy / sxx : 1.0;
    const olsIntercept = my - olsSlope * mx;
    const diff = syy - lam * sxx;
    const demSlope = sxy !== 0 ? (diff + Math.sqrt(diff * diff + 4 * lam * sxy * sxy)) / (2 * sxy) : 1.0;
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
  // 3. CLIENT-SIDE SEEDED SANDBOX ENGINE (3,000-PATIENT LIVE COHORT)
  // --------------------------------------------------------------------------
  function drawSandboxPatient(rng, params) {
    const pHypo = params.hypoPct / 100;
    const pPlt = params.pltPct / 100;
    const sigBgaNa = SIGMA_BGA_NA_BASE * params.noiseMult;
    const sigBgaK = SIGMA_BGA_K_BASE * params.noiseMult;

    let tp;
    if (rng() < pHypo) {
      tp = clip(randNormal(rng, 4.65, 0.45), 3.5, 5.49);
    } else {
      tp = clip(randNormal(rng, 7.0, 0.95), 5.5, 11.0);
    }
    const tg = clip(Math.exp(randNormal(rng, 5.0, 0.7)), 50, 2500);

    let plt;
    if (rng() < pPlt) {
      plt = clip(450 + rng() * 550, 450, 1100);
    } else {
      plt = clip(Math.exp(randNormal(rng, 5.3, 0.45)), 20, 449);
    }

    const wbc = rng() < 0.03 ? 50 + rng() * 100 : clip(Math.exp(randNormal(rng, 2.2, 0.45)), 1.5, 45);
    const hemolyzed = rng() < 0.035;
    const hemShift = hemolyzed ? 0.35 + rng() * 0.45 : 0;
    const wbcShift = wbc > 50 ? WBC_K_SLOPE * (wbc - 50) : 0;

    const pwf = waughPwf(tp, tg);
    const naTrue = drawTrueNa(rng);
    const kTrue = drawTrueK(rng);

    const naBga = naTrue + randNormal(rng, 0, sigBgaNa);
    const naSer = naTrue * (pwf / PWF_REF) + randNormal(rng, 0, SIGMA_SER_NA);
    const kBga = kTrue + wbcShift + randNormal(rng, 0, sigBgaK);
    const kSer = kTrue * (pwf / PWF_REF) + PLT_K_SLOPE * plt + hemShift + randNormal(rng, 0, SIGMA_SER_K);

    return { tp, tg, plt, wbc, hemolyzed, pwf, naBga, naSer, kBga, kSer };
  }

  function runSandboxSimulation(params) {
    const rng = mulberry32(42 + params.n * 17 + params.hypoPct * 31 + Math.round(params.noiseMult * 100) * 53 + params.pltPct * 71);
    const sigBgaNa = SIGMA_BGA_NA_BASE * params.noiseMult;
    const sigBgaK = SIGMA_BGA_K_BASE * params.noiseMult;
    const lamNa = (sigBgaNa * sigBgaNa) / (SIGMA_SER_NA * SIGMA_SER_NA);
    const lamK = (sigBgaK * sigBgaK) / (SIGMA_SER_K * SIGMA_SER_K);

    const poolSize = 3000;
    const dNaPool = new Float64Array(poolSize);
    const dKPool = new Float64Array(poolSize);
    const absNaPool = new Float64Array(poolSize);
    let naIn4 = 0, kIn03 = 0, kIn05 = 0;

    // Subgroup accumulators for genuine dynamic recomputation in Table 6.2
    const sgBuckets = {
      normoproteinemic: [],
      hypoproteinemia: [],
      high_solids: [],
      thrombocytosis: [],
      leukocytosis: [],
    };

    for (let i = 0; i < poolSize; i++) {
      const p = drawSandboxPatient(rng, params);
      const dn = p.naBga - p.naSer;
      const dk = p.kBga - p.kSer;
      dNaPool[i] = dn;
      dKPool[i] = dk;
      absNaPool[i] = Math.abs(dn);
      if (Math.abs(dn) <= TEA_NA) naIn4++;
      if (Math.abs(dk) <= TEA_K_CLIA) kIn03++;
      if (Math.abs(dk) <= TEA_K_BEDSIDE) kIn05++;

      if (p.tp >= 6.0 && p.tp <= 8.2 && p.tg <= 300) sgBuckets.normoproteinemic.push(dn);
      if (p.tp < 5.5) sgBuckets.hypoproteinemia.push(dn);
      if (p.tp > 8.5 || p.tg > 500) sgBuckets.high_solids.push(dn);
      if (p.plt > 450) sgBuckets.thrombocytosis.push(dk);
      if (p.wbc > 50) sgBuckets.leukocytosis.push(dk);
    }

    const naStats = meanAndSd(dNaPool);
    const kStats = meanAndSd(dKPool);
    const naTdi90 = percentile(Array.from(absNaPool), 0.90);
    const naCp4 = (100 * naIn4) / poolSize;
    const kCp03 = (100 * kIn03) / poolSize;
    const kCp05 = (100 * kIn05) / poolSize;

    // Analytical assurance approximation P(Lu-MOVER HW <= 0.40) using chi-square variance of sample SD
    function approxAssurance(sdPop, nVal, targetHw) {
      const mult = loaCiHalfWidthLu2016(1.0, nVal);
      const reqSd = targetHw / mult;
      const seSd = sdPop / Math.sqrt(2 * (nVal - 1));
      const zScore = (reqSd - sdPop) / seSd;
      // Standard normal CDF approximation
      const t = 1 / (1 + 0.2316419 * Math.abs(zScore));
      const d = 0.3989423 * Math.exp(-zScore * zScore / 2);
      const p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
      const cdf = zScore >= 0 ? 1 - p : p;
      return Number((100 * clip(cdf, 0, 1)).toFixed(1));
    }

    const baseNs = [40, 150, 250, 300, 340, 400];
    if (!baseNs.includes(params.n)) {
      baseNs.push(params.n);
      baseNs.sort((a, b) => a - b);
    }

    const operating_matrix = baseNs.map((nVal) => {
      const naHw = loaCiHalfWidthLu2016(naStats.sd, nVal);
      const kHw = loaCiHalfWidthLu2016(kStats.sd, nVal);
      const naAssur = approxAssurance(naStats.sd, nVal, 0.40);
      let status = "UNDERPOWERED";
      if (naHw <= 0.40 && kHw <= 0.050 && naAssur >= 80.0) status = "TARGET MET";
      else if (naHw <= 0.60 && kHw <= 0.065) status = "MARGINAL";
      return {
        n: nVal,
        na_loa_ci_hw: Number(naHw.toFixed(3)),
        na_assur_040: naAssur,
        na_cp_4: Number(naCp4.toFixed(1)),
        na_tdi_90: Number(naTdi90.toFixed(2)),
        na_bias: Number(naStats.mean.toFixed(2)),
        na_sd: Number(naStats.sd.toFixed(2)),
        k_loa_ci_hw: Number(kHw.toFixed(3)),
        k_cp_03: Number(kCp03.toFixed(1)),
        k_cp_05: Number(kCp05.toFixed(1)),
        status,
        isUserN: nVal === params.n,
      };
    });

    const curveNs = [40, 60, 80, 100, 125, 150, 175, 200, 250, 300, 340, 400, 450, 500];
    const precision_curve = curveNs.map((nVal) => ({
      n: nVal,
      na_loa_ci_hw: Number(loaCiHalfWidthLu2016(naStats.sd, nVal).toFixed(3)),
      k_loa_ci_hw: Number(loaCiHalfWidthLu2016(kStats.sd, nVal).toFixed(3)),
    }));

    // Representative cohort of size params.n
    const tier1 = [];
    const naGrid = { A: 0, B: 0, CD: 0 };
    const kGrid = { A: 0, B: 0, CD: 0 };

    for (let i = 0; i < params.n; i++) {
      const p = drawSandboxPatient(rng, params);
      const naStratum = p.tp < 5.5 ? "hypoproteinemic" : (p.tp > 8.5 || p.tg > 500) ? "high_solids" : "normal";
      const kStratum = p.plt > 450 ? "thrombocytosis" : p.wbc > 50 ? "leukocytosis" : p.hemolyzed ? "hemolyzed" : "normal";
      const naZone = classifyNaAction(p.naSer, p.naBga);
      const kZone = classifyKAction(p.kSer, p.kBga);
      naGrid[naZone]++;
      kGrid[kZone]++;

      tier1.push({
        id: i + 1,
        tp: Number(p.tp.toFixed(2)),
        tg: Number(p.tg.toFixed(1)),
        plt: Math.round(p.plt),
        wbc: Number(p.wbc.toFixed(1)),
        hemolyzed: p.hemolyzed,
        na_bga: Number(p.naBga.toFixed(2)),
        na_ser: Number(p.naSer.toFixed(2)),
        na_mean: Number(((p.naBga + p.naSer) / 2).toFixed(2)),
        na_diff: Number((p.naBga - p.naSer).toFixed(2)),
        k_bga: Number(p.kBga.toFixed(3)),
        k_ser: Number(p.kSer.toFixed(3)),
        k_mean: Number(((p.kBga + p.kSer) / 2).toFixed(3)),
        k_diff: Number((p.kBga - p.kSer).toFixed(3)),
        na_stratum: naStratum,
        k_stratum: kStratum,
        na_zone: naZone,
        k_zone: kZone,
      });
    }

    const naReg = olsAndDeming(tier1.map((p) => p.na_ser), tier1.map((p) => p.na_bga), lamNa);
    const kReg = olsAndDeming(tier1.map((p) => p.k_ser), tier1.map((p) => p.k_bga), lamK);

    // Tier 2 longitudinal delta (n = 78) with Critchley (2010) mean-delta exclusion
    const tier2 = [];
    const t2Diffs = [];
    let t2In2 = 0, concNum = 0, concDen = 0;
    for (let j = 0; j < 78; j++) {
      const p0 = drawSandboxPatient(rng, params);
      const pwf0 = p0.pwf;
      const pwf1 = clip(pwf0 + (rng() * 0.01 - 0.005), 0.82, 0.985);
      const na0 = 120 + rng() * 35;
      const dTrue = -10 + rng() * 20;
      const na1 = na0 + dTrue;

      const bga0 = na0 + randNormal(rng, 0, sigBgaNa);
      const bga1 = na1 + randNormal(rng, 0, sigBgaNa);
      const ser0 = na0 * (pwf0 / PWF_REF) + randNormal(rng, 0, SIGMA_SER_NA);
      const ser1 = na1 * (pwf1 / PWF_REF) + randNormal(rng, 0, SIGMA_SER_NA);

      const dbga = bga1 - bga0;
      const dser = ser1 - ser0;
      const dd = dbga - dser;
      t2Diffs.push(dd);
      if (Math.abs(dd) <= TEA_DELTA_NA) t2In2++;
      const excluded = 0.5 * (Math.abs(dbga) + Math.abs(dser)) <= 1.0;
      const concordant = (dbga > 0 && dser > 0) || (dbga < 0 && dser < 0);
      if (!excluded) {
        concDen++;
        if (concordant) concNum++;
      }
      tier2.push({
        id: j + 1,
        delta_bga: Number(dbga.toFixed(2)),
        delta_ser: Number(dser.toFixed(2)),
        delta_diff: Number(dd.toFixed(2)),
        excluded,
        concordant,
      });
    }

    const t2Stats = meanAndSd(t2Diffs);
    const subgroups = groundTruthSummary.subgroups.map((row) => {
      if (row.key === "tier2_delta") {
        return {
          ...row,
          mean_bias: Number(t2Stats.mean.toFixed(2)),
          loa_lower: Number((t2Stats.mean - Z_975 * t2Stats.sd).toFixed(2)),
          loa_upper: Number((t2Stats.mean + Z_975 * t2Stats.sd).toFixed(2)),
          loa_ci_hw: Number(loaCiHalfWidthLu2016(t2Stats.sd, 78).toFixed(2)),
          cp_tea: Number(((100 * t2In2) / 78).toFixed(1)),
          concordance_rate: Number(((100 * concNum) / Math.max(1, concDen)).toFixed(1)),
        };
      }
      const bucket = sgBuckets[row.key];
      const isK = row.key === "thrombocytosis" || row.key === "leukocytosis";
      const prec = isK ? 3 : 2;
      const teaLim = isK ? TEA_K_BEDSIDE : TEA_NA;
      if (bucket && bucket.length >= 15) {
        const st = meanAndSd(bucket);
        const inLim = bucket.filter((v) => Math.abs(v) <= teaLim).length;
        return {
          ...row,
          mean_bias: Number(st.mean.toFixed(prec)),
          sd: Number(st.sd.toFixed(prec)),
          loa_lower: Number((st.mean - Z_975 * st.sd).toFixed(prec)),
          loa_upper: Number((st.mean + Z_975 * st.sd).toFixed(prec)),
          loa_ci_hw: Number(loaCiHalfWidthLu2016(st.sd, row.n).toFixed(prec)),
          cp_tea: Number(((100 * inLim) / bucket.length).toFixed(1)),
        };
      }
      return row;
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
        na_regression: naReg,
        k_regression: kReg,
        tier2_concordance_pct: Number(((100 * concNum) / Math.max(1, concDen)).toFixed(1)),
        tier1,
        tier2,
      },
    };
  }

  // --------------------------------------------------------------------------
  // 4. TABLE RENDERERS
  // --------------------------------------------------------------------------
  function renderTable61(rows) {
    const tbody = document.getElementById("tbody-6-1");
    if (!tbody) return;
    tbody.innerHTML = rows
      .map((r) => {
        const pillClass = r.status === "TARGET MET" ? "pass" : r.status === "MARGINAL" ? "warn" : "fail";
        const highlight = (currentMode === "locked" && r.n === 340) || r.isUserN ? ' class="row-highlight"' : "";
        const nTag = r.n === 340 ? " (Target)" : r.n === 40 ? " (CLSI Floor)" : r.isUserN ? " (Sandbox)" : "";
        const assurVal = r.na_assur_040 !== undefined ? `${r.na_assur_040.toFixed(1)}%` : "—";
        const kCp03 = r.k_cp_03 !== undefined ? `${r.k_cp_03.toFixed(1)}%` : "—";
        return `
          <tr${highlight}>
            <td class="num"><strong>${r.n}</strong>${nTag}</td>
            <td class="num">&plusmn;${r.na_loa_ci_hw.toFixed(3)}</td>
            <td class="num">${assurVal}</td>
            <td class="num">${r.na_cp_4.toFixed(1)}%</td>
            <td class="num">&plusmn;${r.na_tdi_90.toFixed(2)}</td>
            <td class="num">&plusmn;${r.k_loa_ci_hw.toFixed(3)}</td>
            <td class="num">${kCp03} / ${r.k_cp_05.toFixed(1)}%</td>
            <td><span class="status-pill ${pillClass}">${r.status}</span></td>
          </tr>
        `;
      })
      .join("");
  }

  function renderTable62(rows) {
    const tbody = document.getElementById("tbody-6-2");
    if (!tbody) return;
    tbody.innerHTML = rows
      .map((r) => {
        const prec = r.key === "thrombocytosis" || r.key === "leukocytosis" ? 3 : 2;
        const sign = r.mean_bias > 0 ? "+" : "";
        const cpClass = r.cp_tea >= 90 ? "pass" : r.cp_tea >= 65 ? "warn" : "fail";
        const extra = r.concordance_rate !== undefined ? ` (4Q Conc: ${r.concordance_rate.toFixed(1)}%)` : "";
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
  // 5. VECTOR SVG CHART RENDERERS (PORTED BEST UX FROM BLUEPRINT A)
  // --------------------------------------------------------------------------
  function renderGraph6A(scatter) {
    const slot = document.getElementById("svg-6a");
    const legend = document.getElementById("legend-6a");
    const sub = document.getElementById("sub-6a");
    if (!slot) return;

    const isNa = currentAnalyte === "na";
    const pts = scatter.tier1;
    const ys = pts.map((p) => (isNa ? p.na_diff : p.k_diff));
    const stats = meanAndSd(ys);
    const upper = stats.mean + Z_975 * stats.sd;
    const lower = stats.mean - Z_975 * stats.sd;
    const hw = loaCiHalfWidthLu2016(stats.sd, pts.length);
    const tea = isNa ? TEA_NA : TEA_K_BEDSIDE;

    // Dedicated right margin for collision-avoided callout labels (ported from Blueprint A)
    const W = 486, H = 260;
    const pad = { l: 44, r: 96, t: 16, b: 36 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;
    const plotRight = pad.l + pw;

    const xMin = isNa ? 112 : 2.0;
    const xMax = isNa ? 168 : 7.4;
    const yMin = isNa ? -9.5 : -1.35;
    const yMax = isNa ? 9.5 : 1.05;

    const sx = (v) => pad.l + ((clip(v, xMin, xMax) - xMin) / (xMax - xMin)) * pw;
    const sy = (v) => pad.t + ph - ((clip(v, yMin, yMax) - yMin) / (yMax - yMin)) * ph;

    const bandUpTop = sy(upper + hw);
    const bandUpBot = sy(upper - hw);
    const bandLoTop = sy(lower + hw);
    const bandLoBot = sy(lower - hw);

    const colorMap = isNa
      ? { normal: "#1D4ED8", hypoproteinemic: "#D97706", high_solids: "#DC2626" }
      : { normal: "#1D4ED8", thrombocytosis: "#DC2626", leukocytosis: "#7C3AED", hemolyzed: "#D97706" };

    const circles = pts
      .map((p, idx) => {
        const cx = sx(isNa ? p.na_mean : p.k_mean).toFixed(1);
        const cy = sy(isNa ? p.na_diff : p.k_diff).toFixed(1);
        const st = isNa ? p.na_stratum : p.k_stratum;
        const fill = colorMap[st] || "#1D4ED8";
        return `<circle class="ba-dot" data-idx="${idx}" cx="${cx}" cy="${cy}" r="2.3" fill="${fill}" fill-opacity="0.72" />`;
      })
      .join("");

    // Deterministic collision avoidance for right-margin callout labels
    const prec = isNa ? 2 : 3;
    const marginLabels = [
      { rawY: sy(tea), y: sy(tea), text: `+TEa (${isNa ? "+4.0" : "+0.50"})`, color: "#DC2626", weight: "700" },
      { rawY: sy(upper), y: sy(upper), text: `+1.96SD (${upper.toFixed(prec)})`, color: "#1D4ED8", weight: "600" },
      { rawY: sy(stats.mean), y: sy(stats.mean), text: `Bias (${stats.mean >= 0 ? "+" : ""}${stats.mean.toFixed(prec)})`, color: "#0F172A", weight: "700" },
      { rawY: sy(-tea), y: sy(-tea), text: `−TEa (${isNa ? "−4.0" : "−0.50"})`, color: "#DC2626", weight: "700" },
      { rawY: sy(lower), y: sy(lower), text: `−1.96SD (${lower.toFixed(prec)})`, color: "#1D4ED8", weight: "600" },
    ].sort((a, b) => a.rawY - b.rawY);

    const minGap = 13;
    const topBound = pad.t + 6;
    const botBound = H - pad.b - 4;
    for (let pass = 0; pass < 6; pass++) {
      for (let i = 1; i < marginLabels.length; i++) {
        if (marginLabels[i].y - marginLabels[i - 1].y < minGap) {
          const shift = (minGap - (marginLabels[i].y - marginLabels[i - 1].y)) / 2;
          marginLabels[i - 1].y -= shift;
          marginLabels[i].y += shift;
        }
      }
      if (marginLabels[0].y < topBound) marginLabels[0].y = topBound;
      const last = marginLabels.length - 1;
      if (marginLabels[last].y > botBound) marginLabels[last].y = botBound;
      for (let i = last - 1; i >= 0; i--) {
        if (marginLabels[i + 1].y - marginLabels[i].y < minGap) {
          marginLabels[i].y = marginLabels[i + 1].y - minGap;
        }
      }
    }

    const calloutsSvg = marginLabels
      .map(
        (l) => `
          <polyline points="${plotRight},${l.rawY.toFixed(1)} ${(plotRight + 4).toFixed(1)},${l.rawY.toFixed(1)} ${(plotRight + 8).toFixed(1)},${l.y.toFixed(1)}"
            fill="none" stroke="${l.color}" stroke-width="0.9" stroke-opacity="0.7" />
          <text x="${plotRight + 10}" y="${(l.y + 3).toFixed(1)}" text-anchor="start"
            font-family="JetBrains Mono, monospace" font-size="7.5" font-weight="${l.weight}" fill="${l.color}">${l.text}</text>`
      )
      .join("");

    const yTicks = isNa ? [-8, -4, 0, 4, 8] : [-1.0, -0.5, 0, 0.5, 1.0];
    const xTicks = isNa ? [120, 130, 140, 150, 160] : [2.5, 3.5, 4.5, 5.5, 6.5];

    const yGrid = yTicks
      .map((t) => {
        const y = sy(t).toFixed(1);
        return `<line x1="${pad.l}" y1="${y}" x2="${plotRight}" y2="${y}" stroke="#F1F5F9" stroke-width="1" />
                <text x="${pad.l - 6}" y="${Number(y) + 3}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8.4" fill="#64748B">${isNa ? t : t.toFixed(1)}</text>`;
      })
      .join("");

    const xGrid = xTicks
      .map((t) => `<text x="${sx(t).toFixed(1)}" y="${H - 20}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="8.4" fill="#64748B">${t}</text>`)
      .join("");

    const cliaKLines = !isNa
      ? `<line x1="${pad.l}" y1="${sy(TEA_K_CLIA).toFixed(1)}" x2="${plotRight}" y2="${sy(TEA_K_CLIA).toFixed(1)}" stroke="#D97706" stroke-width="0.9" stroke-dasharray="2 3" />
         <line x1="${pad.l}" y1="${sy(-TEA_K_CLIA).toFixed(1)}" x2="${plotRight}" y2="${sy(-TEA_K_CLIA).toFixed(1)}" stroke="#D97706" stroke-width="0.9" stroke-dasharray="2 3" />`
      : "";

    slot.innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Bland-Altman Plot" id="svg-ba-el">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${yGrid}
        <line x1="${pad.l}" y1="${sy(0).toFixed(1)}" x2="${plotRight}" y2="${sy(0).toFixed(1)}" stroke="#CBD5E1" stroke-width="1" />
        <rect x="${pad.l}" y="${bandUpTop.toFixed(1)}" width="${pw}" height="${Math.max(2, bandUpBot - bandUpTop).toFixed(1)}" fill="#1D4ED8" fill-opacity="0.14" />
        <rect x="${pad.l}" y="${bandLoTop.toFixed(1)}" width="${pw}" height="${Math.max(2, bandLoBot - bandLoTop).toFixed(1)}" fill="#1D4ED8" fill-opacity="0.14" />
        <line x1="${pad.l}" y1="${sy(tea).toFixed(1)}" x2="${plotRight}" y2="${sy(tea).toFixed(1)}" stroke="#DC2626" stroke-width="1.25" stroke-dasharray="5 3" />
        <line x1="${pad.l}" y1="${sy(-tea).toFixed(1)}" x2="${plotRight}" y2="${sy(-tea).toFixed(1)}" stroke="#DC2626" stroke-width="1.25" stroke-dasharray="5 3" />
        ${cliaKLines}
        ${circles}
        <line x1="${pad.l}" y1="${sy(stats.mean).toFixed(1)}" x2="${plotRight}" y2="${sy(stats.mean).toFixed(1)}" stroke="#0F172A" stroke-width="1.35" />
        <line x1="${pad.l}" y1="${sy(upper).toFixed(1)}" x2="${plotRight}" y2="${sy(upper).toFixed(1)}" stroke="#1D4ED8" stroke-width="1.25" stroke-dasharray="3 2" />
        <line x1="${pad.l}" y1="${sy(lower).toFixed(1)}" x2="${plotRight}" y2="${sy(lower).toFixed(1)}" stroke="#1D4ED8" stroke-width="1.25" stroke-dasharray="3 2" />
        ${calloutsSvg}
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#94A3B8" stroke-width="1" />
        ${xGrid}
        <text x="${pad.l + pw / 2}" y="${H - 5}" text-anchor="middle" font-size="8.8" font-weight="600" fill="#475569">Pair Mean (${isNa ? "Na⁺" : "K⁺"}, mmol/L)</text>
        <text x="12" y="${pad.t + ph / 2}" text-anchor="middle" font-size="8.8" font-weight="600" fill="#475569" transform="rotate(-90 12 ${pad.t + ph / 2})">BGA &minus; Serum (mmol/L)</text>
      </svg>
    `;

    sub.innerHTML = isNa
      ? `Sodium (n=${pts.length}): Difference vs. Pair Mean &bull; Dashed red = CLIA 2024 TE<sub>a</sub> (&plusmn;4.0 mmol/L) &bull; Hover points to inspect`
      : `Potassium (n=${pts.length}): Difference vs. Pair Mean &bull; Dashed red = Bedside (&plusmn;0.50) &bull; Dotted amber = CLIA 2024 (&plusmn;0.30)`;

    const defaultProbe = `<span id="ba-probe" class="mono" style="margin-left:auto;font-size:10px;color:#475569;">Lu-MOVER HW: &plusmn;${hw.toFixed(prec)}</span>`;
    legend.innerHTML = isNa
      ? `<span class="legend-item"><span class="legend-swatch" style="background:#1D4ED8;"></span>Normo</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#D97706;"></span>Hypo (TP&lt;5.5)</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#DC2626;"></span>High-Solids</span>
         ${defaultProbe}`
      : `<span class="legend-item"><span class="legend-swatch" style="background:#1D4ED8;"></span>Normal</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#DC2626;"></span>PLT&gt;450</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#7C3AED;"></span>WBC&gt;50</span>
         <span class="legend-item"><span class="legend-swatch" style="background:#D97706;"></span>H-index+</span>
         ${defaultProbe}`;

    // Wire live hover data probe (ported from Blueprint A)
    const svgEl = document.getElementById("svg-ba-el");
    const probeEl = document.getElementById("ba-probe");
    if (svgEl && probeEl) {
      svgEl.addEventListener("mouseover", (e) => {
        if (e.target && e.target.classList.contains("ba-dot")) {
          const p = pts[Number(e.target.dataset.idx)];
          if (p) {
            const dVal = isNa ? p.na_diff : p.k_diff;
            probeEl.textContent = `#${p.id}: d=${dVal >= 0 ? "+" : ""}${dVal.toFixed(prec)} · TP=${p.tp} · PLT=${p.plt} · WBC=${p.wbc ?? "—"}`;
          }
        }
      });
      svgEl.addEventListener("mouseleave", () => {
        probeEl.innerHTML = `Lu-MOVER HW: &plusmn;${hw.toFixed(prec)}`;
      });
    }
  }

  function renderGraph6B(summary) {
    const slot = document.getElementById("svg-6b");
    if (!slot) return;

    // True dual Y-axis (ported from Blueprint A): aligns Na+ 0.40 and K+ 0.050 onto the exact same horizontal target line
    const curve = summary.precision_curve;
    const W = 460, H = 260;
    const pad = { l: 46, r: 46, t: 18, b: 36 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const xMin = 30, xMax = 510;
    const maxNaY = Math.max(1.35, Math.ceil(curve[0].na_loa_ci_hw * 10) / 10 + 0.1);
    const maxKY = maxNaY / 8.0; // Exact 8:1 alignment: 0.40 Na+ == 0.050 K+

    const sx = (v) => pad.l + ((v - xMin) / (xMax - xMin)) * pw;
    const syNa = (v) => pad.t + ph - ((clip(v, 0, maxNaY)) / maxNaY) * ph;
    const syK = (v) => pad.t + ph - ((clip(v, 0, maxKY)) / maxKY) * ph;

    const naPath = curve.map((pt, i) => `${i === 0 ? "M" : "L"}${sx(pt.n).toFixed(1)},${syNa(pt.na_loa_ci_hw).toFixed(1)}`).join(" ");
    const kPath = curve.map((pt, i) => `${i === 0 ? "M" : "L"}${sx(pt.n).toFixed(1)},${syK(pt.k_loa_ci_hw).toFixed(1)}`).join(" ");

    const yTicks = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2].filter((t) => t <= maxNaY + 0.01);
    const xTicks = [40, 100, 150, 250, 340, 400, 500];

    const yGrid = yTicks
      .map((t) => {
        const y = syNa(t).toFixed(1);
        const kTick = (t / 8.0).toFixed(3);
        return `<line x1="${pad.l}" y1="${y}" x2="${W - pad.r}" y2="${y}" stroke="#F1F5F9" stroke-width="1" />
                <text x="${pad.l - 6}" y="${Number(y) + 3}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8.2" fill="#1D4ED8">&plusmn;${t.toFixed(1)}</text>
                <text x="${W - pad.r + 6}" y="${Number(y) + 3}" text-anchor="start" font-family="JetBrains Mono, monospace" font-size="8.2" fill="#D97706">&plusmn;${kTick}</text>`;
      })
      .join("");

    const xGrid = xTicks
      .map((t) => `<text x="${sx(t).toFixed(1)}" y="${H - 20}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="8.2" font-weight="${t === 340 ? "700" : "400"}" fill="${t === 340 ? "#059669" : "#64748B"}">${t}</text>`)
      .join("");

    const pt340 = curve.find((c) => c.n === 340) || curve[curve.length - 1];
    const pt40 = curve[0];
    const targetY = syNa(0.40);

    slot.innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Dual-Axis Precision Operating Curves">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${yGrid}
        <rect x="${pad.l}" y="${targetY.toFixed(1)}" width="${pw}" height="${(syNa(0) - targetY).toFixed(1)}" fill="#ECFDF5" fill-opacity="0.65" />
        <line x1="${pad.l}" y1="${targetY.toFixed(1)}" x2="${W - pad.r}" y2="${targetY.toFixed(1)}" stroke="#059669" stroke-width="1.3" stroke-dasharray="5 3" />
        <text x="${W - pad.r - 4}" y="${(targetY - 5).toFixed(1)}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="7.8" font-weight="700" fill="#059669">Target: Na⁺ &le; 0.40 | K⁺ &le; 0.050</text>

        <line x1="${sx(40).toFixed(1)}" y1="${pad.t}" x2="${sx(40).toFixed(1)}" y2="${H - pad.b}" stroke="#DC2626" stroke-width="1.1" stroke-dasharray="3 2" />
        <text x="${(sx(40) + 4).toFixed(1)}" y="${pad.t + 10}" font-family="JetBrains Mono, monospace" font-size="7.8" font-weight="700" fill="#DC2626">CLSI n=40 (&plusmn;${pt40.na_loa_ci_hw.toFixed(2)})</text>

        <line x1="${sx(340).toFixed(1)}" y1="${pad.t}" x2="${sx(340).toFixed(1)}" y2="${H - pad.b}" stroke="#059669" stroke-width="1.3" stroke-dasharray="4 2" />
        <text x="${(sx(340) - 4).toFixed(1)}" y="${pad.t + 24}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="7.8" font-weight="700" fill="#059669">Protocol n=340 (&plusmn;${pt340.na_loa_ci_hw.toFixed(2)})</text>

        <path d="${naPath}" fill="none" stroke="#1D4ED8" stroke-width="2.2" />
        <path d="${kPath}" fill="none" stroke="#D97706" stroke-width="2.0" stroke-dasharray="6 3" />

        <circle cx="${sx(40).toFixed(1)}" cy="${syNa(pt40.na_loa_ci_hw).toFixed(1)}" r="3.5" fill="#DC2626" />
        <circle cx="${sx(340).toFixed(1)}" cy="${syNa(pt340.na_loa_ci_hw).toFixed(1)}" r="4" fill="#1D4ED8" stroke="#FFFFFF" stroke-width="1.2" />
        <circle cx="${sx(340).toFixed(1)}" cy="${syK(pt340.k_loa_ci_hw).toFixed(1)}" r="3.5" fill="#D97706" stroke="#FFFFFF" stroke-width="1" />

        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#94A3B8" stroke-width="1" />
        ${xGrid}
        <text x="${pad.l + pw / 2}" y="${H - 5}" text-anchor="middle" font-size="8.8" font-weight="600" fill="#475569">Evaluable Paired Sample Size (n)</text>
        <text x="11" y="${pad.t + ph / 2}" text-anchor="middle" font-size="8.5" font-weight="600" fill="#1D4ED8" transform="rotate(-90 11 ${pad.t + ph / 2})">Na⁺ Lu-MOVER HW</text>
        <text x="${W - 10}" y="${pad.t + ph / 2}" text-anchor="middle" font-size="8.5" font-weight="600" fill="#D97706" transform="rotate(90 ${W - 10} ${pad.t + ph / 2})">K⁺ Lu-MOVER HW</text>
      </svg>
    `;
  }

  function renderGraph6C(scatter) {
    const slot = document.getElementById("svg-6c");
    const legend = document.getElementById("legend-6c");
    if (!slot) return;

    const isNa = currentAnalyte === "na";
    const pts = scatter.tier1;
    const reg = isNa ? scatter.na_regression : scatter.k_regression;

    const W = 460, H = 250;
    const pad = { l: 46, r: 16, t: 16, b: 34 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    const lo = isNa ? 112 : 2.0;
    const hi = isNa ? 168 : 7.4;
    const sx = (v) => pad.l + ((clip(v, lo, hi) - lo) / (hi - lo)) * pw;
    const sy = (v) => pad.t + ph - ((clip(v, lo, hi) - lo) / (hi - lo)) * ph;

    const ticks = isNa ? [120, 130, 140, 150, 160] : [2.5, 3.5, 4.5, 5.5, 6.5];
    const grid = ticks
      .map((t) => {
        const x = sx(t).toFixed(1);
        const y = sy(t).toFixed(1);
        return `<line x1="${pad.l}" y1="${y}" x2="${W - pad.r}" y2="${y}" stroke="#F1F5F9" stroke-width="1" />
                <text x="${pad.l - 6}" y="${Number(y) + 3}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8.5" fill="#64748B">${t}</text>
                <text x="${x}" y="${H - 18}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="8.5" fill="#64748B">${t}</text>`;
      })
      .join("");

    const circles = pts
      .map((p) => `<circle cx="${sx(isNa ? p.na_ser : p.k_ser).toFixed(1)}" cy="${sy(isNa ? p.na_bga : p.k_bga).toFixed(1)}" r="2.1" fill="#64748B" fill-opacity="0.45" />`)
      .join("");

    const x1 = lo + (hi - lo) * 0.04;
    const x2 = hi - (hi - lo) * 0.04;
    const yOls1 = reg.ols_intercept + reg.ols_slope * x1;
    const yOls2 = reg.ols_intercept + reg.ols_slope * x2;
    const yDem1 = reg.deming_intercept + reg.deming_slope * x1;
    const yDem2 = reg.deming_intercept + reg.deming_slope * x2;

    const dl1 = isNa ? 120 : 3.0;
    const dl2 = isNa ? 155 : 6.0;
    const demAt1 = (reg.deming_intercept + reg.deming_slope * dl1).toFixed(isNa ? 1 : 2);
    const demAt2 = (reg.deming_intercept + reg.deming_slope * dl2).toFixed(isNa ? 1 : 2);

    slot.innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Deming vs OLS Regression">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />
        ${grid}
        <line x1="${sx(x1).toFixed(1)}" y1="${sy(x1).toFixed(1)}" x2="${sx(x2).toFixed(1)}" y2="${sy(x2).toFixed(1)}" stroke="#94A3B8" stroke-width="1.2" stroke-dasharray="4 3" />
        ${circles}
        <line x1="${sx(x1).toFixed(1)}" y1="${sy(yOls1).toFixed(1)}" x2="${sx(x2).toFixed(1)}" y2="${sy(yOls2).toFixed(1)}" stroke="#DC2626" stroke-width="2" />
        <line x1="${sx(x1).toFixed(1)}" y1="${sy(yDem1).toFixed(1)}" x2="${sx(x2).toFixed(1)}" y2="${sy(yDem2).toFixed(1)}" stroke="#1D4ED8" stroke-width="2.2" />
        <line x1="${sx(dl1).toFixed(1)}" y1="${pad.t}" x2="${sx(dl1).toFixed(1)}" y2="${H - pad.b}" stroke="#CBD5E1" stroke-width="1" stroke-dasharray="2 2" />
        <line x1="${sx(dl2).toFixed(1)}" y1="${pad.t}" x2="${sx(dl2).toFixed(1)}" y2="${H - pad.b}" stroke="#CBD5E1" stroke-width="1" stroke-dasharray="2 2" />
        <rect x="${pad.l + 6}" y="${pad.t + 4}" width="182" height="44" rx="4" fill="#FFFFFF" fill-opacity="0.93" stroke="#E2E8F0" />
        <text x="${pad.l + 12}" y="${pad.t + 17}" font-family="JetBrains Mono, monospace" font-size="8.2" font-weight="700" fill="#1D4ED8">Deming: y = ${reg.deming_slope.toFixed(3)}x ${reg.deming_intercept >= 0 ? "+" : ""}${reg.deming_intercept.toFixed(2)}</text>
        <text x="${pad.l + 12}" y="${pad.t + 30}" font-family="JetBrains Mono, monospace" font-size="8.2" font-weight="700" fill="#DC2626">OLS:    y = ${reg.ols_slope.toFixed(3)}x ${reg.ols_intercept >= 0 ? "+" : ""}${reg.ols_intercept.toFixed(2)}</text>
        <text x="${pad.l + 12}" y="${pad.t + 42}" font-family="JetBrains Mono, monospace" font-size="7.8" fill="#475569">DL ${dl1}&rarr;${demAt1} | DL ${dl2}&rarr;${demAt2}</text>
        <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#94A3B8" stroke-width="1" />
        <text x="${pad.l + pw / 2}" y="${H - 4}" text-anchor="middle" font-size="9" font-weight="600" fill="#475569">Central Lab Serum iISE (${isNa ? "Na⁺" : "K⁺"}, mmol/L)</text>
        <text x="12" y="${pad.t + ph / 2}" text-anchor="middle" font-size="9" font-weight="600" fill="#475569" transform="rotate(-90 12 ${pad.t + ph / 2})">Blood Gas dISE (mmol/L)</text>
      </svg>
    `;

    legend.innerHTML = `
      <span class="legend-item"><span class="legend-line" style="background:#1D4ED8;"></span>Deming (Homoscedastic Tier 3 &lambda;)</span>
      <span class="legend-item"><span class="legend-line" style="background:#DC2626;"></span>OLS (Attenuated — Banned)</span>
      <span class="legend-item"><span class="legend-line" style="background:#94A3B8;"></span>Identity (y = x)</span>
    `;
  }

  function renderGraph6D(scatter) {
    const slot = document.getElementById("svg-6d");
    const legend = document.getElementById("legend-6d");
    if (!slot) return;

    const isNa = currentAnalyte === "na";
    const pts = scatter.tier1;
    const gridPct = isNa ? scatter.na_grid_pct : scatter.k_grid_pct;
    const t2 = scatter.tier2;

    const W = 460, H = 250;
    const lp = { l: 38, r: 244, t: 22, b: 34 };
    const rp = { l: 266, r: 12, t: 22, b: 34 };
    const lpw = W - lp.l - lp.r;
    const rpw = W - rp.l - rp.r;
    const ph = H - lp.t - lp.b;

    const lo = isNa ? 112 : 2.0;
    const hi = isNa ? 168 : 7.4;
    const tea = isNa ? 4.0 : 0.5;
    const bBand = isNa ? 6.0 : 0.8;

    const lsx = (v) => lp.l + ((clip(v, lo, hi) - lo) / (hi - lo)) * lpw;
    const lsy = (v) => lp.t + ph - ((clip(v, lo, hi) - lo) / (hi - lo)) * ph;

    const polyPoints = (band) => {
      const p1 = `${lsx(lo).toFixed(1)},${lsy(clip(lo + band, lo, hi)).toFixed(1)}`;
      const p2 = `${lsx(clip(hi - band, lo, hi)).toFixed(1)},${lsy(hi).toFixed(1)}`;
      const p3 = `${lsx(hi).toFixed(1)},${lsy(hi).toFixed(1)}`;
      const p4 = `${lsx(hi).toFixed(1)},${lsy(clip(hi - band, lo, hi)).toFixed(1)}`;
      const p5 = `${lsx(clip(lo + band, lo, hi)).toFixed(1)},${lsy(lo).toFixed(1)}`;
      const p6 = `${lsx(lo).toFixed(1)},${lsy(lo).toFixed(1)}`;
      return `${p1} ${p2} ${p3} ${p4} ${p5} ${p6}`;
    };

    const egDots = pts
      .map((p) => {
        const z = isNa ? p.na_zone : p.k_zone;
        const fill = z === "A" ? "#059669" : z === "B" ? "#D97706" : "#DC2626";
        return `<circle cx="${lsx(isNa ? p.na_ser : p.k_ser).toFixed(1)}" cy="${lsy(isNa ? p.na_bga : p.k_bga).toFixed(1)}" r="${z === "CD" ? "2.4" : "1.8"}" fill="${fill}" fill-opacity="${z === "CD" ? "0.95" : "0.75"}" />`;
      })
      .join("");

    // ICU Action-Threshold trigger lines on Left Panel
    const trig1 = isNa ? 120 : 3.0;
    const trig2 = isNa ? 155 : 6.0;

    // Right Panel: Tier 2 4-Quadrant Trending with Critchley (2010) diamond exclusion (0.5*(|x|+|y|) <= 1.0 -> |x|+|y| <= 2.0)
    const rLo = -12, rHi = 12;
    const rsx = (v) => rp.l + ((clip(v, rLo, rHi) - rLo) / (rHi - rLo)) * rpw;
    const rsy = (v) => rp.t + ph - ((clip(v, rLo, rHi) - rLo) / (rHi - rLo)) * ph;

    const critchleyDiamond = `${rsx(0).toFixed(1)},${rsy(2).toFixed(1)} ${rsx(2).toFixed(1)},${rsy(0).toFixed(1)} ${rsx(0).toFixed(1)},${rsy(-2).toFixed(1)} ${rsx(-2).toFixed(1)},${rsy(0).toFixed(1)}`;

    const t2Dots = t2
      .map((p) => {
        const fill = p.excluded ? "#64748B" : p.concordant ? "#059669" : "#DC2626";
        return `<circle cx="${rsx(p.delta_ser).toFixed(1)}" cy="${rsy(p.delta_bga).toFixed(1)}" r="2.4" fill="${fill}" fill-opacity="0.85" />`;
      })
      .join("");

    slot.innerHTML = `
      <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="ICU Action-Threshold Matrix and Critchley 4-Quadrant Trending">
        <rect x="0" y="0" width="${W}" height="${H}" fill="#FFFFFF" />

        <text x="${lp.l + lpw / 2}" y="13" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0F172A">${isNa ? "Na⁺" : "K⁺"} Action-Threshold Matrix</text>
        <rect x="${lp.l}" y="${lp.t}" width="${lpw}" height="${ph}" fill="#FEE2E2" />
        <polygon points="${polyPoints(bBand)}" fill="#FEF3C7" />
        <polygon points="${polyPoints(tea)}" fill="#D1FAE5" />
        <line x1="${lsx(trig1).toFixed(1)}" y1="${lp.t}" x2="${lsx(trig1).toFixed(1)}" y2="${lp.t + ph}" stroke="#94A3B8" stroke-width="0.8" stroke-dasharray="2 2" />
        <line x1="${lsx(trig2).toFixed(1)}" y1="${lp.t}" x2="${lsx(trig2).toFixed(1)}" y2="${lp.t + ph}" stroke="#94A3B8" stroke-width="0.8" stroke-dasharray="2 2" />
        <line x1="${lsx(lo).toFixed(1)}" y1="${lsy(lo).toFixed(1)}" x2="${lsx(hi).toFixed(1)}" y2="${lsy(hi).toFixed(1)}" stroke="#059669" stroke-width="1" stroke-dasharray="3 2" />
        ${egDots}
        <rect x="${lp.l}" y="${lp.t}" width="${lpw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${lp.l + lpw / 2}" y="${H - 6}" text-anchor="middle" font-size="8.2" font-weight="600" fill="#475569">Serum iISE (${isNa ? "Na⁺" : "K⁺"})</text>
        <text x="11" y="${lp.t + ph / 2}" text-anchor="middle" font-size="8.2" font-weight="600" fill="#475569" transform="rotate(-90 11 ${lp.t + ph / 2})">BGA dISE</text>

        <text x="${rp.l + rpw / 2}" y="13" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0F172A">Tier 2 Critchley 4Q (${scatter.tier2_concordance_pct.toFixed(1)}%)</text>
        <rect x="${rsx(0).toFixed(1)}" y="${rp.t}" width="${(rpw / 2).toFixed(1)}" height="${(ph / 2).toFixed(1)}" fill="#ECFDF5" />
        <rect x="${rp.l}" y="${rsy(0).toFixed(1)}" width="${(rpw / 2).toFixed(1)}" height="${(ph / 2).toFixed(1)}" fill="#ECFDF5" />
        <rect x="${rp.l}" y="${rp.t}" width="${(rpw / 2).toFixed(1)}" height="${(ph / 2).toFixed(1)}" fill="#FEF2F2" />
        <rect x="${rsx(0).toFixed(1)}" y="${rsy(0).toFixed(1)}" width="${(rpw / 2).toFixed(1)}" height="${(ph / 2).toFixed(1)}" fill="#FEF2F2" />
        <line x1="${rp.l}" y1="${rsy(0).toFixed(1)}" x2="${rp.l + rpw}" y2="${rsy(0).toFixed(1)}" stroke="#94A3B8" stroke-width="1" />
        <line x1="${rsx(0).toFixed(1)}" y1="${rp.t}" x2="${rsx(0).toFixed(1)}" y2="${rp.t + ph}" stroke="#94A3B8" stroke-width="1" />
        <polygon points="${critchleyDiamond}" fill="#CBD5E1" fill-opacity="0.72" stroke="#64748B" stroke-width="1" />
        ${t2Dots}
        <rect x="${rp.l}" y="${rp.t}" width="${rpw}" height="${ph}" fill="none" stroke="#334155" stroke-width="1" />
        <text x="${rp.l + rpw / 2}" y="${H - 6}" text-anchor="middle" font-size="8.2" font-weight="600" fill="#475569">&Delta;Na⁺ Serum (mmol/L)</text>
        <text x="${rp.l - 12}" y="${rp.t + ph / 2}" text-anchor="middle" font-size="8.2" font-weight="600" fill="#475569" transform="rotate(-90 ${rp.l - 12} ${rp.t + ph / 2})">&Delta;Na⁺ BGA</text>
      </svg>
    `;

    legend.innerHTML = `
      <span class="legend-item"><span class="legend-swatch" style="background:#059669;"></span>Zone A: <strong>${gridPct.A}%</strong></span>
      <span class="legend-item"><span class="legend-swatch" style="background:#D97706;"></span>Zone B: <strong>${gridPct.B}%</strong></span>
      <span class="legend-item"><span class="legend-swatch" style="background:#DC2626;"></span>Action Flip C–D: <strong>${gridPct.CD}%</strong></span>
      <span class="legend-item"><span class="legend-swatch" style="background:#64748B;"></span>Critchley Excl. | 4Q: <strong>${scatter.tier2_concordance_pct.toFixed(1)}%</strong></span>
    `;
  }

  // --------------------------------------------------------------------------
  // 6. MASTER RENDER PIPELINE
  // --------------------------------------------------------------------------
  function renderAll() {
    if (!groundTruthSummary || !groundTruthScatter) return;

    let summaryData, scatterData;
    const headerBadge = document.getElementById("sim-header-badge");
    const statusText = document.getElementById("sim-status-text");

    if (currentMode === "locked") {
      summaryData = groundTruthSummary;
      scatterData = groundTruthScatter;
      if (headerBadge) headerBadge.textContent = "Locked Ground Truth: 10,000 Iterations (seed=42, Lu 2016 MOVER)";
      if (statusText) statusText.textContent = "Displaying verified Python MC output (seed=42, Lu 2016 MOVER)";
    } else {
      const live = runSandboxSimulation(sandboxParams);
      summaryData = live.summary;
      scatterData = live.scatter;
      if (headerBadge) {
        headerBadge.textContent = `Live Sandbox: n=${sandboxParams.n}, Hypo=${sandboxParams.hypoPct}%, Noise=${sandboxParams.noiseMult.toFixed(1)}×, PLT=${sandboxParams.pltPct}%`;
      }
      if (statusText) statusText.textContent = "Interactive Committee Q&A Sandbox (3,000-patient live cohort, Lu 2016 MOVER)";
    }

    renderTable61(summaryData.operating_matrix);
    renderTable62(summaryData.subgroups);
    renderGraph6A(scatterData);
    renderGraph6B(summaryData);
    renderGraph6C(scatterData);
    renderGraph6D(scatterData);
  }

  // --------------------------------------------------------------------------
  // 7. EVENT WIRING
  // --------------------------------------------------------------------------
  function bindEvents() {
    const roleBtns = document.querySelectorAll(".role-btn");
    const sections = document.querySelectorAll(".module-section");
    roleBtns.forEach((btn) => {
      btn.addEventListener("click", () => {
        roleBtns.forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        const role = btn.dataset.role;

        sections.forEach((sec) => {
          const roles = (sec.dataset.roles || "").split(" ");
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

        const targetId = btn.dataset.target;
        if (targetId) {
          const el = document.getElementById(targetId);
          if (el) el.scrollIntoView({ behavior: "smooth", block: "start" });
        }
      });
    });

    const printBtn = document.getElementById("btn-print-dossier");
    if (printBtn) printBtn.addEventListener("click", () => window.print());

    window.addEventListener("beforeprint", () => {
      prePrintMode = currentMode;
      if (currentMode !== "locked") {
        currentMode = "locked";
        renderAll();
      }
    });

    window.addEventListener("afterprint", () => {
      if (prePrintMode && prePrintMode !== currentMode) {
        currentMode = prePrintMode;
        renderAll();
      }
      prePrintMode = null;
    });

    const tabLocked = document.getElementById("tab-locked");
    const tabSandbox = document.getElementById("tab-sandbox");
    const sandboxPanel = document.getElementById("sandbox-panel");

    if (tabLocked && tabSandbox && sandboxPanel) {
      tabLocked.addEventListener("click", () => {
        currentMode = "locked";
        tabLocked.classList.add("active");
        tabLocked.setAttribute("aria-selected", "true");
        tabSandbox.classList.remove("active");
        tabSandbox.setAttribute("aria-selected", "false");
        sandboxPanel.classList.remove("open");
        renderAll();
      });

      tabSandbox.addEventListener("click", () => {
        currentMode = "sandbox";
        tabSandbox.classList.add("active");
        tabSandbox.setAttribute("aria-selected", "true");
        tabLocked.classList.remove("active");
        tabLocked.setAttribute("aria-selected", "false");
        sandboxPanel.classList.add("open");
        renderAll();
      });
    }

    const sN = document.getElementById("slider-n");
    const sHypo = document.getElementById("slider-hypo");
    const sNoise = document.getElementById("slider-noise");
    const sPlt = document.getElementById("slider-plt");
    const oN = document.getElementById("out-n");
    const oHypo = document.getElementById("out-hypo");
    const oNoise = document.getElementById("out-noise");
    const oPlt = document.getElementById("out-plt");

    function onSliderChange() {
      sandboxParams.n = Number(sN.value);
      sandboxParams.hypoPct = Number(sHypo.value);
      sandboxParams.noiseMult = Number(sNoise.value);
      sandboxParams.pltPct = Number(sPlt.value);

      oN.textContent = String(sandboxParams.n);
      oHypo.textContent = `${sandboxParams.hypoPct}%`;
      oNoise.textContent = `${sandboxParams.noiseMult.toFixed(1)}×`;
      oPlt.textContent = `${sandboxParams.pltPct}%`;
      if (currentMode === "sandbox") renderAll();
    }

    [sN, sHypo, sNoise, sPlt].forEach((el) => {
      if (el) el.addEventListener("input", onSliderChange);
    });

    const resetBtn = document.getElementById("btn-reset-sandbox");
    if (resetBtn) {
      resetBtn.addEventListener("click", () => {
        sN.value = String(DEFAULT_PARAMS.n);
        sHypo.value = String(DEFAULT_PARAMS.hypoPct);
        sNoise.value = String(DEFAULT_PARAMS.noiseMult);
        sPlt.value = String(DEFAULT_PARAMS.pltPct);
        onSliderChange();
      });
    }

    const analyteBtns = document.querySelectorAll(".analyte-btn");
    analyteBtns.forEach((btn) => {
      btn.addEventListener("click", () => {
        analyteBtns.forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        currentAnalyte = btn.dataset.analyte || "na";
        renderAll();
      });
    });
  }

  // --------------------------------------------------------------------------
  // 8. INITIALIZATION
  // --------------------------------------------------------------------------
  async function init() {
    try {
      const [sumRes, scatRes] = await Promise.all([
        fetch("data/sim_summary.json"),
        fetch("data/sim_scatter.json"),
      ]);
      if (sumRes.ok && scatRes.ok) {
        groundTruthSummary = await sumRes.json();
        groundTruthScatter = await scatRes.json();
      }
    } catch (_err) {
      // Fallback for file:// opening
    }

    if (!groundTruthSummary && window.__GROUND_TRUTH_SUMMARY__) {
      groundTruthSummary = window.__GROUND_TRUTH_SUMMARY__;
    }
    if (!groundTruthScatter && window.__GROUND_TRUTH_SCATTER__) {
      groundTruthScatter = window.__GROUND_TRUTH_SCATTER__;
    }

    bindEvents();
    renderAll();
  }

  document.addEventListener("DOMContentLoaded", init);
})();
