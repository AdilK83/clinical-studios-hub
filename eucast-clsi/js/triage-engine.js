/* ============================================================================
   EUCAST vs. CLSI AST Discordance & Pitfall Resolution Studio
   Deterministic 8-Step Bedside Triage Engine, ±1 log2 Dilution Evaluator,
   Global Weighted Search Indexer & Zero-Dead-End Graph Integrity Auditor
   ============================================================================ */
(function () {
  "use strict";
  window.ASTStudio = window.ASTStudio || {};

  function getClinical() { return window.ASTStudio.CLINICAL; }
  function getFlow() { return window.ASTStudio.FLOW; }

  const CAT_LABELS = {
    S: "S (Susceptible)",
    I_INC_EXP: "I (High Exp.)",
    SDD: "SDD (Max Dose)",
    I_CLSI: "I (Intermediate)",
    R: "R (Resistant)",
    NS: "NS (No R BP)",
    ATU: "R / ATU (Uncertain)",
    IE: "IE (No BP)",
    INTRINSIC_R: "Intrinsic R",
    NA: "MIC N/A"
  };

  const EPS = 1e-9;

  // Microbiological two-fold equivalence helper: standard 0.06 == 1/16 (0.0625), 0.12 == 1/8 (0.125)
  function satisfiesCutoff(parsed, cutoff) {
    if (!parsed || !parsed.isNumeric || typeof cutoff !== "number" || !Number.isFinite(cutoff)) return false;
    const v = parsed.value;
    if (v <= cutoff + EPS) return true;
    if (Math.abs(cutoff - 0.06) < 1e-6 && Math.abs(v - 0.0625) < 1e-6) return true;
    if (Math.abs(cutoff - 0.12) < 1e-6 && Math.abs(v - 0.125) < 1e-6) return true;
    if (parsed.comparator === "<" && typeof parsed.nominalValue === "number" && parsed.nominalValue <= cutoff + EPS) return true;
    return false;
  }

  // Baseline Gram-polarity intrinsic resistance (supplemented by species-specific INTRINSIC_R)
  const GRAM_INTRINSIC = {
    GN: {
      VAN: "Gram-negative outer membrane excludes glycopeptides",
      DAP: "Gram-negative outer membrane excludes lipopeptides",
      LZD: "Gram-negative outer membrane / RND efflux excludes oxazolidinones",
      OXA: "Narrow-spectrum anti-staphylococcal penicillin — inactive vs. Gram-negatives",
      CPT: "Anti-MRSA cephalosporin — lacks antipseudomonal/CRE activity",
      BDQ: "Mycobacterial ATP-synthase specific",
      CFZ_MYCO: "Antimycobacterial agent — inactive vs. Gram-negatives",
      ALIS: "Inhaled liposomal amikacin validated for MAC lung disease"
    },
    GP: {
      ATM: "Monobactam — zero Gram-positive PBP affinity",
      CST: "Polymyxin — targets Gram-negative LPS; zero Gram-positive activity",
      FDC: "Siderophore cephalosporin — Gram-negative spectrum only",
      SULDUR: "Acinetobacter-specific BL/BLI — zero Gram-positive activity",
      ATMAVI: "Aztreonam-avibactam — Gram-negative spectrum only",
      BDQ: "Mycobacterial ATP-synthase specific",
      CFZ_MYCO: "Antimycobacterial agent"
    }
  };

  // ============================================================================
  // SAFE MIC PARSER (Numeric + Inequality Prefixes <=, >=, <, >, ≤, ≥, LE_, GE_)
  // ============================================================================
  function parseMicValue(rawMic, ladder) {
    const C = getClinical();
    const list = ladder || C.MIC_LADDER;
    if (rawMic === null || rawMic === undefined || rawMic === "" || rawMic === "NA_DISK") {
      return { id: "NA_DISK", value: null, comparator: null, isNumeric: false, isCensoredLow: false, isCensoredHigh: false, label: "Not available / Disk only" };
    }
    // 1. Exact ladder object or ID match
    if (typeof rawMic === "object" && rawMic !== null && "id" in rawMic) {
      return parseMicValue(rawMic.id, list);
    }
    const ladderHit = list.find(m => m.id === String(rawMic));
    if (ladderHit) {
      const comp = ladderHit.id.startsWith("LE_") ? "<=" : ladderHit.id.startsWith("GE_") ? ">=" : "=";
      return {
        id: ladderHit.id,
        value: typeof ladderHit.value === "number" && Number.isFinite(ladderHit.value) ? ladderHit.value : null,
        comparator: ladderHit.value === null ? null : comp,
        isNumeric: typeof ladderHit.value === "number" && Number.isFinite(ladderHit.value),
        isCensoredLow: comp === "<=",
        isCensoredHigh: comp === ">=",
        label: ladderHit.label
      };
    }
    // 2. Arbitrary numeric input or string with inequality prefix (e.g. "<=2", ">=4", "<0.125 mg/L")
    if (typeof rawMic === "number") {
      if (!Number.isFinite(rawMic) || rawMic <= 0) {
        return { id: "NA_DISK", value: null, comparator: null, isNumeric: false, isCensoredLow: false, isCensoredHigh: false, label: "Not available / Invalid MIC" };
      }
      return { id: String(rawMic), value: rawMic, comparator: "=", isNumeric: true, isCensoredLow: false, isCensoredHigh: false, label: `${rawMic} mg/L` };
    }
    const str = String(rawMic).trim().replace(/^LE_/i, "<=").replace(/^GE_/i, ">=");
    const match = str.match(/^(<=|>=|<|>|≤|≥)?\s*([0-9]+(?:\.[0-9]+)?)(?:\s*(?:mg\/l|µg\/ml|ug\/ml))?$/i);
    if (!match) {
      return { id: "NA_DISK", value: null, comparator: null, isNumeric: false, isCensoredLow: false, isCensoredHigh: false, label: "Not available / Disk only" };
    }
    const rawComp = match[1] || "=";
    const comparator = rawComp === "≤" ? "<=" : rawComp === "≥" ? ">=" : rawComp;
    const num = Number(match[2]);
    if (!Number.isFinite(num) || num <= 0) {
      return { id: "NA_DISK", value: null, comparator: null, isNumeric: false, isCensoredLow: false, isCensoredHigh: false, label: "Not available / Invalid MIC" };
    }
    // Strict "< X" or "> X" adjustments: keep nominal numeric value while flagging comparator
    const effectiveVal = comparator === "<" ? num / 2 : comparator === ">" ? num * 2 : num;
    const sym = comparator === "<=" ? "≤" : comparator === ">=" ? "≥" : comparator === "=" ? "" : comparator;
    return {
      id: str,
      value: effectiveVal,
      nominalValue: num,
      comparator,
      isNumeric: true,
      isCensoredLow: comparator === "<=" || comparator === "<",
      isCensoredHigh: comparator === ">=" || comparator === ">",
      label: `${sym}${num} mg/L`
    };
  }

  function formatMicNum(v) {
    if (!Number.isFinite(v)) return "N/A";
    if (v >= 1) return `${Number(v.toFixed(2))} mg/L`;
    return `${Number(v.toFixed(4))} mg/L`;
  }

  function evalSingleAuthority(rule, micObj, org, site, authority) {
    if (!rule) {
      return { category: "IE", label: CAT_LABELS.IE, ruleText: "No clinical breakpoint published", note: "Verify local validation or switch to validated agent." };
    }
    if (rule.ie) {
      return { category: "IE", label: CAT_LABELS.IE, ruleText: rule.text, note: rule.note };
    }
    if (rule.ecoliOnly && !org.isEcoli) {
      return { category: "IE", label: "IE (Non-E. coli)", ruleText: rule.text, note: "Breakpoint restricted to E. coli — do not extrapolate to Klebsiella/Enterobacter!" };
    }
    if (rule.uutiOnly && site !== "UUTI") {
      return { category: "IE", label: "Invalid Site", ruleText: rule.text, note: "Breakpoint applies strictly to uncomplicated cystitis (uUTI) — invalid for systemic/pyelonephritis." };
    }
    if (rule.urineOnly && !["UUTI", "CUTI_PYELO"].includes(site)) {
      return { category: "IE", label: "Urine Only (CLSI)", ruleText: rule.text, note: "CLSI M100 Ed36 (2026) restricts P. aeruginosa amikacin strictly to urinary isolates — no systemic breakpoint!" };
    }
    const parsed = (micObj && typeof micObj.isNumeric === "boolean") ? micObj : parseMicValue(micObj);
    if (!parsed || !parsed.isNumeric || typeof parsed.value !== "number" || !Number.isFinite(parsed.value)) {
      return { category: "NA", label: "Disk / No MIC", ruleText: rule.text, note: rule.note };
    }

    const v = parsed.value;

    // EUCAST CNS meningitis stricter cutoff (e.g., MEM CNS R >2, CRO CNS R >1)
    if (authority === "eucast" && site === "CNS_MENINGITIS" && rule.cnsRMin && v >= rule.cnsRMin) {
      return { category: "R", label: "R (CNS BP)", ruleText: rule.text, note: "EUCAST enforces stricter meningitis breakpoint (no 'I' category in CNS!)." };
    }

    // EUCAST ATU exact match (e.g., Enterobacterales TZP MIC 16)
    if (authority === "eucast" && Array.isArray(rule.atuVals) && rule.atuVals.includes(v)) {
      return { category: "ATU", label: CAT_LABELS.ATU, ruleText: rule.text, note: rule.note };
    }

    if (rule.noS) {
      if (rule.sddMax !== undefined && v <= rule.sddMax) {
        return { category: "SDD", label: CAT_LABELS.SDD, ruleText: rule.text, note: rule.note };
      }
      if (rule.iMax !== undefined && v <= rule.iMax) {
        return { category: "I_CLSI", label: "I (No 'S' Cat.)", ruleText: rule.text, note: rule.note };
      }
      return { category: "R", label: CAT_LABELS.R, ruleText: rule.text, note: rule.note };
    }

    if (rule.sMax !== undefined && satisfiesCutoff(parsed, rule.sMax)) {
      return { category: "S", label: CAT_LABELS.S, ruleText: rule.text, note: rule.note };
    }
    if (rule.susceptibleOnly) {
      return {
        category: "NS",
        label: CAT_LABELS.NS,
        ruleText: rule.text,
        note: `Above susceptible-only breakpoint (≤${rule.sMax}); no Intermediate or Resistant category is defined — treat as non-susceptible / outside S cutoff and verify by reference BMD.`
      };
    }
    if (rule.iIncMax !== undefined && satisfiesCutoff(parsed, rule.iIncMax)) {
      return { category: "I_INC_EXP", label: CAT_LABELS.I_INC_EXP, ruleText: rule.text, note: rule.note };
    }
    if (rule.sddMax !== undefined && satisfiesCutoff(parsed, rule.sddMax)) {
      return { category: "SDD", label: CAT_LABELS.SDD, ruleText: rule.text, note: rule.note };
    }
    if (rule.iMax !== undefined && satisfiesCutoff(parsed, rule.iMax)) {
      return { category: "I_CLSI", label: CAT_LABELS.I_CLSI, ruleText: rule.text, note: rule.note };
    }
    return { category: "R", label: CAT_LABELS.R, ruleText: rule.text, note: rule.note };
  }

  function classifyDiscordance(eu, cl, hasCriticalTrap) {
    if (eu.category === "INTRINSIC_R" || cl.category === "INTRINSIC_R") {
      return { code: "INTRINSIC_R", label: "INTRINSIC RESISTANCE", tone: "critical" };
    }
    if (eu.category === "NA" || cl.category === "NA") {
      return { code: "DISK_ONLY", label: "MIC N/A (DISK / ZONE ONLY)", tone: "discordant" };
    }
    if (eu.category === "IE" && cl.category === "IE") {
      return { code: "BOTH_IE", label: "NO BREAKPOINTS (BOTH IE)", tone: "discordant" };
    }
    if (eu.category === "IE" || cl.category === "IE") {
      return { code: "ONE_SIDED_IE", label: "ONE-SIDED IE / NO BP", tone: "discordant" };
    }
    const euR = eu.category === "R" || eu.category === "ATU" || eu.category === "NS";
    const clR = cl.category === "R" || cl.category === "NS";
    if ((euR && cl.category === "S") || (clR && eu.category === "S")) {
      return { code: "CRITICAL_S_VS_R", label: "⚡ CRITICAL: S vs. R/NS CLASH", tone: "critical" };
    }
    if ((euR && !clR) || (clR && !euR)) {
      return { code: "MAJOR_I_VS_R", label: "⚡ MAJOR: I/SDD/ATU vs. R/NS", tone: "critical" };
    }
    if (eu.category !== cl.category) {
      return { code: "SEMANTIC_DIFF", label: "⚡ EUCAST ≠ CLSI EXPOSURE", tone: "discordant" };
    }
    if (hasCriticalTrap) {
      return { code: "HIDDEN_TRAP", label: "CONCORDANT · HIDDEN TRAP", tone: "critical" };
    }
    return { code: "CONCORDANT", label: "CONCORDANT", tone: "concordant" };
  }

  function trackToNodeId(trackId) {
    const map = { T1: "N11", T2: "N12", T3: "N13", T4: "N14", T5: "N15", T6: "N16", T7: "N17" };
    return map[trackId] || "N12";
  }

  function evaluateTriage(inputs) {
    const C = getClinical();
    const rawOrg = C.ORGANISMS.find(o => o.id === inputs.organism);
    const rawDrug = C.DRUGS.find(d => d.id === inputs.drug);
    const org = rawOrg || C.ORGANISMS[0];
    const drug = rawDrug || C.DRUGS[0];
    const micObj = parseMicValue(inputs.mic, C.MIC_LADDER);
    const method = C.METHODS.find(m => m.id === inputs.method) || C.METHODS[0];
    const markerObj = C.MARKERS.find(m => m.id === inputs.marker) || C.MARKERS[0];
    const siteObj = C.SITES.find(s => s.id === inputs.site) || C.SITES[0];
    const hostObj = C.HOSTS.find(h => h.id === inputs.host) || C.HOSTS[0];

    const alerts = [];
    const pathSet = new Set();
    const addPath = id => { if (id) pathSet.add(id); };
    const pushAlert = (tier, title, summary, nodeId) => {
      alerts.push({ tier, title, summary, nodeId });
    };

    if (!rawOrg || !rawDrug) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Unrecognized Organism/Antimicrobial Input Substituted",
        `Unknown ID (${inputs.organism}/${inputs.drug}) was reset to ${org.label} + ${drug.label}. Verify selections.`,
        "N10"
      );
      addPath("N10");
    }

    // STEP 1: Organism–Marker Biological Coherence Check
    let effectiveMarker = markerObj.id;
    let markerMismatch = false;
    if (markerObj.id !== "NONE" && !markerObj.validGrams.includes(org.gram)) {
      markerMismatch = true;
      pushAlert(
        "HIGH_RISK_TRAP",
        "Organism–Marker Mismatch Ignored",
        `${markerObj.label} is not biologically applicable to ${org.label}; excluded from override logic.`,
        "N10"
      );
      addPath("N10");
      effectiveMarker = "NONE";
    }

    // STEP 2: Intrinsic Resistance (Species-specific + Gram-polarity baseline) & Site Viability
    const speciesIntrinsic = C.INTRINSIC_R[org.id] && C.INTRINSIC_R[org.id][drug.id];
    const gramIntrinsic = !(org.bpGroup === "ent" && drug.id === "CPT") && GRAM_INTRINSIC[org.gram] && GRAM_INTRINSIC[org.gram][drug.id];
    const intrinsicReason = speciesIntrinsic || gramIntrinsic || null;
    const isIntrinsic = Boolean(intrinsicReason);

    if (isIntrinsic) {
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        `Intrinsic Resistance: ${org.label} vs. ${drug.id}`,
        `${intrinsicReason}. NEVER report or treat as Susceptible even if a spurious low MIC is entered!`,
        "N10"
      );
    }

    // Site contraindications
    let siteHardStop = false;
    if (drug.id === "DAP" && siteObj.id === "PNEUMONIA_VAP") {
      siteHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "Pulmonary Surfactant Inactivation (Daptomycin)",
        "Daptomycin is irreversibly sequestered by pulmonary surfactant — ABSOLUTELY CONTRAINDICATED in pneumonia/VAP regardless of MIC!",
        "N23"
      );
    }
    if ((drug.id === "FOF_PO" || drug.id === "NIT") && siteObj.id !== "UUTI") {
      siteHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "Uncomplicated Cystitis ONLY — Fails in Systemic / Pyelonephritis",
        `${drug.label} achieves therapeutic levels ONLY in lower bladder urine; strictly contraindicated for ${siteObj.label}.`,
        "N23"
      );
    }
    if ((drug.id === "FOF_PO" || drug.id === "FOF_IV") && org.bpGroup === "ent" && !org.isEcoli) {
      siteHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        `Non-E. coli Fosfomycin Excluded (${org.label} — Chromosomal fosA)`,
        "EUCAST v16 (removed since v14/v15) excludes non-E. coli IV fosfomycin (chromosomal fosA in Klebsiella/Enterobacter), and CLSI Ed36 restricts oral fosfomycin strictly to E. coli uUTI.",
        "N12"
      );
    }
    if (drug.id === "FOF_IV" && org.isEcoli && !["UUTI", "CUTI_PYELO", "BLOOD_IE"].includes(siteObj.id)) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "EUCAST v16 Restricts IV Fosfomycin to E. coli Urinary-Origin Infections",
        `EUCAST S ≤8 mg/L applies to E. coli infections originating from the urinary tract; non-urinary ${siteObj.label} lacks EUCAST v16 / CLSI Ed36 IV breakpoints.`,
        "N12"
      );
    }
    if ((drug.id === "TGC" || drug.id === "ERV") && (siteObj.id === "BLOOD_IE" || siteObj.id === "CNS_MENINGITIS" || siteObj.id === "UUTI" || siteObj.id === "CUTI_PYELO")) {
      siteHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "High Vd / Subtherapeutic Serum, CSF & Urine Exposure",
        `${drug.label} yields low serum (~0.6–0.9 mg/L) and urinary levels (FDA Boxed Mortality Warning) — NEVER use as monotherapy for ${siteObj.label}.`,
        "N16"
      );
    }
    if (drug.id === "AMK" && (siteObj.id === "PNEUMONIA_VAP" || siteObj.id === "CNS_MENINGITIS")) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Poor ELF / CSF Penetration — Never Aminoglycoside Monotherapy",
        "Systemic amikacin achieves only ~12–30% ELF penetration and negligible CSF levels (and CLSI restricts P. aeruginosa AMK to urine only!). Pair with an active systemic backbone.",
        "N23"
      );
    }
    if (drug.id === "ETP" && (siteObj.id === "CNS_MENINGITIS" || hostObj.id === "SEPTIC_SHOCK")) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Ertapenem Poor CNS Penetration / Hypoalbuminemia Clearance",
        "Avoid ertapenem in CNS meningitis and critically ill hypoalbuminemic septic shock (~95% protein bound) — switch to meropenem.",
        "N24"
      );
    }

    // STEP 3: AST Method & Media Validity Audit
    let methodInvalid = false;
    if (drug.id === "CST" && method.id !== "BMD") {
      methodInvalid = true;
      pushAlert(
        "METHOD_INVALID",
        "Invalid Colistin Method — ISO-BMD Mandatory (CLSI Ed36 & EUCAST v16)!",
        `${method.label} is unreliable/prohibited (disk diffusion, agar dilution, gradient strips [Etest/MTS], and automated panels produce unacceptable VMEs from polycationic binding). Reject result; order ISO 20776-1 BMD in untreated polystyrene without Tween-80 (QC: mcr-1 E. coli NCTC 13846).`,
        "N05"
      );
    }
    if ((drug.id === "FOF_IV" || drug.id === "FOF_PO") && method.id !== "AGAR_DIL" && !(drug.id === "FOF_PO" && org.isEcoli && method.id === "DISK")) {
      methodInvalid = true;
      pushAlert(
        "METHOD_INVALID",
        "Invalid Fosfomycin Method — Agar Dilution + 25 mg/L G6P Required",
        `CLSI explicitly prohibits BMD for fosfomycin; ${method.label} produces high categorical errors. Verify via Agar Dilution + 25 mg/L glucose-6-phosphate.`,
        "N06"
      );
    }
    if (drug.id === "FDC" && ["GRADIENT", "VITEK2", "PHOENIX", "MICROSCAN"].includes(method.id)) {
      if (!(method.id === "GRADIENT" && org.id === "p_aeruginosa")) {
        methodInvalid = true;
        pushAlert(
          "METHOD_INVALID",
          "Invalid Cefiderocol Platform — ID-CAMHB BMD Mandatory",
          `${method.label} is NOT validated for cefiderocol against ${org.label} (high VME in CRAB/NDM). Confirm via Iron-Depleted CAMHB BMD (Fe³⁺ ≤0.03 mg/L).`,
          "N06"
        );
      }
    }
    if ((drug.id === "VAN" && org.bpGroup === "sa" && method.id === "DISK") || (drug.id === "DAP" && method.id === "DISK")) {
      methodInvalid = true;
      pushAlert(
        "METHOD_INVALID",
        `Disk Diffusion Invalid for ${drug.label}`,
        "Disk diffusion cannot detect VISA/hVISA or reliably measure lipopeptide activity (requires BMD; 50 mg/L Ca²⁺ for DAP).",
        "N05"
      );
    }
    if (!methodInvalid && method.id === "DISK" && micObj.value !== null) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Disk Diffusion Yields Zone Diameter (mm), Not Quantitative MIC",
        "You selected Disk Diffusion alongside a numeric MIC — verify whether a quantitative BMD/strip MIC was actually run or switch MIC to 'Not available / Disk only'.",
        "N05"
      );
    }
    if (!methodInvalid && micObj.id === "NA_DISK" && ["BLOOD_IE", "CNS_MENINGITIS", "PNEUMONIA_VAP"].includes(siteObj.id)) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Disk-Only Quantitative MIC Gap in Invasive Disease",
        `Without an exact quantitative MIC in ${siteObj.label}, ±1 dilution R-cliff & PK/PD target attainment (fT>MIC / AUC/MIC) cannot be verified. Confirm MIC by BMD.`,
        "N05"
      );
    }
    if (drug.id === "VAN" && org.bpGroup === "sa" && method.id === "GRADIENT" && micObj.value !== null && micObj.value >= 1.5) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Vancomycin Gradient Strip Over-Call Bias (+0.5–1.5 log2 vs. BMD)",
        "Etest/MTS systematically reads 0.5–1.5 dilutions HIGHER than reference BMD (Etest 2.0 often = BMD 1.0 mg/L). Verify by BMD before abandoning vancomycin if cultures are clearing.",
        "N05"
      );
    }
    if (drug.id === "TZP" && ["VITEK2", "GRADIENT", "MICROSCAN", "PHOENIX"].includes(method.id) && micObj.value !== null && micObj.value >= 8 && micObj.value <= 16) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Automated / Gradient Bias Near TZP Breakpoint (8–16 mg/L)",
        `${method.label} shows elevated major/very major error rates right at MIC 8–16 mg/L (EUCAST ATU / CLSI SDD cliff). Confirm by reference BMD in invasive disease.`,
        "N05"
      );
    }
    if (drug.id === "SXT" && org.id === "s_maltophilia") {
      pushAlert(
        "HIGH_RISK_TRAP",
        "TMP-SMX 80% Inhibition Trailing Growth Rule",
        "S. maltophilia produces heavy trailing haze in TMP-SMX BMD/disk — read at ≥80% inhibition relative to growth control to prevent false resistance.",
        "N08"
      );
    }
    if (drug.id === "CAZ" && org.id === "s_maltophilia") {
      siteHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "Ceftazidime DELETED for S. maltophilia (CLSI M100 Ed36, since Ed34)",
        "Chromosomal L1 MBL + L2 β-lactamase cause clinical failure. Suppress legacy LIS panels and switch to CZA + ATM or active combination.",
        "N15"
      );
    }

    // STEP 4: Genotype & Inducible Resistance Overrides
    let genotypeHardStop = false;
    if (effectiveMarker === "KPC_WT" && ["MEM", "IPM", "ETP", "TZP", "FEP", "CRO", "CAZ", "ATM", "CT"].includes(drug.id)) {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "Wild-Type blaKPC Carbapenemase Override — Avoid Standard β-Lactam / Carbapenem Monotherapy",
        `Confirmed blaKPC overrides low/borderline ${drug.label} MICs. Switch to Meropenem-Vaborbactam (4 g q8h 3h EI), Ceftazidime-Avibactam (2.5 g q8h 2–3h EI), or Imipenem-Relebactam.`,
        "N18"
      );
    }
    if (effectiveMarker === "KPC_OMEGA" && ["MEM", "IPM", "ETP", "CZA", "TZP", "FEP", "CRO", "CAZ"].includes(drug.id)) {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "Paradoxical KPC-31/33 Ω-Loop Shift — Do NOT Use Meropenem Monotherapy!",
        "Ω-loop mutation causes CZA-R, drops MEM MIC ≤1 (false 'S'), and turns NG-Test CARBA 5 & mCIM FALSE-NEGATIVE! MEM monotherapy rapidly selects reversion to WT KPC → switch to Meropenem-Vaborbactam.",
        "N20"
      );
    }
    if (effectiveMarker === "OXA48" && ["MEM", "IPM", "ETP", "TZP"].includes(drug.id)) {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "OXA-48 Low-MIC Carbapenemase Override",
        "OXA-48 frequently tests MEM MIC 0.25–2 ('S'), yet carbapenem/TZP monotherapy carries high clinical failure → switch to Ceftazidime-Avibactam.",
        "N18"
      );
    }
    if (effectiveMarker === "MBL" && ["MEM", "IPM", "ETP", "CZA", "MVB", "CT", "TZP", "FEP", "CRO", "CAZ", "SULDUR"].includes(drug.id)) {
      genotypeHardStop = true;
      const mblTarget = org.id === "a_baumannii"
        ? "NDM-CRAB resists SUL-DUR AND is intrinsically resistant to aztreonam (NEVER use ATM-AVI/CZA+ATM)! Pivot to ID-CAMHB-confirmed Cefiderocol + Polymyxin B / high-dose Minocycline / high-dose AMS combo."
        : org.id === "p_aeruginosa"
        ? "MBL P. aeruginosa resists CZA/MVB/C-T/carbapenems. Pivot to ID-CAMHB-confirmed Cefiderocol (preferred) or polymyxin combination."
        : `${drug.label} is hydrolyzed by MBLs. Switch to Aztreonam-Avibactam (or simultaneous CZA + ATM) or ID-CAMHB-confirmed Cefiderocol.`;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "Metallo-β-Lactamase (NDM/VIM/IMP) Hydrolysis Override",
        mblTarget,
        "N18"
      );
    }
    if (effectiveMarker === "MBL" && org.bpGroup === "ent" && drug.id === "ATMAVI" && micObj.value !== null && micObj.value > 4) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Elevated ATM-AVI MIC (>4 mg/L) in MBL-CRE — Suspect E. coli PBP3 YRIN/YRIK Insertion!",
        "4-amino-acid PBP3 insertion + CMY-42/NDM elevates both ATM-AVI and Cefiderocol MICs without a new β-lactamase gene. Confirm by BMD & consult ID/reference lab.",
        "N19"
      );
    }
    if (effectiveMarker === "ESBL" && drug.id === "TZP" && siteObj.id !== "UUTI") {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "MERINO Trial Trap: Avoid TZP in Invasive ESBL Infection",
        "CTX-M (± OXA-1) exhibits severe inoculum effect with TZP (12.3% vs 3.7% 30-day mortality vs meropenem in MERINO even when TZP MIC ≤8–16). Switch to meropenem or ertapenem.",
        "N07"
      );
    }
    if (effectiveMarker === "ESBL" && drug.id === "FEP" && micObj.value !== null && micObj.value >= 2 && siteObj.id !== "UUTI") {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "ESBL Cefepime Inoculum Effect (MIC 2 EUCAST I / MIC 4–8 CLSI SDD)",
        "In invasive ESBL disease, cefepime MIC 2 (EUCAST I) warrants extreme caution and MIC 4–8 (CLSI SDD / EUCAST I–R) carries high inoculum failure → IDSA 2024 prefers a carbapenem.",
        "N07"
      );
    }
    if ((effectiveMarker === "MECA" || effectiveMarker === "MECC" || org.id === "sa_mrsa") && ["OXA", "CFZ", "FOX"].includes(drug.id)) {
      genotypeHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        `${effectiveMarker === "MECC" ? "mecC (PBP2c)" : "mecA (PBP2a)"} MRSA Override`,
        "β-lactams (except ceftaroline/ceftobiprole) are clinically ineffective. Note: mecC tests OXA-S and PBP2a-LFA negative — always verify with cefoxitin screen!",
        "N18"
      );
    }
    if (org.id === "sa_borsa" && ["OXA", "CFZ"].includes(drug.id)) {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "BORSA / MOD-SA Phenotypic Override (mecA/mecC-Negative, OXA-R)",
        "Negative mecA/mecC PCR does NOT authorize oxacillin/nafcillin in BORSA/MOD-SA (hyper-β-lactamase or altered PBP affinity). For severe invasive infection, use vancomycin, daptomycin (non-lung), ceftaroline, or linezolid.",
        "N19"
      );
    }
    if (effectiveMarker === "ERM41_T28" && drug.id === "CLR") {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "Inducible erm(41) T28 Macrolide Resistance (Day-3 S → Day-14 R)",
        "Functional erm(41) T28 flips Day-3 clarithromycin 'S' to Day-14 'R' (≥16). Exclude macrolide as an active core agent; build ≥3-drug regimen (IV AMK + IPM/FOX + TGC/OMD/CFZ).",
        "N17"
      );
    }
    if (effectiveMarker === "ERM41_C28" && drug.id === "CLR" && micObj.value !== null && micObj.value >= 8) {
      genotypeHardStop = true;
      pushAlert(
        "GENOTYPE_OVERRIDE",
        "Constitutive rrl 23S rRNA Mutation Despite Non-Functional erm(41) C28",
        "Even in C28 / subsp. massiliense, Day-3 clarithromycin MIC ≥8 indicates constitutive rrl (2058/2059) macrolide resistance — do NOT rely on macrolide!",
        "N17"
      );
    }
    if (effectiveMarker === "VAN_AB" && drug.id === "VAN") {
      genotypeHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "vanA / vanB VRE Glycopeptide Override",
        "Do NOT use vancomycin (beware vanB low MIC at 18h and teicoplanin monotherapy selecting constitutive mutants). Switch to high-dose DAP (+ β-lactam if E. faecium MIC 3–4) or linezolid.",
        "N18"
      );
    }

    // Organism-intrinsic inducible & mycobacterial traps
    if (org.highRiskAmpC && ["CRO", "CAZ", "TZP"].includes(drug.id) && siteObj.id !== "UUTI") {
      genotypeHardStop = true;
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "High-Risk Inducible AmpC (HECK-Yes) Derepression Trap",
        `${org.label} tests 'S' to ${drug.id} initially yet undergoes 8–40% on-therapy AmpC derepression in invasive/high-inoculum disease! Switch to Cefepime (if MIC ≤2) or Carbapenem.`,
        "N13"
      );
    }
    if (org.highRiskAmpC && drug.id === "FEP" && micObj.isNumeric && micObj.value >= 4 && micObj.value <= 8 && effectiveMarker !== "ESBL") {
      pushAlert(
        "HIGH_RISK_TRAP",
        "High-Risk AmpC + Cefepime MIC 4–8 (CLSI SDD vs. EUCAST I/R)",
        "IDSA AMR guidance permits cefepime (2 g IV q8h over 3h EI) for clinically significant AmpC Enterobacterales up to MIC 8 µg/mL when an ESBL has NOT been identified (MIC 4–8 alone is not proof of ESBL). However, EUCAST calls MIC 8 R (>4 mg/L); verify ESBL status and favor a carbapenem if ESBL is detected, under EUCAST rules, or in un-debulked septic shock.",
        "N13"
      );
    }
    if (org.id === "sa_mssa" && drug.id === "CFZ" && (hostObj.id === "HIGH_INOCULUM" || siteObj.id === "BLOOD_IE" || siteObj.id === "IAI_ABSCESS")) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "MSSA Cefazolin Inoculum Effect (CzIE) Risk",
        "blaZ Type A/C can jump cefazolin MIC ≥16 at 10⁷ CFU/mL in endocarditis or undrained abscess. Prefer nafcillin/oxacillin if persistent bacteremia or un-debulked deep infection.",
        "N07"
      );
    }
    if ((org.id === "sa_mrsa" || org.id === "sa_hvisa") && drug.id === "VAN" && micObj.value !== null && micObj.value >= 2) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Vancomycin BMD MIC ≥2 mg/L: AUC/MIC Nephrotoxicity Cliff & hVISA",
        "Achieving AUC24/MIC ≥400 at BMD MIC 2 requires AUC ≥800 (severe AKI) and signals possible hVISA. Confirm BMD (not Etest); pivot to high-dose DAP 8–10 mg/kg ± CPT (if non-pulmonary) or LZD (if lung).",
        "N14"
      );
    }
    if (org.id === "entc_faecium" && drug.id === "DAP" && micObj.value !== null && micObj.value >= 2 && micObj.value <= 4) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "E. faecium DAP MIC 2–4 (CLSI SDD vs EUCAST IE) & liaFSR Risk",
        "Standard 6 mg/kg fails SDD; MIC 3–4 often carries liaFSR mutations causing monotherapy failure even at 10–12 mg/kg. Combine DAP 10–12 mg/kg + β-lactam (AMP/ETP/CPT) or switch to linezolid.",
        "N14"
      );
    }
    if (org.id === "a_baumannii" && (drug.id === "CST" || drug.id === "FDC") && siteObj.id !== "UUTI") {
      pushAlert(
        "HIGH_RISK_TRAP",
        "CRAB Heteroresistance — Never Monotherapy (CREDIBLE-CR / ID-CAMHB)",
        "30–50% of CRAB harbor unstable FDC/colistin heteroresistant subpopulations; verify ID-CAMHB (Fe³⁺ ≤0.03 mg/L, ≤1 skipped well) for FDC and ISO-BMD for colistin. Always use combination therapy (prefer SUL-DUR + carbapenem ONLY if NDM-negative).",
        "N08"
      );
    }
    if (org.id === "a_baumannii" && drug.id === "SULDUR" && effectiveMarker !== "MBL") {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Verify NDM-Negative Before Sulbactam-Durlobactam in CRAB (ICMR India Context)",
        "Durlobactam inhibits OXA-23/24/58 & ADC but NOT MBLs (blaNDM). In India/South Asia (~15–25% CRAB co-carry NDM), screen for blaNDM first and pair SUL-DUR with a carbapenem.",
        "N15"
      );
    }
    if (org.isSalmonella && drug.id === "CIP") {
      if (micObj.isNumeric && !satisfiesCutoff(micObj, 0.06)) {
        genotypeHardStop = true;
        pushAlert(
          "CRITICAL_DO_NOT_USE",
          "Salmonella Fluoroquinolone Breakpoint Trap (S ≤0.06 — NOT Ent ≤0.25!)",
          `CIP ${micObj.label} is EUCAST R (>0.06) / CLSI I–R (0.12–0.5 = I, ≥1 = R) for Salmonella! ICMR AMRSN reports >95% FQ non-susceptibility in Indian S. Typhi (pefloxacin 5 µg disk is preferred screen). Switch to Ceftriaxone (IV) or Azithromycin (PO).`,
          "N12"
        );
      } else {
        pushAlert(
          "HIGH_RISK_TRAP",
          "Salmonella FQ Screen Caveat — Confirm With Pefloxacin 5 µg Disk",
          "Routine ciprofloxacin 5 µg disk & generic Enterobacterales ≤0.25 breakpoints miss low-level gyrA/qnr resistance in S. Typhi. Confirm via pefloxacin 5 µg disk or BMD ≤0.06.",
          "N12"
        );
      }
    }
    if (org.isSalmonella && drug.id === "AZM") {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Azithromycin Breakpoint Applies to S. Typhi ONLY (S ≤16 / R ≥32)",
        "Validated for uncomplicated S. Typhi (do NOT extrapolate to invasive non-typhoidal Salmonella); monitor MIC creep / acrB R717Q tracked by ICMR-NIRBI.",
        "N12"
      );
    }
    if ((org.bpGroup === "sa" || org.bpGroup === "efael" || org.bpGroup === "efaec") && drug.id === "LZD") {
      pushAlert(
        "PK_PD_OPTIMIZATION",
        "Linezolid Stewardship (ICMR / India DR-TB Protection & optrA/cfr Surveillance)",
        "Preserve linezolid against casual/prolonged overuse in India where it is a Group A BPaLM/MDR-TB anchor; audit optrA/cfr if MIC ≥4 and monitor trough (2–7 mg/L) + CBC if >14 days.",
        "N14"
      );
    }
    if (org.bpGroup === "ent" && drug.id === "MEM" && effectiveMarker === "NONE" && micObj.value !== null && micObj.value >= 0.25) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "EUCAST Carbapenemase Screening Cutoff Triggered (MEM >0.125 mg/L)",
        "MIC exceeds EUCAST ECOFF (0.125 mg/L) — order NG-Test CARBA 5 or mCIM/eCIM immediately to exclude cryptic OXA-48 or low-MIC KPC!",
        "N21"
      );
    }
    if (org.id === "myco_abscessus" && drug.id === "CLR" && effectiveMarker === "NONE") {
      pushAlert(
        "HIGH_RISK_TRAP",
        "Mandatory 14-Day Clarithromycin Hold & erm(41) Sequencing Required",
        "Do NOT finalize macrolide susceptibility on Day 3–5 read — functional erm(41) T28 flips to R by Day 14!",
        "N08"
      );
    }
    if (org.id === "myco_mac" && (drug.id === "AMK" || drug.id === "ALIS")) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "MAC Route-Specific Amikacin Breakpoint (IV ≤16 vs. Inhaled ALIS ≤64)",
        "Never apply IV amikacin R ≥64 to disqualify inhaled ALIS (S ≤64 / R ≥128). Also NEVER act on rifampin or ethambutol MICs in MAC!",
        "N17"
      );
    }
    if (org.id === "myco_mtb" && drug.id === "MFX" && micObj.value !== null && micObj.value >= 0.5 && micObj.value <= 1) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "MTBC Moxifloxacin WHO CC (0.25) vs. Clinical Breakpoint (1.0 mg/L)",
        "MIC 0.5–1.0 exceeds MGIT Critical Concentration (low-level gyrA R) yet lies ≤ WHO Clinical Breakpoint (1.0) — high-dose MFX 800 mg/day may retain partial activity; verify WGS!",
        "N17"
      );
    }
    if (org.id === "myco_mtb" && (drug.id === "BDQ" || drug.id === "CFZ_MYCO") && micObj.value !== null && micObj.value >= 0.5 && micObj.value <= 2) {
      pushAlert(
        "HIGH_RISK_TRAP",
        "MTBC Rv0678 Efflux Straddles BDQ/CFZ MGIT CC (1.0 mg/L)",
        "Rv0678 mutations cause borderline MICs (0.5–2.0) AND cross-resistance between bedaquiline and clofazimine. Liquid MGIT + WHO WGS catalogue mandatory (solid LJ unvalidated).",
        "N17"
      );
    }

    // STEP 5: Dual EUCAST v16.0/v16.1 vs CLSI M100 Ed36 (2026) Breakpoint Evaluation
    const bpEntry = (C.BREAKPOINT_DB[org.bpGroup] && C.BREAKPOINT_DB[org.bpGroup][drug.id]) || null;
    let eucast, clsi;
    if (isIntrinsic) {
      eucast = { category: "INTRINSIC_R", label: "Intrinsic R", ruleText: "Expected Resistant Phenotype (EUCAST)", note: intrinsicReason };
      clsi = { category: "INTRINSIC_R", label: "Intrinsic R", ruleText: "Appendix B Intrinsic R (CLSI M100)", note: intrinsicReason };
    } else {
      eucast = evalSingleAuthority(bpEntry && bpEntry.eucast, micObj, org, siteObj.id, "eucast");
      clsi = evalSingleAuthority(bpEntry && bpEntry.clsi, micObj, org, siteObj.id, "clsi");
    }

    // STEP 6: Automatic ±1 Two-Fold Dilution Sensitivity Engine (Safe Numeric / Inequality Math)
    let dilution = { severity: "INFO", headline: "±1 Dilution Analysis N/A", detail: "Select a numeric MIC on an agent with defined breakpoints to evaluate ±1 log2 flip risk.", lowText: null, curText: micObj.label, highText: null };
    if (!isIntrinsic && micObj.isNumeric && typeof micObj.value === "number" && Number.isFinite(micObj.value) && !(eucast.category === "IE" && clsi.category === "IE")) {
      const baseVal = micObj.value;
      const lowVal = baseVal / 2;
      const highVal = baseVal * 2;
      const lowMic = micObj.isCensoredLow ? null : { id: String(lowVal), value: lowVal, comparator: "=", isNumeric: true, label: formatMicNum(lowVal) };
      const highMic = micObj.isCensoredHigh ? null : { id: String(highVal), value: highVal, comparator: "=", isNumeric: true, label: formatMicNum(highVal) };
      const euLow = lowMic ? evalSingleAuthority(bpEntry && bpEntry.eucast, lowMic, org, siteObj.id, "eucast") : null;
      const euHigh = highMic ? evalSingleAuthority(bpEntry && bpEntry.eucast, highMic, org, siteObj.id, "eucast") : null;
      const clLow = lowMic ? evalSingleAuthority(bpEntry && bpEntry.clsi, lowMic, org, siteObj.id, "clsi") : null;
      const clHigh = highMic ? evalSingleAuthority(bpEntry && bpEntry.clsi, highMic, org, siteObj.id, "clsi") : null;

      const isR = c => c && (c.category === "R" || c.category === "ATU" || c.category === "NS");
      const euRFlip = (euHigh && isR(euHigh) && !isR(eucast)) || (euLow && !isR(euLow) && isR(eucast));
      const clRFlip = (clHigh && isR(clHigh) && !isR(clsi)) || (clLow && !isR(clLow) && isR(clsi));
      const anyShift = (euLow && euLow.category !== eucast.category) || (euHigh && euHigh.category !== eucast.category) ||
                       (clLow && clLow.category !== clsi.category) || (clHigh && clHigh.category !== clsi.category);

      const whoR = [euRFlip ? "EUCAST" : null, clRFlip ? "CLSI" : null].filter(Boolean).join(" & ");
      const lowText = lowMic ? `${lowMic.label}: EU ${euLow.category} / CL ${clLow.category}` : (micObj.isCensoredLow ? "Off-scale low (≤ floor)" : null);
      const curText = `${micObj.label}: EU ${eucast.category} / CL ${clsi.category}`;
      const highText = highMic ? `${highMic.label}: EU ${euHigh.category} / CL ${clHigh.category}` : (micObj.isCensoredHigh ? "Off-scale high (≥ ceiling)" : null);

      if (euRFlip || clRFlip) {
        dilution = {
          severity: "CRITICAL_R_FLIP",
          headline: `±1 log2 Technical Variance Crosses R/NS Breakpoint (${whoR})!`,
          detail: "Within normal ±1 doubling-dilution BMD reproducibility (Essential Agreement), this MIC crosses into Resistance or Non-Susceptible (outside S-only cutoff). Avoid standard dosing or single automated reads in severe infection.",
          lowText, curText, highText
        };
      } else if (anyShift) {
        dilution = {
          severity: "EXPOSURE_OR_ATU_FLIP",
          headline: "±1 log2 Shifts Exposure Category (S ↔ I / SDD / ATU)",
          detail: "One doubling dilution shifts dosing-exposure category without crossing R — mandate high-dose extended/continuous infusion.",
          lowText, curText, highText
        };
      } else {
        dilution = {
          severity: "STABLE",
          headline: "Stable Across ±1 Two-Fold Dilution Envelope",
          detail: "Category remains identical at MIC/2, MIC, and MIC×2 across both committees (audit non-breakpoint clinical traps separately).",
          lowText, curText, highText
        };
      }
    }

    // STEP 7: Host PK/PD Optimization Gate & Fallback Discordance Alerts
    if (hostObj.id === "ARC") {
      pushAlert(
        "PK_PD_OPTIMIZATION",
        "Augmented Renal Clearance (ARC, CrCl >130) — Severe Underdosing Risk",
        "ARC drops β-lactam/cefiderocol/vancomycin exposure 40–70%. Mandate extended/continuous infusions, cefiderocol 2 g q6h 3h EI, and early β-lactam/Bayesian VAN TDM.",
        "N24"
      );
    } else if (hostObj.id === "CRRT_HD") {
      pushAlert(
        "PK_PD_OPTIMIZATION",
        "CRRT / AKI PK Nuance — Full Loading Doses Mandatory",
        "Never cut loading doses in the first 24–48h of septic AKI; Polymyxin B is NOT renally adjusted; match β-lactam maintenance to effluent rate (≥30 mL/kg/h) + TDM.",
        "N24"
      );
    } else if (hostObj.id === "SEPTIC_SHOCK") {
      pushAlert(
        "PK_PD_OPTIMIZATION",
        "Septic Shock / Hypoalbuminemia — Maximize fT>4×MIC",
        "Give full stat load followed by 3–4h extended/continuous infusion; avoid highly protein-bound ertapenem and avoid borderline R-cliff drugs when a cleaner class exists.",
        "N22"
      );
    } else if (hostObj.id === "HIGH_INOCULUM") {
      pushAlert(
        "PK_PD_OPTIMIZATION",
        "High-Inoculum / Undrained Source — Debulk & Avoid IE-Prone Drugs",
        "10⁷–10⁹ CFU burden defeats TZP/FEP in ESBL, 3GCs in AmpC, and CFZ in blaZ-A MSSA. Urgent drainage/hardware removal + repeat blood cultures q24–48h mandatory.",
        "N29"
      );
    }

    const blockedByHardStop = isIntrinsic || siteHardStop || genotypeHardStop || methodInvalid;
    if (!blockedByHardStop && (eucast.category === "I_INC_EXP" || clsi.category === "SDD")) {
      const expLabels = [
        eucast.category === "I_INC_EXP" ? "EUCAST I (High Exp.)" : null,
        clsi.category === "SDD" ? "CLSI SDD" : null
      ].filter(Boolean).join(" + ");
      pushAlert(
        "PK_PD_OPTIMIZATION",
        `Exposure-Dependent Category (${expLabels})`,
        "Usable ONLY with explicit maximized dosing / prolonged infusion (e.g., TZP 4.5 g q6h 3–4h EI, FEP 2 g q8h 3h EI, MEM 2 g q8h 3h EI, CIP 400 mg IV q8h, DAP 8–12 mg/kg).",
        "N22"
      );
    }

    const preliminaryHasTrap = alerts.some(a => ["CRITICAL_DO_NOT_USE", "METHOD_INVALID", "GENOTYPE_OVERRIDE", "HIGH_RISK_TRAP"].includes(a.tier));
    const discordance = classifyDiscordance(eucast, clsi, preliminaryHasTrap);

    // Guarantee explicit alert on S vs R clash, CNS R, or BOTH_IE when no higher-tier alert already fired
    if (!preliminaryHasTrap && discordance.code === "CRITICAL_S_VS_R") {
      pushAlert(
        "HIGH_RISK_TRAP",
        `Critical EUCAST vs. CLSI S/R Divergence (${drug.id} ${micObj.label})`,
        `EUCAST reports ${eucast.label} (${eucast.ruleText}) while CLSI reports ${clsi.label} (${clsi.ruleText}). Reconcile with clinical severity, local validation, and reference BMD.`,
        "N01"
      );
    } else if (!preliminaryHasTrap && discordance.code === "BOTH_IE") {
      pushAlert(
        "HIGH_RISK_TRAP",
        `No Clinical Breakpoints Published (Both EUCAST & CLSI IE)`,
        `Neither committee publishes validated breakpoints for ${org.label} + ${drug.label}. Do NOT fabricate 'S' — consult ECOFF, ID/AMS, or switch to a breakpoint-validated agent.`,
        "N19"
      );
    } else if (!preliminaryHasTrap && eucast.label === "R (CNS BP)") {
      pushAlert(
        "CRITICAL_DO_NOT_USE",
        "EUCAST Meningitis Breakpoint Exceeded (No 'I' in CNS!)",
        `In CNS meningitis, EUCAST sets a stricter R cutoff (${eucast.ruleText}). Switch to a CNS-penetrating active agent or verify maximal dose + ID consult.`,
        "N23"
      );
    }

    const tierRank = { CRITICAL_DO_NOT_USE: 1, METHOD_INVALID: 2, GENOTYPE_OVERRIDE: 3, HIGH_RISK_TRAP: 4, PK_PD_OPTIMIZATION: 5 };
    alerts.sort((a, b) => (tierRank[a.tier] || 9) - (tierRank[b.tier] || 9));

    const hasCriticalTrap = alerts.some(a => ["CRITICAL_DO_NOT_USE", "METHOD_INVALID", "GENOTYPE_OVERRIDE", "HIGH_RISK_TRAP"].includes(a.tier));
    const finalDiscordance = classifyDiscordance(eucast, clsi, hasCriticalTrap);

    // STEP 8: Assemble Ordered Active Path across Stages 0 -> 5
    if (effectiveMarker !== "NONE" && genotypeHardStop) addPath("N03");
    else if (siteHardStop || org.id === "sa_hvisa") addPath("N04");
    else if (finalDiscordance.code !== "CONCORDANT" && finalDiscordance.code !== "HIDDEN_TRAP") addPath("N01");
    else if (dilution.severity === "CRITICAL_R_FLIP" || eucast.category === "ATU" || clsi.category === "SDD") addPath("N02");
    else addPath("N01");

    // Stage 1
    if (isIntrinsic) {
      addPath("N10");
    } else {
      if (markerMismatch) addPath("N10");
      if (methodInvalid || ["VITEK2", "GRADIENT", "DISK", "PHOENIX", "MICROSCAN"].includes(method.id)) addPath("N05");
      if (["FDC", "FOF_IV", "FOF_PO", "DAP", "CST", "TGC"].includes(drug.id)) addPath("N06");
      if (hostObj.id === "HIGH_INOCULUM" || effectiveMarker === "ESBL" || org.highRiskAmpC) addPath("N07");
      if (org.id === "myco_abscessus" || org.id === "a_baumannii" || org.id === "s_maltophilia" || org.id === "sa_hvisa") addPath("N08");
      if (dilution.severity !== "STABLE" || eucast.category === "ATU") addPath("N09");
      if (![...pathSet].some(id => ["N05","N06","N07","N08","N09","N10"].includes(id))) addPath("N05");
    }

    // Stage 2 (exact track node)
    const trackNode = trackToNodeId(org.track);
    addPath(trackNode);

    // Stage 3
    if (effectiveMarker === "KPC_OMEGA") { addPath("N20"); addPath("N21"); }
    else if (effectiveMarker !== "NONE") { addPath("N18"); if (["MBL","OXA48","KPC_WT"].includes(effectiveMarker)) addPath("N21"); }
    else if (org.highRiskAmpC || eucast.category === "IE" || clsi.category === "IE" || org.id === "sa_borsa") addPath("N19");
    else if (org.bpGroup === "ent" && drug.id === "MEM" && micObj.value !== null && micObj.value >= 0.25) addPath("N21");
    else addPath("N19");

    // Stage 4
    if (eucast.category === "I_INC_EXP" || clsi.category === "SDD" || hostObj.id === "SEPTIC_SHOCK") addPath("N22");
    if (siteHardStop || ["PNEUMONIA_VAP", "CNS_MENINGITIS", "BLOOD_IE", "IAI_ABSCESS"].includes(siteObj.id)) addPath("N23");
    if (hostObj.id === "ARC" || hostObj.id === "CRRT_HD") addPath("N24");
    if (hostObj.id === "ARC" || hostObj.id === "CRRT_HD" || drug.id === "VAN" || drug.id === "LZD") addPath("N25");
    if (["a_baumannii", "s_maltophilia", "myco_abscessus", "myco_mac", "myco_mtb"].includes(org.id) || effectiveMarker === "MBL" || (org.id === "entc_faecium" && drug.id === "DAP")) addPath("N26");
    if (![...pathSet].some(id => ["N22","N23","N24","N25","N26"].includes(id))) addPath("N22");

    // Stage 5 terminal closure
    if (isIntrinsic || siteHardStop || genotypeHardStop || (eucast.category === "R" && clsi.category === "R")) {
      addPath("N30");
      addPath("N27");
    } else if (methodInvalid) {
      addPath("N28");
      addPath("N30");
    } else {
      addPath("N27");
    }
    if (hostObj.id === "HIGH_INOCULUM" || siteObj.id === "BLOOD_IE" || siteObj.id === "IAI_ABSCESS") addPath("N29");
    if (eucast.category === "ATU" || (eucast.category === "IE" && clsi.category === "IE")) addPath("N28");

    // Guarantee primary alert's nodeId is always inside activePath
    const primaryNodeId = (alerts[0] && alerts[0].nodeId) || trackNode;
    addPath(primaryNodeId);

    // Sort active path monotonically by stage then node id
    const F = getFlow();
    const nodeById = Object.fromEntries(F.NODES.map(n => [n.id, n]));
    const activePath = [...pathSet].sort((a, b) => {
      const na = nodeById[a], nb = nodeById[b];
      if (!na || !nb) return 0;
      return na.stage !== nb.stage ? na.stage - nb.stage : a.localeCompare(b);
    });

    const resolutionCard = buildResolutionCard({
      org, drug, micObj, method, effectiveMarker, siteObj, hostObj,
      eucast, clsi, isIntrinsic, siteHardStop, methodInvalid, genotypeHardStop, dilution
    });
    const icmrKey = org.isSalmonella ? "salm" : org.track;
    const icmrContext = (C.ICMR_CONTEXT && C.ICMR_CONTEXT.byTrack && C.ICMR_CONTEXT.byTrack[icmrKey]) || null;

    return {
      inputs: { organism: org.id, drug: drug.id, mic: micObj.id, method: method.id, marker: markerObj.id, site: siteObj.id, host: hostObj.id },
      entities: { org, drug, micObj, method, markerObj, siteObj, hostObj },
      eucast,
      clsi,
      discordance: finalDiscordance,
      dilution,
      alerts,
      activePath,
      primaryNodeId,
      resolutionCard,
      icmrContext
    };
  }

  function buildResolutionCard(ctx) {
    const { org, drug, micObj, method, effectiveMarker, siteObj, hostObj, eucast, clsi, isIntrinsic, siteHardStop, methodInvalid, genotypeHardStop, dilution } = ctx;
    let regimen = `Continue ${drug.label} with optimized clinical monitoring if corroborated by reference AST.`;
    let dosing = "Standard-to-optimized dosing per renal function; consider extended infusion (3–4h) for β-lactams in ICU.";
    let labOrder = "Verify exact MIC, organism subspecies, and QC metrics on local bench.";
    let escalation = "Escalate to ID/AMS immediately if fever or blood cultures persist ≥48–72h.";
    let fallbackPlan = "If advanced molecular or reference BMD testing is unavailable on-site, execute low-cost bench phenotypic screens (mCIM/eCIM, cefoxitin disk, CBDE, 14-day hold) and bridge with a reliable broad-spectrum class.";

    if (isIntrinsic) {
      regimen = `STOP ${drug.label} IMMEDIATELY — Intrinsically resistant in ${org.label}. Switch to a validated active class for ${org.group}.`;
      dosing = "Administer full stat loading dose of the replacement agent matched to site & host PK.";
      labOrder = "Verify organism ID (MALDI-TOF) and suppress intrinsic-R agent from LIS reporting.";
      escalation = "Notify Microbiology Lab Director to enforce intrinsic-R LIS suppression rules.";
    } else if (drug.id === "DAP" && siteObj.id === "PNEUMONIA_VAP") {
      regimen = "STOP DAPTOMYCIN — Pulmonary surfactant inactivation! Switch to Linezolid 600 mg IV/PO q12h, Vancomycin (Bayesian AUC 400–600), or Ceftaroline 600 mg IV q12h (q8h if SDD).";
      dosing = "Linezolid 600 mg q12h (excellent ELF penetration; check CBC/TDM if >14d) OR Vancomycin 25–30 mg/kg load + AUC-guided maintenance.";
      labOrder = "Confirm vancomycin MIC by reference BMD (not Etest alone) and obtain repeat respiratory/blood cultures.";
      escalation = "Urgent ID consult if necrotizing MRSA pneumonia or persistent bacteremia.";
    } else if (effectiveMarker === "KPC_WT" && genotypeHardStop) {
      regimen = "AVOID Standard β-Lactam / Carbapenem Monotherapy for blaKPC — Switch to Meropenem-Vaborbactam (preferred), Ceftazidime-Avibactam, or Imipenem-Relebactam.";
      dosing = "Meropenem-Vaborbactam 4 g (2 g/2 g) IV q8h over 3h EI OR Ceftazidime-Avibactam 2.5 g IV q8h over 2–3h EI.";
      labOrder = "Confirm MVB/CZA susceptibility by BMD and monitor for CZA-selected KPC Ω-loop resistance on follow-up isolates.";
      escalation = "ID/AMS consult + infection-control carbapenemase alert + source control.";
    } else if (effectiveMarker === "KPC_OMEGA") {
      regimen = "AVOID Meropenem monotherapy & CZA — Switch to Meropenem-Vaborbactam (preferred), Imipenem-Relebactam, or ID-CAMHB-confirmed Cefiderocol.";
      dosing = "Meropenem-Vaborbactam 4 g (2 g/2 g) IV q8h over 3h extended infusion.";
      labOrder = "Confirm blaKPC Ω-loop mutation via WGS/sequencing; perform MVB & FDC BMD (note CARBA 5 & mCIM are false-negative!).";
      escalation = "ID + Lab Director huddle; repeat blood cultures q24–48h & evaluate line/source control.";
      fallbackPlan = "If MVB is unavailable, test Imipenem-Relebactam or ID-CAMHB Cefiderocol; NEVER step down to meropenem monotherapy.";
    } else if (effectiveMarker === "OXA48" && ["MEM","IPM","ETP","TZP"].includes(drug.id)) {
      regimen = "AVOID Carbapenem/TZP monotherapy for OXA-48 — Switch to Ceftazidime-Avibactam (preferred).";
      dosing = "Ceftazidime-Avibactam 2.5 g IV q8h over 2–3h extended infusion (adjust for CrCl; full load in AKI).";
      labOrder = "Confirm CZA susceptibility by BMD and screen for co-harbored MBL (NG-Test CARBA 5 / mCIM+eCIM).";
    } else if (effectiveMarker === "MBL") {
      if (org.id === "a_baumannii") {
        regimen = "NDM-CRAB: NEVER Sulbactam-Durlobactam and NEVER ATM-AVI / CZA+ATM (intrinsic aztreonam R)! Pivot to ID-CAMHB-confirmed Cefiderocol + Polymyxin B / High-Dose Minocycline / High-Dose AMS combination.";
        dosing = "Cefiderocol 2 g IV q8h 3h EI (q6h in ARC) + Polymyxin B (2.5 mg/kg load → 1.25–1.5 mg/kg q12h, non-renal) or Minocycline 200 mg IV q12h.";
        labOrder = "Confirm NDM genotype, ID-CAMHB Cefiderocol BMD, and ISO-BMD Polymyxin/Colistin.";
      } else if (org.id === "p_aeruginosa") {
        regimen = "MBL P. aeruginosa: Switch to ID-CAMHB-confirmed Cefiderocol (preferred) or Polymyxin/Colistin combination (ATM-AVI less reliable in P. aeruginosa).";
        dosing = "Cefiderocol 2 g IV q8h over 3h EI (escalate to q6h in ARC).";
        labOrder = "Dispatch ID-CAMHB Cefiderocol BMD + ISO-BMD Colistin; check VIM/IMP/NDM subtype.";
      } else if (drug.id === "ATMAVI" && micObj.value !== null && micObj.value > 4) {
        regimen = "ATM-AVI Resistant MBL-CRE (Suspect E. coli PBP3 YRIN/YRIK Insertion): Confirm BMD and pivot to ID-CAMHB-confirmed Cefiderocol or combination salvage (ID/AMS consult).";
        dosing = "Cefiderocol 2 g IV q8h 3h EI (if ID-CAMHB confirmed) ± active partner.";
        labOrder = "Reference BMD for ATM-AVI & ID-CAMHB Cefiderocol + WGS for PBP3 insertion.";
      } else {
        regimen = "MBL-CRE Targeted Therapy: Aztreonam-Avibactam (EUCAST v16 S ≤4) OR simultaneous Ceftazidime-Avibactam + Aztreonam, OR ID-CAMHB-confirmed Cefiderocol.";
        dosing = "CZA 2.5 g IV q8h (2–3h EI) + ATM 2 g IV q8h (2–3h EI) infused SIMULTANEOUSLY via Y-site/dual lumens.";
        labOrder = "Confirm synergy via CLSI CZA-ATM Broth Disk Elution (CBDE) or gradient crossing; if using FDC, mandate ID-CAMHB BMD.";
        fallbackPlan = "Where ATM-AVI is not on formulary, pair CZA + ATM simultaneously and confirm bench synergy via inexpensive CBDE.";
      }
    } else if (effectiveMarker === "ESBL" && (drug.id === "TZP" || (drug.id === "FEP" && micObj.value !== null && micObj.value >= 2)) && siteObj.id !== "UUTI") {
      regimen = "ABANDON TZP / Borderline FEP in Invasive ESBL Disease (MERINO Trap) — Switch to Meropenem (septic shock/CNS) or Ertapenem (stable non-CNS).";
      dosing = "Meropenem 1–2 g IV q8h over 3h EI (or Ertapenem 1 g IV q24h if normal albumin & non-shock).";
      labOrder = "Verify carbapenem MIC (<0.125 mg/L) and perform urgent source drainage (ERCP/abscess/line).";
    } else if (org.highRiskAmpC && ["CRO","CAZ","TZP"].includes(drug.id) && siteObj.id !== "UUTI") {
      regimen = "AVOID 3rd-Gen Cephalosporins & TZP in High-Risk AmpC — Switch to Cefepime (2 g q8h 3h EI, usable across S and CLSI SDD ≤8 µg/mL when ESBL is NOT identified) or a Carbapenem.";
      dosing = "Cefepime 2 g IV q8h over 3h EI (if MIC ≤8 and ESBL not identified; note EUCAST calls MIC 8 R >4) OR Meropenem 1–2 g q8h EI / Ertapenem 1 g q24h. Oral step-down: TMP-SMX or FQ.";
      labOrder = "Confirm cefepime BMD MIC, evaluate ESBL status if MIC 4–8, and pursue abscess/source drainage.";
    } else if (org.highRiskAmpC && drug.id === "FEP" && micObj.isNumeric && micObj.value >= 4 && micObj.value <= 8 && siteObj.id !== "UUTI") {
      regimen = hostObj.id === "SEPTIC_SHOCK"
        ? "High-Risk AmpC + FEP MIC 4–8 in Septic Shock / EUCAST R (>4): Favor Meropenem while evaluating ESBL status; per IDSA AMR guidance, Cefepime 2 g q8h 3h EI is acceptable up to MIC 8 if ESBL is NOT identified and CLSI SDD is applied."
        : "High-Risk AmpC + FEP MIC 4–8 (CLSI SDD vs. EUCAST I/R): Per IDSA AMR guidance, Cefepime 2 g IV q8h over 3h EI is an option up to MIC 8 µg/mL when ESBL is NOT identified (do NOT assume ESBL from MIC alone); switch to Carbapenem if ESBL is identified or under EUCAST MIC 8 (R >4).";
      dosing = "Cefepime 2 g IV q8h over 3h extended infusion (mandatory SDD/high-exposure schedule) OR Meropenem 1–2 g q8h EI if ESBL confirmed / EUCAST R (>4) / septic shock.";
      labOrder = "Confirm cefepime BMD MIC and evaluate ESBL status; ensure source drainage for deep abscesses.";
    } else if (org.id === "sa_borsa" && ["OXA", "CFZ"].includes(drug.id)) {
      regimen = "AVOID Oxacillin/Nafcillin (and Cefazolin in Severe Invasive BORSA/MOD-SA) — Switch to Vancomycin (AUC 400–600), Daptomycin (8–10 mg/kg, non-pulmonary), Ceftaroline, or Linezolid.";
      dosing = "Vancomycin Bayesian AUC 400–600 OR Daptomycin 8–10 mg/kg IV q24h (non-lung) OR Ceftaroline 600 mg IV q12h.";
      labOrder = "Verify mecA/mecC PCR + cefoxitin 30 µg disk + reference oxacillin/vancomycin BMD.";
    } else if (org.id === "sa_mssa" && drug.id === "CFZ" && (hostObj.id === "HIGH_INOCULUM" || siteObj.id === "BLOOD_IE" || siteObj.id === "IAI_ABSCESS")) {
      regimen = "MSSA Deep/High-Inoculum CzIE Caution: Prefer Antistaphylococcal Penicillin (Nafcillin/Oxacillin/Flucloxacillin) over Cefazolin in un-debulked IE, deep abscess, or persistent bacteremia.";
      dosing = "Nafcillin or Oxacillin 2 g IV q4h (12 g/day) + urgent surgical drainage/valve evaluation; if cefazolin retained after debulking, repeat blood cultures q24–48h.";
      labOrder = "Repeat blood cultures q24–48h until clearance; consider reference CzIE/blaZ evaluation if failing.";
    } else if ((org.id === "sa_mrsa" || org.id === "sa_hvisa") && drug.id === "VAN" && micObj.value !== null && micObj.value >= 2) {
      regimen = siteObj.id === "PNEUMONIA_VAP"
        ? "MRSA Pneumonia with VAN MIC ≥2: Verify by reference BMD (not Etest!) and strongly consider Linezolid 600 mg q12h or Ceftaroline (NEVER Daptomycin in lung!)."
        : "MRSA Invasive Disease with VAN MIC ≥2 / Suspected hVISA: Verify BMD MIC; if true BMD ≥2 or persistent BSI, pivot to High-Dose Daptomycin (8–10 mg/kg) ± Ceftaroline salvage synergy.";
      dosing = siteObj.id === "PNEUMONIA_VAP"
        ? "Linezolid 600 mg IV/PO q12h OR Ceftaroline 600 mg IV q12h (q8h if SDD); if VAN continued awaiting BMD, strict Bayesian AUC 400–600."
        : "Daptomycin 8–10 (up to 12) mg/kg IV q24h + Ceftaroline 600 mg IV q8–12h (monitor weekly CPK).";
      labOrder = "Dispatch reference VAN BMD (exclude Etest over-call), Ca²⁺-verified DAP BMD, and PAP-AUC if persistent BSI.";
    } else if (org.id === "entc_faecium" && drug.id === "DAP") {
      regimen = "VRE E. faecium DAP SDD/IE Trap: Escalate to High-Dose Daptomycin + β-Lactam Synergy (Ampicillin, Ertapenem, or Ceftaroline) OR switch to Linezolid.";
      dosing = "Daptomycin 10–12 mg/kg IV q24h (monitor weekly CPK) + Ampicillin 2 g q4–6h or Ceftaroline 600 mg q12h to counter liaFSR mutations.";
      labOrder = "Confirm Ca²⁺ 50 mg/L BMD MIC, repeat blood cultures q24–48h, and obtain TEE / cardiac surgery consult if IE.";
    } else if (org.isSalmonella && drug.id === "CIP" && micObj.isNumeric && !satisfiesCutoff(micObj, 0.06)) {
      regimen = "AVOID Fluoroquinolones in Salmonella (MIC >0.06 mg/L = Non-Susceptible; ICMR AMRSN >95% Indian S. Typhi FQ-R) — Switch to Ceftriaxone (hospitalized/severe) or Azithromycin (uncomplicated OPD S. Typhi).";
      dosing = "Ceftriaxone 2 g IV q24h (7–14 days for enteric fever) OR Azithromycin 1 g PO load → 500 mg daily (uncomplicated S. Typhi; reserve Meropenem for XDR CRO-R clusters).";
      labOrder = "Confirm FQ screen with Pefloxacin 5 µg disk; test CRO & AZM MICs; suppress 1st/2nd-gen cephalosporins & aminoglycosides from LIS.";
    } else if (org.id === "a_baumannii") {
      regimen = "CRAB Combination Mandatory (Never Colistin/FDC Monotherapy): Sulbactam-Durlobactam + Carbapenem (preferred if NDM-neg) OR High-Dose Ampicillin-Sulbactam + Minocycline / Polymyxin B.";
      dosing = "SUL-DUR 1 g/1 g IV q6h 3h EI + MEM 1–2 g q8h EI; Fallback: Ampicillin-Sulbactam 27 g/day EI (9 g sulbactam) + Minocycline 200 mg IV q12h.";
      labOrder = "Reject VITEK/Etest colistin & iron-replete FDC; dispatch ISO-BMD (colistin), ID-CAMHB BMD (FDC), SUL-DUR disk/BMD, and verify NDM-negative!";
      fallbackPlan = "If SUL-DUR is unavailable, combine High-Dose Ampicillin-Sulbactam (27 g/day EI) + High-Dose Minocycline (200 mg q12h) or Polymyxin B (2.5 mg/kg load, non-renal).";
    } else if (org.id === "s_maltophilia") {
      regimen = "Moderate-to-Severe S. maltophilia Combination: CZA + Aztreonam OR ≥2 Active Agents (High-Dose TMP-SMX + Minocycline [if MIC ≤1] / Levofloxacin / Cefiderocol). NEVER Ceftazidime!";
      dosing = "TMP-SMX 8–12 mg/kg/day (TMP component) div q8–12h + Minocycline 200 mg IV q12h (or CZA 2.5 g + ATM 2 g q8h simultaneous EI).";
      labOrder = "Re-read TMP-SMX BMD at ≥80% inhibition (ignore trailing haze); verify CLSI Ed36 minocycline S ≤1 (lowered since Ed34) and suppress legacy CAZ.";
    } else if (org.id === "myco_abscessus" && drug.id === "CLR") {
      if (effectiveMarker === "ERM41_T28" || (micObj.value !== null && micObj.value >= 8)) {
        regimen = "EXCLUDE Macrolide as Active Core Agent (erm(41) T28 or Constitutive rrl R) — Build ≥3-Drug Induction: IV Amikacin + Imipenem/Cefoxitin + Tigecycline/Omadacycline/Clofazimine.";
        dosing = "IV Amikacin 10–15 mg/kg/day (or 15–25 mg/kg 3×/wk with TDM) + Imipenem 1 g q12h (or Cefoxitin 12 g/day) + Omadacycline/Clofazimine/Linezolid.";
      } else if (effectiveMarker === "ERM41_C28") {
        regimen = "Macrolide-Active M. abscessus (Non-Functional erm(41) C28 / subsp. massiliense, MIC ≤2): INCLUDE Azithromycin/Clarithromycin inside a ≥3-Drug Multi-Agent Regimen (NEVER monotherapy!).";
        dosing = "Azithromycin 250–500 mg daily (or Clarithromycin 500 mg BID) + IV Amikacin + Imipenem/Cefoxitin (induction) → multi-drug oral continuation.";
      } else {
        regimen = "HOLD Definitive Macrolide Call Until Day-14 Read & erm(41) Subspecies Typing Complete.";
        dosing = "Bridge with multi-drug IV induction (IV Amikacin + Imipenem/Cefoxitin + companion agent) until Day-14/erm(41) confirms macrolide utility.";
      }
      labOrder = "Mandatory 14-day clarithromycin BMD hold + subspecies ID + erm(41) T28/C28 & rrl 2058/2059 sequencing.";
      fallbackPlan = "If erm(41) PCR is unavailable, never release clarithromycin 'S' before completing full 14-day broth incubation.";
    } else if (org.id === "myco_mac") {
      regimen = (drug.id === "AMK" && micObj.value !== null && micObj.value >= 32 && micObj.value <= 64)
        ? "MAC Route-Specific Amikacin Rule: MIC 32–64 is IV Amikacin I/R, yet STILL SUSCEPTIBLE for Inhaled Liposomal ALIS (S ≤64)! Anchor on Macrolide + Ethambutol + Rifamycin ± ALIS."
        : (eucast.category === "R" || clsi.category === "R")
        ? `MAC Resistant to ${drug.label} — Exclude failing agent; consult NTM specialist for macrolide-resistant / rrs-mutated salvage regimen (≥3 active drugs).`
        : "MAC Multi-Drug Regimen Mandatory (Azithromycin/Clarithromycin + Ethambutol + Rifamycin ± IV AMK / ALIS for cavitary or refractory disease). NEVER monotherapy!";
      dosing = "Azithromycin 250–500 mg + Ethambutol 15 mg/kg + Rifampin/Rifabutin (TIW for non-cavitary; daily + ALIS 590 mg inhaled daily for refractory cavitary MAC).";
      labOrder = "Test ONLY Clarithromycin & Amikacin (IV vs ALIS); IGNORE rifampin/ethambutol MICs. Check rrl 2058/2059 & rrs A1408G.";
    } else if (org.id === "myco_mtb") {
      regimen = (drug.id === "MFX" && micObj.value !== null && micObj.value >= 0.5 && micObj.value <= 1)
        ? "MTBC Low-Level Moxifloxacin R (MIC 0.5–1.0: Above WHO CC 0.25, ≤ CB 1.0): Consider High-Dose MFX 800 mg/day within MDR-TB backbone (BPaLM) guided by gyrA WGS & QTc monitoring."
        : (eucast.category === "R" || clsi.category === "R")
        ? `MTBC Resistant to ${drug.label} (> WHO MGIT CC) — Exclude from MDR/XDR-TB regimen and replace with WHO Group A/B/C active drug guided by WGS/tNGS!`
        : "MTBC Multi-Drug Regimen (e.g., BPaLM / WHO Group A–C) — Verify liquid MGIT 960 DST + WHO 2023 Mutation Catalogue WGS/tNGS (watch Rv0678 cross-resistance).";
      dosing = "BPaLM standard dosing; monitor Linezolid trough (<2 mg/L if prolonged), CBC, neuropathy, and QTc (BDQ + CFZ + MFX).";
      labOrder = "Liquid BACTEC MGIT 960 (never solid LJ for BDQ/CFZ) + WHO WGS/tNGS (Rv0678, atpE, rplC, gyrA, ddn).";
    } else if (drug.id === "FOF_PO" && (!org.isEcoli || siteObj.id !== "UUTI")) {
      regimen = "REJECT Oral Fosfomycin — Valid strictly for uncomplicated E. coli cystitis (uUTI). Switch to systemic agent (Ertapenem/Meropenem/Ceftriaxone/FQ per AST).";
      dosing = "Systemic therapy matched to site (pyelonephritis/BSI requires parenchymal/serum-achieving β-lactam or FQ).";
      labOrder = "Confirm agar dilution + G6P only if evaluating E. coli uUTI.";
    } else if (drug.id === "FOF_IV" && !org.isEcoli) {
      regimen = "REJECT IV Fosfomycin for Non-E. coli Enterobacterales (EUCAST v16 [removed since v14/v15] excludes non-E. coli due to chromosomal fosA; no CLSI Ed36 IV BP). Switch to Ertapenem/Meropenem or validated systemic agent.";
      dosing = "Meropenem 1–2 g q8h EI or Ertapenem 1 g q24h based on sepsis/ESBL status.";
      labOrder = "Never rely on BMD/VITEK fosfomycin.";
    } else if (drug.id === "FOF_IV" && org.isEcoli) {
      regimen = eucast.category === "S"
        ? "E. coli Urinary-Origin IV Fosfomycin (EUCAST v16 S ≤8; No CLSI Ed36 IV BP): Usable in urinary-origin E. coli infection when confirmed by Agar Dilution + G6P (monitor Na⁺/K⁺ overload)."
        : "E. coli IV Fosfomycin Resistant (EUCAST v16 >8 mg/L) / No CLSI Ed36 IV BP — Switch to validated systemic β-lactam or carbapenem.";
      dosing = "IV Fosfomycin 4 g q6h or 6–8 g q8h (if EUCAST S ≤8 & urinary origin; monitor hypernatremia/hypokalemia).";
      labOrder = "Confirm by Agar Dilution + 25 mg/L G6P (never BMD).";
    } else if (org.id === "p_aeruginosa" && drug.id === "MEM" && micObj.value === 8 && siteObj.id !== "CNS_MENINGITIS") {
      regimen = "MAJOR DISCORDANCE: P. aeruginosa Meropenem MIC 8 = EUCAST 'I' vs. CLSI 'R'! In septic shock or when C/T / CZA is active, switch to a wider-margin antipseudomonal; if MEM retained under EUCAST 'I', mandate maximal EI + TDM.";
      dosing = "Meropenem 2 g IV q8h over 3h EI (or 6 g/24h CI with q6–8h bag exchange) + β-lactam TDM (100% fT>1–4×MIC).";
      labOrder = "Screen for MBL/carbapenemase (CARBA 5 / mCIM+eCIM) & OprD loss; confirm BMD MIC.";
    } else if (org.id === "p_aeruginosa" && ["TZP","FEP","CAZ","CIP","MEM"].includes(drug.id) && (eucast.category === "I_INC_EXP" || clsi.category === "S") && eucast.category !== "R" && clsi.category !== "R") {
      regimen = `RETAIN ${drug.label} — Do NOT unnecessarily escalate to reserve agents solely because EUCAST reports 'I' (Increased Exposure); enforce mandatory high-dose extended infusion!`;
      dosing = drug.id === "TZP" ? "Piperacillin-Tazobactam 4.5 g IV q6h over 3–4h EI (or 18 g/24h CI after 4.5 g load)."
        : drug.id === "CIP" ? "Ciprofloxacin 400 mg IV q8h or 750 mg PO q12h."
        : `${drug.label} 2 g IV q8h over 3h extended infusion (consider TDM targeting 100% fT>1–4×MIC).`;
      labOrder = "If MIC sits on breakpoint (TZP 16 / FEP 8 / MEM 8) via VITEK/Etest, confirm by reference BMD and monitor for ARC.";
    } else if (siteHardStop || genotypeHardStop) {
      regimen = `AVOID ${drug.label} due to critical clinical/genetic/site trap; pivot immediately to a validated site-penetrating active class.`;
    } else if (methodInvalid) {
      regimen = `HOLD ${drug.label} Categorical Call — Invalid AST Method (${method.label}). Initiate safe empiric bridge while dispatching reference assay.`;
      labOrder = "Dispatch reference ISO-BMD / ID-CAMHB / Agar+G6P immediately and retain isolate.";
    } else if (eucast.category === "R" && clsi.category === "R") {
      regimen = `STOP / AVOID ${drug.label} — Concordantly RESISTANT under BOTH EUCAST v16.0/16.1 & CLSI M100 Ed36 (MIC ${micObj.label}). Switch immediately to a verified active antimicrobial class!`;
      dosing = "Administer full stat loading dose of replacement active agent optimized for site & host clearance.";
      labOrder = "Review full antibiogram for active alternatives; confirm mechanism (carbapenemase/ESBL/porin/efflux) if MDR.";
    } else if (eucast.category === "NS" || clsi.category === "NS") {
      regimen = `NON-SUSCEPTIBLE / OUTSIDE SUSCEPTIBLE-ONLY BREAKPOINT (${eucast.label} vs. ${clsi.label} at ${micObj.label}): No Intermediate or Resistant category is defined for the susceptible-only cutoff — do NOT rely on ${drug.label}; confirm by reference BMD and switch to a validated active agent.`;
      dosing = "Select an alternative agent with established clinical breakpoints & verified PK/PD target attainment for the infection site.";
      labOrder = "Confirm exact MIC by reference ISO-BMD (check media/cation QC) and consult ID/Stewardship.";
    } else if (eucast.category === "R" || clsi.category === "R" || eucast.category === "ATU") {
      regimen = siteObj.id === "CNS_MENINGITIS" || hostObj.id === "SEPTIC_SHOCK"
        ? `AVOID ${drug.label} in ${siteObj.label} / Critical Illness — Resistant or ATU under ${eucast.category === "R" || eucast.category === "ATU" ? "EUCAST" : "CLSI"} (${eucast.label} vs. ${clsi.label})! Switch to an unambiguous active class.`
        : `MAJOR DISCORDANCE (${eucast.label} vs. ${clsi.label} at ${micObj.label}): Favor an unambiguous alternative class; if retained, confirm via reference ISO-BMD and mandate maximized extended-infusion exposure + TDM.`;
      dosing = "If no cleaner class exists and isolate is non-CNS/non-shock, deploy maximal extended/continuous infusion + β-lactam TDM.";
      labOrder = "Confirm quantitative MIC by reference ISO-BMD and review EUCAST ATU / local validation rules with Lab Director.";
    } else if (eucast.category === "IE" && clsi.category === "IE") {
      regimen = `NO VALIDATED BREAKPOINTS (Both EUCAST & CLSI IE) for ${org.label} + ${drug.label} — Do NOT assume susceptibility! Switch to a breakpoint-validated agent or consult ID/Stewardship using ECOFF/PK-PD.`;
      labOrder = "Check EUCAST ECOFF distribution and request ID/Microbiology Lab Director guidance.";
    } else if (micObj.id === "NA_DISK" && ["BLOOD_IE", "CNS_MENINGITIS", "PNEUMONIA_VAP"].includes(siteObj.id)) {
      regimen = `Disk-Only Result in Invasive ${siteObj.label}: Verify zone diameter against EUCAST ATU / CLSI breakpoints and confirm quantitative MIC by BMD before finalizing monotherapy.`;
      labOrder = "Order quantitative reference BMD MIC and audit incubation/trailing rules.";
    }

    if (hostObj.id === "ARC") {
      dosing += " [ARC MODIFIER: CrCl >130 — maximize frequency (e.g., FDC q6h EI), use CI/EI & order early TDM.]";
    } else if (hostObj.id === "CRRT_HD") {
      dosing += " [CRRT MODIFIER: Give full stat load first 24–48h; match maintenance to effluent rate ≥30 mL/kg/h; do NOT renally reduce Polymyxin B.]";
    }
    if (dilution.severity === "CRITICAL_R_FLIP") {
      labOrder += " [±1 log2 R-CLIFF: Confirm by ISO-BMD before committing to monotherapy.]";
    }

    return { regimen, dosing, labOrder, escalation, fallbackPlan };
  }

  // ============================================================================
  // GLOBAL WEIGHTED SEARCH ENGINE
  // ============================================================================
  function buildSearchIndex() {
    const C = getClinical();
    const F = getFlow();
    const items = [];

    C.PRESETS.forEach(p => items.push({
      kind: "Preset", id: p.id, title: `${p.id}: ${p.title}`,
      sub: `${p.shortTitle} · ${p.badge}`,
      text: `${p.id} ${p.title} ${p.shortTitle} ${p.badge} ${p.vignette} ${Object.values(p.inputs).join(" ")}`.toLowerCase(),
      action: { type: "preset", id: p.id }
    }));

    F.NODES.forEach(n => items.push({
      kind: "Flowchart Node", id: n.id, title: `${n.id}: ${n.title}`,
      sub: `Stage ${n.stage} · ${n.microTag} — ${n.rule}`,
      text: `${n.id} ${n.title} ${n.rule} ${n.microTag} ${n.actionHeadline} ${n.eucastBox} ${n.clsiBox} ${n.dosing} ${(n.pitfalls || []).join(" ")}`.toLowerCase(),
      action: { type: "node", id: n.id }
    }));

    C.TRACKS.forEach(t => items.push({
      kind: "Controversy Track", id: t.id, title: `${t.code}: ${t.title}`,
      sub: t.subtitle,
      text: `${t.id} ${t.code} ${t.title} ${t.subtitle} ${t.keyDivergences.join(" ")} ${t.analyticalTraps.join(" ")} ${t.bedsideResolution.join(" ")}`.toLowerCase(),
      action: { type: "track", id: t.id }
    }));

    C.PITFALLS.forEach(p => items.push({
      kind: "Method Pitfall", id: p.id, title: `${p.code}: ${p.title}`,
      sub: `${p.errorDirection} · ${p.platforms}`,
      text: `${p.id} ${p.code} ${p.title} ${p.mechanism} ${p.highYieldPairs.join(" ")} ${p.resolution}`.toLowerCase(),
      action: { type: "pitfall", id: p.id }
    }));

    C.MATRIX_ROWS.forEach(m => items.push({
      kind: "Genotype–Phenotype", id: m.id, title: `${m.id}: ${m.marker}`,
      sub: m.precedence,
      text: `${m.id} ${m.marker} ${m.precedence} ${m.expectedPheno} ${m.pitfall} ${m.confirmation} ${m.action}`.toLowerCase(),
      action: { type: "matrix", id: m.id, nodeId: m.linkedNodes[0] }
    }));

    C.LEDGER.forEach((r, idx) => items.push({
      kind: "Breakpoint Ledger", id: `L${idx + 1}`, title: `${r.org} · ${r.drug}`,
      sub: `EUCAST: ${r.eucast} | CLSI: ${r.clsi}`,
      text: `${r.track} ${r.org} ${r.drug} ${r.eucast} ${r.clsi} ${r.clash} ${r.rule}`.toLowerCase(),
      action: { type: "ledger", query: r.drug, nodeId: r.node }
    }));

    if (C.ICMR_CONTEXT && C.ICMR_CONTEXT.byTrack) {
      Object.entries(C.ICMR_CONTEXT.byTrack).forEach(([k, v]) => items.push({
        kind: "ICMR AMRSN (India)", id: `ICMR-${k}`, title: v.headline,
        sub: v.stewardship,
        text: `icmr amrsn india secondary tertiary opd ${k} ${v.headline} ${v.summary} ${v.stewardship}`.toLowerCase(),
        action: k === "salm" ? { type: "preset", id: "PR13" } : { type: "track", id: k }
      }));
    }

    return items;
  }

  function searchStudio(query, index) {
    const q = (query || "").trim().toLowerCase();
    if (!q) return index.slice(0, 12);
    const terms = q.split(/\s+/).filter(Boolean);
    const scored = [];
    index.forEach(item => {
      let score = 0;
      const titleL = item.title.toLowerCase();
      const idL = item.id.toLowerCase();
      let allMatch = true;
      for (const t of terms) {
        if (!item.text.includes(t)) { allMatch = false; break; }
        if (idL === t) score += 20;
        if (titleL.includes(t)) score += 8;
        if (item.sub.toLowerCase().includes(t)) score += 4;
        score += 2;
      }
      if (allMatch) scored.push({ ...item, score });
    });
    scored.sort((a, b) => b.score - a.score);
    return scored.slice(0, 28);
  }

  // ============================================================================
  // AUTOMATED GRAPH & CROSS-LINK INTEGRITY SELF-TEST (Full 2026 Schema Audit)
  // ============================================================================
  function verifyGraphIntegrity() {
    const C = getClinical();
    const F = getFlow();
    const errors = [];
    const nodeIds = new Set(F.NODES.map(n => n.id));
    const trackIds = new Set(C.TRACKS.map(t => t.id));
    const pitfallIds = new Set(C.PITFALLS.map(p => p.id));
    const presetIds = new Set(C.PRESETS.map(p => p.id));
    const orgIds = new Set(C.ORGANISMS.map(o => o.id));
    const drugIds = new Set(C.DRUGS.map(d => d.id));
    const micIds = new Set(C.MIC_LADDER.map(m => m.id));
    const methodIds = new Set(C.METHODS.map(m => m.id));
    const markerIds = new Set(C.MARKERS.map(m => m.id));
    const siteIds = new Set(C.SITES.map(s => s.id));
    const hostIds = new Set(C.HOSTS.map(h => h.id));

    const inDeg = Object.fromEntries([...nodeIds].map(id => [id, 0]));
    const outDeg = Object.fromEntries([...nodeIds].map(id => [id, 0]));

    F.EDGES.forEach(e => {
      if (!nodeIds.has(e.from) || !nodeIds.has(e.to)) errors.push(`Broken edge: ${e.from}->${e.to}`);
      else { outDeg[e.from]++; inDeg[e.to]++; }
    });

    F.NODES.forEach(n => {
      if (n.stage > 0 && inDeg[n.id] === 0) errors.push(`Orphan node: ${n.id}`);
      if (n.stage < 5 && outDeg[n.id] === 0) errors.push(`Dead-end non-terminal node: ${n.id}`);
      if (n.stage === 5 && !n.isTerminalResolution) errors.push(`Stage 5 missing closure flag: ${n.id}`);
      (n.linkedTracks || []).forEach(tid => { if (!trackIds.has(tid)) errors.push(`Node ${n.id} invalid track: ${tid}`); });
      (n.linkedPitfalls || []).forEach(pid => { if (!pitfallIds.has(pid)) errors.push(`Node ${n.id} invalid pitfall: ${pid}`); });
      (n.linkedPresets || []).forEach(pr => { if (!presetIds.has(pr)) errors.push(`Node ${n.id} invalid preset: ${pr}`); });
    });

    C.TRACKS.forEach(t => {
      (t.linkedNodes || []).forEach(nid => { if (!nodeIds.has(nid)) errors.push(`Track ${t.id} invalid node: ${nid}`); });
      (t.linkedPresets || []).forEach(pr => { if (!presetIds.has(pr)) errors.push(`Track ${t.id} invalid preset: ${pr}`); });
    });

    C.PITFALLS.forEach(p => {
      (p.linkedNodes || []).forEach(nid => { if (!nodeIds.has(nid)) errors.push(`Pitfall ${p.id} invalid node: ${nid}`); });
      (p.linkedPresets || []).forEach(pr => { if (!presetIds.has(pr)) errors.push(`Pitfall ${p.id} invalid preset: ${pr}`); });
    });

    C.MATRIX_ROWS.forEach(m => {
      (m.linkedNodes || []).forEach(nid => { if (!nodeIds.has(nid)) errors.push(`Matrix ${m.id} invalid node: ${nid}`); });
      if (m.linkedPreset && !presetIds.has(m.linkedPreset)) errors.push(`Matrix ${m.id} invalid preset: ${m.linkedPreset}`);
    });

    C.LEDGER.forEach((r, idx) => {
      if (!trackIds.has(r.track)) errors.push(`Ledger[${idx}] invalid track: ${r.track}`);
      if (!nodeIds.has(r.node)) errors.push(`Ledger[${idx}] invalid node: ${r.node}`);
      if (r.preset && !presetIds.has(r.preset)) errors.push(`Ledger[${idx}] invalid preset: ${r.preset}`);
    });

    C.ORGANISMS.forEach(o => {
      if (!trackIds.has(o.track)) errors.push(`Organism ${o.id} invalid track: ${o.track}`);
      (o.primaryDrugs || []).forEach(did => { if (!drugIds.has(did)) errors.push(`Organism ${o.id} invalid primaryDrug: ${did}`); });
    });

    C.PRESETS.forEach(p => {
      if (!trackIds.has(p.track)) errors.push(`Preset ${p.id} invalid track: ${p.track}`);
      const i = p.inputs || {};
      if (!orgIds.has(i.organism)) errors.push(`Preset ${p.id} invalid organism: ${i.organism}`);
      if (!drugIds.has(i.drug)) errors.push(`Preset ${p.id} invalid drug: ${i.drug}`);
      if (!micIds.has(i.mic)) errors.push(`Preset ${p.id} invalid mic: ${i.mic}`);
      if (!methodIds.has(i.method)) errors.push(`Preset ${p.id} invalid method: ${i.method}`);
      if (!markerIds.has(i.marker)) errors.push(`Preset ${p.id} invalid marker: ${i.marker}`);
      if (!siteIds.has(i.site)) errors.push(`Preset ${p.id} invalid site: ${i.site}`);
      if (!hostIds.has(i.host)) errors.push(`Preset ${p.id} invalid host: ${i.host}`);

      const res = evaluateTriage(i);
      const last = res.activePath[res.activePath.length - 1];
      const firstNode = F.NODES.find(n => n.id === res.activePath[0]);
      if (!firstNode || firstNode.stage !== 0 || !["N27", "N28", "N29", "N30"].includes(last)) {
        errors.push(`Preset ${p.id} invalid path termination: ${res.activePath.join("->")}`);
      }
      if (!res.activePath.includes(res.primaryNodeId)) {
        errors.push(`Preset ${p.id} primaryNodeId ${res.primaryNodeId} missing from activePath`);
      }
      const rc = res.resolutionCard;
      if (!rc || !rc.regimen || !rc.dosing || !rc.labOrder || !rc.escalation || !rc.fallbackPlan) {
        errors.push(`Preset ${p.id} incomplete 5-part resolutionCard`);
      }
    });

    return {
      ok: errors.length === 0,
      errors,
      stats: {
        organisms: C.ORGANISMS.length,
        drugs: C.DRUGS.length,
        tracks: C.TRACKS.length,
        pitfalls: C.PITFALLS.length,
        matrix: C.MATRIX_ROWS.length,
        ledger: C.LEDGER.length,
        presets: C.PRESETS.length,
        nodes: F.NODES.length,
        edges: F.EDGES.length
      }
    };
  }

  window.ASTStudio.ENGINE = {
    CAT_LABELS,
    parseMicValue,
    evaluateTriage,
    buildSearchIndex,
    searchStudio,
    verifyGraphIntegrity
  };
})();
