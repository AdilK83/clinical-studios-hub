/* ============================================================================
   EUCAST vs. CLSI AST Discordance & Pitfall Resolution Studio
   Authoritative Clinical, Microbiological & Breakpoint Data Layer
   Audited against EUCAST Clinical Breakpoint Tables v16.0 (Jan 1, 2026) /
   v16.1 (Jun 24, 2026), CLSI M100 36th Edition (2026), CLSI M24S (2nd ed.),
   IDSA AMR Guidance, WHO MGIT CC/CB Catalogue, and ICMR AMRSN Surveillance
   & Diagnostic SOP Guidance (India — Tertiary & Secondary/District Care)
   ============================================================================ */
(function () {
  "use strict";
  window.ASTStudio = window.ASTStudio || {};

  const ONTOLOGY = [
    {
      code: "S",
      eucast: "Susceptible, standard dosing regimen — high likelihood of clinical success using standard EUCAST dosing table.",
      clsi: "Susceptible — inhibited by usually achievable concentrations with standard recommended dosage.",
      trap: "For P. aeruginosa (TZP, FEP, CAZ, CIP, ATM, IPM), EUCAST sets arbitrary off-scale S ≤0.001 mg/L so wild-type isolates are NEVER 'S'—always 'I'."
    },
    {
      code: "I",
      eucast: "Susceptible, INCREASED EXPOSURE — high likelihood of success when exposure is increased (high dose, extended/continuous infusion, or urinary concentration). NOT an uncertain buffer!",
      clsi: "Intermediate — lower response than S; may work at high-concentration sites (urine) or higher doses, PLUS acts as a technical buffer zone.",
      trap: "CLSI-trained clinicians routinely misread EUCAST 'I' as 'Avoid/Resistant', triggering needless escalation from TZP/FEP/CIP to carbapenems."
    },
    {
      code: "SDD",
      eucast: "Not used separately (functionally embedded into EUCAST 'I — Increased Exposure').",
      clsi: "Susceptible–Dose Dependent — efficacy strictly depends on maximal dosing/prolonged infusion (FEP 2 g q8h EI, TZP 4.5 g q6h EI, E. faecium DAP 8–12 mg/kg, CPT 600 mg q8h).",
      trap: "LIS reports frequently drop dosing footnotes; prescribing standard doses (e.g., FEP 1 g q12h) for an SDD isolate drives treatment failure."
    },
    {
      code: "ATU",
      eucast: "Area of Technical Uncertainty — MIC/zone range where assay reproducibility fails; lab MUST repeat, switch method, upgrade to R, suppress, or add explicit caveat.",
      clsi: "No formal ATU category (partially buffered by CLSI 'I' or footnotes such as cefiderocol disk zones ≤14 mm).",
      trap: "Releasing an unverified EUCAST ATU MIC (e.g., Enterobacterales TZP 16 mg/L or FDC disk 21–23 mm) without confirmatory action."
    },
    {
      code: "IE / −",
      eucast: "Insufficient Evidence (IE) or AST not recommended (−) — breakpoints intentionally withheld in v16.0/16.1 (e.g., Enterococcus daptomycin; non-E. coli IV fosfomycin removed since v14/v15; v16.1 also split Gram-neg vs Gram-pos anaerobe tables).",
      clsi: "CLSI M100 Ed36 (2026) retains E. faecium DAP SDD ≤4 and Colistin I ≤2 / R ≥4 (NO 'S' category), while removing P. aeruginosa gentamicin, restricting P. aeruginosa AMK to urine, and maintaining S. maltophilia CAZ deletion (since Ed34).",
      trap: "Extrapolating FDA or legacy pre-2024 breakpoints when EUCAST v16 lists IE or CLSI Ed36 has deleted/restricted an agent."
    }
  ];

  const ORGANISMS = [
    { id: "p_aeruginosa", group: "Pseudomonas aeruginosa", label: "Pseudomonas aeruginosa", track: "T1", gram: "GN", bpGroup: "paer", primaryDrugs: ["TZP","FEP","CAZ","MEM","IPM","CT","CZA","FDC","CIP","LVX","ATM","AMK","CST"] },

    { id: "ent_ecoli", group: "Enterobacterales (Standard)", label: "Escherichia coli", track: "T2", gram: "GN", bpGroup: "ent", isEcoli: true, primaryDrugs: ["TZP","FEP","CRO","CAZ","MEM","ETP","CZA","MVB","ATMAVI","FDC","CIP","AMK","FOF_PO","FOF_IV","NIT","TGC","ERV","CST"] },
    { id: "ent_kpneumo", group: "Enterobacterales (Standard)", label: "Klebsiella pneumoniae", track: "T2", gram: "GN", bpGroup: "ent", primaryDrugs: ["TZP","FEP","CRO","CAZ","MEM","ETP","CZA","MVB","ATMAVI","FDC","CIP","AMK","FOF_PO","FOF_IV","TGC","ERV","CST"] },
    { id: "ent_general", group: "Enterobacterales (Standard)", label: "Enterobacterales (General / Non-AmpC)", track: "T2", gram: "GN", bpGroup: "ent", primaryDrugs: ["TZP","FEP","CRO","CAZ","MEM","ETP","CZA","MVB","ATMAVI","FDC","CIP","AMK","FOF_IV","TGC","ERV","CST"] },
    { id: "salm_typhi", group: "Enterobacterales (Standard)", label: "Salmonella enterica (Typhi / Paratyphi / NTS)", track: "T2", gram: "GN", bpGroup: "salm", isSalmonella: true, primaryDrugs: ["CIP","CRO","AZM","AMP","SXT","MEM","CFZ","AMK"] },

    { id: "ampc_ecloacae", group: "Enterobacterales — AmpC Producers", label: "High-Risk AmpC: Enterobacter cloacae complex", track: "T3", gram: "GN", bpGroup: "ent", highRiskAmpC: true, primaryDrugs: ["CRO","CAZ","TZP","FEP","MEM","ETP","CIP","SXT","CZA","FDC","FOF_IV","TGC"] },
    { id: "ampc_kaerogenes", group: "Enterobacterales — AmpC Producers", label: "High-Risk AmpC: Klebsiella aerogenes (f. E. aerogenes)", track: "T3", gram: "GN", bpGroup: "ent", highRiskAmpC: true, primaryDrugs: ["CRO","CAZ","TZP","FEP","MEM","ETP","CIP","SXT","CZA","FDC","TGC"] },
    { id: "ampc_cfreundii", group: "Enterobacterales — AmpC Producers", label: "High-Risk AmpC: Citrobacter freundii complex", track: "T3", gram: "GN", bpGroup: "ent", highRiskAmpC: true, primaryDrugs: ["CRO","CAZ","TZP","FEP","MEM","ETP","CIP","SXT","CZA","FDC"] },
    { id: "ampc_smarcescens", group: "Enterobacterales — AmpC Producers", label: "Low-Risk AmpC: Serratia marcescens", track: "T3", gram: "GN", bpGroup: "ent", lowRiskAmpC: true, primaryDrugs: ["CRO","CAZ","TZP","FEP","MEM","ETP","CIP","SXT","CST","NIT"] },
    { id: "ampc_mmorganii", group: "Enterobacterales — AmpC Producers", label: "Low-Risk AmpC: Morganella morganii", track: "T3", gram: "GN", bpGroup: "ent", lowRiskAmpC: true, primaryDrugs: ["CRO","CAZ","TZP","FEP","MEM","ETP","CIP","SXT","CST","TGC","NIT"] },

    { id: "sa_mssa", group: "Staphylococcus aureus", label: "S. aureus — MSSA (Methicillin-Susceptible)", track: "T4", gram: "GP", bpGroup: "sa", primaryDrugs: ["CFZ","OXA","FOX","VAN","DAP","CPT","LZD","SXT"] },
    { id: "sa_mrsa", group: "Staphylococcus aureus", label: "S. aureus — MRSA (mecA / mecC)", track: "T4", gram: "GP", bpGroup: "sa", primaryDrugs: ["VAN","DAP","CPT","LZD","OXA","FOX","CFZ","SXT","TGC"] },
    { id: "sa_borsa", group: "Staphylococcus aureus", label: "S. aureus — BORSA / MOD-SA (mecA/C-neg, OXA-R)", track: "T4", gram: "GP", bpGroup: "sa", primaryDrugs: ["OXA","FOX","CFZ","VAN","DAP","CPT","LZD"] },
    { id: "sa_hvisa", group: "Staphylococcus aureus", label: "S. aureus — Suspected hVISA / VISA", track: "T4", gram: "GP", bpGroup: "sa", primaryDrugs: ["VAN","DAP","CPT","LZD"] },

    { id: "entc_faecalis", group: "Enterococcus spp.", label: "Enterococcus faecalis", track: "T4", gram: "GP", bpGroup: "efael", primaryDrugs: ["AMP","VAN","DAP","LZD","CRO","NIT","FOF_PO","SXT"] },
    { id: "entc_faecium", group: "Enterococcus spp.", label: "Enterococcus faecium (inc. VRE)", track: "T4", gram: "GP", bpGroup: "efaec", primaryDrugs: ["DAP","VAN","LZD","AMP","TGC","ERV","CRO"] },

    { id: "a_baumannii", group: "Non-Fermenters (CRAB & S. maltophilia)", label: "Acinetobacter baumannii complex (CRAB)", track: "T5", gram: "GN", bpGroup: "abau", primaryDrugs: ["CST","SULDUR","AMS","FDC","MEM","MIN","TGC","ERV","AMK"] },
    { id: "s_maltophilia", group: "Non-Fermenters (CRAB & S. maltophilia)", label: "Stenotrophomonas maltophilia", track: "T5", gram: "GN", bpGroup: "smalt", primaryDrugs: ["SXT","MIN","LVX","FDC","CAZ","ATMAVI","MEM","CST","TGC"] },

    { id: "myco_abscessus", group: "Mycobacteria (TB & NTM)", label: "Mycobacterium abscessus complex", track: "T7", gram: "MYCO", bpGroup: "mabsc", primaryDrugs: ["CLR","AMK","LZD","TGC","CFZ","IPM","FOX"] },
    { id: "myco_mac", group: "Mycobacteria (TB & NTM)", label: "Mycobacterium avium complex (MAC)", track: "T7", gram: "MYCO", bpGroup: "mac", primaryDrugs: ["CLR","AMK","ALIS","CFZ","LZD"] },
    { id: "myco_mtb", group: "Mycobacteria (TB & NTM)", label: "Mycobacterium tuberculosis complex (MTBC)", track: "T7", gram: "MYCO", bpGroup: "mtb", primaryDrugs: ["BDQ","LZD","MFX","CFZ","AMK"] }
  ];

  const DRUGS = [
    { id: "TZP", label: "Piperacillin-Tazobactam (TZP)", cls: "BL/BLI" },
    { id: "FEP", label: "Cefepime (FEP)", cls: "4th-Gen Cephalosporin" },
    { id: "CRO", label: "Ceftriaxone (CRO)", cls: "3rd-Gen Cephalosporin" },
    { id: "CAZ", label: "Ceftazidime (CAZ)", cls: "3rd-Gen Cephalosporin" },
    { id: "MEM", label: "Meropenem (MEM)", cls: "Carbapenem" },
    { id: "IPM", label: "Imipenem (IPM)", cls: "Carbapenem" },
    { id: "ETP", label: "Ertapenem (ETP)", cls: "Carbapenem" },
    { id: "ATM", label: "Aztreonam (ATM)", cls: "Monobactam" },
    { id: "CT", label: "Ceftolozane-Tazobactam (C/T)", cls: "Novel BL/BLI" },
    { id: "CZA", label: "Ceftazidime-Avibactam (CZA)", cls: "Novel BL/BLI" },
    { id: "MVB", label: "Meropenem-Vaborbactam (MVB)", cls: "Novel BL/BLI" },
    { id: "ATMAVI", label: "Aztreonam-Avibactam / CZA+ATM", cls: "MBL-Active BL/BLI" },
    { id: "FDC", label: "Cefiderocol (FDC)", cls: "Siderophore Cephalosporin" },
    { id: "SULDUR", label: "Sulbactam-Durlobactam (SUL-DUR)", cls: "CRAB BL/BLI" },
    { id: "AMS", label: "Ampicillin-Sulbactam (High-Dose)", cls: "BL/BLI" },
    { id: "CIP", label: "Ciprofloxacin (CIP)", cls: "Fluoroquinolone" },
    { id: "LVX", label: "Levofloxacin (LVX)", cls: "Fluoroquinolone" },
    { id: "MFX", label: "Moxifloxacin (MFX)", cls: "Fluoroquinolone" },
    { id: "AMK", label: "Amikacin (IV AMK)", cls: "Aminoglycoside" },
    { id: "ALIS", label: "Amikacin Liposomal Inhaled (ALIS)", cls: "Inhaled Aminoglycoside" },
    { id: "CST", label: "Colistin / Polymyxin E (CST)", cls: "Polymyxin" },
    { id: "FOF_PO", label: "Fosfomycin Oral (Tromethamine)", cls: "Epoxide (Oral UTI)" },
    { id: "FOF_IV", label: "Fosfomycin IV (Systemic)", cls: "Epoxide (IV)" },
    { id: "NIT", label: "Nitrofurantoin (NIT)", cls: "Urinary Agent" },
    { id: "SXT", label: "TMP-SMX (Co-trimoxazole)", cls: "Folate Antagonist" },
    { id: "TGC", label: "Tigecycline (TGC)", cls: "Glycylcycline" },
    { id: "ERV", label: "Eravacycline (ERV)", cls: "Fluorocycline" },
    { id: "MIN", label: "Minocycline (MIN)", cls: "Tetracycline" },
    { id: "OXA", label: "Oxacillin / Nafcillin (OXA)", cls: "Anti-Staph Penicillin" },
    { id: "FOX", label: "Cefoxitin (FOX — MRSA Screen)", cls: "Cephamycin" },
    { id: "CFZ", label: "Cefazolin (CFZ)", cls: "1st-Gen Cephalosporin" },
    { id: "AMP", label: "Ampicillin (AMP)", cls: "Aminopenicillin" },
    { id: "VAN", label: "Vancomycin (VAN)", cls: "Glycopeptide" },
    { id: "DAP", label: "Daptomycin (DAP)", cls: "Lipopeptide" },
    { id: "CPT", label: "Ceftaroline (CPT)", cls: "Anti-MRSA Cephalosporin" },
    { id: "LZD", label: "Linezolid (LZD)", cls: "Oxazolidinone" },
    { id: "CLR", label: "Clarithromycin / Azithromycin (CLR — NTM)", cls: "Macrolide" },
    { id: "AZM", label: "Azithromycin (AZM — S. Typhi)", cls: "Macrolide" },
    { id: "BDQ", label: "Bedaquiline (BDQ)", cls: "Diarylquinoline (TB)" },
    { id: "CFZ_MYCO", label: "Clofazimine (CFZ-NTM/TB)", cls: "Riminophenazine" }
  ];
  // Alias CFZ_MYCO cleanly if referenced as CFZ in myco primary list
  ORGANISMS.forEach(o => {
    if (o.gram === "MYCO") {
      o.primaryDrugs = o.primaryDrugs.map(d => (d === "CFZ" ? "CFZ_MYCO" : d));
    }
  });

  const MIC_LADDER = [
    { id: "LE_0.06", value: 0.06, label: "≤0.06 mg/L" },
    { id: "0.125", value: 0.125, label: "0.125 mg/L" },
    { id: "0.25", value: 0.25, label: "0.25 mg/L" },
    { id: "0.5", value: 0.5, label: "0.5 mg/L" },
    { id: "1", value: 1, label: "1 mg/L" },
    { id: "2", value: 2, label: "2 mg/L" },
    { id: "4", value: 4, label: "4 mg/L" },
    { id: "8", value: 8, label: "8 mg/L" },
    { id: "16", value: 16, label: "16 mg/L" },
    { id: "32", value: 32, label: "32 mg/L" },
    { id: "64", value: 64, label: "64 mg/L" },
    { id: "GE_128", value: 128, label: "≥128 mg/L" },
    { id: "NA_DISK", value: null, label: "Not available / Disk only" }
  ];

  const METHODS = [
    { id: "BMD", label: "Reference Broth Microdilution (ISO-BMD / ID-CAMHB)" },
    { id: "AGAR_DIL", label: "Agar Dilution (+ 25 mg/L G6P)" },
    { id: "GRADIENT", label: "Gradient Strip (Etest / MTS)" },
    { id: "DISK", label: "Disk Diffusion (Kirby-Bauer)" },
    { id: "VITEK2", label: "Automated: VITEK 2" },
    { id: "PHOENIX", label: "Automated: BD Phoenix" },
    { id: "MICROSCAN", label: "Automated: MicroScan WalkAway" }
  ];

  const MARKERS = [
    { id: "NONE", label: "None / Not Tested / Wild-Type", validGrams: ["GN", "GP", "MYCO"] },
    { id: "ESBL", label: "ESBL (blaCTX-M / SHV / TEM ± blaOXA-1)", validGrams: ["GN"] },
    { id: "KPC_WT", label: "blaKPC (Wild-Type Serine Carbapenemase)", validGrams: ["GN"] },
    { id: "KPC_OMEGA", label: "blaKPC Ω-Loop Variant (KPC-31/33 D179Y — CZA-R / MEM-S)", validGrams: ["GN"] },
    { id: "OXA48", label: "blaOXA-48-like Carbapenemase", validGrams: ["GN"] },
    { id: "MBL", label: "Metallo-β-Lactamase (blaNDM / VIM / IMP)", validGrams: ["GN"] },
    { id: "MECA", label: "mecA (Classic MRSA PBP2a)", validGrams: ["GP"] },
    { id: "MECC", label: "mecC (PBP2c — OXA-S / FOX-R / LFA-Neg MRSA)", validGrams: ["GP"] },
    { id: "VAN_AB", label: "vanA / vanB (VRE Glycopeptide Resistance)", validGrams: ["GP"] },
    { id: "ERM41_T28", label: "erm(41) Functional T28 (Inducible Macrolide R — Day 14)", validGrams: ["MYCO"] },
    { id: "ERM41_C28", label: "erm(41) Non-Functional T28C/C28 Sequevar or subsp. massiliense", validGrams: ["MYCO"] }
  ];

  const SITES = [
    { id: "BLOOD_IE", label: "Bacteremia / Endocarditis (Endovascular)" },
    { id: "PNEUMONIA_VAP", label: "Pneumonia / HAP / VAP (ELF)" },
    { id: "CNS_MENINGITIS", label: "CNS / Meningitis (CSF)" },
    { id: "BONE_PJI", label: "Bone / Prosthetic Joint (Biofilm)" },
    { id: "IAI_ABSCESS", label: "Intra-Abdominal / Deep Abscess" },
    { id: "UUTI", label: "Uncomplicated UTI (Cystitis)" },
    { id: "CUTI_PYELO", label: "Complicated UTI / Pyelonephritis" }
  ];

  const HOSTS = [
    { id: "STANDARD", label: "Standard Adult PK (CrCl 60–120)" },
    { id: "SEPTIC_SHOCK", label: "Septic Shock / Critical Illness / Hypoalbuminemia" },
    { id: "ARC", label: "Augmented Renal Clearance (ARC, CrCl >130)" },
    { id: "CRRT_HD", label: "CRRT / CVVHDF / Hemodialysis" },
    { id: "HIGH_INOCULUM", label: "High-Inoculum / Undrained Source / Hardware" }
  ];

  // ============================================================================
  // BREAKPOINT LOOKUP DATABASE (EUCAST v16.0/16.1 vs CLSI M100 Ed36 [2026] / M24S 2nd ed. / WHO)
  // Rules: { sMax, iIncMax, iMax, sddMax, rMin, atuVals, ie, noS, text, note }
  // ============================================================================
  const BREAKPOINT_DB = {
    paer: {
      TZP: {
        eucast: { sMax: 0.001, iIncMax: 16, rMin: 16.001, text: "S ≤0.001 / I ≤16 / R >16", note: "EUCAST v16 off-scale S: all wild-type P. aeruginosa are 'I' (4.5 g q6h 3–4h EI)." },
        clsi: { sMax: 16, iMax: 32, rMin: 64, text: "S ≤16 / I = 32 / R ≥64 (Ed36)", note: "Revised downward (since Ed33, retained Ed36); MIC 16 still requires extended infusion for PTA." }
      },
      FEP: {
        eucast: { sMax: 0.001, iIncMax: 8, rMin: 8.001, text: "S ≤0.001 / I ≤8 / R >8", note: "Wild-type = 'I' (2 g q8h 3h EI)." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "S ≤8 / I = 16 / R ≥32", note: "MIC 8 = CLSI S vs EUCAST I; use 2 g q8h EI." }
      },
      CAZ: {
        eucast: { sMax: 0.001, iIncMax: 8, rMin: 8.001, text: "S ≤0.001 / I ≤8 / R >8", note: "Wild-type = 'I' (2 g q8h 3h EI)." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "S ≤8 / I = 16 / R ≥32", note: "MIC 8 = CLSI S vs EUCAST I." }
      },
      ATM: {
        eucast: { sMax: 0.001, iIncMax: 16, rMin: 16.001, text: "S ≤0.001 / I ≤16 / R >16", note: "Wild-type = 'I' (2 g q6–8h EI)." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "S ≤8 / I = 16 / R ≥32", note: "MIC 16 = EUCAST I vs CLSI I." }
      },
      MEM: {
        eucast: { sMax: 2, iIncMax: 8, rMin: 8.001, cnsRMin: 2.001, text: "S ≤2 / I = 4–8 / R >8 (CNS R >2)", note: "MIC 8 = EUCAST I (2 g q8h 3h EI) except in CNS meningitis (R >2)!" },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "S ≤2 / I = 4 / R ≥8", note: "MIC 8 = CLSI R vs EUCAST I." }
      },
      IPM: {
        eucast: { sMax: 0.001, iIncMax: 4, rMin: 4.001, text: "S ≤0.001 / I ≤4 / R >4", note: "Wild-type = 'I' (1 g q6h or 500 mg q6h high exposure)." },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "S ≤2 / I = 4 / R ≥8", note: "MIC 4 = EUCAST I vs CLSI I." }
      },
      CT: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4", note: "Use 3 g q8h 3h EI for HAP/VAP; PDC Ω-loop mutation drives C/T-R." },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "S ≤4 / I = 8 / R ≥16", note: "MIC 8 = EUCAST R vs CLSI I." }
      },
      CZA: {
        eucast: { sMax: 8, rMin: 8.001, text: "S ≤8 / R >8", note: "Aligned numerically; 2.5 g q8h over 2–3h." },
        clsi: { sMax: 8, rMin: 16, text: "S ≤8 / R ≥16", note: "Aligned; no I category." }
      },
      FDC: {
        eucast: { sMax: 2, rMin: 2.001, text: "S ≤2 / R >2 (Disk ATU 20–21 mm)", note: "3-way split! EUCAST ≤2 vs CLSI ≤4 vs FDA ≤1. ID-CAMHB BMD mandatory." },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "CLSI S ≤4 / I = 8 / R ≥16 (FDA S ≤1)", note: "MIC 4 = CLSI S vs EUCAST R & FDA R!" }
      },
      CIP: {
        eucast: { sMax: 0.001, iIncMax: 0.5, rMin: 0.501, text: "S ≤0.001 / I ≤0.5 / R >0.5", note: "All wild-type = 'I' (400 mg IV q8h or 750 mg PO q12h)." },
        clsi: { sMax: 0.5, iMax: 1, rMin: 2, text: "S ≤0.5 / I = 1 / R ≥2 (Ed36)", note: "Lowered FQ breakpoints enforced in CLSI Ed36; MIC 0.5 = CLSI S vs EUCAST I; MIC 1 = CLSI I vs EUCAST R." }
      },
      LVX: {
        eucast: { sMax: 0.001, iIncMax: 2, rMin: 2.001, text: "S ≤0.001 / I ≤2 / R >2", note: "Wild-type = 'I' (750 mg q24h or 500 mg q12h)." },
        clsi: { sMax: 1, iMax: 2, rMin: 4, text: "S ≤1 / I = 2 / R ≥4 (Ed36)", note: "Lowered FQ breakpoint; MIC 2 = EUCAST I vs CLSI I." }
      },
      AMK: {
        eucast: { sMax: 16, rMin: 16.001, text: "S ≤16 (Combo/UTI only) / R >16", note: "EUCAST v16 restricts systemic aminoglycoside S to combination therapy." },
        clsi: { sMax: 16, iMax: 32, rMin: 64, urineOnly: true, text: "Urine ONLY (U): S ≤16 / I = 32 / R ≥64 (Ed36)", note: "CLSI M100 Ed36 (2026) restricts P. aeruginosa amikacin strictly to urinary isolates and REMOVED gentamicin breakpoints!" }
      },
      CST: {
        eucast: { sMax: 2, rMin: 2.001, text: "S ≤2 (Combo, ISO-BMD only) / R >2", note: "EUCAST v16 retains S ≤2 with BMD-only rule (disk, agar dilution, gradient strips & automated cards invalid; QC E. coli NCTC 13846)." },
        clsi: { noS: true, iMax: 2, rMin: 4, text: "NO 'S' · I ≤2 (BMD only) / R ≥4 (Ed36)", note: "CLSI Ed36 has NO Susceptible category for colistin/polymyxin B; BMD ONLY (disk, agar dilution, gradient strips invalid)." }
      }
    },

    ent: {
      TZP: {
        eucast: { sMax: 8, rMin: 8.001, atuVals: [16], text: "S ≤8 / R >8 (ATU = 16 mg/L)", note: "MIC 16 sits inside EUCAST ATU; avoid in invasive ESBL BSI (MERINO)." },
        clsi: { sMax: 8, sddMax: 16, rMin: 32, text: "S ≤8 / SDD = 16 / R ≥32", note: "SDD 16 requires 4.5 g q6h 3h EI or q8h 4h EI (non-ESBL only)." }
      },
      FEP: {
        eucast: { sMax: 1, iIncMax: 4, rMin: 4.001, text: "S ≤1 / I = 2–4 / R >4", note: "MIC 2 = EUCAST I vs CLSI S; MIC 8 = EUCAST R vs CLSI SDD." },
        clsi: { sMax: 2, sddMax: 8, rMin: 16, text: "S ≤2 / SDD = 4–8 / R ≥16", note: "SDD 4–8 requires 2 g q8h 3h EI; IDSA permits FEP up to MIC 8 in AmpC if ESBL is NOT identified (avoid in confirmed ESBL invasive BSI)." }
      },
      CRO: {
        eucast: { sMax: 1, iIncMax: 2, rMin: 2.001, cnsRMin: 1.001, text: "S ≤1 / I = 2 / R >2 (CNS R >1)", note: "Trap: High-risk AmpC tests S initially yet derepresses on therapy!" },
        clsi: { sMax: 1, iMax: 2, rMin: 4, text: "S ≤1 / I = 2 / R ≥4", note: "Avoid in invasive HECK-Yes AmpC or ESBL regardless of S." }
      },
      CAZ: {
        eucast: { sMax: 1, iIncMax: 4, rMin: 4.001, text: "S ≤1 / I = 2–4 / R >4", note: "MIC 4 = EUCAST I vs CLSI S." },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "S ≤4 / I = 8 / R ≥16", note: "CTX-M ESBLs may test CAZ ≤4 (false-S trap!)." }
      },
      MEM: {
        eucast: { sMax: 2, iIncMax: 8, rMin: 8.001, cnsRMin: 2.001, text: "S ≤2 / I = 4–8 / R >8 (Screen >0.125)", note: "Screen >0.125 mg/L for OXA-48/KPC/MBL! CNS meningitis R >2." },
        clsi: { sMax: 1, iMax: 2, rMin: 4, text: "S ≤1 / I = 2 / R ≥4", note: "MIC 2 = EUCAST S vs CLSI I; MIC 4–8 = EUCAST I vs CLSI R." }
      },
      ETP: {
        eucast: { sMax: 0.5, rMin: 0.501, text: "S ≤0.5 / R >0.5", note: "Most sensitive screening marker for OXA-48 & AmpC+porin loss." },
        clsi: { sMax: 0.5, iMax: 1, rMin: 2, text: "S ≤0.5 / I = 1 / R ≥2", note: "MIC 1 = EUCAST R vs CLSI I. Avoid in septic shock/hypoalbuminemia or CNS." }
      },
      CZA: {
        eucast: { sMax: 8, rMin: 8.001, text: "S ≤8 / R >8", note: "Active vs KPC-WT & OXA-48; inactive vs MBL & KPC-31/33 Ω-loop!" },
        clsi: { sMax: 8, rMin: 16, text: "S ≤8 / R ≥16", note: "Aligned; if CZA-R + MEM-S, suspect KPC Ω-loop variant." }
      },
      MVB: {
        eucast: { sMax: 8, rMin: 8.001, text: "S ≤8 / R >8", note: "Retains potent activity vs KPC-31/33 Ω-loop variants; inactive vs OXA-48/MBL." },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "S ≤4 / I = 8 / R ≥16", note: "MIC 8 = EUCAST S vs CLSI I." }
      },
      ATMAVI: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4 (EUCAST v16; added v15)", note: "Preferred for MBL-CRE (NDM/VIM/IMP); watch E. coli PBP3 YRIN/YRIK insertions." },
        clsi: { sMax: 4, rMin: 8, text: "CLSI Ed36 / FDA ≤4/4 (Verify local panel)", note: "If ATM-AVI unavailable, use simultaneous CZA + ATM + CBDE synergy." }
      },
      FDC: {
        eucast: { sMax: 2, rMin: 2.001, text: "S ≤2 / R >2 (Disk ATU 21–23 mm)", note: "MIC 4 = EUCAST R vs CLSI/FDA S! Frequent in NDM-5 producers." },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "CLSI & FDA S ≤4 / I = 8 / R ≥16", note: "ID-CAMHB BMD mandatory; watch NDM inoculum effect & PBP3 insert." }
      },
      CIP: {
        eucast: { sMax: 0.25, iIncMax: 0.5, rMin: 0.501, text: "S ≤0.25 / I = 0.5 / R >0.5", note: "MIC 0.25–0.5 often harbors single gyrA or qnr mutation (Salmonella S ≤0.06!)." },
        clsi: { sMax: 0.25, iMax: 0.5, rMin: 1, text: "S ≤0.25 / I = 0.5 / R ≥1", note: "Aligned numerically; different I definition." }
      },
      SXT: {
        eucast: { sMax: 2, iIncMax: 4, rMin: 4.001, text: "S ≤2 / I = 4 / R >4", note: "Read at 80% inhibition; immune to AmpC induction." },
        clsi: { sMax: 2, rMin: 4, text: "S ≤2/38 / R ≥4/76", note: "MIC 4 = EUCAST I vs CLSI R." }
      },
      AMK: {
        eucast: { sMax: 8, rMin: 8.001, text: "S ≤8 (Combo/UTI only) / R >8", note: "MIC 8 = EUCAST S (combo/UTI) vs CLSI I!" },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "S ≤4 / I = 8 / R ≥16 (Ed36)", note: "CLSI lowered Enterobacterales AMK S from ≤16 to ≤4 (since Ed33, retained Ed36)." }
      },
      FOF_PO: {
        eucast: { sMax: 8, rMin: 8.001, ecoliOnly: true, uutiOnly: true, text: "E. coli uUTI ONLY: S ≤8 / R >8", note: "8-fold gap vs CLSI (≤64)! Non-E. coli = NO EUCAST BP." },
        clsi: { sMax: 64, iMax: 128, rMin: 256, ecoliOnly: true, uutiOnly: true, text: "E. coli uUTI ONLY: S ≤64 / I = 128 / R ≥256", note: "Agar dilution + 25 mg/L G6P ONLY; never BMD or pyelonephritis!" }
      },
      FOF_IV: {
        eucast: { sMax: 8, rMin: 8.001, ecoliOnly: true, text: "v16: E. coli UTI-origin ONLY S ≤8; Non-E. coli REMOVED", note: "EUCAST (since v14/v15, maintained v16) removed legacy ≤32 BP for K. pneumoniae/Enterobacter (fosA)!" },
        clsi: { ie: true, text: "IE — No CLSI IV Fosfomycin Breakpoint", note: "CLSI M100 Ed36 does not publish IV fosfomycin breakpoints." }
      },
      NIT: {
        eucast: { sMax: 64, rMin: 64.001, ecoliOnly: true, uutiOnly: true, text: "E. coli uUTI ONLY: S ≤64 / R >64", note: "Strictly uncomplicated lower UTI only." },
        clsi: { sMax: 32, iMax: 64, rMin: 128, uutiOnly: true, text: "uUTI ONLY: S ≤32 / I = 64 / R ≥128", note: "MIC 64 = EUCAST S vs CLSI I." }
      },
      TGC: {
        eucast: { sMax: 0.5, rMin: 0.501, ecoliOnly: true, text: "E. coli/C. koseri S ≤0.5 / R >0.5; Other Ent = IE", note: "4-fold lower than FDA (≤2). Never BSI/UTI monotherapy!" },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "No CLSI BP · FDA Ent: S ≤2 / I = 4 / R ≥8", note: "FDA boxed warning for excess mortality in bacteremia/VAP." }
      },
      ERV: {
        eucast: { sMax: 0.5, rMin: 0.501, ecoliOnly: true, text: "E. coli S ≤0.5 / R >0.5; Non-E. coli = IE", note: "Same high Vd / low serum-urine PK caveat as tigecycline." },
        clsi: { sMax: 0.5, susceptibleOnly: true, text: "No CLSI BP · FDA Ent: S ≤0.5 (S-only; no I/R)", note: "Susceptible-only FDA cutoff (no I/R defined above 0.5); avoid monotherapy in bacteremia or UTI." }
      },
      CST: {
        eucast: { sMax: 2, rMin: 2.001, text: "S ≤2 (Combo, ISO-BMD only) / R >2", note: "ISO-BMD untreated polystyrene without Tween-80 ONLY (disk, agar dilution, gradient strips invalid; QC NCTC 13846)." },
        clsi: { noS: true, iMax: 2, rMin: 4, text: "NO 'S' · I ≤2 (BMD only) / R ≥4 (Ed36)", note: "CLSI Ed36 I-only warns of dismal monotherapy efficacy and nephrotoxicity; BMD ONLY." }
      }
    },

    salm: {
      CIP: {
        eucast: { sMax: 0.06, rMin: 0.12, text: "Salmonella ONLY: S ≤0.06 / R >0.06 (Pefloxacin 5 µg screen!)", note: "EUCAST v16 has NO 'I' category for Salmonella CIP! Never apply generic Enterobacterales S ≤0.25." },
        clsi: { sMax: 0.06, iMax: 0.5, rMin: 1, text: "Salmonella ONLY: S ≤0.06 / I = 0.12–0.5 / R ≥1 (Ed36)", note: "Pefloxacin 5 µg disk is preferred surrogate for gyrA/qnr; ICMR AMRSN shows >95% FQ non-susceptibility in Indian S. Typhi!" }
      },
      CRO: {
        eucast: { sMax: 1, iIncMax: 2, rMin: 2.001, text: "S ≤1 / I = 2 / R >2", note: "ICMR AMRSN shows high preserved susceptibility (~95–99%) in India, but monitor regional XDR/ESBL S. Typhi clusters!" },
        clsi: { sMax: 1, iMax: 2, rMin: 4, text: "S ≤1 / I = 2 / R ≥4 (Ed36)", note: "Preferred IV empirical therapy for hospitalized enteric fever in India (watch XDR blaCTX-M-15 clusters)." }
      },
      AZM: {
        eucast: { sMax: 16, rMin: 16.001, text: "S. Typhi ECOFF/Guidance: WT ≤16 / Non-WT >16", note: "EUCAST provides ECOFF-based S. Typhi guidance only (not NTS); watch acrB R717Q MIC creep!" },
        clsi: { sMax: 16, rMin: 32, text: "S. Typhi ONLY: S ≤16 / R ≥32 (Disk ≥13 mm, Ed36)", note: "Preferred oral therapy for uncomplicated enteric fever in India; do NOT extrapolate to invasive NTS." }
      },
      AMP: {
        eucast: { sMax: 8, rMin: 8.001, text: "S ≤8 / R >8", note: "Historical MDR marker (AMP/CHL/SXT) has partially re-emerged as S in many Indian regions — verify AST." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "S ≤8 / I = 16 / R ≥32", note: "Usable only if confirmed susceptible on AST." }
      },
      SXT: {
        eucast: { sMax: 2, iIncMax: 4, rMin: 4.001, text: "S ≤2 / I = 4 / R >4", note: "Check AST before use; read at 80% inhibition." },
        clsi: { sMax: 2, rMin: 4, text: "S ≤2/38 / R ≥4/76", note: "Oral option when confirmed S." }
      },
      MEM: {
        eucast: { sMax: 2, iIncMax: 8, rMin: 8.001, text: "S ≤2 / I = 4–8 / R >8", note: "Reserve strictly for confirmed XDR (CRO-R + FQ-R) or AZM-R complicated enteric fever." },
        clsi: { sMax: 1, iMax: 2, rMin: 4, text: "S ≤1 / I = 2 / R ≥4", note: "Reserve for XDR S. Typhi only." }
      }
    },

    sa: {
      OXA: {
        eucast: { sMax: 2, rMin: 2.001, text: "S ≤2 / R >2 (2% NaCl, ≤35°C, 24h)", note: "Oxacillin misses mecC MRSA — always verify with cefoxitin!" },
        clsi: { sMax: 2, rMin: 4, text: "S ≤2 / R ≥4 (Cefoxitin preferred screen)", note: "OXA-R + FOX-S + mecA/C-neg = BORSA / MOD-SA." }
      },
      FOX: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4 (Disk 30 µg <22 mm = R)", note: "Superior inducer for both mecA and mecC." },
        clsi: { sMax: 4, rMin: 8, text: "S ≤4 / R ≥8 (Disk 30 µg ≤21 mm = R)", note: "Gold-standard phenotypic screen for MRSA." }
      },
      CFZ: {
        eucast: { sMax: 2, rMin: 2.001, text: "Inferred from Cefoxitin S (MSSA only)", note: "Watch Cefazolin Inoculum Effect (CzIE) in high-inoculum MSSA IE/abscess!" },
        clsi: { sMax: 2, rMin: 4, text: "Inferred from Cefoxitin/Oxacillin S (MSSA)", note: "blaZ Type A/C can jump cefazolin MIC ≥16 at 10^7 CFU/mL." }
      },
      VAN: {
        eucast: { sMax: 2, rMin: 2.001, text: "S ≤2 / R >2 (No I category)", note: "MIC 4 (VISA) = EUCAST R vs CLSI I. At MIC 2, AUC/MIC ≥400 causes AKI!" },
        clsi: { sMax: 2, iMax: 8, rMin: 16, text: "S ≤2 / I = 4–8 (VISA) / R ≥16", note: "Etest reads 0.5–1 log2 higher than BMD; check BMD & hVISA PAP-AUC." }
      },
      DAP: {
        eucast: { sMax: 1, rMin: 1.001, text: "S ≤1 / R >1 (Ca²⁺ 50 mg/L BMD)", note: "ABSOLUTELY CONTRAINDICATED in pneumonia (surfactant inactivation)." },
        clsi: { sMax: 1, susceptibleOnly: true, text: "S ≤1 / NS >1 (S-only; no I/R, no disk BP)", note: "Susceptible-only CLSI cutoff (MIC >1 = Non-Susceptible, no R defined); dose 8–10 (up to 12) mg/kg in MRSA BSI/IE." }
      },
      CPT: {
        eucast: { sMax: 1, rMin: 1.001, text: "v16 Binary: S ≤1 / R >1", note: "MIC 2–4 = EUCAST R vs CLSI SDD! Active against MRSA PBP2a." },
        clsi: { sMax: 1, sddMax: 4, rMin: 8, text: "S ≤1 / SDD = 2–4 / R ≥8 (Ed36)", note: "CLSI SDD requires 600 mg IV q8h over 2h." }
      },
      LZD: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4", note: "Check optrA/cfr if MIC ≥4; TDM trough 2–7 mg/L if >14 days." },
        clsi: { sMax: 4, rMin: 8, text: "S ≤4 / R ≥8", note: "Read at 80% inhibition for pinpoint trailing; preferred over DAP in MRSA VAP." }
      },
      SXT: {
        eucast: { sMax: 2, iIncMax: 4, rMin: 4.001, text: "S ≤2 / I = 4 / R >4", note: "Oral option for skin/soft tissue; avoid monotherapy in MRSA IE/bacteremia." },
        clsi: { sMax: 2, rMin: 4, text: "S ≤2/38 / R ≥4/76", note: "MIC 4 = EUCAST I vs CLSI R." }
      },
      TGC: {
        eucast: { sMax: 0.5, rMin: 0.501, text: "S ≤0.5 / R >0.5", note: "Avoid monotherapy in MRSA bacteremia." },
        clsi: { sMax: 0.5, susceptibleOnly: true, text: "No CLSI BP · FDA S ≤0.5 (S-only; no I/R)", note: "Susceptible-only FDA cutoff (no I/R defined); low serum Cmax & FDA mortality warning." }
      }
    },

    efael: {
      AMP: {
        eucast: { sMax: 4, iIncMax: 8, rMin: 8.001, text: "S ≤4 / I = 8 / R >8", note: "Pair AMP + CRO for E. faecalis IE (dual-PBP saturation even in HLAR!)." },
        clsi: { sMax: 8, rMin: 16, text: "S ≤8 / R ≥16", note: "MIC 8 = EUCAST I vs CLSI S." }
      },
      VAN: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4 (Full 24h read)", note: "24h incubation mandatory to catch inducible vanB VRE." },
        clsi: { sMax: 4, iMax: 16, rMin: 32, text: "S ≤4 / I = 8–16 / R ≥32", note: "MIC 8–16 = EUCAST R vs CLSI I." }
      },
      DAP: {
        eucast: { ie: true, text: "IE — No EUCAST Breakpoint (AST discouraged)", note: "EUCAST cites ECOFF overlap & Ca²⁺-BMD variability." },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "S ≤2 / I = 4 / R ≥8 (Ca²⁺ 50 mg/L)", note: "CLSI S ≤2 vs EUCAST IE." }
      },
      LZD: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4", note: "Watch transferable optrA/poxtA/cfr." },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "S ≤2 / I = 4 / R ≥8", note: "MIC 4 = EUCAST S vs CLSI I!" }
      },
      NIT: {
        eucast: { sMax: 64, rMin: 64.001, uutiOnly: true, text: "uUTI ONLY: S ≤64 / R >64", note: "Lower urinary tract cystitis only." },
        clsi: { sMax: 32, iMax: 64, rMin: 128, uutiOnly: true, text: "uUTI ONLY: S ≤32 / I = 64 / R ≥128", note: "MIC 64 = EUCAST S vs CLSI I." }
      },
      FOF_PO: {
        eucast: { ie: true, text: "IE — No EUCAST Enterococcus BP", note: "EUCAST restricts oral FOF to E. coli uUTI." },
        clsi: { sMax: 64, iMax: 128, rMin: 256, uutiOnly: true, text: "E. faecalis uUTI ONLY: S ≤64 / I = 128 / R ≥256", note: "Agar dilution + G6P; uUTI only." }
      }
    },

    efaec: {
      AMP: {
        eucast: { sMax: 4, iIncMax: 8, rMin: 8.001, text: "S ≤4 / I = 8 / R >8", note: "Most hospital E. faecium are AMP-R via PBP5 mutations." },
        clsi: { sMax: 8, rMin: 16, text: "S ≤8 / R ≥16", note: "If AMP-R, do not use β-lactam monotherapy." }
      },
      VAN: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4 (24h read)", note: "vanB may read 4–8 at 18h; never use teicoplanin monotherapy for vanB!" },
        clsi: { sMax: 4, iMax: 16, rMin: 32, text: "S ≤4 / I = 8–16 / R ≥32", note: "MIC 8–16 = EUCAST R vs CLSI I." }
      },
      DAP: {
        eucast: { ie: true, text: "IE — Insufficient Evidence (NO EUCAST BP)", note: "Major divergence! EUCAST discourages routine testing." },
        clsi: { sddMax: 4, rMin: 8, noS: true, text: "NO 'S' · SDD ≤4 (8–12 mg/kg) / R ≥8", note: "MIC 3–4 often harbors liaFSR → combine DAP 10–12 mg/kg + β-lactam!" }
      },
      LZD: {
        eucast: { sMax: 4, rMin: 4.001, text: "S ≤4 / R >4", note: "Check optrA/poxtA/cfr; TDM trough 2–7 mg/L if prolonged." },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "S ≤2 / I = 4 / R ≥8", note: "MIC 4 = EUCAST S vs CLSI I!" }
      },
      TGC: {
        eucast: { sMax: 0.25, rMin: 0.251, text: "S ≤0.25 / R >0.25", note: "Do not use monotherapy for VRE bacteremia." },
        clsi: { sMax: 0.25, susceptibleOnly: true, text: "No CLSI BP · FDA S ≤0.25 (VSE, S-only; no I/R)", note: "Susceptible-only FDA cutoff (no I/R defined); low serum Cmax, cIAI/soft tissue adjunct only." }
      },
      ERV: {
        eucast: { sMax: 0.125, rMin: 0.126, text: "S ≤0.125 / R >0.125", note: "Avoid monotherapy in VRE BSI/UTI." },
        clsi: { sMax: 0.06, susceptibleOnly: true, text: "No CLSI BP · FDA S ≤0.06 (cIAI, S-only; no I/R)", note: "Susceptible-only FDA cutoff (no I or R category defined above 0.06); cIAI only." }
      }
    },

    abau: {
      MEM: {
        eucast: { sMax: 2, iIncMax: 8, rMin: 8.001, cnsRMin: 2.001, text: "S ≤2 / I = 4–8 / R >8", note: "MIC 8 = EUCAST I vs CLSI R." },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "S ≤2 / I = 4 / R ≥8", note: "In CRAB, carbapenem is paired with SUL-DUR for PBP synergy." }
      },
      CST: {
        eucast: { sMax: 2, rMin: 2.001, text: "S ≤2 (Combo, ISO-BMD only) / R >2", note: "ISO-BMD untreated polystyrene ONLY (disk, agar dilution, gradient strips & automated panels invalid); never CRAB monotherapy." },
        clsi: { noS: true, iMax: 2, rMin: 4, text: "NO 'S' · I ≤2 (BMD only) / R ≥4 (Ed36)", note: "CLSI Ed36 I-only reflects high heteroresistance, mortality & AKI; BMD ONLY." }
      },
      SULDUR: {
        eucast: { ie: true, text: "No Official EUCAST v16 BP Yet (IE)", note: "EUCAST evaluation pending; IDSA preferred CRAB agent (INACTIVE against NDM-CRAB!)." },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "CLSI Ed36: S ≤4/4 / I = 8/4 / R ≥16/4", note: "1 g/1 g q6h 3h EI + carbapenem. Durlobactam inhibits OXA-23/24/58 & ADC ONLY — INACTIVE against NDM-CRAB (~15–25% of Indian CRAB)!" }
      },
      AMS: {
        eucast: { ie: true, text: "No EUCAST Acinetobacter BP", note: "High-dose sulbactam (9 g/day = 27 g/day AMS EI) still used in combo for CRAB." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "S ≤8/4 / I = 16/8 / R ≥32/16", note: "IDSA 2024: high-dose AMS EI retains PBP1/3 activity even at MIC 16–32 in combo." }
      },
      FDC: {
        eucast: { ie: true, text: "No Clinical BP (PK/PD Cutoff ≤2, Disk ≥17 mm)", note: "CREDIBLE-CR heteroresistance mortality signal — salvage combo only!" },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "CLSI S ≤4 / I = 8 / R ≥16 (FDA S ≤1!)", note: "3-way split (CLSI ≤4 vs PK/PD ≤2 vs FDA ≤1). ID-CAMHB BMD only." }
      },
      MIN: {
        eucast: { ie: true, text: "No EUCAST Acinetobacter BP", note: "Use high-dose 200 mg IV q12h in CRAB combination." },
        clsi: { sMax: 4, iMax: 8, rMin: 16, text: "S ≤4 / I = 8 / R ≥16", note: "Standard 100 mg q12h underdoses MIC 2–4; give 200 mg IV q12h." }
      },
      TGC: {
        eucast: { ie: true, text: "IE — No EUCAST CRAB BP", note: "No clinical BP anywhere; high-dose 200→100 mg q12h combo only if forced." },
        clsi: { ie: true, text: "No CLSI or FDA CRAB Breakpoint", note: "Never monotherapy in CRAB bacteremia/VAP." }
      },
      ERV: {
        eucast: { ie: true, text: "IE — No EUCAST CRAB BP", note: "ECOFF-only evaluation; combo salvage." },
        clsi: { ie: true, text: "No CLSI or FDA CRAB Breakpoint", note: "2–4× lower MICs than TGC, yet lacks official breakpoints." }
      },
      AMK: {
        eucast: { sMax: 8, rMin: 8.001, text: "S ≤8 (Combo/UTI) / R >8", note: "MIC 16 = EUCAST R vs CLSI S." },
        clsi: { sMax: 16, iMax: 32, rMin: 64, text: "S ≤16 / I = 32 / R ≥64", note: "Never monotherapy for CRAB pneumonia/BSI." }
      }
    },

    smalt: {
      SXT: {
        eucast: { sMax: 0.001, iIncMax: 4, rMin: 4.001, text: "S ≤0.001 / I ≤4 / R >4", note: "MIC 4 = EUCAST I vs CLSI R! Read BMD at 80% inhibition (ignore trailing)." },
        clsi: { sMax: 2, rMin: 4, text: "S ≤2/38 / R ≥4/76", note: "Dose 8–12 mg/kg/day TMP in combination for moderate-to-severe disease." }
      },
      MIN: {
        eucast: { ie: true, text: "No EUCAST v16 S. maltophilia BP", note: "EUCAST omits minocycline." },
        clsi: { sMax: 1, iMax: 2, rMin: 4, text: "CLSI Ed36 (since Ed34): S ≤1 / I = 2 / R ≥4!", note: "Lowered from legacy ≤4! Legacy panels calling MIC 2–4 'S' are WRONG." }
      },
      LVX: {
        eucast: { ie: true, text: "No EUCAST v16 S. maltophilia BP (IE)", note: "High commercial AST error & rapid smeDEF efflux selection." },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "S ≤2 / I = 4 / R ≥8 (Ed36)", note: "IDSA guidance: do NOT use as monotherapy in moderate-to-severe infection." }
      },
      FDC: {
        eucast: { ie: true, text: "No Clinical BP (PK/PD Disk ≥20 mm ≈ ≤0.5)", note: "ID-CAMHB BMD required." },
        clsi: { sMax: 1, susceptibleOnly: true, text: "CLSI Ed36: S ≤1 (S-only; no I/R defined)", note: "Susceptible-only CLSI cutoff (MIC >1 = Non-Susceptible, no I/R defined); pair in combination for severe S. maltophilia." }
      },
      CAZ: {
        eucast: { ie: true, text: "No EUCAST BP — Do NOT Use", note: "Chromosomal L1 MBL + L2 β-lactamase." },
        clsi: { ie: true, text: "DELETED (CLSI Ed34–36)!", note: "Ceftazidime removed entirely; suppress legacy panels and use CZA + ATM." }
      },
      ATMAVI: {
        eucast: { ie: true, text: "No Formal BP (PK/PD ≤4 mg/L)", note: "IDSA 2024 preferred combo: CZA + ATM neutralizes L2 while resisting L1 MBL!" },
        clsi: { ie: true, text: "No Formal BP (IDSA 2024 Preferred CZA+ATM)", note: "Confirm ATM MIC ≤4 with avibactam via broth disk elution if available." }
      },
      TGC: {
        eucast: { ie: true, text: "IE — No Breakpoint", note: "smeDEF efflux reduces activity; avoid BSI monotherapy." },
        clsi: { ie: true, text: "No CLSI or FDA Breakpoint", note: "Salvage combination consideration only." }
      }
    },

    mabsc: {
      CLR: {
        eucast: { sMax: 2, iMax: 4, rMin: 8, text: "Follows CLSI M24S (2nd ed.): S ≤2 / I = 4 / R ≥8 (Day 14!)", note: "MANDATORY 14-day incubation + erm(41) T28 vs T28C/massiliense sequencing! Functional T28 compromises BOTH CLR & AZM as active core drugs." },
        clsi: { sMax: 2, iMax: 4, rMin: 8, text: "CLSI M24S (2nd ed.): S ≤2 / I = 4 / R ≥8 (Day 3 & Day 14)", note: "Day-3 S flips to Day-14 R in functional erm(41) T28 (even though AZM induces erm(41) less strongly in vitro, neither is counted as an active core drug!)." }
      },
      AMK: {
        eucast: { sMax: 16, iMax: 32, rMin: 64, text: "CLSI M24S: IV S ≤16 / I = 32 / R ≥64", note: "Check rrs A1408G for high-level R (≥64)." },
        clsi: { sMax: 16, iMax: 32, rMin: 64, text: "CLSI M24S: IV S ≤16 / I = 32 / R ≥64", note: "Core IV backbone in multi-drug M. abscessus induction." }
      },
      LZD: {
        eucast: { sMax: 8, iMax: 16, rMin: 32, text: "CLSI M24S: S ≤8 / I = 16 / R ≥32", note: "Monitor CBC/neuropathy/TDM trough 2–7 mg/L." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "CLSI M24S: S ≤8 / I = 16 / R ≥32", note: "Clinical correlation limited; use within ≥3-drug regimen." }
      },
      IPM: {
        eucast: { sMax: 4, iMax: 16, rMin: 32, text: "CLSI M24S: S ≤4 / I = 8–16 / R ≥32", note: "Thermal instability in broth — read carefully at Day 3–5." },
        clsi: { sMax: 4, iMax: 16, rMin: 32, text: "CLSI M24S: S ≤4 / I = 8–16 / R ≥32", note: "Often preferred IV β-lactam alongside amikacin." }
      },
      FOX: {
        eucast: { sMax: 16, iMax: 64, rMin: 128, text: "CLSI M24S: S ≤16 / I = 32–64 / R ≥128", note: "High-dose 12 g/day IV in divided doses; monitor neutropenia." },
        clsi: { sMax: 16, iMax: 64, rMin: 128, text: "CLSI M24S: S ≤16 / I = 32–64 / R ≥128", note: "Alternative IV β-lactam backbone." }
      },
      TGC: {
        eucast: { ie: true, text: "No Validated Clinical BP (MIC ≤1 typical WT)", note: "Unvalidated BP; high-GI toxicity; omadacycline is oral alternative." },
        clsi: { ie: true, text: "No CLSI M24S Breakpoint", note: "Report MIC only without S/I/R category." }
      },
      CFZ_MYCO: {
        eucast: { ie: true, text: "No Validated Clinical BP (Synergy w/ AMK)", note: "No M24S BP; monitor QTc and skin discoloration." },
        clsi: { ie: true, text: "No CLSI M24S Breakpoint", note: "Core oral companion agent in M. abscessus." }
      }
    },

    mac: {
      CLR: {
        eucast: { sMax: 8, iMax: 16, rMin: 32, text: "CLSI M24S: S ≤8 / I = 16 / R ≥32", note: "Surrogate for azithromycin; check rrl 2058/2059." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "CLSI M24S: S ≤8 / I = 16 / R ≥32", note: "NEVER act on rifampin/ethambutol MICs in MAC!" }
      },
      AMK: {
        eucast: { sMax: 16, iMax: 32, rMin: 64, text: "IV AMK: S ≤16 / I = 32 / R ≥64", note: "Route-specific! Do NOT apply IV R ≥64 to disqualify inhaled ALIS!" },
        clsi: { sMax: 16, iMax: 32, rMin: 64, text: "CLSI M24S IV: S ≤16 / I = 32 / R ≥64", note: "For ALIS inhaled liposomal amikacin, S is ≤64!" }
      },
      ALIS: {
        eucast: { sMax: 64, rMin: 128, text: "ALIS Inhaled: S ≤64 / R ≥128", note: "Route-dependent MAC breakpoint: MIC 64 = ALIS S vs IV AMK R!" },
        clsi: { sMax: 64, rMin: 128, text: "CLSI M24S ALIS: S ≤64 / R ≥128", note: "High bronchial concentration overcomes MIC 32–64 (rrs WT)." }
      },
      LZD: {
        eucast: { sMax: 8, iMax: 16, rMin: 32, text: "CLSI M24S (Limited Validation): S ≤8", note: "Secondary agent only when macrolide-R." },
        clsi: { sMax: 8, iMax: 16, rMin: 32, text: "CLSI M24S: S ≤8 / I = 16 / R ≥32", note: "Limited outcome correlation in MAC." }
      },
      CFZ_MYCO: {
        eucast: { ie: true, text: "No Validated MAC Breakpoint", note: "Companion agent in refractory/macrolide-R MAC." },
        clsi: { ie: true, text: "No CLSI M24S MAC Breakpoint", note: "Report MIC only if tested." }
      }
    },

    mtb: {
      BDQ: {
        eucast: { sMax: 1, rMin: 1.001, text: "WHO MGIT CC = 1.0 mg/L", note: "Rv0678 mutations straddle 0.5–2.0 mg/L CC & cause CFZ cross-resistance!" },
        clsi: { sMax: 1, rMin: 2, text: "CLSI M24S aligns WHO MGIT CC = 1.0", note: "Solid LJ unvalidated for BDQ; pair MGIT with WHO WGS/tNGS catalogue." }
      },
      LZD: {
        eucast: { sMax: 1, rMin: 1.001, text: "WHO MGIT CC = 1.0 mg/L", note: "Check rplC C154R / rrl; TDM trough <2 mg/L for prolonged BPaLM." },
        clsi: { sMax: 1, rMin: 2, text: "CLSI M24S aligns WHO MGIT CC = 1.0", note: "Core Group A MDR-TB drug." }
      },
      MFX: {
        eucast: { sMax: 0.25, iIncMax: 1, rMin: 1.001, text: "WHO MGIT CC = 0.25 / Clinical BP (CB) = 1.0", note: "MIC 0.5–1.0 = Low-level R (high-dose MFX 800 mg/day may retain activity)." },
        clsi: { sMax: 0.25, iMax: 1, rMin: 2, text: "MGIT CC 0.25 / CB 1.0 mg/L", note: "Distinguish CC (ECOFF-like) vs Clinical Breakpoint (PK/PD)!" }
      },
      CFZ_MYCO: {
        eucast: { sMax: 1, rMin: 1.001, text: "WHO MGIT CC = 1.0 mg/L", note: "Shares Rv0678 efflux cross-resistance with bedaquiline!" },
        clsi: { sMax: 1, rMin: 2, text: "WHO MGIT CC = 1.0 mg/L", note: "Liquid MGIT only." }
      },
      AMK: {
        eucast: { sMax: 1, rMin: 1.001, text: "WHO MGIT CC = 1.0 mg/L", note: "Check rrs A1401G (high-level) vs eis promoter (low-level kanamycin)." },
        clsi: { sMax: 1, rMin: 2, text: "WHO MGIT CC = 1.0 mg/L", note: "Group C reserve agent." }
      }
    }
  };

  // ============================================================================
  // INTRINSIC RESISTANCE & SPECTRUM GUARDRAIL MATRIX
  // ============================================================================
  const INTRINSIC_R = {
    p_aeruginosa: { ETP: "Intrinsic resistance (OprD/efflux)", CRO: "Intrinsic resistance (AmpC + efflux)", TGC: "Intrinsic resistance (MexXY-OprM efflux)", ERV: "Intrinsic resistance (Mex efflux)", SXT: "Intrinsic resistance (efflux)", NIT: "Intrinsic resistance", FOF_PO: "No validated oral UTI activity", VAN: "Gram-negative outer membrane excludes glycopeptides", DAP: "Gram-negative outer membrane", LZD: "Gram-negative efflux", OXA: "Gram-negative", CFZ: "Gram-negative", CPT: "No antipseudomonal activity", AMP: "Intrinsic resistance" },
    ent_ecoli: { VAN: "Gram-negative outer membrane", DAP: "Gram-negative outer membrane", LZD: "Gram-negative efflux", OXA: "Gram-negative", CLR: "Gram-negative outer membrane", BDQ: "Mycobacterial ATP synthase specific" },
    ent_kpneumo: { AMP: "Intrinsic SHV-1 chromosomal penicillinase", VAN: "Gram-negative outer membrane", DAP: "Gram-negative outer membrane", LZD: "Gram-negative efflux", OXA: "Gram-negative" },
    salm_typhi: { CFZ: "IN VIVO FAILURE TRAP — 1st/2nd-gen cephalosporins may test 'S' in vitro against Salmonella yet FAIL clinically (CLSI/EUCAST mandatory suppression)!", FOX: "IN VIVO FAILURE TRAP — Cephamycins fail clinically against intracellular Salmonella despite in vitro 'S'!", AMK: "IN VIVO FAILURE TRAP — Aminoglycosides penetrate poorly into intracellular macrophage niches and FAIL in Salmonella despite in vitro 'S'!", VAN: "Gram-negative outer membrane", DAP: "Gram-negative outer membrane", LZD: "Gram-negative efflux", OXA: "Gram-negative" },
    ampc_smarcescens: { CST: "Intrinsic polymyxin resistance (arnBCADTEF lipid A modification!)", NIT: "Intrinsic resistance", AMP: "Intrinsic resistance", CFZ: "Intrinsic AmpC resistance", VAN: "Gram-negative", DAP: "Gram-negative" },
    ampc_mmorganii: { CST: "Intrinsic polymyxin resistance (lipid A modification!)", NIT: "Intrinsic resistance", TGC: "Intrinsic low-level efflux resistance (Morganellaceae)", AMP: "Intrinsic resistance", CFZ: "Intrinsic resistance", VAN: "Gram-negative", DAP: "Gram-negative" },
    ampc_ecloacae: { AMP: "Intrinsic AmpC", CFZ: "Intrinsic AmpC", VAN: "Gram-negative", DAP: "Gram-negative" },
    ampc_kaerogenes: { AMP: "Intrinsic AmpC", CFZ: "Intrinsic AmpC", VAN: "Gram-negative", DAP: "Gram-negative" },
    ampc_cfreundii: { AMP: "Intrinsic AmpC", CFZ: "Intrinsic AmpC", VAN: "Gram-negative", DAP: "Gram-negative" },
    sa_mssa: { ATM: "Zero Gram-positive PBP affinity", CST: "Zero Gram-positive activity", FDC: "Zero Gram-positive activity", SULDUR: "Acinetobacter-specific" },
    sa_mrsa: { ATM: "Zero Gram-positive affinity", CST: "Zero Gram-positive activity", FDC: "Zero Gram-positive activity", TZP: "MRSA PBP2a resists all β-lactams except ceftaroline/ceftobiprole", MEM: "MRSA PBP2a resists carbapenems", FEP: "MRSA PBP2a resists cefepime", CRO: "MRSA PBP2a resists ceftriaxone", CFZ: "MRSA PBP2a resists cefazolin" },
    entc_faecalis: { CRO: "Intrinsic resistance as monotherapy (only used WITH ampicillin for dual-PBP IE synergy!)", CAZ: "Intrinsic cephalosporin resistance (PBP5)", FEP: "Intrinsic cephalosporin resistance", CFZ: "Intrinsic cephalosporin resistance", SXT: "Intrinsic IN VIVO resistance (exogenous folate scavenging even if in vitro S!)", CST: "Zero Gram-positive activity", ATM: "Zero Gram-positive activity", FDC: "Zero Gram-positive activity" },
    entc_faecium: { CRO: "Intrinsic cephalosporin resistance (PBP5)", CAZ: "Intrinsic cephalosporin resistance", FEP: "Intrinsic cephalosporin resistance", CFZ: "Intrinsic cephalosporin resistance", SXT: "Intrinsic IN VIVO resistance (exogenous folate scavenging)", CST: "Zero Gram-positive activity", ATM: "Zero Gram-positive activity" },
    a_baumannii: { ETP: "Intrinsic resistance", ATM: "Intrinsic resistance", ATMAVI: "Intrinsic aztreonam resistance — ATM-AVI / CZA+ATM is INACTIVE against NDM-CRAB!", NIT: "Intrinsic resistance", FOF_PO: "Intrinsic resistance", FOF_IV: "Intrinsic resistance", VAN: "Gram-negative", DAP: "Gram-negative", LZD: "Gram-negative" },
    s_maltophilia: { MEM: "Intrinsic resistance — chromosomal L1 metallo-β-lactamase!", IPM: "Intrinsic resistance — chromosomal L1 MBL!", ETP: "Intrinsic resistance — chromosomal L1 MBL!", TZP: "Intrinsic resistance (L1 + L2 β-lactamases)", FEP: "Intrinsic resistance (L1 + L2)", CRO: "Intrinsic resistance (L1 + L2)", AMK: "Intrinsic resistance (AAC(6')-Iz + efflux)", CST: "Unreliable / intrinsically resistant; EUCAST & CLSI advise against testing", VAN: "Gram-negative", DAP: "Gram-negative" }
  };

  // ============================================================================
  // INDIAN / ICMR AMRSN EPIDEMIOLOGY, LAB SOP & STEWARDSHIP CONTEXT LAYER
  // ============================================================================
  const ICMR_CONTEXT = {
    labStandardNote: "ICMR Network Practice: The 3rd Edition (2026) ICMR AMRSN Bacteriology SOP standardizes antimicrobial panels and interpretation on CLSI M100 (Ed36, 2026) across network sites; because individual referral or hospital laboratories outside a unified SOP may apply CLSI, EUCAST v16, or differing commercial panels, always verify the breakpoint standard on transferred reports.",
    surveillanceCaveat: "Tertiary ICU vs. Community/OPD Caution: ICMR AMRSN data primarily reflect tertiary & expanded secondary/district referral hospitals (enriched for prior antibiotic exposure). Do NOT reflexively extrapolate ICU carbapenem resistance to uncomplicated community/OPD infections!",
    byTrack: {
      T1: {
        headline: "ICMR AMRSN (India) — P. aeruginosa Tertiary vs. OPD Stratification",
        summary: "Retains better baseline susceptibility than CRAB or K. pneumoniae (especially in OPD/ward samples), yet ICU VAP/BSI shows substantial carbapenem & BL/BLI resistance (including VIM/NDM MBLs). CLSI Ed36 adoption in the 3rd Ed. (2026) ICMR AMRSN Bacteriology SOP mandates suppressing systemic gentamicin & restricting amikacin to urine.",
        stewardship: "Use high-dose extended-infusion TZP/FEP/CAZ when susceptible (avoid knee-jerk carbapenem escalation); confirm MBL status before C/T or CZA in Indian ICU DTR-P. aeruginosa."
      },
      T2: {
        headline: "ICMR AMRSN (India) — High ESBL, NDM + OXA-48-like CRE & Low FQ Reliability",
        summary: "Tertiary E. coli 3GC/ESBL susceptibility is ~18–25% (extending into OPD/secondary care), with carbapenem susceptibility ~60–65% in E. coli and only ~30–35% in K. pneumoniae — driven predominantly by blaNDM and blaOXA-48-like (frequently co-harbored in ICU!). Invasive Enterobacterales fluoroquinolone reliability is poor.",
        stewardship: "Preserve oral nitrofurantoin / agar-verified oral fosfomycin for uncomplicated community/OPD E. coli cystitis; reserve carbapenems, CZA (OXA-48), or CZA+ATM / ATM-AVI (NDM & dual NDM+OXA-48) for confirmed severe sepsis with rapid CARBA 5 / mCIM-eCIM."
      },
      T3: {
        headline: "ICMR AMRSN (India) — Inducible AmpC Stewardship & ESBL/CRE Vigilance",
        summary: "In high-ESBL/CRE tertiary and secondary hospital settings, chromosomal AmpC producers (E. cloacae complex, K. aerogenes, C. freundii) may co-harbor ESBLs or carbapenemases — making mechanism verification important when cefepime MICs sit in the SDD (4–8 µg/mL) range.",
        stewardship: "Avoid 3GCs & TZP in invasive HECK-Yes disease; per IDSA AMR guidance, cefepime (2 g q8h 3h EI) remains an option up to MIC 8 µg/mL when an ESBL has NOT been identified (switch to a carbapenem if ESBL is identified, under EUCAST MIC >4 = R, or in critical illness)."
      },
      T4: {
        headline: "ICMR AMRSN (India) — High MRSA, E. faecium VRE Gap & DR-TB Linezolid Stewardship",
        summary: "Persistent ~40–50% MRSA across Indian hospital pus/BSI isolates; stark enterococcal split with higher VRE in E. faecium (~20–25%, plus vancomycin-variable enterococci) vs. E. faecalis (<5%). Emerging linezolid resistance (optrA/cfr/23S rRNA) is actively tracked by ICMR AMRSN.",
        stewardship: "CRITICAL INDIA STEWARDSHIP: Protect linezolid from casual empiric/prolonged non-TB overuse — linezolid is an irreplaceable Group A anchor of BPaLM / MDR-TB regimens in India! Verify MRSA VAN MIC by BMD, avoid DAP in pneumonia, and prefer teicoplanin/vancomycin/daptomycin where appropriate."
      },
      T5: {
        headline: "ICMR AMRSN (India) — Extreme ICU CRAB (>80%) & NDM Co-Carriage Warning",
        summary: "A. baumannii is a leading Indian ICU VAP/BSI bottleneck with >80–88% carbapenem resistance (largely blaOXA-23, with blaNDM co-carriage reported in ICMR surveillance). Where routine ID-CAMHB cefiderocol or reference ISO-BMD colistin is unavailable on-site, relying on commercial VITEK/Etest colistin creates high VME risk.",
        stewardship: "Verify NDM-negative before sulbactam-durlobactam (inactive vs NDM-CRAB, and ATM-AVI is intrinsically inactive!). Where SUL-DUR is unavailable, anchor on high-dose ampicillin-sulbactam (27 g/day EI) + high-dose minocycline (200 mg q12h) or polymyxin B; enforce ISO-BMD / CLSI CBDE."
      },
      T6: {
        headline: "ICMR AMRSN (India) — Tigecycline/Minocycline Salvage Caveats",
        summary: "With high Indian K. pneumoniae CRE & CRAB rates, tigecycline and IV minocycline are widely used off-label in ICU salvage combinations — often despite lacking CLSI/EUCAST CRAB breakpoints and frequent commercial strip inaccuracy.",
        stewardship: "NEVER use tigecycline/eravacycline monotherapy for CRE/CRAB bacteremia or UTI; use high-dose tigecycline (200→100 mg q12h) or minocycline (200 mg q12h) strictly in combination with fibrinogen monitoring."
      },
      T7: {
        headline: "ICMR / NTEP (India) — High DR-TB Burden, BPaLM Protection & NTM Speciation",
        summary: "India bears the world's highest TB & MDR/XDR-TB burden (NTEP BPaLM rollout relies on bedaquiline, pretomanid, linezolid, moxifloxacin). Rapid NTM infections (M. abscessus post-surgical/pulmonary) are frequently misreported as 'macrolide-S' when Day-14 reads or erm(41) PCR are omitted.",
        stewardship: "Pair liquid MGIT 960 DST with WHO/NTEP tNGS/WGS for Rv0678/rplC/gyrA; mandate 14-day clarithromycin hold for M. abscessus; guard linezolid across non-TB Gram-positive syndromes."
      },
      salm: {
        headline: "ICMR-NIRBI / AMRSN (India) — >95% S. Typhi FQ Resistance & Preserved Ceftriaxone",
        summary: "ICMR enteric surveillance confirms >95% ciprofloxacin non-susceptibility in Indian S. Typhi (susceptibility ~2–5%), while ceftriaxone (~95–99%) and azithromycin remain largely active (with rising azithromycin MICs / acrB R717Q and regional XDR S. Typhi vigilance).",
        stewardship: "NEVER use empiric ciprofloxacin/ofloxacin for enteric fever in India! Use ceftriaxone (hospitalized) or azithromycin (uncomplicated OPD); screen FQ susceptibility with pefloxacin 5 µg disk & Salmonella-specific CIP S ≤0.06 — NEVER Enterobacterales ≤0.25!"
      }
    }
  };

  // ============================================================================
  // 7 DEEP-DIVE CONTROVERSY TRACKS (T1–T7)
  // ============================================================================
  const TRACKS = [
    {
      id: "T1",
      code: "TRACK 01",
      title: "Pseudomonas aeruginosa vs. β-Lactams & Fluoroquinolones",
      subtitle: "EUCAST v16 off-scale 'I' paradigm, CLSI Ed36 TZP/FQ/aminoglycoside revisions (gentamicin removed, AMK urine-only), MEM 8 clash & 3-way FDC split.",
      type: "conflict",
      linkedNodes: ["N01", "N05", "N11", "N20", "N22", "N24", "N27"],
      linkedPresets: ["PR01"],
      keyDivergences: [
        "EUCAST v16.0/16.1 sets arbitrary off-scale S ≤0.001 mg/L for TZP (I ≤16), FEP (I ≤8), CAZ (I ≤8), ATM (I ≤16), IPM (I ≤4), CIP (I ≤0.5), LVX (I ≤2) so ALL wild-type P. aeruginosa report 'I' (Increased Exposure).",
        "CLSI M100 Ed36 (2026) enforces revised TZP (S ≤16 / I = 32 / R ≥64), lowered fluoroquinolones (CIP S ≤0.5, LVX S ≤1), complete REMOVAL of gentamicin breakpoints, and restriction of amikacin strictly to urinary isolates ((U) S ≤16)!",
        "Meropenem MIC 8 mg/L = EUCAST 'I' (treatable with 2 g q8h 3h EI outside CNS) vs. CLSI 'R' (≥8 µg/mL).",
        "Cefiderocol 3-Way Breakpoint Split: EUCAST S ≤2 (disk ATU 20–21 mm) vs. CLSI S ≤4 vs. FDA S ≤1! MIC 4 mg/L is CLSI S, EUCAST R, and FDA R.",
        "Ceftolozane-tazobactam: EUCAST S ≤4 / R >4 vs. CLSI S ≤4 / I = 8 / R ≥16. PDC (AmpC) Ω-loop mutations (G183D, E247K) confer C/T-R + CZA-R while sometimes restoring imipenem susceptibility."
      ],
      analyticalTraps: [
        "Automated systems (VITEK 2 / MicroScan) & gradient strips over-call or under-call TZP right at MIC 16 mg/L; disk diffusion ATU sits at 18–19 mm.",
        "Cefiderocol MUST be tested in Iron-Depleted CAMHB (ID-CAMHB) BMD; standard CAMHB represses TonB-dependent siderophore receptors and causes false resistance.",
        "Aminoglycoside MICs shift dramatically if Ca²⁺ (20–25 mg/L) or Mg²⁺ (10–12.5 mg/L) in CAMHB drifts out of range."
      ],
      bedsideResolution: [
        "Never abandon wild-type TZP, FEP, CAZ, or CIP solely because EUCAST reports 'I' — 'I' means USE IT AT HIGH EXPOSURE.",
        "Conversely, never prescribe standard bolus dosing when CLSI reports 'S' at MIC 16 (TZP), 8 (FEP/CAZ), or 0.5 (CIP): enforce TZP 4.5 g q6h 3–4h EI, FEP 2 g q8h 3h EI, CIP 400 mg IV q8h / 750 mg PO q12h, C/T 3 g q8h 3h EI in HAP/VAP.",
        "In ARC (CrCl >130), escalate cefiderocol to 2 g q6h 3h EI and utilize β-lactam TDM targeting 100% fT>1–4×MIC."
      ]
    },
    {
      id: "T2",
      code: "TRACK 02",
      title: "Enterobacterales vs. Carbapenems, BL/BLIs, Cefepime, Fosfomycin & FQs",
      subtitle: "Low-MIC carbapenemases (OXA-48-like), NDM/MBL BL/BLI gaps, KPC-31/33 Ω-loop shift, MERINO TZP trap, cefepime SDD clash & EUCAST v16 fosfomycin restrictions.",
      type: "mechanism",
      linkedNodes: ["N02", "N03", "N06", "N12", "N18", "N20", "N21", "N27"],
      linkedPresets: ["PR02", "PR03", "PR09", "PR11", "PR12"],
      keyDivergences: [
        "Meropenem: EUCAST v16 S ≤2 / I = 4–8 / R >8 (mandatory carbapenemase screen >0.125 mg/L or disk <28 mm) vs. CLSI Ed36 S ≤1 / I = 2 / R ≥4. Never treat phenotypic carbapenem MICs as interchangeable across OXA-48, NDM/MBL, KPC, and porin/efflux mechanisms!",
        "Piperacillin-Tazobactam: EUCAST S ≤8 / R >8 with ATU = 16 mg/L vs. CLSI Ed36 S ≤8 / SDD = 16 / R ≥32.",
        "Cefepime: EUCAST S ≤1 / I = 2–4 / R >4 vs. CLSI Ed36 S ≤2 / SDD = 4–8 / R ≥16 (MIC 8 = EUCAST R vs CLSI SDD!).",
        "Fosfomycin 8-Fold Gap & EUCAST Non-E. coli Removal: Oral E. coli uUTI EUCAST S ≤8 vs. CLSI S ≤64; EUCAST (since v14/v15, maintained v16) DELETED legacy IV ≤32 for non-E. coli (chromosomal fosA) and restricted IV to E. coli urinary-origin S ≤8!",
        "Aztreonam-Avibactam: EUCAST v16 S ≤4 / R >4 (added v15); CLSI Ed36/FDA ≤4/4. Cefiderocol MIC 4 = CLSI/FDA S vs. EUCAST R."
      ],
      analyticalTraps: [
        "KPC-31/33 (D179Y) Ω-loop mutations render CZA MIC ≥32 (R), drop MEM MIC to 0.25–1 (false-'S'!), and turn NG-Test CARBA 5 and mCIM FALSE-NEGATIVE while blaKPC PCR stays positive.",
        "Fosfomycin MUST be tested by Agar Dilution + 25 mg/L G6P ONLY (CLSI explicitly prohibits BMD; automated panels unreliable).",
        "Single gyrA or plasmid qnr mutations raise ciprofloxacin MIC into the 0.25–0.5 borderline zone, risking rapid step-up resistance under monotherapy (Salmonella uses separate S ≤0.06)."
      ],
      bedsideResolution: [
        "ESBL (CTX-M ± OXA-1) Bacteremia: Avoid TZP even if MIC ≤8 (MERINO excess mortality 12.3% vs 3.7%) and avoid cefepime at MIC 4–8; treat with meropenem/ertapenem.",
        "OXA-48 with low MEM MIC (0.5–2): Do NOT rely on carbapenem monotherapy — use ceftazidime-avibactam.",
        "KPC-31/33 Ω-Loop Variant: Never use meropenem monotherapy (rapid reversion to WT KPC) — switch to meropenem-vaborbactam 4 g q8h 3h EI or cefiderocol/imipenem-relebactam.",
        "MBL-CRE (NDM/VIM/IMP): Treat with aztreonam-avibactam (or simultaneous CZA 2.5 g q8h EI + ATM 2 g q8h EI, confirmed by CBDE synergy) or cefiderocol (watch E. coli PBP3 YRIN insert)."
      ]
    },
    {
      id: "T3",
      code: "TRACK 03",
      title: "AmpC-Inducible / Derepressed Enterobacterales",
      subtitle: "High-risk HECK-Yes vs. low-risk Serratia/Morganella stratification, 3rd-gen cephalosporin derepression, and cefepime S/SDD vs. EUCAST R decision logic.",
      type: "warning",
      linkedNodes: ["N07", "N10", "N13", "N19", "N22", "N27", "N29"],
      linkedPresets: ["PR04"],
      keyDivergences: [
        "Both EUCAST and CLSI report wild-type E. cloacae complex, K. aerogenes (formerly E. aerogenes), and C. freundii as 'S' to ceftriaxone (≤1) and TZP (≤8) — a classic phenotypic trap.",
        "Cefepime MIC 4–8 mg/L: CLSI classifies 4–8 as SDD (usable with 2 g q8h 3h EI per IDSA AMR guidance if an ESBL has NOT been identified), whereas EUCAST calls MIC 4 'I' and MIC 8 'R (>4 mg/L)'!",
        "IDSA AMR guidance downgrades S. marcescens, M. morganii, and Providencia spp. to LOW risk (<5%) of clinically significant AmpC derepression."
      ],
      analyticalTraps: [
        "Standard 5×10⁵ CFU/mL AST misses pre-existing ampD/ampR derepressed mutants (frequency 10⁻⁵–10⁻⁷) present inside >10⁷ CFU abscesses, pneumonia, or endocarditis.",
        "Automated panels rarely flag ESBL co-production when masked behind chromosomal AmpC overexpression; MIC 4–8 alone is NOT proof of ESBL, so verify ESBL status where available."
      ],
      bedsideResolution: [
        "High-Risk AmpC (E. cloacae, K. aerogenes, C. freundii) Invasive Disease: NEVER use ceftriaxone, cefotaxime, ceftazidime, or TZP even when reported 'S' (sole exception: uncomplicated cystitis responding clinically).",
        "Cefepime Gate (IDSA AMR Guidance): Cefepime is effective for clinically significant AmpC Enterobacterales across S (≤2 µg/mL) and CLSI SDD (4–8 µg/mL) using optimized dosing (2 g IV q8h over 3h EI) IF an ESBL has not been identified. Switch to a carbapenem if an ESBL is identified, if following EUCAST at MIC 8 (R >4), or in un-debulked septic shock.",
        "Low-Risk AmpC (S. marcescens, M. morganii): Treat per phenotypic AST (avoid knee-jerk carbapenem escalation); remember Serratia & Morganella are intrinsically colistin- and nitrofurantoin-resistant!",
        "Oral Step-Down: TMP-SMX and fluoroquinolones do not induce AmpC and are ideal oral step-down agents once bacteremia clears."
      ]
    },
    {
      id: "T4",
      code: "TRACK 04",
      title: "Staphylococcus aureus & Enterococcus spp. Traps",
      subtitle: "mecA/mecC & BORSA discordance, vancomycin Etest creep & hVISA, daptomycin lung inactivation, ceftaroline SDD vs R, and E. faecium DAP SDD vs EUCAST IE.",
      type: "trap",
      linkedNodes: ["N05", "N06", "N07", "N08", "N14", "N18", "N23", "N25", "N26"],
      linkedPresets: ["PR05", "PR06"],
      keyDivergences: [
        "S. aureus Vancomycin MIC 4 (VISA): EUCAST v16 R (>2, no 'I') vs. CLSI Ed36 I (4–8).",
        "S. aureus Ceftaroline MIC 2–4: EUCAST v16 binary R (>1) vs. CLSI Ed36 SDD (2–4, requires 600 mg q8h 2h EI).",
        "E. faecium Daptomycin: CLSI Ed36 SDD ≤4 (NO 'S', requires 8–12 mg/kg) vs. EUCAST v16 IE (Insufficient Evidence — NO breakpoint; AST discouraged).",
        "Enterococcus Linezolid MIC 4: EUCAST S (≤4) vs. CLSI I (4)."
      ],
      analyticalTraps: [
        "mecC MRSA tests oxacillin-S and PBP2a-LFA NEGATIVE (encodes PBP2c) — Cefoxitin (30 µg disk ≤21 mm / MIC ≥8) is mandatory!",
        "BORSA / MOD-SA tests mecA/mecC-negative and cefoxitin-S, yet oxacillin MIC 4–8 mg/L.",
        "Vancomycin Etest reads 0.5–1.5 log2 dilutions HIGHER than reference BMD (Etest 2.0 often = BMD 1.0 mg/L). Disk diffusion is INVALID for both VAN and DAP.",
        "Daptomycin BMD requires physiological 50 mg/L Ca²⁺ (standard 25 mg/L CAMHB causes 2–4× false MIC elevation).",
        "MSSA Cefazolin Inoculum Effect (CzIE): blaZ Type A/C jumps CFZ MIC ≥16 at 10⁷ CFU/mL in deep un-debulked IE/abscess.",
        "vanB VRE can appear vancomycin-S/borderline at 18 h (requires full 24 h incubation) and tests teicoplanin-S (teicoplanin monotherapy selects constitutive resistance!)."
      ],
      bedsideResolution: [
        "MRSA Pneumonia: ABSOLUTE CONTRAINDICATION to daptomycin (pulmonary surfactant inactivation) — use linezolid 600 mg q12h, vancomycin (AUC 400–600), or ceftaroline.",
        "MRSA Persistent BSI / True BMD VAN MIC = 2: Achieving AUC/MIC ≥400 requires AUC ≥800 (severe AKI); switch to high-dose daptomycin 8–10 (up to 12) mg/kg ± ceftaroline ('seesaw effect').",
        "VRE E. faecium with DAP MIC 3–4 (CLSI SDD): High probability of liaFSR mutation → do NOT use 6 mg/kg or monotherapy in IE/BSI; escalate to DAP 10–12 mg/kg + β-lactam (ampicillin/ertapenem/ceftaroline) or linezolid.",
        "E. faecalis IE: Ampicillin + ceftriaxone dual-PBP synergy works regardless of high-level aminoglycoside resistance (HLAR)."
      ]
    },
    {
      id: "T5",
      code: "TRACK 05",
      title: "Non-Fermenters (CRAB & S. maltophilia) & Polymyxins",
      subtitle: "ISO-BMD colistin mandate, CLSI Ed36 I-only polymyxin rule, CRAB SUL-DUR & FDC heteroresistance, and S. maltophilia CLSI Ed36 rules.",
      type: "warning",
      linkedNodes: ["N05", "N06", "N08", "N10", "N15", "N26", "N28", "N30"],
      linkedPresets: ["PR07", "PR08"],
      keyDivergences: [
        "Colistin / Polymyxin B MIC ≤2: EUCAST v16 'S ≤2' (ISO-BMD only + combo warning) vs. CLSI Ed36 'I ≤2 / R ≥4' (NO 'S' category exists!).",
        "CRAB Sulbactam-Durlobactam: CLSI Ed36 S ≤4/4 (IDSA preferred + carbapenem) vs. EUCAST v16 no official breakpoint yet (note: inactive against NDM-CRAB!).",
        "CRAB Cefiderocol: CLSI Ed36 S ≤4 vs. FDA S ≤1 vs. EUCAST no clinical BP (PK/PD ≤2) — plus 30–50% heteroresistance in CREDIBLE-CR.",
        "S. maltophilia (CLSI Ed36, revisions since Ed34): Ceftazidime DELETED; Minocycline LOWERED from legacy ≤4 to S ≤1 / I = 2 / R ≥4 (EUCAST no BP); TMP-SMX MIC 4 = EUCAST 'I ≤4' vs. CLSI 'R ≥4'; Cefiderocol CLSI S ≤1 only."
      ],
      analyticalTraps: [
        "Colistin disk diffusion, agar dilution, gradient strips (Etest/MTS — shifted to RUO/withdrawn), and VITEK 2/Phoenix/MicroScan are STRICTLY INVALID (polycationic peptide binds agar/plastic → catastrophic VME). ISO 20776-1 BMD in untreated polystyrene without Tween-80 ONLY (QC: mcr-1 E. coli NCTC 13846; CLSI CBDE fallback for Ent/Pa).",
        "S. maltophilia TMP-SMX produces prominent trailing haze — MUST read BMD at ≥80% inhibition or false-R ensues.",
        "Cefiderocol BMD in A. baumannii frequently exhibits skipped wells (>1 skipped well = uninterpretable)."
      ],
      bedsideResolution: [
        "CRAB Moderate-to-Severe Disease: Never polymyxin or cefiderocol monotherapy! First-line = Sulbactam-durlobactam (1 g/1 g q6h 3h EI) + meropenem/imipenem (verify NDM-negative). Fallback = High-dose ampicillin-sulbactam (27 g/day EI = 9 g sulbactam) + high-dose minocycline (200 mg IV q12h) or polymyxin B.",
        "Polymyxin PK: Prefer polymyxin B (active drug, non-renal dosing, 2–2.5 mg/kg load) for systemic/BSI/VAP; reserve CMS/colistin (9 MIU load) for urinary tract infections.",
        "S. maltophilia Moderate-to-Severe Disease: NEVER use ceftazidime or carbapenems. Use CZA + aztreonam OR ≥2 active agents from high-dose TMP-SMX (8–12 mg/kg/day TMP), minocycline (200 mg q12h if MIC ≤1), levofloxacin, or cefiderocol."
      ]
    },
    {
      id: "T6",
      code: "TRACK 06",
      title: "Tetracyclines & Glycylcyclines (Tigecycline, Eravacycline, Minocycline)",
      subtitle: "High Vd / low serum-urine exposure traps, FDA boxed mortality warning, and 4-fold EUCAST vs. FDA breakpoint divergence.",
      type: "pkpd",
      linkedNodes: ["N04", "N16", "N22", "N23", "N26", "N27"],
      linkedPresets: ["PR07", "PR08"],
      keyDivergences: [
        "Tigecycline Enterobacterales: EUCAST E. coli/C. koseri S ≤0.5 / R >0.5 (other Enterobacterales & CRAB = IE) vs. FDA Enterobacterales S ≤2 / I = 4 / R ≥8 (4-fold gap!) vs. CLSI no breakpoints.",
        "Eravacycline: EUCAST E. coli S ≤0.5 (non-E. coli = IE) vs. FDA Enterobacterales S ≤0.5 vs. CLSI no breakpoints.",
        "Minocycline: CLSI CRAB S ≤4, S. maltophilia lowered to S ≤1; EUCAST has no Gram-negative breakpoints."
      ],
      analyticalTraps: [
        "Tigecycline & eravacycline are prone to oxidative degradation in aged broth (fresh CAMHB <12 h old mandatory in BMD to prevent false MIC elevation!).",
        "Commercial gradient strips and automated cards show poor categorical agreement for tigecycline in Acinetobacter and Klebsiella."
      ],
      bedsideResolution: [
        "NEVER use tigecycline or eravacycline monotherapy for bacteremia (serum Cmax ~0.6–0.9 mg/L due to Vd 7–10 L/kg → FDA Boxed Warning for excess mortality) or UTI (<15–22% urinary excretion).",
        "When used in cIAI, cSSTI, or CRAB salvage combination, prescribe HIGH-DOSE tigecycline (200 mg IV load → 100 mg IV q12h) and monitor fibrinogen for coagulopathy.",
        "Minocycline IV for CRAB or S. maltophilia: Always prescribe HIGH-DOSE 200 mg IV q12h (standard 100 mg q12h fails fAUC/MIC at MIC 2–4)."
      ]
    },
    {
      id: "T7",
      code: "TRACK 07",
      title: "Mycobacteria (TB & NTM) AST Caveats",
      subtitle: "M. abscessus erm(41) T28 14-day macrolide trap, MAC route-specific IV vs. ALIS amikacin breakpoints, and MTBC WHO critical concentrations vs. clinical breakpoints.",
      type: "mechanism",
      linkedNodes: ["N03", "N08", "N10", "N17", "N18", "N26", "N28", "N30"],
      linkedPresets: ["PR10"],
      keyDivergences: [
        "M. abscessus Clarithromycin (CLSI M24S 2nd ed., S ≤2 / I = 4 / R ≥8): Day-3 'S' flips to Day-14 'R' (≥16) in functional erm(41) T28 strains (subsp. abscessus/bolletii), whereas non-functional erm(41) T28C/C28 sequevars & subsp. massiliense stay truly macrolide-susceptible unless constitutive rrl 2058/2059 mutated.",
        "MAC Amikacin Route-Dependent Breakpoint (CLSI M24S 2nd ed.): IV Amikacin S ≤16 / R ≥64 vs. Inhaled Liposomal ALIS S ≤64 / R ≥128! MIC 64 = IV R yet ALIS S.",
        "MTBC WHO MGIT Critical Concentration (CC) vs. Clinical Breakpoint (CB): Moxifloxacin CC = 0.25 mg/L vs. CB = 1.0 mg/L (0.5–1.0 may respond to high-dose 800 mg/day MFX). Bedaquiline CC = 1.0, Linezolid CC = 1.0, Clofazimine CC = 1.0."
      ],
      analyticalTraps: [
        "Releasing Day-3 clarithromycin MIC without mandatory 14-day incubation or erm(41)/subspecies sequencing is a catastrophic NTM error.",
        "Testing/acting on rifampin or ethambutol MICs in MAC is invalid (MICs do not correlate with clinical outcomes — still include ethambutol to prevent macrolide resistance!).",
        "In MTBC, Rv0678 efflux mutations straddle the BDQ/CFZ 1.0 mg/L MGIT CC causing false-'S' phenotypic reads AND cross-resistance between bedaquiline and clofazimine. Solid LJ media is unvalidated for BDQ/CFZ."
      ],
      bedsideResolution: [
        "M. abscessus with functional erm(41) T28: Do NOT count clarithromycin/azithromycin as an active agent; build ≥3-drug induction (IV amikacin + imipenem or cefoxitin + tigecycline/omadacycline/clofazimine/linezolid).",
        "MAC Refractory Cavitary Disease: Check rrl & rrs A1408G; apply ALIS ≤64 breakpoint separately from IV amikacin ≤16.",
        "MDR/XDR-TB: Pair liquid BACTEC MGIT 960 DST with WHO 2023 Mutation Catalogue WGS/tNGS; monitor linezolid trough (<2 mg/L in prolonged BPaLM) and QTc on BDQ+CFZ+MFX."
      ]
    }
  ];

  // ============================================================================
  // 6 ANALYTICAL, METHODOLOGICAL & STATISTICAL PITFALL MODULES (P1–P6)
  // ============================================================================
  const PITFALLS = [
    {
      id: "P1",
      code: "PITFALL 01",
      title: "Inoculum Effect (IE): 10⁷ vs. 5×10⁵ CFU/mL Hydrolysis",
      type: "warning",
      errorDirection: "False-Susceptible (VME) in Deep / High-Burden Disease",
      platforms: "All Standard AST (5×10⁵ CFU/mL)",
      linkedNodes: ["N04", "N07", "N12", "N13", "N14", "N29"],
      linkedPresets: ["PR03", "PR04"],
      mechanism: "Standard BMD tests 5×10⁵ CFU/mL, whereas vegetations, undrained abscesses, empyema, and severe VAP harbor 10⁷–10⁹ CFU/mL. β-lactamase-producing populations hydrolyze drug en masse (≥8-fold / ≥3 log2 MIC jump).",
      highYieldPairs: [
        "MSSA + Cefazolin (CzIE, blaZ Type A/C): Routine MIC ≤2 jumps to ≥16 at 10⁷ CFU → favor nafcillin/oxacillin/flucloxacillin in un-debulked MSSA IE or persistent BSI.",
        "ESBL Enterobacterales + TZP / Cefepime: Drives MERINO trial mortality gap (12.3% TZP vs 3.7% MEM) and FEP SDD failure.",
        "High-Risk AmpC + 3rd-Gen Cephalosporins: High burden guarantees pre-existing ampD/ampR derepressed mutants (10⁻⁵–10⁻⁷).",
        "blaNDM-5 / blaPER-1 + Cefiderocol: Marked inoculum-driven MIC surge."
      ],
      resolution: "Perform urgent source control (drainage/hardware removal) AND switch to inoculum-stable agents (carbapenem for ESBL/AmpC; antistaphylococcal penicillin for deep MSSA IE)."
    },
    {
      id: "P2",
      code: "PITFALL 02",
      title: "Heteroresistance, Trailing Growth & Extended Read Windows",
      type: "trap",
      errorDirection: "Missed Resistant Subpopulations (VME) or False-R from Trailing (ME)",
      platforms: "BMD, Automated Cards, Disk Diffusion",
      linkedNodes: ["N04", "N08", "N14", "N15", "N17", "N28"],
      linkedPresets: ["PR05", "PR07", "PR08", "PR10"],
      mechanism: "Low-frequency resistant subpopulations (10⁻⁷–10⁻⁵, MIC ≥8× baseline) remain invisible at standard 18h 5×10⁵ reads, while trailing haze in folate antagonists or pinpoint buttons cause misreads.",
      highYieldPairs: [
        "hVISA (S. aureus VAN MIC 1–2): Confirmed only by PAP-AUC ≥0.90 vs Mu3; drives persistent MRSA bacteremia.",
        "Cefiderocol & Colistin Heteroresistance in CRAB: 30–50% unstable gene amplification → explains CREDIBLE-CR mortality; avoid monotherapy.",
        "TMP-SMX Trailing Haze (S. maltophilia / Ent): MUST read at ≥80% inhibition (reading 100% clear causes massive false-R).",
        "Extended Reads Mandatory: M. abscessus clarithromycin Day 14 (erm(41)); S. aureus OXA & Enterococcus VAN full 24h (mecA/vanB)."
      ],
      resolution: "Enforce 80% trailing rules for TMP-SMX/LZD, hold M. abscessus CLR 14 days, reject FDC BMD with >1 skipped well, and escalate to combination/alternate class in suspected HR."
    },
    {
      id: "P3",
      code: "PITFALL 03",
      title: "Media, Divalent Cation, Supplement & Atmosphere Sensitivity",
      type: "trap",
      errorDirection: "Bidirectional Technical Error (2–8× MIC Shift)",
      platforms: "BMD, Agar Dilution, Disk Diffusion",
      linkedNodes: ["N05", "N06", "N12", "N14", "N15", "N28"],
      linkedPresets: ["PR07", "PR09", "PR11"],
      mechanism: "Specific antimicrobials depend strictly on media iron chelation, sugar-phosphate transporters, physiological divalent cations, salt/temperature, or neutral pH.",
      highYieldPairs: [
        "Cefiderocol: Iron-Depleted CAMHB (Fe³⁺ ≤0.03 mg/L via Chelex-100, re-supplemented with Ca²⁺/Mg²⁺/Zn²⁺). Iron-replete broth represses siderophore receptors → false R.",
        "Fosfomycin: Agar + 25 mg/L Glucose-6-Phosphate (G6P) induces UhpT transporter. Omitting G6P → massive false R.",
        "Daptomycin: CAMHB MUST be adjusted to 50 mg/L Ca²⁺ (standard 25 mg/L → 2–4× false MIC elevation).",
        "Colistin / Polymyxin B: Plain UNTREATED polystyrene ONLY, NO Tween-80 (tissue-culture plastic binds drug → false R; Tween-80 → false S).",
        "Aminoglycosides (P. aeruginosa): Ca²⁺ 20–25 / Mg²⁺ 10–12.5 mg/L. MRSA Oxacillin: 2% NaCl, ≤35°C, 24h. Macrolides/AGs: Avoid 5% CO₂ (acid pH → false R). Tigecycline: Fresh broth <12h old."
      ],
      resolution: "Audit bench media/QC records before accepting unexpected R/S results on FDC, FOF, DAP, CST, OXA, or TGC; re-test via accredited reference BMD/agar dilution."
    },
    {
      id: "P4",
      code: "PITFALL 04",
      title: "Essential/Categorical Agreement, ±1 log2 Variance & EUCAST ATU",
      type: "conflict",
      errorDirection: "Category Flip Without Biological Change",
      platforms: "All Quantitative MIC & Disk Methods",
      linkedNodes: ["N02", "N09", "N11", "N12", "N22", "N30"],
      linkedPresets: ["PR01", "PR03", "PR04"],
      mechanism: "Even ISO-20776-1 reference BMD has an irreducible reproducibility variance of ±1 two-fold dilution (±1 log2). Where EUCAST/CLSI breakpoints lack a wide buffer, a single technical dilution flips S ↔ R.",
      highYieldPairs: [
        "Enterobacterales TZP MIC 16: Inside EUCAST ATU (disk 19–20 mm) and CLSI SDD — ±1 dilution spans 8 (S) to 32 (R).",
        "P. aeruginosa TZP MIC 16 / FEP MIC 8 / CIP MIC 0.5: Sitting directly on the clinical resistance cliff; +1 dilution crosses R in EUCAST.",
        "Cefiderocol Disk ATU: 21–23 mm (Enterobacterales), 20–21 mm (P. aeruginosa).",
        "ECOFF Rule: When MIC > ECOFF yet ≤ S breakpoint (e.g., K. pneumoniae MEM 0.5 > ECOFF 0.125), an acquired resistance mechanism is ALREADY present!"
      ],
      resolution: "Never silently release an EUCAST ATU. Apply EUCAST's 4-option ATU protocol: (1) repeat by reference BMD, (2) upgrade to R, (3) suppress if better active agents exist, or (4) release with mandatory warning + ID/AMS huddle."
    },
    {
      id: "P5",
      code: "PITFALL 05",
      title: "Commercial Platform Biases (VITEK 2, Phoenix, MicroScan, Gradient Strips)",
      type: "trap",
      errorDirection: "Platform-Specific VME (False-S) & ME (False-R)",
      platforms: "VITEK 2, BD Phoenix, MicroScan, Etest/MTS, Disk",
      linkedNodes: ["N05", "N09", "N11", "N12", "N14", "N15", "N28"],
      linkedPresets: ["PR01", "PR03", "PR05", "PR07", "PR09"],
      mechanism: "Short-incubation kinetic extrapolations (VITEK/Phoenix) and agar diffusion strips deviate systematically from 18–24h reference BMD for specific bug–drug pairs.",
      highYieldPairs: [
        "Colistin on VITEK 2 / Phoenix / Etest / Disk: Unacceptable VME rates (false-S in colistin-R CRAB/CRE) → strictly prohibited.",
        "Vancomycin Etest vs BMD in S. aureus: Gradient strips read 0.5–1.5 log2 HIGHER than BMD (Etest 2.0 often = BMD 1.0 mg/L).",
        "TZP & FEP on VITEK 2 / Gradient Strips in ESBL/AmpC: High error rates right at MIC 8–16 mg/L.",
        "Cefiderocol MTS Gradient Strip: FDA-cleared ONLY for P. aeruginosa — high VME in CRAB & NDM-Enterobacterales.",
        "mecC MRSA on Automated Panels: Frequently tests oxacillin-S → MUST use cefoxitin screen."
      ],
      resolution: "Verify discordant or high-stakes borderline automated/gradient results with reference ISO-BMD (or CLSI CBDE/agar dilution where specified) before finalizing toxic or salvage regimens."
    },
    {
      id: "P6",
      code: "PITFALL 06",
      title: "Gold-Standard Reference Assay Mandates (Colistin, Fosfomycin, Cefiderocol)",
      type: "resolution",
      errorDirection: "Preventable Methodological Invalidity",
      platforms: "Reference BMD, Agar Dilution+G6P, ID-CAMHB, CBDE",
      linkedNodes: ["N05", "N06", "N12", "N15", "N21", "N28", "N30"],
      linkedPresets: ["PR07", "PR09", "PR11"],
      mechanism: "Three high-stakes Gram-negative agents CANNOT be tested reliably by standard routine methods and demand dedicated reference protocols.",
      highYieldPairs: [
        "Colistin / Polymyxin B: ISO 20776-1 BMD in untreated polystyrene without Tween-80 ONLY (disk, agar dilution, gradient strips & automated panels INVALID; QC E. coli NCTC 13846). Resource-limited fallback for Ent/Pa: CLSI Colistin Broth Disk Elution (CBDE, 4-tube 0/1/2/4 µg/mL).",
        "Fosfomycin: Agar Dilution + 25 mg/L G6P ONLY (CLSI forbids BMD; EUCAST disk valid ONLY for E. coli uUTI ignoring isolated colonies inside zone).",
        "Cefiderocol: ID-CAMHB BMD (Fe³⁺ ≤0.03 mg/L) or strictly QC-controlled 30 µg disk diffusion respecting EUCAST ATUs and CLSI ≤14 mm warning."
      ],
      resolution: "Hard-code LIS rejection rules blocking non-BMD colistin, BMD fosfomycin, and iron-replete cefiderocol; dispatch to reference lab (`N28`) while initiating safe empiric bridging."
    }
  ];

  // ============================================================================
  // 8 GENOTYPE–PHENOTYPE RECONCILIATION MATRIX ROWS (M1–M8)
  // ============================================================================
  const MATRIX_ROWS = [
    {
      id: "M1",
      marker: "blaKPC Ω-Loop (KPC-31 / KPC-33 D179Y)",
      precedence: "Paradoxical Shift — Genotype Overrides MEM 'S'",
      expectedPheno: "CZA MIC ≥32 (R); MEM MIC drops to 0.25–1 (S); NG-Test CARBA 5 & mCIM turn FALSE-NEGATIVE!",
      pitfall: "Clinicians see MEM-S + negative CARBA 5 and step down to meropenem monotherapy → rapid in vivo reversion to wild-type KPC & septic relapse.",
      confirmation: "blaKPC PCR stays positive; confirm by WGS/targeted sequencing and test meropenem-vaborbactam (MVB) BMD.",
      action: "NEVER use meropenem monotherapy. Switch to Meropenem-Vaborbactam (4 g q8h 3h EI), Imipenem-Relebactam, or Cefiderocol.",
      linkedNodes: ["N03", "N12", "N18", "N20", "N27", "N28"],
      linkedPreset: "PR02"
    },
    {
      id: "M2",
      marker: "blaOXA-48-like Carbapenemase",
      precedence: "Genotype Overrides Low-MIC Carbapenem 'S'",
      expectedPheno: "Ertapenem MIC ≥0.5–2 (R/I); Meropenem often 0.25–2 (EUCAST S / CLSI S-I); TZP high-level R; 3GC may appear S if no ESBL.",
      pitfall: "Standard automated panels miss OXA-48 unless EUCAST MEM >0.125 mg/L screening cutoff or temocillin high-level R (>128) is applied.",
      confirmation: "NG-Test CARBA 5 (15 min), GeneXpert Carba-R, or mCIM (+EDTA negative eCIM).",
      action: "Avoid carbapenem or TZP monotherapy even if MEM MIC ≤2. Preferred definitive therapy: Ceftazidime-Avibactam (2.5 g q8h 2–3h EI).",
      linkedNodes: ["N03", "N12", "N18", "N21", "N27"],
      linkedPreset: "PR02"
    },
    {
      id: "M3",
      marker: "Metallo-β-Lactamase (blaNDM / VIM / IMP)",
      precedence: "Genotype Overrides All β-Lactams Except ATM-AVI / FDC",
      expectedPheno: "Resistant to carbapenems, CZA, MVB, I-R, C/T; Aztreonam escapes MBL hydrolysis (but usually hydrolyzed by co-carried ESBL/AmpC).",
      pitfall: "Standard CAMHB has supra-physiological Zn²⁺ (in vitro R vs lower in vivo Zn²⁺); dual KPC+NDM turns eCIM false-negative! E. coli PBP3 YRIN/YRIK insert elevates ATM-AVI & FDC MICs.",
      confirmation: "NG-Test CARBA 5 / PCR + mCIM/eCIM + CZA-ATM Broth Disk Elution (CBDE) synergy assay.",
      action: "Treat with Aztreonam-Avibactam (EUCAST v16 S ≤4) or simultaneous CZA 2.5 g q8h EI + ATM 2 g q8h EI (CZA standalone is INACTIVE vs NDM!), or Cefiderocol (ID-CAMHB confirmed, watch NDM inoculum effect). Never ATM-AVI in NDM-CRAB (intrinsic ATM-R).",
      linkedNodes: ["N03", "N06", "N12", "N18", "N21", "N26", "N27"],
      linkedPreset: "PR12"
    },
    {
      id: "M4",
      marker: "ESBL (blaCTX-M / SHV / TEM ± blaOXA-1)",
      precedence: "Genotype Overrides TZP/3GC 'S' in Invasive BSI",
      expectedPheno: "CRO-R; CAZ may test ≤4 (S) with CTX-M; TZP often ≤8–16 (S/SDD/ATU); FEP 2–8 (I/SDD).",
      pitfall: "MERINO trial showed 12.3% vs 3.7% mortality with TZP vs meropenem in ESBL BSI; blaOXA-1 co-carriage defeats tazobactam and causes severe inoculum effect.",
      confirmation: "CTX-M PCR / BCID2, clavulanate synergy disk/BMD, or cefepime MIC audit.",
      action: "For bacteremia, septic shock, VAP, or deep abscess: use Meropenem or Ertapenem (avoid TZP and avoid FEP MIC 4–8). TZP acceptable only for uncomplicated cystitis.",
      linkedNodes: ["N02", "N07", "N12", "N18", "N27", "N29"],
      linkedPreset: "PR03"
    },
    {
      id: "M5",
      marker: "High-Risk Inducible AmpC (E. cloacae / K. aerogenes / C. freundii)",
      precedence: "Species Identity Overrides Baseline 3GC 'S'",
      expectedPheno: "Baseline CRO ≤1 (S), CAZ ≤4 (S), TZP ≤8 (S); rapid on-therapy derepression via ampD/ampR mutations.",
      pitfall: "Treating invasive HECK-Yes disease with CRO/CAZ/TZP fails in 8–40% of cases. At FEP MIC 4–8, EUCAST calls MIC 8 R (>4) while CLSI calls 4–8 SDD — MIC 4–8 alone is NOT proof of ESBL, yet requires high-dose EI and ESBL assessment.",
      confirmation: "Species ID (MALDI-TOF); confirm FEP BMD MIC and evaluate for ESBL co-production if clinically indicated.",
      action: "Per IDSA AMR guidance, Cefepime 2 g q8h 3h EI is usable up to MIC 8 µg/mL when ESBL is NOT identified; switch to Carbapenem if ESBL is confirmed, under EUCAST MIC >4, or in critical illness. Step down to oral TMP-SMX/FQ once cleared.",
      linkedNodes: ["N07", "N10", "N13", "N19", "N27"],
      linkedPreset: "PR04"
    },
    {
      id: "M6",
      marker: "mecA / mecC vs. BORSA / MOD-SA (S. aureus)",
      precedence: "mecA/mecC Overrides OXA 'S'; Phenotype Overrides Neg PCR in BORSA",
      expectedPheno: "mecC tests OXA-S + FOX-R + PBP2a-LFA NEGATIVE. BORSA tests OXA-R (4–8) + FOX-S + mecA/C NEGATIVE.",
      pitfall: "Automated panels relying on oxacillin MIC miss mecC MRSA; conversely, negative mecA PCR does NOT make BORSA safe for oxacillin/nafcillin!",
      confirmation: "Cefoxitin 30 µg disk (≤21 mm) / MIC (≥8) + mecA/mecC multiplex PCR (do not rely on PBP2a LFA alone to rule out mecC).",
      action: "Treat mecA/mecC as MRSA (VAN/DAP/CPT/LZD; never DAP in lung). For invasive BORSA/MOD-SA, use vancomycin or daptomycin (avoid oxacillin).",
      linkedNodes: ["N03", "N05", "N14", "N18", "N19", "N27"],
      linkedPreset: "PR05"
    },
    {
      id: "M7",
      marker: "vanA / vanB & liaFSR (Enterococcus spp.)",
      precedence: "Genotype Overrides Low-MIC VAN/TEI 'S'; liaFSR Compromises DAP SDD",
      expectedPheno: "vanA = VAN-R + TEI-R; vanB = inducible VAN-R (may read 4–8 at 18h!) + TEI-S; E. faecium DAP MIC 3–4 (CLSI SDD / EUCAST IE) often carries liaFSR.",
      pitfall: "Teicoplanin monotherapy for vanB selects constitutive mutants on therapy; DAP 6 mg/kg (or even 10–12 mg/kg monotherapy) fails liaFSR E. faecium IE.",
      confirmation: "Full 24h VAN incubation + vanA/vanB PCR; Ca²⁺ 50 mg/L BMD for DAP.",
      action: "Avoid teicoplanin in vanB. For VRE E. faecium BSI/IE with DAP MIC 3–4, use DAP 10–12 mg/kg + β-lactam (AMP/ETP/CPT) or linezolid.",
      linkedNodes: ["N06", "N08", "N14", "N18", "N19", "N26"],
      linkedPreset: "PR06"
    },
    {
      id: "M8",
      marker: "erm(41) T28 vs. C28 & rrl / Rv0678 (Mycobacteria)",
      precedence: "erm(41) T28 Overrides Day-3 CLR 'S'; Rv0678 Overrides Borderline BDQ 'S'",
      expectedPheno: "M. abscessus erm(41) T28 = Day-3 CLR ≤2 (false S) → Day-14 ≥16 (R). MTBC Rv0678 = BDQ/CFZ MIC 0.5–2.0 straddling MGIT CC 1.0.",
      pitfall: "Stopping M. abscessus BMD read at Day 3 causes macrolide treatment failure; Rv0678 causes silent BDQ+CFZ cross-resistance.",
      confirmation: "Mandatory 14-day clarithromycin BMD + subspecies/erm(41)/rrl sequencing; WHO WGS/tNGS catalogue paired with MGIT 960.",
      action: "Exclude macrolide as active core drug in erm(41) T28 (build ≥3-drug IV AMK + IPM/FOX + TGC/OMD/CFZ). Treat Rv0678 frameshifts as BDQ/CFZ compromised.",
      linkedNodes: ["N03", "N08", "N17", "N18", "N26", "N28"],
      linkedPreset: "PR10"
    }
  ];

  // ============================================================================
  // 33-ROW EXACT DISCREPANCY LEDGER (EUCAST v16.0/16.1 vs CLSI M100 Ed36 [2026] / FDA / M24S 2nd ed. / WHO)
  // ============================================================================
  const LEDGER = [
    { track:"T1", org:"P. aeruginosa", drug:"Piperacillin-Tazobactam", eucast:"S ≤0.001 / I ≤16 / R >16 (ATU disk 18–19 mm)", clsi:"S ≤16 / I = 32 / R ≥64 (Ed36; lowered Ed33)", clash:"MIC 16 = EUCAST I vs CLSI S; MIC 32 = EUCAST R vs CLSI I", rule:"Always dose 4.5 g q6h 3–4h EI; never misread EUCAST I as R.", discordant:true, node:"N11", preset:"PR01" },
    { track:"T1", org:"P. aeruginosa", drug:"Cefepime / Ceftazidime", eucast:"S ≤0.001 / I ≤8 / R >8", clsi:"S ≤8 / I = 16 / R ≥32 (Ed36)", clash:"MIC 8 = EUCAST I vs CLSI S; MIC 16 = EUCAST R vs CLSI I", rule:"Dose 2 g q8h 3h EI; monitor cefepime neurotoxicity (trough >20).", discordant:true, node:"N11" },
    { track:"T1", org:"P. aeruginosa", drug:"Meropenem", eucast:"S ≤2 / I = 4–8 / R >8 (CNS R >2)", clsi:"S ≤2 / I = 4 / R ≥8 (Ed36)", clash:"MIC 8 = EUCAST I vs CLSI R!", rule:"EUCAST I (non-CNS) requires 2 g q8h 3h EI; screen OprD/MBL.", discordant:true, node:"N11" },
    { track:"T1", org:"P. aeruginosa", drug:"Ceftolozane-Tazobactam", eucast:"S ≤4 / R >4", clsi:"S ≤4 / I = 8 / R ≥16 (Ed36)", clash:"MIC 8 = EUCAST R vs CLSI I", rule:"3 g q8h 3h EI for HAP/VAP; PDC Ω-loop drives C/T + CZA resistance.", discordant:true, node:"N11" },
    { track:"T1", org:"P. aeruginosa", drug:"Cefiderocol", eucast:"S ≤2 / R >2 (ATU disk 20–21 mm)", clsi:"CLSI Ed36 S ≤4 / I = 8 / R ≥16 · FDA S ≤1 / R ≥4", clash:"3-Way Split! MIC 4 = CLSI S, EUCAST R, FDA R", rule:"ID-CAMHB BMD ONLY; 2 g q6h 3h EI in ARC (CrCl ≥120).", discordant:true, node:"N11" },
    { track:"T1", org:"P. aeruginosa", drug:"Ciprofloxacin / Aminoglycosides (GEN/AMK)", eucast:"CIP S ≤0.001 / I ≤0.5; AMK S ≤16 (Combo/UTI)", clsi:"Ed36: CIP S ≤0.5; GEN REMOVED; AMK Urine ONLY (U) ≤16!", clash:"CIP 0.5 = I vs S; CLSI Ed36 removed GEN & restricted AMK to urine!", rule:"High-dose CIP 400 mg IV q8h; never report systemic GEN/AMK per CLSI Ed36.", discordant:true, node:"N11" },
    { track:"T2", org:"Enterobacterales", drug:"Meropenem", eucast:"S ≤2 / I = 4–8 / R >8 (Screen >0.125)", clsi:"S ≤1 / I = 2 / R ≥4 (Ed36)", clash:"MIC 2 = EUCAST S vs CLSI I; MIC 4–8 = EUCAST I vs CLSI R", rule:"Screen MEM >0.125 (EUCAST) for OXA-48/KPC/MBL; CNS R >2.", discordant:true, node:"N12", preset:"PR02" },
    { track:"T2", org:"Enterobacterales", drug:"Piperacillin-Tazobactam", eucast:"S ≤8 / R >8 (ATU = 16 mg/L)", clsi:"S ≤8 / SDD = 16 / R ≥32 (Ed36; lowered Ed32)", clash:"MIC 16 = EUCAST R/ATU vs CLSI SDD", rule:"Avoid in invasive CTX-M ESBL BSI (MERINO); 4.5 g q6h EI if non-ESBL SDD.", discordant:true, node:"N12", preset:"PR03" },
    { track:"T2", org:"Enterobacterales", drug:"Cefepime", eucast:"S ≤1 / I = 2–4 / R >4", clsi:"S ≤2 / SDD = 4–8 / R ≥16 (Ed36)", clash:"MIC 2 = EUCAST I vs CLSI S; MIC 8 = EUCAST R vs CLSI SDD", rule:"IDSA: FEP 2 g q8h 3h EI usable up to MIC 8 in AmpC if ESBL NOT identified; avoid in confirmed ESBL BSI.", discordant:true, node:"N12", preset:"PR04" },
    { track:"T2", org:"Enterobacterales", drug:"Ceftazidime-Avibactam", eucast:"S ≤8 / R >8", clsi:"S ≤8 / R ≥16 (Ed36)", clash:"Aligned — Inactive standalone vs NDM/MBL!", rule:"Active vs OXA-48 & KPC-WT; CZA-R + MEM-S → KPC-31/33 (use MVB).", discordant:false, node:"N20", preset:"PR02" },
    { track:"T2", org:"Enterobacterales", drug:"Aztreonam-Avibactam", eucast:"S ≤4 / R >4 (v16; added v15.0)", clsi:"CLSI Ed36 / FDA ≤4/4 (Verify local panel)", clash:"Formalized in EUCAST v16 & CLSI Ed36 pipelines", rule:"Preferred for MBL-CRE (NDM); if unavailable, simultaneous CZA + ATM + CBDE.", discordant:true, node:"N12", preset:"PR12" },
    { track:"T2", org:"Enterobacterales", drug:"Cefiderocol", eucast:"S ≤2 / R >2 (ATU disk 21–23 mm)", clsi:"CLSI Ed36 & FDA S ≤4 / I = 8 / R ≥16", clash:"MIC 4 = CLSI/FDA S vs EUCAST R (NDM hotspot!)", rule:"ID-CAMHB BMD ONLY; watch PBP3 YRIN insertion & NDM inoculum effect.", discordant:true, node:"N12", preset:"PR12" },
    { track:"T2", org:"E. coli (uUTI)", drug:"Fosfomycin (Oral)", eucast:"S ≤8 / R >8 (v16)", clsi:"S ≤64 / I = 128 / R ≥256 (Ed36, E. coli uUTI only)", clash:"8-Fold Gap! MIC 16–64 = EUCAST R vs CLSI S", rule:"Agar dilution + 25 mg/L G6P ONLY; never BMD or pyelonephritis.", discordant:true, node:"N12", preset:"PR11" },
    { track:"T2", org:"Enterobacterales (Non-E. coli)", drug:"Fosfomycin (IV)", eucast:"REMOVED (since v14/15, v16); E. coli UTI-origin S ≤8", clsi:"No CLSI Ed36 IV Breakpoint (IE)", clash:"Legacy IV ≤32 DELETED for non-E. coli!", rule:"K. pneumoniae/Enterobacter harbor chromosomal fosA — reject IV FOF.", discordant:true, node:"N12", preset:"PR09" },
    { track:"T2", org:"Enterobacterales", drug:"Amikacin", eucast:"S ≤8 (Combo/UTI) / R >8", clsi:"S ≤4 / I = 8 / R ≥16 (Ed36; lowered Ed33)", clash:"MIC 8 = EUCAST S (combo/UTI) vs CLSI I", rule:"Never systemic monotherapy in pneumonia/bacteremia.", discordant:true, node:"N12" },
    { track:"T2", org:"Enterobacterales", drug:"Ciprofloxacin", eucast:"S ≤0.25 / I = 0.5 / R >0.5 (Salmonella ≤0.06)", clsi:"S ≤0.25 / I = 0.5 / R ≥1 (Salmonella ≤0.06)", clash:"Numerically aligned (EUCAST I vs CLSI I)", rule:"MIC 0.25–0.5 frequently hides single gyrA or qnr mutation.", discordant:false, node:"N12" },
    { track:"T2", org:"Salmonella enterica (Typhi / NTS)", drug:"Ciprofloxacin / Azithromycin / Ceftriaxone", eucast:"CIP S ≤0.06 / R >0.06 (No I!); CRO S ≤1; AZM Typhi ECOFF ≤16", clsi:"Ed36: CIP S ≤0.06 / I = 0.12–0.5 / R ≥1; AZM Typhi S ≤16 / R ≥32", clash:"MIC 0.12–0.25 = Salmonella I/R vs Generic Ent 'S'! (Pefloxacin 5 µg screen)", rule:"ICMR AMRSN: >95% Indian S. Typhi FQ-R; use CRO (IV) or AZM (PO). Suppress 1st/2nd-gen ceph & AGs!", discordant:true, node:"N12", preset:"PR13" },
    { track:"T3", org:"AmpC HECK-Yes (E. cloacae, K. aerogenes, C. freundii)", drug:"Ceftriaxone / Ceftazidime", eucast:"CRO S ≤1 / I = 2 / R >2; CAZ S ≤1 / I = 2–4", clsi:"CRO S ≤1 / I = 2 / R ≥4; CAZ S ≤4 / I = 8", clash:"Both report wild-type 'S' — Phenotypic Trap!", rule:"Avoid 3GCs & TZP in invasive HECK-Yes; use FEP (MIC ≤2) or carbapenem.", discordant:true, node:"N13", preset:"PR04" },
    { track:"T4", org:"S. aureus", drug:"Oxacillin / Cefoxitin", eucast:"OXA S ≤2 / R >2; FOX S ≤4 (disk <22 mm)", clsi:"OXA S ≤2 / R ≥4; FOX S ≤4 (disk ≤21 mm)", clash:"Aligned — Cefoxitin mandatory for mecC!", rule:"2% NaCl, ≤35°C, 24h; distinguish mecC (OXA-S/FOX-R) & BORSA (FOX-S/OXA-R).", discordant:false, node:"N14" },
    { track:"T4", org:"S. aureus", drug:"Vancomycin", eucast:"S ≤2 / R >2 (No I category)", clsi:"S ≤2 / I = 4–8 (VISA) / R ≥16", clash:"MIC 4–8 = EUCAST R vs CLSI I; MIC 2 = Hidden Trap", rule:"Etest reads 0.5–1 log2 > BMD; target AUC/MIC 400–600; check hVISA.", discordant:true, node:"N14", preset:"PR05" },
    { track:"T4", org:"S. aureus", drug:"Ceftaroline", eucast:"v16 Binary: S ≤1 / R >1", clsi:"S ≤1 / SDD = 2–4 / R ≥8 (Ed36)", clash:"MIC 2–4 = EUCAST R vs CLSI SDD!", rule:"CLSI SDD requires 600 mg IV q8h over 2h.", discordant:true, node:"N14" },
    { track:"T4", org:"S. aureus", drug:"Daptomycin", eucast:"S ≤1 / R >1", clsi:"S ≤1 / NS >1", clash:"Aligned — Lung Surfactant Contraindication!", rule:"NEVER use in pneumonia; Ca²⁺ 50 mg/L BMD; 8–10 mg/kg in MRSA BSI/IE.", discordant:false, node:"N23", preset:"PR05" },
    { track:"T4", org:"E. faecium", drug:"Daptomycin", eucast:"IE — Insufficient Evidence (NO BP)", clsi:"NO 'S' · SDD ≤4 (8–12 mg/kg) / R ≥8 (Ed36)", clash:"Complete Divergence: EUCAST IE vs CLSI SDD!", rule:"MIC 3–4 harbors liaFSR → pair DAP 10–12 mg/kg + β-lactam in IE/BSI.", discordant:true, node:"N14", preset:"PR06" },
    { track:"T4", org:"E. faecalis / E. faecium", drug:"Linezolid", eucast:"S ≤4 / R >4", clsi:"S ≤2 / I = 4 / R ≥8", clash:"MIC 4 = EUCAST S vs CLSI I", rule:"Check optrA/poxtA/cfr; TDM trough 2–7 mg/L if >14 days.", discordant:true, node:"N14" },
    { track:"T5", org:"Ent / Pa / A. baumannii", drug:"Colistin / Polymyxin B", eucast:"v16: S ≤2 (BMD only + combo warning) / R >2", clsi:"Ed36: NO 'S' · I ≤2 (BMD only) / R ≥4", clash:"MIC ≤2 = EUCAST S vs CLSI I (No 'S' category!)", rule:"ISO-BMD untreated polystyrene ONLY (disk/agar/gradient/automated INVALID; QC NCTC 13846).", discordant:true, node:"N15", preset:"PR07" },
    { track:"T5", org:"A. baumannii (CRAB)", drug:"Sulbactam-Durlobactam", eucast:"No official EUCAST v16 BP yet (IE)", clsi:"CLSI Ed36: S ≤4/4 / I = 8/4 / R ≥16/4", clash:"CLSI/FDA established; EUCAST absent", rule:"IDSA preferred CRAB agent (+ carbapenem); inactive vs NDM-CRAB.", discordant:true, node:"N15", preset:"PR07" },
    { track:"T5", org:"A. baumannii (CRAB)", drug:"Cefiderocol", eucast:"No clinical BP (PK/PD ≤2, disk ≥17 mm)", clsi:"CLSI Ed36 S ≤4 / I = 8 / R ≥16 · FDA S ≤1 / R ≥4", clash:"3-Way Split + CREDIBLE-CR Heteroresistance!", rule:"ID-CAMHB BMD; salvage combination ONLY; >1 skipped well invalid.", discordant:true, node:"N15", preset:"PR07" },
    { track:"T5", org:"S. maltophilia", drug:"Minocycline", eucast:"No EUCAST v16 BP (IE)", clsi:"CLSI Ed36 (since Ed34): S ≤1 / I = 2 / R ≥4!", clash:"Lowered from legacy ≤4; EUCAST absent", rule:"Suppress legacy MIC 2–4 'S' calls; dose 200 mg IV/PO q12h in combo.", discordant:true, node:"N15", preset:"PR08" },
    { track:"T5", org:"S. maltophilia", drug:"Ceftazidime", eucast:"No EUCAST BP", clsi:"DELETED (CLSI Ed34–36)!", clash:"Deleted due to L1/L2 β-lactamases!", rule:"NEVER test or use CAZ; switch to CZA + ATM.", discordant:true, node:"N15", preset:"PR08" },
    { track:"T5", org:"S. maltophilia", drug:"TMP-SMX", eucast:"S ≤0.001 / I ≤4 / R >4", clsi:"S ≤2/38 / R ≥4/76", clash:"MIC 2 = EUCAST I vs CLSI S; MIC 4 = EUCAST I vs CLSI R!", rule:"Read at 80% inhibition (ignore trailing); 8–12 mg/kg/day TMP.", discordant:true, node:"N15", preset:"PR08" },
    { track:"T6", org:"Enterobacterales / CRAB", drug:"Tigecycline / Eravacycline", eucast:"E. coli S ≤0.5 / R >0.5; Non-E. coli & CRAB = IE", clsi:"No CLSI BP · FDA Ent TGC S ≤2, ERV S ≤0.5", clash:"4-Fold TGC Gap (≤0.5 vs ≤2); No CRAB BP!", rule:"High Vd / low serum-urine (FDA mortality warning); never BSI/UTI monotherapy.", discordant:true, node:"N16" },
    { track:"T7", org:"M. abscessus complex", drug:"Clarithromycin", eucast:"Follows CLSI M24S (2nd ed., Day-14 read)", clsi:"CLSI M24S (2nd ed.): S ≤2 / I = 4 / R ≥8 (Day 3 & 14)", clash:"Day-3 'S' vs Day-14 'R' in erm(41) T28!", rule:"Mandatory 14-day read + subspecies/erm(41) T28 vs T28C/rrl sequencing.", discordant:true, node:"N17", preset:"PR10" },
    { track:"T7", org:"MAC / MTBC", drug:"AMK (IV vs ALIS) / BDQ / MFX", eucast:"MAC: IV ≤16 vs ALIS ≤64; TB MGIT CC: BDQ 1, MFX 0.25 (CB 1)", clsi:"CLSI M24S (2nd ed.) aligns route-specific MAC & WHO MGIT CC", clash:"Route-specific AMK (64 = IV R vs ALIS S); MFX CC vs CB!", rule:"Ignore MAC RIF/EMB MICs; pair MTBC MGIT with WHO WGS (Rv0678).", discordant:true, node:"N17" }
  ];

  // ============================================================================
  // 12 ONE-CLICK MASTER TRAP PRESETS (PR01–PR12)
  // ============================================================================
  const PRESETS = [
    {
      id: "PR01",
      shortTitle: "P. aeruginosa · TZP 16 · ARC",
      title: "Pseudomonas 'I' Misread vs. CLSI 'S' Bolus Failure in ARC",
      badge: "EUCAST I ≠ CLSI S",
      track: "T1",
      inputs: { organism: "p_aeruginosa", drug: "TZP", mic: "16", method: "VITEK2", marker: "NONE", site: "PNEUMONIA_VAP", host: "ARC" },
      vignette: "ICU VAP with wild-type P. aeruginosa (TZP MIC 16 on VITEK 2, CrCl 148 mL/min ARC). EUCAST 'I' risks needless meropenem escalation, while CLSI 'S' risks standard bolus PTA failure and ±1 dilution R-cliff."
    },
    {
      id: "PR02",
      shortTitle: "K. pneumo · KPC-31 · MEM 0.5",
      title: "KPC-31 Ω-Loop Paradoxical MEM-S / CZA-R Shift",
      badge: "PARADOXICAL SHIFT",
      track: "T2",
      inputs: { organism: "ent_kpneumo", drug: "MEM", mic: "0.5", method: "BMD", marker: "KPC_OMEGA", site: "BLOOD_IE", host: "SEPTIC_SHOCK" },
      vignette: "Recurrent ICU K. pneumoniae BSI after 10 days of CZA: CZA MIC 64 (R), MEM MIC 0.5 (S), blaKPC PCR POS yet NG-Test CARBA 5 & mCIM NEG. Meropenem monotherapy rapidly reverts to wild-type KPC."
    },
    {
      id: "PR03",
      shortTitle: "E. coli ESBL · TZP 16 · Shock",
      title: "ESBL Bacteremia + TZP ATU/SDD (MERINO Trap)",
      badge: "ATU vs SDD · MERINO",
      track: "T2",
      inputs: { organism: "ent_ecoli", drug: "TZP", mic: "16", method: "GRADIENT", marker: "ESBL", site: "BLOOD_IE", host: "SEPTIC_SHOCK" },
      vignette: "Biliary sepsis due to blaCTX-M-15 + blaOXA-1 E. coli (TZP MIC 16 by gradient strip). EUCAST R/ATU vs CLSI SDD, compounded by severe inoculum effect and MERINO excess mortality."
    },
    {
      id: "PR04",
      shortTitle: "K. aerogenes AmpC · FEP 8",
      title: "High-Risk AmpC Derepression + Cefepime SDD vs. R",
      badge: "EUCAST R ≠ CLSI SDD",
      track: "T3",
      inputs: { organism: "ampc_kaerogenes", drug: "FEP", mic: "8", method: "BMD", marker: "NONE", site: "IAI_ABSCESS", host: "HIGH_INOCULUM" },
      vignette: "Post-op intra-abdominal abscess + BSI with K. aerogenes (CRO 0.5 S, FEP 8). CRO fails via AmpC derepression; FEP 8 is CLSI SDD (usable at 2 g q8h 3h EI per IDSA if ESBL is NOT identified) yet EUCAST R (>4) — check ESBL status, optimize EI or switch to carbapenem in high-inoculum shock."
    },
    {
      id: "PR05",
      shortTitle: "MRSA VAP · DAP 0.5 (Surfactant)",
      title: "MRSA Pneumonia: Surfactant-Inactivated Daptomycin",
      badge: "CRITICAL SITE TRAP",
      track: "T4",
      inputs: { organism: "sa_mrsa", drug: "DAP", mic: "0.5", method: "BMD", marker: "MECA", site: "PNEUMONIA_VAP", host: "SEPTIC_SHOCK" },
      vignette: "Necrotizing MRSA pneumonia with persistent fever on vancomycin (Etest 2.0): team switches to DAP (MIC 0.5 S) — catastrophic clinical failure because pulmonary surfactant irreversibly inactivates daptomycin."
    },
    {
      id: "PR06",
      shortTitle: "VRE E. faecium · DAP 4 · IE",
      title: "VRE E. faecium DAP SDD vs. EUCAST IE + liaFSR Trap",
      badge: "CLSI SDD ≠ EUCAST IE",
      track: "T4",
      inputs: { organism: "entc_faecium", drug: "DAP", mic: "4", method: "BMD", marker: "VAN_AB", site: "BLOOD_IE", host: "HIGH_INOCULUM" },
      vignette: "Prosthetic valve VRE E. faecium endocarditis failing DAP 6 mg/kg (MIC 4 by Ca²⁺-BMD). CLSI SDD ≤4 vs EUCAST IE; MIC 3–4 strongly predicts liaFSR mutation requiring DAP 10–12 mg/kg + β-lactam."
    },
    {
      id: "PR07",
      shortTitle: "CRAB VAP · Colistin 1 (VITEK)",
      title: "CRAB Colistin VITEK Artifact & CLSI I-Only Rule",
      badge: "METHOD INVALID",
      track: "T5",
      inputs: { organism: "a_baumannii", drug: "CST", mic: "1", method: "VITEK2", marker: "NONE", site: "PNEUMONIA_VAP", host: "CRRT_HD" },
      vignette: "ICU CRAB VAP on CVVHDF with VITEK 2 colistin MIC 1. VITEK 2 has unacceptable VME (ISO-BMD only!), CLSI has NO 'S' category (I ≤2), and colistin monotherapy fails CRAB VAP."
    },
    {
      id: "PR08",
      shortTitle: "S. maltophilia · MIN 2 (Ed36)",
      title: "S. maltophilia Lowered Minocycline BP & Legacy Panel Trap",
      badge: "CLSI Ed36 SHIFT",
      track: "T5",
      inputs: { organism: "s_maltophilia", drug: "MIN", mic: "2", method: "BMD", marker: "NONE", site: "PNEUMONIA_VAP", host: "SEPTIC_SHOCK" },
      vignette: "Neutropenic hemorrhagic S. maltophilia pneumonia with MIN MIC 2. Legacy pre-2024 panels call MIC 2 'S', but CLSI Ed36 (since Ed34) lowered minocycline to S ≤1 / I = 2 / R ≥4 and deleted ceftazidime entirely!"
    },
    {
      id: "PR09",
      shortTitle: "K. pneumo Pyelo · FOF IV 32",
      title: "Fosfomycin BMD Invalidity, fosA & EUCAST Non-E. coli Removal",
      badge: "BP DELETED + BMD FAIL",
      track: "T2",
      inputs: { organism: "ent_kpneumo", drug: "FOF_IV", mic: "32", method: "VITEK2", marker: "ESBL", site: "CUTI_PYELO", host: "STANDARD" },
      vignette: "Febrile ESBL K. pneumoniae pyelonephritis with VITEK fosfomycin MIC 32. Wrong method (agar dilution+G6P required), chromosomal fosA, and EUCAST (since v14/v15, maintained v16) deleted legacy non-E. coli IV ≤32 BP."
    },
    {
      id: "PR10",
      shortTitle: "M. abscessus · CLR 1 (Day 3)",
      title: "M. abscessus Day-3 False-Susceptible Clarithromycin (erm41 T28)",
      badge: "INDUCIBLE DAY-14 R",
      track: "T7",
      inputs: { organism: "myco_abscessus", drug: "CLR", mic: "1", method: "BMD", marker: "ERM41_T28", site: "PNEUMONIA_VAP", host: "STANDARD" },
      vignette: "Cavitary M. abscessus subsp. abscessus lung disease with Day-3 clarithromycin MIC 1 (S) and functional erm(41) T28 sequevar — flips to Day-14 R (≥16) per CLSI M24S (2nd ed.), disqualifying macrolide as an active core agent."
    },
    {
      id: "PR11",
      shortTitle: "E. coli uUTI · Oral FOF 32",
      title: "Oral Fosfomycin 8-Fold EUCAST vs. CLSI Divergence",
      badge: "EUCAST R ≠ CLSI S",
      track: "T2",
      inputs: { organism: "ent_ecoli", drug: "FOF_PO", mic: "32", method: "AGAR_DIL", marker: "NONE", site: "UUTI", host: "STANDARD" },
      vignette: "Uncomplicated E. coli cystitis with agar-dilution (+G6P) fosfomycin MIC 32 mg/L: EUCAST v16 calls Resistant (>8) whereas CLSI M100 Ed36 calls Susceptible (≤64)."
    },
    {
      id: "PR12",
      shortTitle: "NDM K. pneumo · FDC 4 (Etest)",
      title: "MBL-CRE Cefiderocol MIC 4 Split & Gradient Strip Error",
      badge: "EUCAST R ≠ CLSI S",
      track: "T2",
      inputs: { organism: "ent_kpneumo", drug: "FDC", mic: "4", method: "GRADIENT", marker: "MBL", site: "PNEUMONIA_VAP", host: "SEPTIC_SHOCK" },
      vignette: "NDM-5 K. pneumoniae VAP with gradient strip cefiderocol MIC 4. Gradient strip is unvalidated for Enterobacterales/NDM, and MIC 4 is EUCAST R (>2) vs CLSI/FDA S (≤4) — pivot to ATM-AVI / CZA+ATM."
    },
    {
      id: "PR13",
      shortTitle: "S. Typhi BSI · CIP 0.25 (ICMR)",
      title: "Salmonella Typhi Fluoroquinolone Breakpoint Trap (ICMR AMRSN >95% FQ-R)",
      badge: "SALM ≤0.06 ≠ ENT ≤0.25",
      track: "T2",
      inputs: { organism: "salm_typhi", drug: "CIP", mic: "0.25", method: "VITEK2", marker: "NONE", site: "BLOOD_IE", host: "STANDARD" },
      vignette: "Enteric fever bacteremia in India with S. Typhi CIP MIC 0.25 mg/L: generic Enterobacterales tables call 0.25 'S', but Salmonella-specific breakpoints call it EUCAST R (>0.06) / CLSI I (0.12–0.5)! ICMR AMRSN shows >95% Indian S. Typhi FQ resistance — treat with ceftriaxone (IV) or azithromycin (PO)."
    }
  ];

  window.ASTStudio.CLINICAL = {
    ONTOLOGY,
    ICMR_CONTEXT,
    ORGANISMS,
    DRUGS,
    MIC_LADDER,
    METHODS,
    MARKERS,
    SITES,
    HOSTS,
    BREAKPOINT_DB,
    INTRINSIC_R,
    TRACKS,
    PITFALLS,
    MATRIX_ROWS,
    LEDGER,
    PRESETS
  };
})();
