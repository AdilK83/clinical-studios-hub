/* ============================================================================
   EUCAST vs. CLSI AST Discordance & Pitfall Resolution Studio
   30-Node Master Decision Flowchart Graph (Stages 0–5, N01–N30)
   Zero-Orphan, Zero-Dead-End Topology with Bidirectional Cross-Links
   ============================================================================ */
(function () {
  "use strict";
  window.ASTStudio = window.ASTStudio || {};

  const STAGES = [
    { id: 0, code: "STAGE 0", name: "Entry & Trigger Gates", subtitle: "Discordance, borderline MIC, mismatch, or clinical failure" },
    { id: 1, code: "STAGE 1", name: "Analytical & Pre-Analytical Audit", subtitle: "Method validity, media/cations, inoculum, HR & ATU" },
    { id: 2, code: "STAGE 2", name: "Bug–Drug Controversy Tracks", subtitle: "7 high-controversy pathogen–antimicrobial domains" },
    { id: 3, code: "STAGE 3", name: "Genotype–Phenotype Reconciliation", subtitle: "Precedence rules, paradoxical shifts & synergy" },
    { id: 4, code: "STAGE 4", name: "PK/PD & Host-Site Translation", subtitle: "I/SDD dosing, penetration, ARC/CRRT & TDM" },
    { id: 5, code: "STAGE 5", name: "Bedside Action & Escalation", subtitle: "Definitive therapy, reference lab, source control & fallback" }
  ];

  const SEMANTIC_META = {
    conflict:   { label: "CONFLICT",    title: "Breakpoint Conflict", color: "#B45309" },
    trap:       { label: "METHOD TRAP", title: "Methodological Trap", color: "#BE123C" },
    mechanism:  { label: "MECHANISM",   title: "Resistance Mechanism", color: "#6D28D9" },
    pkpd:       { label: "PK/PD",       title: "PK/PD & Host Modifier", color: "#0F766E" },
    resolution: { label: "RESOLUTION",  title: "Actionable Resolution", color: "#15803D" },
    warning:    { label: "HIGH RISK",   title: "High-Risk Warning / Do-Not-Use", color: "#991B1B" }
  };

  const NODES = [
    // ======================= STAGE 0: ENTRY & TRIGGERS =======================
    {
      id: "N01", stage: 0, row: 0, type: "conflict",
      title: "EUCAST vs. CLSI Category Discordance",
      rule: "Same MIC yields divergent S / I / SDD / R / IE calls across committees.",
      microTag: "EUCAST v16 ≠ CLSI Ed36", nextCue: "Audit method → N05",
      actionHeadline: "Deconstruct whether discordance reflects dosing-exposure semantics (EUCAST 'I' vs CLSI 'S/SDD'), stricter PK/PD cutoffs, or intentional breakpoint withdrawal ('IE').",
      eucastBox: "v16.0 (Jan 2026) / v16.1 (Jun 2026, split GN/GP anaerobes): S = standard dose; I = Susceptible, INCREASED EXPOSURE; ATU = technical uncertainty; IE = no BP.",
      clsiBox: "M100 Ed36 (2026): S = standard; SDD = maximal dose mandatory; I = buffer/urine/higher dose; Colistin NO 'S' (I ≤2); P. aeruginosa GEN removed & AMK urine-only.",
      whyDisagree: "EUCAST links category directly to dosing exposure (e.g., off-scale S ≤0.001 for P. aeruginosa), whereas CLSI separates SDD from a broader technical-buffer 'I'.",
      pitfalls: [
        "Misreading EUCAST 'I' as 'Avoid/Resistant' drives unnecessary carbapenem escalation for wild-type P. aeruginosa.",
        "Missing CLSI SDD dosing footnotes leads to standard-dose clinical failure (FEP 4–8, TZP 16, E. faecium DAP ≤4).",
        "Extrapolating legacy/FDA breakpoints when EUCAST assigns IE or CLSI deletes an agent (S. maltophilia CAZ)."
      ],
      dosing: "When discordance is exposure-only (e.g., P. aeruginosa TZP 16, FEP 8, CIP 0.5), retain the narrower drug and enforce EUCAST high-dose extended infusion (`N22`).",
      fallback: "If local LIS hides exact MICs (reporting S/I/R only), phone microbiology for the raw MIC and testing platform before making a class switch.",
      linkedTracks: ["T1", "T2", "T5"], linkedPitfalls: ["P4"], linkedPresets: ["PR01", "PR04", "PR11"]
    },
    {
      id: "N02", stage: 0, row: 1, type: "conflict",
      title: "Borderline MIC (±1 log2) / ATU / SDD",
      rule: "MIC sits within ±1 dilution of breakpoint, EUCAST ATU, or CLSI SDD.",
      microTag: "±1 log2 R-CLIFF", nextCue: "Verify EA/CA → N09",
      actionHeadline: "Recognize that a single ±1 two-fold dilution shift (intrinsic BMD variance) flips categorical calls on tight breakpoints—verify assay precision and maximize PK/PD exposure.",
      eucastBox: "Formal ATU flags (Ent TZP 16, E. coli AMC 8, FDC disk 21–23 mm) prohibit silent unmodified release.",
      clsiBox: "SDD (FEP 4–8, TZP 16, CPT 2–4, E. faecium DAP ≤4) demands explicit maximal dosing regimens.",
      whyDisagree: "EUCAST isolates technical grey zones into ATUs requiring laboratory intervention; CLSI absorbs part of that variance into 'I' or SDD footnotes.",
      pitfalls: [
        "Automated panels frequently vary ±1–2 dilutions right at Enterobacterales TZP 8–16 and FEP 4–8.",
        "Treating a septic-shock or ARC patient with a drug sitting 1 dilution below R guarantees sub-90% PTA under bolus dosing."
      ],
      dosing: "In septic shock, ARC, or deep-seated infection, either switch to an agent ≥2 dilutions below breakpoint OR deploy extended/continuous infusion + β-lactam TDM (`N25`).",
      fallback: "When confirmatory BMD is unavailable for an ATU MIC, default conservatively to an unambiguous alternative class in critically ill patients.",
      linkedTracks: ["T1", "T2", "T3"], linkedPitfalls: ["P4", "P5"], linkedPresets: ["PR01", "PR03", "PR04"]
    },
    {
      id: "N03", stage: 0, row: 2, type: "mechanism",
      title: "Genotypic–Phenotypic Mismatch",
      rule: "Rapid PCR/LFA/WGS marker conflicts with phenotypic MIC or zone.",
      microTag: "GENE+ vs PHENO-S", nextCue: "Reconcile → N18–N20",
      actionHeadline: "First exclude mixed culture/contamination (`N05`), then apply strict precedence: confirmed carbapenemase, mecA/mecC, vanA/B, or erm(41) T28 overrides phenotypic 'S', while negative targeted PCR never overrides phenotypic 'R'.",
      eucastBox: "EUCAST mandates carbapenemase screening whenever Enterobacterales MEM MIC >0.125 mg/L (or 10 µg disk <28 mm).",
      clsiBox: "CLSI mandates carbapenemase testing (mCIM/eCIM/PCR) for CRE or ETP ≥2 / MEM 2–4, and cefoxitin screening for mecA/mecC.",
      whyDisagree: "Both committees align on core genetic overrides, but EUCAST uses a much tighter meropenem screening cutoff (>0.125 mg/L) to capture low-MIC OXA-48 producers.",
      pitfalls: [
        "KPC-31/33 Ω-loop variants turn CARBA 5 & mCIM false-negative and restore MEM MIC ≤1 while blaKPC PCR stays positive!",
        "mecC MRSA tests oxacillin-S and PBP2a-LFA negative (caught only by cefoxitin or mecC PCR).",
        "M. abscessus erm(41) T28 reads Day-3 clarithromycin 'S' before flipping to Day-14 'R'."
      ],
      dosing: "Treat according to the confirmed resistance mechanism (e.g., MVB for KPC-31/33; CZA for OXA-48; CZA+ATM for MBL) while awaiting WGS/confirmatory BMD.",
      fallback: "If rapid molecular panels are unavailable, trigger bench phenotypic tests (`N21`: mCIM/eCIM, cefoxitin disk, 14-day macrolide hold).",
      linkedTracks: ["T2", "T4", "T7"], linkedPitfalls: ["P2", "P5"], linkedPresets: ["PR02", "PR10", "PR12"]
    },
    {
      id: "N04", stage: 0, row: 3, type: "warning",
      title: "Clinical Failure Despite Reported 'S'",
      rule: "Persistent BSI (≥48–72h), worsening shock, or relapse on 'S' therapy.",
      microTag: "SILENT FAILURE", nextCue: "Full trap audit → N05",
      actionHeadline: "Assume a hidden analytical, biological, compartmental, or PK/PD failure until proven otherwise—audit all 6 failure axes systematically.",
      eucastBox: "In vitro susceptibility never guarantees clinical cure in undrained abscesses, surfactant-inactivated lung, or ARC.",
      clsiBox: "Explicitly cautions against relying on in vitro 'S' for daptomycin in lung, oral FOF/NIT in pyelonephritis, or 3GCs in HECK-Yes AmpC.",
      whyDisagree: "Both committees converge here: clinical non-response overrides an automated 'S' printout.",
      pitfalls: [
        "Axis 1 (Method): Colistin VITEK/Etest, FDC in iron-replete CAMHB, FOF in BMD.",
        "Axis 2 (Inoculum): MSSA cefazolin (CzIE), ESBL TZP/FEP, AmpC 3GCs.",
        "Axis 3 (Heteroresistance): hVISA (VAN MIC 2), FDC/CST in CRAB.",
        "Axis 4 (Compartment): DAP in pneumonia, TGC in blood/urine, oral FOF in pyelo.",
        "Axis 5 (Host PK): ARC CrCl >130, hypoalbuminemia, premature AKI dose cut.",
        "Axis 6 (Source): Retained CVC, prosthetic valve, undrained abscess/stent."
      ],
      dosing: "Broaden/switch empirically away from the failing class, draw repeat blood cultures q24–48h, pursue urgent source control (`N29`), and dispatch isolate for reference BMD/synergy (`N28`).",
      fallback: "If reference confirmation takes >48h, stabilize with a mechanistically distinct bactericidal class optimized by extended infusion.",
      linkedTracks: ["T3", "T4", "T5", "T6"], linkedPitfalls: ["P1", "P2", "P5"], linkedPresets: ["PR05", "PR06", "PR07"]
    },

    // ======================= STAGE 1: ANALYTICAL AUDIT =======================
    {
      id: "N05", stage: 1, row: 0, type: "trap",
      title: "AST Platform & Method Fidelity Gate",
      rule: "Audit BMD vs. Agar Dilution vs. Gradient Strip vs. Disk vs. Automated.",
      microTag: "PLATFORM BIAS", nextCue: "Check media → N06",
      actionHeadline: "Immediately reject categorically invalid platform–drug pairings (non-BMD colistin, BMD fosfomycin, iron-replete/Etest cefiderocol, disk VAN/DAP) before interpreting any MIC.",
      eucastBox: "ISO 20776-1 BMD mandatory for colistin (disk, agar dilution, gradient strips & automated cards invalid; QC E. coli NCTC 13846); ID-CAMHB BMD for FDC; Agar+G6P for FOF; v16.1 anaerobic disk v3.0.",
      clsiBox: "CLSI Ed36 prohibits BMD for fosfomycin, disk/agar/gradient for colistin, and disk for VAN/DAP; validates CBDE for Ent/Pa colistin.",
      whyDisagree: "EUCAST and CLSI strongly agree on gold-standard reference assays, though EUCAST allows disk diffusion for E. coli uUTI fosfomycin (ignoring inner microcolonies).",
      pitfalls: [
        "VITEK 2 / Phoenix / MicroScan: High VME (false-S) for colistin; variable TZP/FEP at MIC 8–16; can miss mecC MRSA and low-MIC OXA-48.",
        "Gradient Strips (Etest/MTS): Read 0.5–1.5 log2 higher than BMD for S. aureus vancomycin; invalid for colistin; FDC MTS cleared ONLY for P. aeruginosa.",
        "Disk Diffusion: Invalid for colistin, daptomycin, and S. aureus vancomycin — yet preferred for cefoxitin MRSA screen."
      ],
      dosing: "Never de-escalate to an agent validated only by an invalid assay; initiate a safe empiric bridge while dispatching reference testing (`N28`).",
      fallback: "Where ISO-BMD is unavailable for colistin, perform CLSI 4-tube Colistin Broth Disk Elution (CBDE) for Enterobacterales/P. aeruginosa (`N30`).",
      linkedTracks: ["T1", "T2", "T4", "T5"], linkedPitfalls: ["P5", "P6"], linkedPresets: ["PR01", "PR05", "PR07", "PR09", "PR12"]
    },
    {
      id: "N06", stage: 1, row: 1, type: "trap",
      title: "Media, Cation & Supplement Gate",
      rule: "Verify ID-CAMHB (FDC), G6P (FOF), Ca²⁺ 50 (DAP), plastic (CST), NaCl/pH.",
      microTag: "ID-CAMHB · G6P · Ca²⁺", nextCue: "Inoculum check → N07",
      actionHeadline: "Verify exact chemical media compliance—single-ion or supplement errors produce 2-to-8-fold false MIC shifts that masquerade as resistance or susceptibility.",
      eucastBox: "Mandates Chelex-100 ID-CAMHB (Fe³⁺ ≤0.03 mg/L), 25 mg/L G6P agar (FOF), 50 mg/L Ca²⁺ (DAP), untreated polystyrene without Tween-80 (CST).",
      clsiBox: "Identical chemical specifications in M07/M100; emphasizes 2% NaCl & ≤35°C for oxacillin and ambient air (no 5% CO₂) for macrolides/aminoglycosides.",
      whyDisagree: "Harmonized ISO/CLSI/EUCAST reference chemistry; pitfalls arise when routine benches deviate from QC tolerances.",
      pitfalls: [
        "Standard CAMHB (Fe-replete) represses TonB siderophore receptors → false cefiderocol R.",
        "Standard CAMHB (Ca²⁺ 20–25 vs 50 mg/L) elevates daptomycin MIC 2–4×.",
        "Tissue-culture–treated plates bind colistin (false R); Tween-80 disrupts MIC (false S).",
        "Omitting 25 mg/L G6P fails to induce UhpT transporter → false fosfomycin R.",
        "5% CO₂ acidifies agar pH → false macrolide & aminoglycoside resistance; aged broth (>12h) degrades tigecycline."
      ],
      dosing: "Treat unexpected R on FDC, DAP, FOF, CST, or TGC with skepticism until media supplement QC is confirmed; avoid premature switch to inferior salvage therapy.",
      fallback: "If lab cannot confirm ID-CAMHB, 50 mg/L Ca²⁺, or G6P supplementation, hold categorical reporting and send out to reference laboratory (`N28`).",
      linkedTracks: ["T2", "T4", "T5", "T6"], linkedPitfalls: ["P3", "P6"], linkedPresets: ["PR06", "PR07", "PR09", "PR12"]
    },
    {
      id: "N07", stage: 1, row: 2, type: "warning",
      title: "Inoculum Effect (IE) Gate",
      rule: "10⁷ CFU/mL burden hydrolyzes β-lactams masked at 5×10⁵ standard AST.",
      microTag: "10⁷ vs 5×10⁵ CFU", nextCue: "HR/Read check → N08",
      actionHeadline: "In endocarditis, undrained abscesses, empyema, osteomyelitis, or severe VAP, suspect ≥8-fold inoculum-driven MIC surges for MSSA cefazolin, ESBL TZP/FEP, AmpC 3GCs, and NDM cefiderocol.",
      eucastBox: "Standardized to 5×10⁵ CFU/mL; acknowledges clinical inoculum failures via organism/mechanism warnings.",
      clsiBox: "Standardized to 5×10⁵ CFU/mL; IDSA 2024 explicitly translates ESBL & AmpC inoculum effects into avoiding TZP/3GCs/FEP-SDD in invasive disease.",
      whyDisagree: "Neither committee runs routine 10⁷ CFU AST—clinicians must integrate anatomical burden at the bedside.",
      pitfalls: [
        "MSSA + Cefazolin (blaZ Type A/C): Routine MIC ≤2 jumps ≥16 at 10⁷ CFU → relapse/mortality in un-debulked MSSA IE.",
        "ESBL Enterobacterales + TZP: Explains MERINO trial excess mortality despite MIC ≤8.",
        "High-Risk AmpC + 3GCs: High burden ensures pre-existing ampD/ampR derepressed mutants."
      ],
      dosing: "Debulk/drain source urgently (`N29`) and choose inoculum-resilient therapy (meropenem for ESBL/AmpC; nafcillin/oxacillin for deep un-debulked MSSA IE).",
      fallback: "If blaZ typing or high-inoculum testing is unavailable, use clinical severity + source-control status to prefer nafcillin/oxacillin over cefazolin in MSSA IE with persistent bacteremia.",
      linkedTracks: ["T2", "T3", "T4"], linkedPitfalls: ["P1"], linkedPresets: ["PR03", "PR04"]
    },
    {
      id: "N08", stage: 1, row: 3, type: "trap",
      title: "Heteroresistance, Trailing & Read Window",
      rule: "Resistant 10⁻⁷–10⁻⁵ subpopulations, 80% trailing rules & 14-day/24h holds.",
      microTag: "hVISA · 80% · D14", nextCue: "EA/CA check → N09",
      actionHeadline: "Audit incubation duration and endpoint reading criteria before accepting 'S' or 'R'—heteroresistant clones fail monotherapy, while misread trailing haze fabricates false resistance.",
      eucastBox: "Enforces 80% inhibition for TMP-SMX/linezolid, 24h read for S. aureus OXA & Enterococcus VAN, and warns against FDC skipped wells.",
      clsiBox: "CLSI M24S mandates 14-day clarithromycin incubation for M. abscessus; PAP-AUC ≥0.90 defines hVISA; 80% rule for TMP-SMX.",
      whyDisagree: "Strong methodological consensus; failures happen when rapid automated cards release 8–16h reads prematurely.",
      pitfalls: [
        "M. abscessus clarithromycin read at Day 3 misses inducible erm(41) T28 (flips R by Day 14).",
        "S. maltophilia TMP-SMX read at 100% clear instead of 80% inhibition causes massive false resistance.",
        "CRAB cefiderocol & colistin harbor 30–50% heteroresistance → monotherapy relapse.",
        "hVISA (S. aureus VAN BMD 1–2) causes persistent bacteremia despite 'S' AST."
      ],
      dosing: "Use combination therapy where heteroresistance is prevalent (CRAB, S. maltophilia, NTM) or switch class (hVISA → high-dose DAP ± CPT).",
      fallback: "When PAP-AUC or erm(41) PCR is unavailable, treat persistent MRSA BSI (>72h on therapeutic VAN AUC) as presumed hVISA, and hold every M. abscessus CLR broth 14 days.",
      linkedTracks: ["T4", "T5", "T7"], linkedPitfalls: ["P2"], linkedPresets: ["PR05", "PR07", "PR08", "PR10"]
    },
    {
      id: "N09", stage: 1, row: 4, type: "conflict",
      title: "EA/CA ±1 log2 Variance & EUCAST ATU",
      rule: "Single doubling dilution flips S ↔ R; apply EUCAST 4-option ATU rule & ECOFF.",
      microTag: "ATU · ECOFF", nextCue: "Taxonomy → N10",
      actionHeadline: "Compare measured MIC against both the ±1 dilution envelope and EUCAST ECOFF: if MIC > ECOFF yet ≤ S breakpoint, an acquired resistance mechanism is already active.",
      eucastBox: "ATU protocol requires 1 of 4 lab actions: repeat via reference BMD, upgrade to R, suppress if better active agents exist, or add explicit clinical warning.",
      clsiBox: "Evaluates ±1 dilution as Essential Agreement (EA ≥90%); uses 'I' as buffer zone and footnotes for technical overlap.",
      whyDisagree: "EUCAST transparently exposes laboratory uncertainty via ATUs; CLSI aims to mask it through buffer categories.",
      pitfalls: [
        "Treating K. pneumoniae with MEM MIC 0.5 (>ECOFF 0.125) without carbapenemase screening misses OXA-48.",
        "Accepting an automated MIC 16 for Enterobacterales TZP without recognizing it sits squarely inside EUCAST ATU."
      ],
      dosing: "If ±1 dilution crosses R in a septic or ARC patient, either switch to a wider-margin agent or commit to extended/continuous infusion + TDM (`N25`).",
      fallback: "In labs without secondary BMD confirmation, adopt EUCAST Option 2 (report R / switch class) for critically ill patients with ATU results.",
      linkedTracks: ["T1", "T2", "T3"], linkedPitfalls: ["P4"], linkedPresets: ["PR01", "PR03", "PR04"]
    },
    {
      id: "N10", stage: 1, row: 5, type: "warning",
      title: "Taxonomy, Intrinsic R & Colonization Gate",
      rule: "Verify modern species ID, expected intrinsic R & infection vs. colonization.",
      microTag: "INTRINSIC R", nextCue: "Enter Track → N11–N17",
      actionHeadline: "Confirm exact species/subspecies ID and filter out intrinsic resistance or non-pathogenic colonization before invoking last-resort antimicrobials.",
      eucastBox: "EUCAST Expected Resistant Phenotypes table strictly overrides any spurious 'S' MIC (e.g., Serratia/Morganella colistin; S. maltophilia carbapenems).",
      clsiBox: "CLSI M100 Appendix B Intrinsic Resistance tables + CLSI Ed34 deletion of ceftazidime for S. maltophilia.",
      whyDisagree: "Both committees agree on biological intrinsic resistance; taxonomic renamings (K. aerogenes, M. abscessus subsp.) create bedside blind spots.",
      pitfalls: [
        "Klebsiella aerogenes (formerly Enterobacter aerogenes) is still a HIGH-RISK inducible AmpC producer!",
        "Serratia marcescens & Morganella morganii are intrinsically resistant to colistin & nitrofurantoin.",
        "Enterococcus spp. are intrinsically resistant to TMP-SMX in vivo (exogenous folate) and cephalosporin monotherapy.",
        "Treating asymptomatic bacteriuria or sputum Enterococcus/Candida colonization triggers avoidable toxicity."
      ],
      dosing: "Halt antibiotic escalation for confirmed colonization; switch immediately off any intrinsically resistant agent regardless of measured MIC.",
      fallback: "If MALDI-TOF cannot separate M. abscessus subspecies, mandate 14-day clarithromycin incubation (`N17`) rather than assuming subsp. massiliense.",
      linkedTracks: ["T3", "T5", "T7"], linkedPitfalls: ["P5"], linkedPresets: ["PR04", "PR08", "PR09", "PR10"]
    },

    // ======================= STAGE 2: 7 CONTROVERSY TRACKS =======================
    {
      id: "N11", stage: 2, row: 0, type: "conflict",
      title: "Track T1: Pseudomonas aeruginosa",
      rule: "EUCAST off-scale 'I' (TZP/FEP/CAZ/CIP), MEM 8 clash & 3-way FDC split.",
      microTag: "TRACK T1 · PAER", nextCue: "Reconcile → N18–N20",
      actionHeadline: "Interpret EUCAST 'I' for wild-type P. aeruginosa as USABLE AT HIGH EXPOSURE, enforce extended infusions even when CLSI prints 'S', and audit the 3-way cefiderocol split (≤2 vs ≤4 vs ≤1).",
      eucastBox: "v16: TZP I ≤16, FEP/CAZ I ≤8, CIP I ≤0.5 (all S ≤0.001); MEM I = 4–8 (CNS R >2); C/T S ≤4; FDC S ≤2 (ATU disk 20–21 mm); AMK S ≤16 (combo/UTI).",
      clsiBox: "Ed36 (2026): TZP S ≤16 / I = 32 / R ≥64; CIP S ≤0.5; GEN REMOVED; AMK Urine ONLY (U) ≤16; MEM R ≥8; FDC CLSI S ≤4 (FDA S ≤1!).",
      whyDisagree: "EUCAST refuses to call standard antipseudomonal dosing 'S'; CLSI retains 'S' for WT while maintaining lower MEM resistance cutoff (≥8 vs >8).",
      pitfalls: [
        "Abandoning TZP/FEP/CIP solely because EUCAST outputs 'I'.",
        "Using standard bolus dosing at CLSI 'S' TZP 16 or CIP 0.5 in ARC/VAP.",
        "PDC Ω-loop mutations conferring C/T + CZA cross-resistance with collateral imipenem sensitivity."
      ],
      dosing: "TZP 4.5 g q6h 3–4h EI; FEP/CAZ 2 g q8h 3h EI; MEM 2 g q8h 3h EI (for MIC 4–8 non-CNS); C/T 3 g q8h 3h EI (HAP/VAP); CIP 400 mg IV q8h / 750 mg PO q12h; FDC 2 g q6h EI in ARC.",
      fallback: "If C/T & CZA resistance emerges and FDC ID-CAMHB is unavailable, test imipenem-relebactam or optimize high-dose colistin/amikacin combination.",
      linkedTracks: ["T1"], linkedPitfalls: ["P4", "P5", "P6"], linkedPresets: ["PR01"],
      icmrTrack: "T1"
    },
    {
      id: "N12", stage: 2, row: 1, type: "mechanism",
      title: "Track T2: Enterobacterales & CRE",
      rule: "MEM >0.125 screen, TZP ATU/SDD, FEP 8, KPC-Ω, ATM-AVI & FOF collapse.",
      microTag: "TRACK T2 · CRE/ESBL", nextCue: "Reconcile → N18–N21",
      actionHeadline: "Screen every MEM >0.125 mg/L isolate for carbapenemases, avoid TZP/FEP-SDD in invasive ESBL BSI, treat MBL-CRE with ATM-AVI/CZA+ATM, and enforce EUCAST v16 fosfomycin restrictions.",
      eucastBox: "v16: MEM S ≤2 / I = 4–8 (screen >0.125); TZP S ≤8 (ATU 16); FEP S ≤1 / I = 2–4 / R >4; ATM-AVI S ≤4; FDC S ≤2; FOF E. coli ONLY S ≤8 (non-E. coli REMOVED!).",
      clsiBox: "Ed36: MEM S ≤1 / I = 2 / R ≥4; TZP S ≤8 / SDD 16; FEP S ≤2 / SDD 4–8; FDC S ≤4; FOF oral E. coli uUTI S ≤64 (NO IV BP).",
      whyDisagree: "Massive divergences at TZP 16 (ATU vs SDD), FEP 8 (R vs SDD), MEM 2–8, FDC 4 (R vs S), and oral FOF 16–64 (8-fold gap). Never equate carbapenem MICs across OXA-48, NDM/MBL, KPC, and porin/efflux!",
      pitfalls: [
        "OXA-48 hiding at MEM MIC 0.5–2 mg/L; KPC-31/33 masquerading as MEM-S + CARBA 5 negative.",
        "MERINO excess mortality with TZP in CTX-M/OXA-1 ESBL BSI.",
        "Testing fosfomycin by BMD or using it for K. pneumoniae (chromosomal fosA) / pyelonephritis."
      ],
      dosing: "ESBL BSI: MEM 1–2 g q8h EI or ETP 1 g q24h (non-shock). KPC: MVB 4 g q8h EI or CZA 2.5 g q8h EI. OXA-48: CZA. MBL: ATM-AVI or simultaneous CZA 2.5 g + ATM 2 g q8h EI.",
      fallback: "If carbapenemase PCR is unavailable, run low-cost bench mCIM + eCIM (<$2/test) + CZA-ATM CBDE synergy (`N21`, `N30`).",
      linkedTracks: ["T2"], linkedPitfalls: ["P1", "P3", "P4", "P6"], linkedPresets: ["PR02", "PR03", "PR09", "PR11", "PR12", "PR13"],
      icmrTrack: "T2"
    },
    {
      id: "N13", stage: 2, row: 2, type: "warning",
      title: "Track T3: AmpC Enterobacterales",
      rule: "Avoid 3GCs/TZP in HECK-Yes despite 'S'; FEP S/SDD (≤8) usable if ESBL absent.",
      microTag: "TRACK T3 · HECK-YES", nextCue: "Reconcile → N19",
      actionHeadline: "Stratify by species: for high-risk inducible AmpC (E. cloacae, K. aerogenes, C. freundii), reject 3GCs & TZP in invasive infection; per IDSA AMR guidance, cefepime (2 g q8h 3h EI) is usable across S and CLSI SDD (MIC ≤8 µg/mL) when ESBL is NOT identified, whereas EUCAST calls MIC 8 R (>4).",
      eucastBox: "Reports wild-type CRO ≤1 & TZP ≤8 as 'S'; FEP S ≤1 / I = 2–4 / R >4 (flagging MIC 8 as R).",
      clsiBox: "Reports wild-type CRO ≤1 & TZP ≤8 as 'S'; FEP S ≤2 / SDD 4–8 (usable with 2 g q8h 3h EI if ESBL not identified).",
      whyDisagree: "Both call WT 3GC 'S', creating a shared bedside trap; at FEP MIC 8, EUCAST R (>4) diverges from CLSI SDD (4–8).",
      pitfalls: [
        "Forgetting Klebsiella aerogenes is former Enterobacter aerogenes (high-risk AmpC!).",
        "Over-escalating low-risk Serratia marcescens or Morganella morganii (<5% derepression) to carbapenems.",
        "Prescribing standard bolus cefepime (1 g q12h) for an SDD (MIC 4–8) isolate or failing to check ESBL status in severe disease."
      ],
      dosing: "FEP MIC ≤2 (or CLSI SDD 4–8 when ESBL NOT identified): Cefepime 2 g IV q8h over 3h EI. Confirmed ESBL, EUCAST MIC >4, or septic shock: Meropenem 1–2 g q8h EI (or Ertapenem 1 g q24h if non-CNS/non-shock). Step down: oral TMP-SMX or FQ.",
      fallback: "If ESBL testing is unavailable and the patient has severe septic shock or EUCAST MIC 8 (R), use a carbapenem while securing source control; otherwise maximize cefepime 2 g q8h 3h EI.",
      linkedTracks: ["T3"], linkedPitfalls: ["P1"], linkedPresets: ["PR04"],
      icmrTrack: "T3"
    },
    {
      id: "N14", stage: 2, row: 3, type: "trap",
      title: "Track T4: S. aureus & Enterococci",
      rule: "mecC/BORSA, VAN Etest vs. BMD & hVISA, DAP lung block, E. faecium SDD/IE.",
      microTag: "TRACK T4 · GP TRAPS", nextCue: "Reconcile → N18–N20",
      actionHeadline: "Use cefoxitin to catch mecC, verify VAN MIC 2 by BMD (never Etest alone), ban daptomycin in pneumonia, and escalate VRE E. faecium DAP MIC 3–4 to high-dose combination.",
      eucastBox: "v16: S. aureus VAN S ≤2 / R >2 (no I); CPT binary S ≤1 / R >1. Enterococcus DAP = IE (no BP); LZD S ≤4.",
      clsiBox: "Ed36: S. aureus VAN I = 4–8 (VISA); CPT SDD 2–4. E. faecium DAP SDD ≤4 (NO S, 8–12 mg/kg); Enterococcus LZD I = 4.",
      whyDisagree: "EUCAST refuses to publish Enterococcus daptomycin breakpoints (IE) and removed ceftaroline I/SDD; CLSI maintains SDD for both.",
      pitfalls: [
        "Daptomycin irreversibly inactivated by pulmonary surfactant (fatal failure in MRSA VAP).",
        "Vancomycin Etest reads 0.5–1.5 log2 higher than BMD; true BMD MIC 2 makes AUC/MIC ≥400 nephrotoxic.",
        "E. faecium DAP MIC 3–4 frequently harbors liaFSR → monotherapy failure even at 10–12 mg/kg.",
        "vanB VRE tests teicoplanin-S yet selects constitutive resistance on teicoplanin monotherapy."
      ],
      dosing: "MRSA VAP: Linezolid 600 mg q12h or VAN (AUC 400–600) or CPT 600 mg q12h/q8h. MRSA persistent BSI: DAP 8–10 (up to 12) mg/kg ± CPT. VRE E. faecium DAP 3–4: DAP 10–12 mg/kg + AMP/ETP/CPT or LZD.",
      fallback: "When PAP-AUC for hVISA or Ca²⁺-verified DAP BMD is unavailable, pivot early on persistent MRSA BSI (>72h) to high-dose DAP + CPT (non-pulmonary).",
      linkedTracks: ["T4"], linkedPitfalls: ["P1", "P2", "P3", "P5"], linkedPresets: ["PR05", "PR06"],
      icmrTrack: "T4"
    },
    {
      id: "N15", stage: 2, row: 4, type: "warning",
      title: "Track T5: Non-Fermenters & Polymyxins",
      rule: "Colistin ISO-BMD & CLSI Ed36 I-only, CRAB SUL-DUR/FDC HR, S. maltophilia Ed36.",
      microTag: "TRACK T5 · CRAB/SMALT", nextCue: "Reconcile → N19–N21",
      actionHeadline: "Reject all non-BMD colistin results (disk, agar dilution, gradient strips, automated cards), avoid polymyxin or cefiderocol monotherapy in CRAB, suppress legacy S. maltophilia ceftazidime/MIN >1 calls, and deploy combination regimens.",
      eucastBox: "v16: Colistin S ≤2 (BMD only + combo); CRAB SUL-DUR & FDC = no clinical BP (FDC PK/PD ≤2); S. maltophilia SXT I ≤4, MIN/LVX/FDC = IE.",
      clsiBox: "Ed36: Colistin NO 'S' (I ≤2 / R ≥4, BMD only); CRAB SUL-DUR S ≤4/4, FDC S ≤4 (FDA ≤1!); S. maltophilia CAZ DELETED, MIN S ≤1 / I = 2, FDC S ≤1.",
      whyDisagree: "CLSI removed colistin 'S' entirely and overhauled S. maltophilia (Ed34); EUCAST restricts S. maltophilia to high-dose TMP-SMX 'I ≤4' only.",
      pitfalls: [
        "Colistin VITEK/Etest/disk false-S catastrophes; polymyxin B vs CMS prodrug PK confusion.",
        "SUL-DUR is INACTIVE against NDM-producing CRAB (durlobactam inhibits OXA/ADC only).",
        "S. maltophilia TMP-SMX trailing growth falsely called R if not read at 80% inhibition."
      ],
      dosing: "CRAB: SUL-DUR 1 g/1 g q6h 3h EI + MEM/IPM (or High-dose AMS 27 g/day EI + MIN 200 mg IV q12h / Polymyxin B 2–2.5 mg/kg load → 1.25–1.5 mg/kg q12h). S. maltophilia: CZA + ATM or ≥2 active (SXT 8–12 mg/kg TMP + MIN/LVX/FDC).",
      fallback: "Where SUL-DUR is unavailable for CRAB, anchor on high-dose ampicillin-sulbactam (9 g/day sulbactam EI) + high-dose minocycline 200 mg q12h or polymyxin B (`N30`).",
      linkedTracks: ["T5"], linkedPitfalls: ["P2", "P3", "P5", "P6"], linkedPresets: ["PR07", "PR08"],
      icmrTrack: "T5"
    },
    {
      id: "N16", stage: 2, row: 5, type: "pkpd",
      title: "Track T6: Tetracyclines & Glycylcyclines",
      rule: "High Vd / low serum-urine Cmax, FDA mortality warning & 4-fold TGC gap.",
      microTag: "TRACK T6 · TGC/ERV/MIN", nextCue: "Site/PK → N23",
      actionHeadline: "Never prescribe tigecycline or eravacycline monotherapy for bacteremia or UTI regardless of MIC; use high-dose schedules in tissue/cIAI or salvage combination therapy.",
      eucastBox: "TGC & ERV: E. coli S ≤0.5 / R >0.5; Non-E. coli Enterobacterales & CRAB = IE (no BP). Minocycline = no GN BP.",
      clsiBox: "No CLSI breakpoints for TGC or ERV (FDA Ent TGC S ≤2 / I = 4, ERV S ≤0.5); CLSI MIN CRAB S ≤4, S. maltophilia S ≤1.",
      whyDisagree: "4-fold TGC gap (EUCAST ≤0.5 vs FDA ≤2) reflects EUCAST's refusal to endorse subtherapeutic serum PK; neither committee establishes CRAB TGC/ERV breakpoints.",
      pitfalls: [
        "Serum Cmax ~0.6–0.9 mg/L at standard TGC 50 mg q12h drives excess mortality in BSI/VAP.",
        "Aged CAMHB (>12h) oxidizes tigecycline/eravacycline → false resistance in BMD.",
        "High-dose tigecycline causes hypofibrinogenemia / coagulopathy."
      ],
      dosing: "Tigecycline (cIAI/CRAB combo only): 200 mg IV load → 100 mg IV q12h (check fibrinogen). Eravacycline: 1 mg/kg IV q12h (1.5 mg/kg with strong CYP3A4 inducers). Minocycline IV: 200 mg IV q12h.",
      fallback: "If bacteremia complicates a cIAI/CRAB case where TGC/ERV is active, pair with a serum-achieving partner (e.g., high-dose AMS, polymyxin B, or BL/BLI).",
      linkedTracks: ["T6"], linkedPitfalls: ["P3"], linkedPresets: ["PR07", "PR08"],
      icmrTrack: "T6"
    },
    {
      id: "N17", stage: 2, row: 6, type: "mechanism",
      title: "Track T7: Mycobacteria (TB & NTM)",
      rule: "M. abscessus erm(41) D14 read, MAC IV vs. ALIS AMK & WHO MGIT CC vs. CB.",
      microTag: "TRACK T7 · NTM/TB", nextCue: "Reconcile → N18",
      actionHeadline: "Enforce 14-day clarithromycin holds + erm(41) sequencing in M. abscessus, separate MAC IV vs. ALIS amikacin breakpoints, and pair WHO MGIT critical concentrations with WGS/tNGS in MTBC.",
      eucastBox: "EUCAST v16 aligns with CLSI M24S (2nd ed.) for RGM/MAC and WHO MGIT CC/CB for MTBC (BDQ 1.0, LZD 1.0, MFX CC 0.25 / CB 1.0, CFZ 1.0).",
      clsiBox: "CLSI M24S (2nd ed.): M. abscessus CLR S ≤2 (Day 3 & Day 14; erm(41) T28 vs T28C/massiliense); MAC CLR S ≤8, IV AMK S ≤16 vs ALIS S ≤64 / R ≥128.",
      whyDisagree: "Core discordance is temporal (Day-3 vs Day-14 MIC), anatomical route (IV AMK 64 = R vs ALIS 64 = S), and statistical (WHO CC vs clinical PK/PD breakpoint).",
      pitfalls: [
        "Releasing Day-3 M. abscessus CLR 'S' misses functional erm(41) T28.",
        "Acting on MAC rifampin/ethambutol MICs (no clinical correlation) or disqualifying ALIS using IV AMK ≤16.",
        "MTBC Rv0678 efflux variants straddle BDQ/CFZ CC 1.0 and confer cross-resistance."
      ],
      dosing: "Never monotherapy! M. abscessus erm(41) T28: IV AMK + IPM/FOX + TGC/OMD/CFZ/LZD. MAC refractory: Macrolide + EMB + RIF + ALIS (if MIC ≤64). MDR-TB: BPaLM (monitor LZD trough <2 & QTc).",
      fallback: "Where erm(41) sequencing is unavailable, ALWAYS hold clarithromycin broth 14 days before declaring macrolide susceptibility (`N30`).",
      linkedTracks: ["T7"], linkedPitfalls: ["P2"], linkedPresets: ["PR10"],
      icmrTrack: "T7"
    },

    // ======================= STAGE 3: GENOTYPE–PHENOTYPE =======================
    {
      id: "N18", stage: 3, row: 0, type: "mechanism",
      title: "Genotype Overrides Phenotypic 'S'",
      rule: "mecA/mecC, KPC/OXA-48/MBL, CTX-M (BSI), vanA/B, erm(41) T28, Rv0678.",
      microTag: "GENE OVERRIDES S", nextCue: "Confirm → N21",
      actionHeadline: "Treat the isolate as Resistant / Unreliable to the affected class despite an in vitro 'S' MIC whenever a validated high-impact resistance determinant is detected.",
      eucastBox: "EUCAST expert rules mandate editing/warning for mecA/mecC, vanA/B, and carbapenemases; clinical guidance avoids carbapenem monotherapy in OXA-48/MBL/KPC.",
      clsiBox: "CLSI M100 mandates reporting mecA/mecC as oxacillin-R and provides strict footnotes for carbapenemase-positive isolates testing low MIC.",
      whyDisagree: "High consensus on mecA/mecC, vanA/B, and erm(41); nuances persist around EUCAST reporting raw MIC vs IDSA/CLSI avoiding carbapenem monotherapy in OXA-48.",
      pitfalls: [
        "Using carbapenem monotherapy for OXA-48 with MEM MIC 0.5–2 → high relapse/mortality.",
        "Using TZP in CTX-M ESBL BSI despite MIC ≤8 (MERINO).",
        "Using clarithromycin backbone in erm(41) T28 M. abscessus despite Day-3 MIC ≤2."
      ],
      dosing: "Match definitive therapy directly to enzyme/target class: CZA for OXA-48/KPC-WT; MVB for KPC/KPC-Ω; ATM-AVI or CZA+ATM for MBL; MEM/ETP for ESBL BSI.",
      fallback: "When molecular testing is absent, trigger rapid bench surrogates (`N21`: mCIM/eCIM, CARBA 5, FOX disk, 14-day hold).",
      linkedTracks: ["T2", "T4", "T7"], linkedPitfalls: ["P2", "P5"], linkedPresets: ["PR02", "PR03", "PR10", "PR12"]
    },
    {
      id: "N19", stage: 3, row: 1, type: "warning",
      title: "Phenotype Overrides Negative Genotype",
      rule: "Negative 5-gene PCR NEVER authorizes de-escalation against phenotypic 'R'.",
      microTag: "PHENO OVERRIDES PCR−", nextCue: "Confirm → N21",
      actionHeadline: "Never de-escalate to a phenotypically resistant agent solely because a rapid PCR panel (KPC/NDM/VIM/IMP/OXA-48 or mecA) came back negative.",
      eucastBox: "Phenotypic resistance due to porin loss + ESBL/AmpC, efflux, PBP3 inserts, or rare carbapenemases (GES/SME/IMI) is clinically binding.",
      clsiBox: "Emphasizes that negative targeted molecular panels only rule out the specific target genes on the panel, not non-enzymatic or rare mechanisms.",
      whyDisagree: "Full consensus across EUCAST and CLSI; bedside errors occur from over-trusting 'All Targets Not Detected' BCID2/ePlex banners.",
      pitfalls: [
        "Non-CP-CRE (OmpK35/36 porin loss + AmpC/ESBL) tests carbapenem-R with negative 5-gene PCR.",
        "E. coli PBP3 YRIN/YRIK 4-aa insertions elevate ATM-AVI & cefiderocol MICs without a new β-lactamase.",
        "BORSA / MOD-SA (mecA/C negative, OXA MIC 4–8); liaFSR / mprF / pmrAB mutations."
      ],
      dosing: "Honor the phenotypic R result; verify with reference BMD (`N28`) and treat with a verified phenotypically active agent.",
      fallback: "If rare carbapenemase (GES/SME/IMI) is suspected in PCR-negative CRE, run mCIM (`N21`) to detect enzymatic hydrolysis missed by 5-gene PCR.",
      linkedTracks: ["T2", "T3", "T4", "T5"], linkedPitfalls: ["P5"], linkedPresets: ["PR04", "PR06"]
    },
    {
      id: "N20", stage: 3, row: 2, type: "mechanism",
      title: "Paradoxical Resistance-Shift Gate",
      rule: "KPC-31/33 (CZA-R / MEM-S), PDC Ω-loop (C/T-R / IPM-S) & MRSA seesaw.",
      microTag: "KPC-Ω · SEESAW", nextCue: "Verify → N21",
      actionHeadline: "Recognize evolutionary trade-off mutations: CZA-selected KPC Ω-loop variants restore MEM MIC ≤1 yet rapidly revert under MEM monotherapy, whereas MRSA DAP–β-lactam seesaw enables salvage synergy.",
      eucastBox: "Alerts labs that KPC Ω-loop variants yield false-negative phenotypic carbapenemase screens (mCIM/CARBA 5) despite positive blaKPC PCR.",
      clsiBox: "IDSA 2024 explicitly advises against meropenem monotherapy for CZA-R / MEM-S KPC variants, favoring meropenem-vaborbactam.",
      whyDisagree: "Both committees warn against interpreting restored meropenem susceptibility in KPC-31/33 as true wild-type susceptibility.",
      pitfalls: [
        "Assuming KPC-31/33 is a harmless ESBL because mCIM and CARBA 5 turned negative!",
        "Relying on collateral imipenem susceptibility in C/T-R P. aeruginosa without confirming imipenem-relebactam or BMD."
      ],
      dosing: "KPC-31/33: Meropenem-Vaborbactam 4 g q8h 3h EI (or Imipenem-Relebactam / Cefiderocol). MRSA DAP-rising seesaw: DAP 10 mg/kg + Ceftaroline 600 mg q8–12h.",
      fallback: "If MVB is unavailable for KPC-31/33, consider cefiderocol (ID-CAMHB confirmed) or imipenem-relebactam; never meropenem monotherapy.",
      linkedTracks: ["T1", "T2", "T4"], linkedPitfalls: ["P5"], linkedPresets: ["PR02"]
    },
    {
      id: "N21", stage: 3, row: 3, type: "resolution",
      title: "Carbapenemase & Synergy Confirmation",
      rule: "NG-Test CARBA 5, mCIM + eCIM & CZA+ATM Broth Disk Elution (CBDE).",
      microTag: "mCIM · eCIM · CBDE", nextCue: "PK/PD → N22",
      actionHeadline: "Deploy targeted bench phenotypic confirmation to separate serine vs. metallo-carbapenemases and prove CZA + aztreonam synergy for MBL-CRE.",
      eucastBox: "Screening cutoff MEM >0.125 mg/L or disk <28 mm triggers CARBA 5 / inhibitor synergy disks (boronic acid + dipicolinic acid/EDTA + temocillin).",
      clsiBox: "Endorses mCIM + eCIM (EDTA) and Broth Disk Elution (CBDE) for CZA + ATM synergy confirmation.",
      whyDisagree: "Both methodologies are highly effective; EUCAST also favors combined-disk inhibitor panels while CLSI centers on mCIM/eCIM + CBDE.",
      pitfalls: [
        "Dual KPC + NDM co-producers render eCIM FALSE-NEGATIVE because EDTA inhibits NDM while KPC still hydrolyzes meropenem!",
        "NG-Test CARBA 5 misses KPC-31/33 Ω-loop variants, GES, SME, and IMI."
      ],
      dosing: "Once MBL synergy confirmed (ATM MIC reduced ≤4 with avibactam), administer CZA 2.5 g q8h (2–3h EI) + ATM 2 g q8h (2–3h EI) SIMULTANEOUSLY via Y-site/separate lines.",
      fallback: "In resource-limited labs without CARBA 5 or PCR, mCIM + eCIM costs <$2/test using standard meropenem disks, TSB, and 0.5 M EDTA (`N30`).",
      linkedTracks: ["T2", "T5"], linkedPitfalls: ["P6"], linkedPresets: ["PR02", "PR12"]
    },

    // ======================= STAGE 4: PK/PD & HOST-SITE =======================
    {
      id: "N22", stage: 4, row: 0, type: "pkpd",
      title: "Operationalizing EUCAST 'I' & CLSI 'SDD'",
      rule: "Convert I / SDD / borderline MICs into prolonged/continuous infusion regimens.",
      microTag: "EI / CI DOSING", nextCue: "Site gate → N23",
      actionHeadline: "Translate every EUCAST 'I' and CLSI 'SDD' directly into its mandatory high-dose extended/continuous infusion schedule—never prescribe legacy bolus dosing.",
      eucastBox: "EUCAST Dosage Table explicitly defines high-exposure regimens required to achieve >90% PTA for every 'I' category.",
      clsiBox: "CLSI M100 SDD footnotes define mandatory maximal dosing (FEP 2 g q8h EI, TZP 4.5 g q6h EI, CPT 600 mg q8h, E. faecium DAP 8–12 mg/kg).",
      whyDisagree: "Both converge pharmacometrically: achieving 100% fT>1–4×MIC (β-lactams) or fAUC/MIC targets requires maximized exposure.",
      pitfalls: [
        "Infusing meropenem CI without respecting 6–8h room-temperature bag stability.",
        "Prescribing cefepime 2 g q8h in renal dysfunction without checking neurotoxicity risk (trough >20 mg/L).",
        "Using standard C/T 1.5 g q8h instead of 3 g q8h EI in HAP/VAP."
      ],
      dosing: "TZP: 4.5 g q6h 3–4h EI (or 18 g/24h CI). FEP/CAZ: 2 g q8h 3h EI. MEM: 2 g q8h 3h EI. C/T (VAP): 3 g q8h 3h EI. CIP: 400 mg IV q8h / 750 mg PO q12h. CPT SDD: 600 mg q8h 2h EI. DAP: 8–12 mg/kg q24h. SXT (S. maltophilia): 8–12 mg/kg/day TMP.",
      fallback: "If IV line access prevents 3–4h extended infusion, verify Y-site compatibility or split into q6h maximized dosing with early TDM (`N25`).",
      linkedTracks: ["T1", "T2", "T3", "T4", "T5"], linkedPitfalls: ["P4"], linkedPresets: ["PR01", "PR06", "PR08"]
    },
    {
      id: "N23", stage: 4, row: 1, type: "warning",
      title: "Site Penetration & Inactivation Gate",
      rule: "ELF/lung (no DAP), CSF (EUCAST CNS BP), IE, Bone/PJI, Abscess, uUTI vs. cUTI.",
      microTag: "SITE BARRIER", nextCue: "Host PK → N24",
      actionHeadline: "Cross-check drug activity at the anatomical site of infection: surfactant inactivation, poor blood–brain barrier transit, low serum/urine levels, or abscess acidity invalidate 'S' AST.",
      eucastBox: "Publishes strict meningitis breakpoints (e.g., MEM CNS S ≤2 / R >2 — NO 'I' category!) and limits oral FOF/NIT strictly to uUTI.",
      clsiBox: "Explicitly warns: never report DAP on respiratory isolates, never use oral FOF/NIT for pyelonephritis/BSI, never use TGC for BSI/UTI.",
      whyDisagree: "Strong clinical consensus; EUCAST more explicitly codifies meningitis & uUTI-only rows directly inside main breakpoint tables.",
      pitfalls: [
        "Lung/ELF: NEVER daptomycin (surfactant inactivation); avoid aminoglycoside or standard-dose TGC monotherapy.",
        "CNS/Meningitis: Avoid ETP, DAP, TGC, 1st/2nd-gen cephalosporins, systemic AGs alone; use MEM 2 g q8h, FEP 2 g q8h, CRO 2 g q12h, LZD, or SXT.",
        "Blood/UTI: NEVER tigecycline/eravacycline monotherapy; NEVER oral fosfomycin/nitrofurantoin in pyelonephritis or bacteremic UTI.",
        "Abscess: Acidic pH (5.5–6.5) inactivates aminoglycosides and impairs macrolides."
      ],
      dosing: "Match drug to compartment: LZD/VAN/CPT for MRSA pneumonia; MEM 2 g q8h for Gram-negative meningitis; Rifampin (combo) or FQ for retained-hardware PJI; CMS over PMB only in UTI.",
      fallback: "For CNS CRAB/CRE with limited IV penetration, coordinate neurosurgery for intraventricular/intrathecal colistin or amikacin alongside systemic therapy.",
      linkedTracks: ["T4", "T5", "T6"], linkedPitfalls: ["P1"], linkedPresets: ["PR05", "PR09"]
    },
    {
      id: "N24", stage: 4, row: 2, type: "pkpd",
      title: "Host Clearance Extremes (ARC / CRRT)",
      rule: "ARC (CrCl >130), CRRT effluent rates, septic shock Vd & hypoalbuminemia.",
      microTag: "ARC · CRRT · ALB<2.5", nextCue: "TDM gate → N25",
      actionHeadline: "Adjust for extreme physiological clearance shifts: ARC drops β-lactam/FDC exposure by 40–70%, while premature renal dose reduction in early septic AKI causes fatal underdosing.",
      eucastBox: "Standard breakpoints assume normal adult PK (CrCl 60–120); extreme ICU PK mandates individualized dosing & TDM.",
      clsiBox: "IDSA/SCCM guidance mandates full loading doses during first 24–48h of septic AKI and q6h cefiderocol in ARC (CrCl ≥120).",
      whyDisagree: "Pharmacometric consensus across international ICU/ID societies.",
      pitfalls: [
        "ARC (trauma, burns, neuro-ICU, young septic patients): Fails standard β-lactam & vancomycin regimens even against 'S' isolates.",
        "Prematurely cutting β-lactam dose in transient septic AKI during the first 24–48h (when Vd is massively expanded).",
        "Renally adjusting Polymyxin B (Polymyxin B is NON-renally cleared — never reduce for AKI/CRRT!).",
        "Hypoalbuminemia (<2.5 g/dL) accelerates clearance of highly bound drugs (ertapenem ~95%, ceftriaxone ~90%, daptomycin ~92%)."
      ],
      dosing: "ARC: FDC 2 g q6h 3h EI; MEM 2 g q8h 3h EI / 6 g CI; TZP 4.5 g q6h 4h EI / 18 g CI; VAN 25–30 mg/kg load + Bayesian AUC. CRRT (high effluent ≥30 mL/kg/h): full loading doses, MEM 1–2 g q8h EI, CZA 1.25–2.5 g q8h, PMB full dose.",
      fallback: "When measured 8h urinary CrCl or β-lactam TDM is unavailable in young/trauma ICU patients, empirically assume ARC and use extended/continuous infusion.",
      linkedTracks: ["T1", "T5"], linkedPitfalls: ["P4"], linkedPresets: ["PR01", "PR07"]
    },
    {
      id: "N25", stage: 4, row: 3, type: "pkpd",
      title: "TDM & PK/PD Target Attainment",
      rule: "β-lactam 100% fT>1–4×MIC, VAN AUC 400–600, AG Cmax/MIC, LZD trough.",
      microTag: "TDM TARGETS", nextCue: "Combo gate → N26",
      actionHeadline: "Order proactive Therapeutic Drug Monitoring whenever treating EUCAST 'I' / CLSI 'SDD' MICs, ARC, CRRT/ECMO, CNS disease, obesity, or prolonged linezolid/vancomycin.",
      eucastBox: "EUCAST PK/PD rationale documents tie clinical breakpoints directly to target attainment probabilities.",
      clsiBox: "ASHP/IDSA 2020 mandates Bayesian AUC24/MIC 400–600 for MRSA vancomycin (retiring trough-only 15–20 mg/L due to excess AKI).",
      whyDisagree: "Full pharmacometric alignment; β-lactam TDM is more widely operationalized across European centers than US community hospitals.",
      pitfalls: [
        "Targeting VAN AUC/MIC ≥400 at true BMD MIC = 2 requires AUC ≥800 → severe nephrotoxicity (switch agent!).",
        "Cefepime unbound trough >20 mg/L (total >22–35) triggers non-convulsive status epilepticus / encephalopathy.",
        "Linezolid trough >8 mg/L strongly predicts thrombocytopenia & lactic acidosis."
      ],
      dosing: "β-lactam ICU efficacy: 100% fT>1–4×MIC (ceilings: FEP <20 unbound, PIP <157, MEM <44–64 mg/L). VAN: Bayesian AUC 400–600. AG: Cmax/MIC ≥8–10 with undetectable trough. LZD (>10–14d / TB): trough 2–7 mg/L.",
      fallback: "When β-lactam TDM is unavailable, rely on validated extended/continuous infusion nomograms calibrated to measured CrCl and monitor daily neuro/renal toxicity.",
      linkedTracks: ["T1", "T4", "T7"], linkedPitfalls: ["P4"], linkedPresets: ["PR01", "PR05"]
    },
    {
      id: "N26", stage: 4, row: 4, type: "resolution",
      title: "Combination vs. Optimized Monotherapy",
      rule: "Mandatory combo (CRAB, S. malto, MBL, NTM/TB, PMB, liaFSR) vs. BL/BLI mono.",
      microTag: "COMBO vs MONO", nextCue: "Finalize → N27–N30",
      actionHeadline: "Reserve combination therapy strictly for proven synergistic or heteroresistance-prone syndromes—avoid adding nephrotoxic aminoglycosides/polymyxins onto active novel BL/BLIs.",
      eucastBox: "Requires combination warning on colistin & systemic aminoglycosides.",
      clsiBox: "IDSA 2024 mandates combination for CRAB, moderate-to-severe S. maltophilia, MBL-CRE (CZA+ATM), and polymyxin salvage; recommends MONOTHERAPY for active C/T, CZA, MVB, I-R.",
      whyDisagree: "High alignment between ESCMID and IDSA 2024 AMR guidance.",
      pitfalls: [
        "Adding gentamicin/colistin onto susceptible C/T, CZA, or MVB adds zero survival benefit while tripling AKI risk.",
        "Using monotherapy for CRAB (FDC/CST), moderate-severe S. maltophilia (LVX/SXT), or any mycobacterial disease rapidly selects resistance."
      ],
      dosing: "MANDATORY COMBO: CRAB (SUL-DUR+MEM or AMS+MIN/PMB); S. maltophilia (CZA+ATM or ≥2 active); MBL-CRE (CZA+ATM); VRE IE DAP MIC 3–4 (DAP 10–12 + β-lactam); all TB/NTM. MONOTHERAPY: Active C/T, CZA, MVB, I-R.",
      fallback: "Once S. maltophilia stabilizes clinically with cleared cultures, de-escalation to single oral high-dose agent may be considered with ID oversight.",
      linkedTracks: ["T4", "T5", "T7"], linkedPitfalls: ["P2"], linkedPresets: ["PR06", "PR07", "PR08", "PR10", "PR12"]
    },

    // ======================= STAGE 5: TERMINAL ACTION & ESCALATION =======================
    {
      id: "N27", stage: 5, row: 0, type: "resolution", isTerminalResolution: true,
      title: "Definitive Optimized Regimen & Step-Down",
      rule: "Lock exact drug, loading/EI dosing, host adjustment & oral step-down plan.",
      microTag: "TERMINAL · ACTION", nextCue: "Execute bedside plan",
      actionHeadline: "Execute the verified, PK/PD-optimized definitive antimicrobial regimen with documented loading dose, infusion duration, renal/ARC adjustment, and clear de-escalation milestones.",
      eucastBox: "Verify EUCAST 'I' high-exposure order sets are explicitly locked into the EHR (not defaulted to standard dose).",
      clsiBox: "Verify CLSI SDD dosing footnotes and route/site restrictions are enforced in pharmacist verification.",
      whyDisagree: "Terminal bedside convergence: convert analytical accuracy into real-world target attainment.",
      pitfalls: [
        "Forgetting the full loading dose prior to continuous/extended infusion.",
        "Failing to transition to high-bioavailability oral step-down (FQ, TMP-SMX, LZD) once bacteremia clears and source is controlled."
      ],
      dosing: "Confirm: (1) Loading dose ordered stat, (2) Extended/CI pump duration set (3–4h), (3) TDM/CPK/CBC/fibrinogen monitoring scheduled, (4) 48–72h stewardship time-out booked.",
      fallback: "Document clear stop/switch criteria in the chart if clinical defervescence or culture clearance fails by 48–72h.",
      linkedTracks: ["T1", "T2", "T3", "T4", "T5", "T6", "T7"], linkedPitfalls: ["P4"], linkedPresets: ["PR01", "PR02", "PR03", "PR04", "PR08", "PR11"]
    },
    {
      id: "N28", stage: 5, row: 1, type: "trap", isTerminalResolution: true,
      title: "Confirmatory Reference-Lab Dispatch",
      rule: "Order ISO-BMD, ID-CAMHB, Agar+G6P, CARBA 5/WGS, CBDE, PAP-AUC or D14 hold.",
      microTag: "TERMINAL · REF LAB", nextCue: "Save isolate & send",
      actionHeadline: "Save the clinical isolate immediately and dispatch the exact reference assay required to resolve invalid methods, ATU uncertainty, or suspected cryptic resistance.",
      eucastBox: "Reference benchmarks: ISO-BMD (CST/VAN/ATU), ID-CAMHB BMD (FDC), Agar+25 mg/L G6P (FOF), inhibitor synergy/PCR.",
      clsiBox: "Reference benchmarks: ISO-BMD, CLSI CBDE (CST or CZA+ATM), mCIM/eCIM, M24S 14-day NTM broth, PAP-AUC (hVISA).",
      whyDisagree: "Methodological convergence: never discard discordant or MDR isolates before reference testing completes.",
      pitfalls: [
        "Lab discards primary plate after 48–72h before ID team requests BMD/synergy/WGS.",
        "Delaying bedside empiric stabilization while waiting 3–5 days for reference-lab turnaround."
      ],
      dosing: "Maintain a safe empiric bactericidal bridge during reference turnaround; schedule automated alert to review confirmatory MIC the moment it posts.",
      fallback: "If no external reference lab is accessible, execute on-site low-cost phenotypic fallbacks (`N30`: mCIM/eCIM, CBDE, 14-day hold).",
      linkedTracks: ["T2", "T4", "T5", "T7"], linkedPitfalls: ["P2", "P3", "P5", "P6"], linkedPresets: ["PR02", "PR05", "PR07", "PR09", "PR10", "PR12"]
    },
    {
      id: "N29", stage: 5, row: 2, type: "pkpd", isTerminalResolution: true,
      title: "Source Control & Clearance Cultures",
      rule: "Drain abscesses, remove hardware/lines & repeat blood cultures q24–48h.",
      microTag: "TERMINAL · SOURCE", nextCue: "Debulk & confirm clear",
      actionHeadline: "Pair optimized pharmacotherapy with definitive anatomical source control—no antibiotic breakpoint overcomes an undrained 10⁹ CFU abscess or infected prosthetic device.",
      eucastBox: "Essential clinical prerequisite for overcoming high-inoculum & biofilm persistence.",
      clsiBox: "Mandatory in IDSA/ESC guidelines for S. aureus BSI, IE, CRE/CRAB BSI, and AmpC/ESBL intra-abdominal abscesses.",
      whyDisagree: "Universal clinical mandate.",
      pitfalls: [
        "Leaving an infected central catheter, obstructed ureteral stent, or prosthetic valve in place while cycling salvage drugs.",
        "Omitting follow-up blood cultures in S. aureus or CRE BSI, missing silent endovascular seeding or hVISA emergence."
      ],
      dosing: "Repeat blood cultures every 24–48h until documented clearance; reset duration clock from Day 1 of first negative blood culture; obtain TTE/TEE for persistent S. aureus/Enterococcus BSI.",
      fallback: "If surgical source control is anatomically impossible (non-operable prosthetic hardware), commit to biofilm-active/suppressive combination therapy with ID specialist oversight.",
      linkedTracks: ["T2", "T3", "T4"], linkedPitfalls: ["P1", "P2"], linkedPresets: ["PR03", "PR04", "PR06"]
    },
    {
      id: "N30", stage: 5, row: 3, type: "warning", isTerminalResolution: true,
      title: "ID/AMS/Lab Huddle & Resource Fallback",
      rule: "Direct lab-director consult, infection control & resource-limited bench plans.",
      microTag: "TERMINAL · ESCALATE", nextCue: "Huddle / Fallback",
      actionHeadline: "Initiate an immediate triad huddle (ID clinician + Antimicrobial Stewardship Pharmacist + Microbiology Lab Director) for critical discordances, ATU overrides, or outbreak carbapenemases—and execute resource-limited fallbacks when advanced tools are absent.",
      eucastBox: "EUCAST ATU Option 4 & IE breakpoints explicitly require direct lab–clinician communication.",
      clsiBox: "CLSI M100 cascade reporting & outbreak reporting rules require immediate stewardship/infection-prevention alerting for CP-CRE/CRAB.",
      whyDisagree: "Governance convergence: automated LIS printouts cannot substitute for multidisciplinary expert adjudication.",
      pitfalls: [
        "Allowing legacy LIS rules to keep printing deleted breakpoints (S. maltophilia CAZ, old MIN ≤4, non-E. coli IV FOF).",
        "Stalling patient care when PCR or novel BL/BLIs are out of stock."
      ],
      dosing: "RESOURCE-LIMITED FALLBACKS: (1) No PCR → run mCIM+eCIM (<$2/test); (2) No CST BMD → run CLSI 4-tube CBDE (Ent/Pa); (3) No SUL-DUR → High-dose AMS 27 g/day EI + MIN 200 mg q12h / PMB; (4) No CZA/MVB → High-dose MEM EI (if MIC ≤8) + PMB/AMK/TGC by site; (5) No erm(41) PCR → mandatory 14-day CLR broth hold.",
      fallback: "Document LIS suppression/correction request so subsequent patients are protected from the same automated reporting trap.",
      linkedTracks: ["T1", "T2", "T3", "T4", "T5", "T6", "T7"], linkedPitfalls: ["P4", "P5", "P6"], linkedPresets: ["PR05", "PR07", "PR08", "PR09"]
    }
  ];

  // Clean directed edges (Stage 0 -> 1 -> 2 -> 3 -> 4 -> 5, zero orphans, zero dead ends)
  const EDGES = [
    // Stage 0 -> Stage 1
    { from: "N01", to: "N05", label: "Audit method" },
    { from: "N01", to: "N06", label: "Media/ions" },
    { from: "N01", to: "N07", label: "Inoculum" },
    { from: "N01", to: "N08", label: "HR / 80% rule" },
    { from: "N01", to: "N09", label: "ATU / EA" },
    { from: "N01", to: "N10", label: "Intrinsic R", warn: true },
    { from: "N02", to: "N05", label: "Platform bias" },
    { from: "N02", to: "N09", label: "±1 log2 flip" },
    { from: "N03", to: "N05", label: "Rule out mix" },
    { from: "N03", to: "N08", label: "Inducible/D14" },
    { from: "N04", to: "N05", label: "Assay error", warn: true },
    { from: "N04", to: "N06", label: "Media check", warn: true },
    { from: "N04", to: "N07", label: "Inoculum", warn: true },
    { from: "N04", to: "N08", label: "Hetero-R", warn: true },

    // Stage 1 internal / -> Stage 2
    { from: "N05", to: "N06", label: "Media/ions" },
    { from: "N05", to: "N07", label: "Inoculum" },
    { from: "N05", to: "N09", label: "EA/CA check" },
    { from: "N05", to: "N11", label: "T1 Paer" },
    { from: "N05", to: "N12", label: "T2 Ent/CRE" },
    { from: "N05", to: "N14", label: "T4 GP" },
    { from: "N05", to: "N15", label: "T5 CRAB/CST", warn: true },
    { from: "N06", to: "N07", label: "High burden" },
    { from: "N06", to: "N08", label: "HR / trailing" },
    { from: "N06", to: "N09", label: "ATU check" },
    { from: "N06", to: "N12", label: "FOF/FDC" },
    { from: "N06", to: "N14", label: "Ca²⁺/NaCl" },
    { from: "N06", to: "N15", label: "CST/ID-CAMHB", warn: true },
    { from: "N06", to: "N16", label: "Fresh broth" },
    { from: "N07", to: "N09", label: "SDD / ATU" },
    { from: "N07", to: "N12", label: "ESBL MERINO", warn: true },
    { from: "N07", to: "N13", label: "AmpC 10⁷", warn: true },
    { from: "N07", to: "N14", label: "MSSA CzIE", warn: true },
    { from: "N08", to: "N09", label: "±1 log2" },
    { from: "N08", to: "N14", label: "hVISA/24h" },
    { from: "N08", to: "N15", label: "CRAB HR/80%", warn: true },
    { from: "N08", to: "N17", label: "D14 erm(41)" },
    { from: "N09", to: "N11", label: "TZP/FDC ATU" },
    { from: "N09", to: "N12", label: "TZP/MEM ATU" },
    { from: "N09", to: "N13", label: "FEP SDD" },
    { from: "N09", to: "N14", label: "VAN/DAP SDD" },
    { from: "N09", to: "N15", label: "MIN/FDC shift" },
    { from: "N09", to: "N10", label: "ECOFF/ID" },
    { from: "N10", to: "N11", label: "Paer ID" },
    { from: "N10", to: "N13", label: "HECK-Yes" },
    { from: "N10", to: "N15", label: "L1/L2 / CST-R", warn: true },
    { from: "N10", to: "N16", label: "Morganellaceae" },
    { from: "N10", to: "N17", label: "Subspecies" },

    // Stage 2 -> Stage 3
    { from: "N11", to: "N20", label: "PDC Ω-loop" },
    { from: "N11", to: "N19", label: "OprD/efflux" },
    { from: "N12", to: "N18", label: "CRE/ESBL+" },
    { from: "N12", to: "N19", label: "Porin/No BP" },
    { from: "N12", to: "N20", label: "KPC-31/33", warn: true },
    { from: "N12", to: "N21", label: "mCIM/CBDE" },
    { from: "N13", to: "N19", label: "AmpC/ESBL", warn: true },
    { from: "N14", to: "N18", label: "mecA/C / van" },
    { from: "N14", to: "N19", label: "BORSA/liaFSR" },
    { from: "N14", to: "N20", label: "DAP seesaw" },
    { from: "N15", to: "N19", label: "NDM/efflux" },
    { from: "N15", to: "N21", label: "CZA+ATM" },
    { from: "N16", to: "N19", label: "No BP / IE" },
    { from: "N17", to: "N18", label: "erm41/Rv0678", warn: true },
    { from: "N17", to: "N19", label: "MAC / MTBC" },

    // Stage 3 -> Stage 4
    { from: "N18", to: "N21", label: "Verify enzyme" },
    { from: "N18", to: "N22", label: "Target class" },
    { from: "N18", to: "N23", label: "Site barrier" },
    { from: "N18", to: "N26", label: "MBL/NTM combo" },
    { from: "N19", to: "N22", label: "Optimize EI" },
    { from: "N19", to: "N23", label: "Site check" },
    { from: "N20", to: "N21", label: "CARBA 5−!", warn: true },
    { from: "N20", to: "N26", label: "Seesaw/MVB" },
    { from: "N21", to: "N22", label: "High exposure" },
    { from: "N21", to: "N23", label: "Site check" },
    { from: "N21", to: "N26", label: "Synergy" },

    // Stage 4 -> Stage 4 / Stage 5
    { from: "N22", to: "N23", label: "Site gate" },
    { from: "N22", to: "N24", label: "ARC/CRRT" },
    { from: "N22", to: "N27", label: "Lock EI dose" },
    { from: "N22", to: "N28", label: "BMD confirm" },
    { from: "N22", to: "N30", label: "Escalate" },
    { from: "N23", to: "N24", label: "Host PK" },
    { from: "N23", to: "N26", label: "Combo check" },
    { from: "N23", to: "N27", label: "Site-matched" },
    { from: "N23", to: "N28", label: "Ref assay" },
    { from: "N23", to: "N29", label: "Source ctrl" },
    { from: "N23", to: "N30", label: "Site block!", warn: true },
    { from: "N24", to: "N25", label: "Order TDM" },
    { from: "N24", to: "N27", label: "Adjust PK" },
    { from: "N24", to: "N28", label: "Ref assay" },
    { from: "N25", to: "N26", label: "Combo check" },
    { from: "N25", to: "N27", label: "Target met" },
    { from: "N25", to: "N28", label: "BMD verify" },
    { from: "N26", to: "N27", label: "Final plan" },
    { from: "N26", to: "N28", label: "Send ref lab" },
    { from: "N26", to: "N29", label: "Source ctrl" },
    { from: "N26", to: "N30", label: "ID/AMS huddle" }
  ];

  window.ASTStudio.FLOW = {
    STAGES,
    SEMANTIC_META,
    NODES,
    EDGES
  };
})();
