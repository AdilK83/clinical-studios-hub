/* ============================================================================
   EUCAST vs. CLSI AST Discordance & Pitfall Resolution Studio
   Interactive Dual-Mode UI Controller (Desktop Workbench + Mobile Bedside)
   ============================================================================ */
(function () {
  "use strict";

  const NS = window.ASTStudio;
  const C = NS.CLINICAL;
  const F = NS.FLOW;
  const E = NS.ENGINE;

  const NODE_W = 262;
  const NODE_H = 132;
  const COL_W = 334;
  const ROW_GAP = 160;
  const TOP_PAD = 80;
  const LEFT_PAD = 24;

  const state = {
    activeView: "flowchart",       // flowchart | tracks | pitfalls | matrix | ledger
    mobileTab: "triage",           // triage | flow | reference
    mobileFlowActiveOnly: false,
    triageInputs: { ...C.PRESETS[0].inputs },
    showAllDrugs: false,
    selectedPresetId: C.PRESETS[0].id,
    triageResult: null,
    selectedNodeId: "N01",
    selectedTrackId: "T1",
    focusActivePath: false,
    semanticFilter: null,
    stepMode: false,
    stepIndex: 0,
    leftRailCollapsed: false,
    inspectorOpenDesktop: true,
    sheetOpenMobile: false,
    sheetHistory: [],
    sheetTriggerEl: null,
    highlightedMatrixId: null,
    history: { past: [], present: { view: "flowchart", nodeId: "N01", trackId: "T1", label: "N01 · Discordance Gate" }, future: [] },
    viewport: { zoom: 0.88, panX: 16, panY: 8 },
    searchIndex: [],
    searchHighlightIdx: 0,
    searchResults: [],
    ledgerFilter: { q: "", track: "ALL", discordantOnly: false },
    pitfallFilter: "ALL"
  };

  const els = {};

  function $(id) { return document.getElementById(id); }
  function escapeHtml(str) {
    return String(str == null ? "" : str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function formatClinicalText(str) {
    return escapeHtml(str).replace(/`([^`]+)`/g, '<code class="num inline-code-ref">$1</code>');
  }

  function isMobileViewport() { return window.innerWidth < 1024; }

  function semanticGlyph(type) {
    const glyphs = {
      conflict: '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.4"><path d="M7 16V4m0 0L3 8m4-4l4 4"/><path d="M17 8v12m0 0l4-4m-4 4l-4-4"/></svg>',
      trap: '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2"><path d="M9 3h6"/><path d="M10 3v6l-5 9a2 2 0 0 0 1.7 3h10.6a2 2 0 0 0 1.7-3l-5-9V3"/></svg>',
      mechanism: '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2"><circle cx="12" cy="12" r="9"/><path d="M8 12h8"/><path d="M12 8v8"/></svg>',
      pkpd: '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2"><polyline points="22 12 18 12 15 21 9 3 6 12 2 12"/></svg>',
      resolution: '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.4"><path d="M12 22s8-4 8-10V5l-8-3-8 3v7c0 6 8 10 8 10z"/><polyline points="9 12 11 14 15 10"/></svg>',
      warning: '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.4"><path d="M10.29 3.86L1.82 18a2 2 0 0 0 1.71 3h16.94a2 2 0 0 0 1.71-3L13.71 3.86a2 2 0 0 0-3.42 0z"/><line x1="12" y1="9" x2="12" y2="13"/><line x1="12" y1="17" x2="12.01" y2="17"/></svg>'
    };
    return glyphs[type] || "";
  }

  function showToast(msg) {
    const t = $("toastBanner");
    t.textContent = msg;
    t.hidden = false;
    clearTimeout(showToast._timer);
    showToast._timer = setTimeout(() => { t.hidden = true; }, 2600);
  }

  // ============================================================================
  // INIT & POPULATE CONTROLS
  // ============================================================================
  function init() {
    state.searchIndex = E.buildSearchIndex();
    cacheElements();
    populateTriageControls();
    populatePresets();
    populateStageAndSemanticControls();
    bindEvents();

    // Hydrate from URL hash if present, else default preset PR01
    if (!hydrateFromHash()) {
      loadPreset(C.PRESETS[0].id, { pushHist: false, openSheet: false });
    }

    renderAllViews();
    updatePrintTimestamp();

    // Auto-collapse left rail on narrow desktop (1024–1219px) so flowchart canvas stays spacious
    if (window.innerWidth >= 1024 && window.innerWidth < 1220) {
      state.leftRailCollapsed = true;
      els.triageRail.classList.add("is-collapsed");
    }

    // Fit flowchart nicely on initial desktop paint at readable zoom
    if (!isMobileViewport()) {
      requestAnimationFrame(() => fitCanvasToActivePath());
    }

    // Run startup graph & cross-reference integrity audit and surface diagnostic banner if any error exists
    const audit = E.verifyGraphIntegrity();
    window.ASTStudio.LAST_AUDIT = audit;
    renderIntegrityBanner(audit);
  }

  function renderIntegrityBanner(audit) {
    const banner = $("integrityBanner");
    if (!banner) return;
    if (audit && audit.ok) {
      banner.hidden = true;
      banner.innerHTML = "";
      return;
    }
    const errs = (audit && audit.errors) || ["Unknown graph integrity failure"];
    console.error("AST Studio Startup Integrity Errors:", errs);
    banner.hidden = false;
    banner.innerHTML = `
      <div class="integrity-banner-inner">
        <div>
          <strong>Graph &amp; Cross-Reference Diagnostic Alert (${errs.length}):</strong>
          <span class="num">${escapeHtml(errs.slice(0, 3).join(" · "))}${errs.length > 3 ? ` (+${errs.length - 3} more)` : ""}</span>
        </div>
        <button type="button" class="btn-xs" id="dismissIntegrityBtn" aria-label="Dismiss diagnostic banner">Dismiss</button>
      </div>
    `;
    const dismissBtn = $("dismissIntegrityBtn");
    if (dismissBtn) dismissBtn.addEventListener("click", () => { banner.hidden = true; });
  }

  function cacheElements() {
    [
      "triageRail", "triageOrganism", "triageDrug", "showAllDrugsToggle", "triageMic",
      "triageMethod", "triageMarker", "triageSite", "triageHost", "triageVerdictCard",
      "presetChipsContainer", "topPresetSelect", "stageJumpPills", "semanticFilterChips",
      "flowchartViewport", "canvasWorld", "stageHeadersLayer", "edgesSvgLayer", "nodesLayer",
      "mobileFlowStack", "flowchartPrintOutline", "inspectorDrawer", "desktopInspectorContent",
      "sheetBackdrop", "bottomSheetInspector", "mobileSheetContent", "sheetHeaderMeta",
      "sheetBackBtn", "breadcrumbTrail", "historyBackBtn", "historyForwardBtn",
      "stepDock", "stepDockCounter", "stepDockLabel", "stepPathCountPill",
      "tracksContainer", "pitfallsContainer", "matrixContainer", "ledgerContainer",
      "searchModalBackdrop", "globalSearchInput", "searchResultsList", "mobileSubbar",
      "zoomReset100Btn", "focusActivePathBtn", "canvasLegend", "collapsedAlertCount",
      "tabletAlertBadge", "mobileAlertBadge"
    ].forEach(id => { els[id] = $(id); });
  }

  function populateTriageControls() {
    // Organisms grouped by optgroup
    const groups = {};
    C.ORGANISMS.forEach(o => {
      if (!groups[o.group]) groups[o.group] = [];
      groups[o.group].push(o);
    });
    els.triageOrganism.innerHTML = Object.entries(groups).map(([g, list]) =>
      `<optgroup label="${escapeHtml(g)}">${list.map(o => `<option value="${o.id}">${escapeHtml(o.label)}</option>`).join("")}</optgroup>`
    ).join("");

    els.triageMic.innerHTML = C.MIC_LADDER.map(m => `<option value="${m.id}">${escapeHtml(m.label)}</option>`).join("");
    els.triageMethod.innerHTML = C.METHODS.map(m => `<option value="${m.id}">${escapeHtml(m.label)}</option>`).join("");
    els.triageSite.innerHTML = C.SITES.map(s => `<option value="${s.id}">${escapeHtml(s.label)}</option>`).join("");
    els.triageHost.innerHTML = C.HOSTS.map(h => `<option value="${h.id}">${escapeHtml(h.label)}</option>`).join("");
    const showAllLbl = $("showAllDrugsLabel");
    if (showAllLbl) showAllLbl.textContent = `Show all (${C.DRUGS.length})`;
    refreshDependentSelects();
  }

  function refreshDependentSelects() {
    const org = C.ORGANISMS.find(o => o.id === state.triageInputs.organism) || C.ORGANISMS[0];
    const primarySet = new Set(org.primaryDrugs || []);
    const primaryDrugs = C.DRUGS.filter(d => primarySet.has(d.id));
    const otherDrugs = C.DRUGS.filter(d => !primarySet.has(d.id));

    let drugHtml = `<optgroup label="High-Yield / Relevant for ${escapeHtml(org.label)}">`;
    drugHtml += primaryDrugs.map(d => `<option value="${d.id}">${escapeHtml(d.label)}</option>`).join("");
    drugHtml += `</optgroup>`;
    if (state.showAllDrugs || !primarySet.has(state.triageInputs.drug)) {
      drugHtml += `<optgroup label="All Other Agents (Triggers Intrinsic-R / Off-Spectrum Audit)">`;
      drugHtml += otherDrugs.map(d => `<option value="${d.id}">${escapeHtml(d.label)} [${escapeHtml(d.cls)}]</option>`).join("");
      drugHtml += `</optgroup>`;
    }
    els.triageDrug.innerHTML = drugHtml;
    els.triageDrug.value = state.triageInputs.drug;

    // Markers relevance-sorted
    const relM = C.MARKERS.filter(m => m.validGrams.includes(org.gram));
    const othM = C.MARKERS.filter(m => !m.validGrams.includes(org.gram));
    let mHtml = `<optgroup label="Relevant Markers">${relM.map(m => `<option value="${m.id}">${escapeHtml(m.label)}</option>`).join("")}</optgroup>`;
    mHtml += `<optgroup label="Other / Cross-Species (Guardrail Tested)">${othM.map(m => `<option value="${m.id}">${escapeHtml(m.label)}</option>`).join("")}</optgroup>`;
    els.triageMarker.innerHTML = mHtml;
    els.triageMarker.value = state.triageInputs.marker;
  }

  function syncTriageFormValues() {
    els.triageOrganism.value = state.triageInputs.organism;
    els.showAllDrugsToggle.checked = state.showAllDrugs;
    refreshDependentSelects();
    els.triageMic.value = state.triageInputs.mic;
    els.triageMethod.value = state.triageInputs.method;
    els.triageMarker.value = state.triageInputs.marker;
    els.triageSite.value = state.triageInputs.site;
    els.triageHost.value = state.triageInputs.host;
  }

  function populatePresets() {
    els.topPresetSelect.innerHTML = `<option value="">⚡ Master Trap Presets (${C.PRESETS.length})…</option>` +
      C.PRESETS.map(p => `<option value="${p.id}">${p.id}: ${escapeHtml(p.shortTitle)} (${escapeHtml(p.badge)})</option>`).join("");

    els.presetChipsContainer.innerHTML = C.PRESETS.map(p => `
      <button type="button" class="preset-chip ${state.selectedPresetId === p.id ? "is-active" : ""}" data-preset="${p.id}" role="listitem" title="${escapeHtml(p.vignette)}">
        <span class="preset-chip-top">
          <span class="num">${p.id}</span>
          <span>${escapeHtml(p.badge)}</span>
        </span>
        <span class="preset-chip-title">${escapeHtml(p.shortTitle)}</span>
      </button>
    `).join("");
  }

  function populateStageAndSemanticControls() {
    els.stageJumpPills.innerHTML = F.STAGES.map(s => `
      <button type="button" class="stage-pill num" data-stage-jump="${s.id}" title="${escapeHtml(s.name)}">S${s.id} · ${escapeHtml(s.name.split(" ")[0])}</button>
    `).join("");

    const counts = {};
    F.NODES.forEach(n => { counts[n.type] = (counts[n.type] || 0) + 1; });
    els.semanticFilterChips.innerHTML = Object.entries(F.SEMANTIC_META).map(([k, meta]) => `
      <button type="button" class="sem-chip" data-sem-filter="${k}">
        <span class="sem-dot" data-type="${k}"></span>
        <span>${meta.label}</span>
        <span class="num">(${counts[k] || 0})</span>
      </button>
    `).join("");

    els.canvasLegend.innerHTML = Object.entries(F.SEMANTIC_META).map(([k, meta]) => `
      <span class="legend-item"><span class="sem-dot" data-type="${k}"></span>${meta.label}</span>
    `).join("");
  }

  // ============================================================================
  // TRIAGE EVALUATION & PRESET LOADING
  // ============================================================================
  function runTriageAndRender({ selectPrimary = false, syncHash = true } = {}) {
    state.triageResult = E.evaluateTriage(state.triageInputs);
    if (selectPrimary && state.triageResult.primaryNodeId) {
      state.selectedNodeId = state.triageResult.primaryNodeId;
    }

    const alertCount = state.triageResult.alerts.filter(a => a.tier !== "PK_PD_OPTIMIZATION").length;
    els.collapsedAlertCount.textContent = alertCount;
    els.tabletAlertBadge.textContent = alertCount;
    els.mobileAlertBadge.textContent = alertCount;
    els.stepPathCountPill.textContent = `(${state.triageResult.activePath.length})`;

    if (state.stepMode) {
      const apLen = state.triageResult.activePath.length;
      state.stepIndex = Math.max(0, Math.min(apLen - 1, state.stepIndex));
      syncStepDock();
    } else {
      renderFlowchartCanvas();
      renderInspector();
      renderBreadcrumbs();
    }
    renderVerdictCard();
    renderMobileFlowStack();
    renderPrintOutline();
    if (syncHash) writeHash();
  }

  function loadPreset(presetId, { pushHist = true, openSheet = false } = {}) {
    const preset = C.PRESETS.find(p => p.id === presetId);
    if (!preset) return;
    state.selectedPresetId = preset.id;
    state.triageInputs = { ...preset.inputs };
    state.showAllDrugs = false;
    state.selectedTrackId = preset.track;
    syncTriageFormValues();
    populatePresets();
    els.topPresetSelect.value = preset.id;

    runTriageAndRender({ selectPrimary: true, syncHash: true });
    if (pushHist) {
      pushHistory({ view: state.activeView, nodeId: state.selectedNodeId, trackId: preset.track, label: `${preset.id} · ${preset.shortTitle}` });
    }
    if (openSheet && isMobileViewport()) {
      openMobileSheetForNode(state.selectedNodeId);
    }
  }

  function renderVerdictCard() {
    const res = state.triageResult;
    if (!res) return;
    const preset = C.PRESETS.find(p => p.id === state.selectedPresetId);
    const discTone = res.discordance.tone === "critical" ? "is-critical" : res.discordance.tone === "concordant" ? "is-concordant" : "";

    const alertsHtml = res.alerts.length ? res.alerts.map(a => `
      <button type="button" class="alert-item tier-${a.tier}" data-jump-node="${a.nodeId}">
        <div class="alert-tier-label">
          <span>${a.tier.replace(/_/g, " ")}</span>
          <span class="num">→ ${a.nodeId}</span>
        </div>
        <div class="alert-title">${escapeHtml(a.title)}</div>
        <div class="alert-summary">${escapeHtml(a.summary)}</div>
      </button>
    `).join("") : `<div class="alert-item" data-jump-node="N27"><div class="alert-title">No Major Analytical or Override Traps Triggered</div><div class="alert-summary">Confirm PK/PD dosing & source control in Stage 4–5.</div></div>`;

    const rc = res.resolutionCard;
    const ent = res.entities;
    els.triageVerdictCard.innerHTML = `
      <div class="print-only-triage-summary num">
        <strong>Active Bedside Case:</strong> ${escapeHtml(ent.org.label)} · ${escapeHtml(ent.drug.label)} (${escapeHtml(ent.micObj.label)}) · Method: ${escapeHtml(ent.method.label)} · Marker: ${escapeHtml(ent.markerObj.label)} · Site: ${escapeHtml(ent.siteObj.label)} · Host: ${escapeHtml(ent.hostObj.label)}
      </div>

      <div class="verdict-header-row">
        <span class="eyebrow">LIVE VERDICT · <span class="num">${escapeHtml(res.entities.drug.id)} ${escapeHtml(res.entities.micObj.label)}</span></span>
        <span class="discord-badge ${discTone}">${escapeHtml(res.discordance.label)}</span>
      </div>

      ${preset ? `<div class="preset-vignette-box"><strong>${preset.id}:</strong> ${escapeHtml(preset.vignette)}</div>` : ""}

      <div class="verdict-split">
        <div class="authority-box is-eucast">
          <div class="auth-head">
            <span class="auth-label eucast">EUCAST v16.0/16.1</span>
            <span class="cat-chip cat-${res.eucast.category} num">${escapeHtml(res.eucast.label)}</span>
          </div>
          <div class="auth-rule num">${escapeHtml(res.eucast.ruleText)}</div>
        </div>
        <div class="authority-box is-clsi">
          <div class="auth-head">
            <span class="auth-label clsi">CLSI M100 Ed36</span>
            <span class="cat-chip cat-${res.clsi.category} num">${escapeHtml(res.clsi.label)}</span>
          </div>
          <div class="auth-rule num">${escapeHtml(res.clsi.ruleText)}</div>
        </div>
      </div>

      <div class="dilution-banner sev-${res.dilution.severity}">
        <strong>${escapeHtml(res.dilution.headline)}</strong>
        <div>${escapeHtml(res.dilution.detail)}</div>
        ${res.dilution.curText ? `
          <div class="dilution-strip num">
            ${res.dilution.lowText ? `<span class="dil-step">−1: ${escapeHtml(res.dilution.lowText)}</span>` : ""}
            <span class="dil-step is-current">MIC: ${escapeHtml(res.dilution.curText)}</span>
            ${res.dilution.highText ? `<span class="dil-step">+1: ${escapeHtml(res.dilution.highText)}</span>` : ""}
          </div>` : ""}
      </div>

      <div class="verdict-alerts">${alertsHtml}</div>

      <div class="insp-box resolution-compact-box">
        <div class="insp-box-title"><span>ACTIONABLE BEDSIDE RESOLUTION</span><span class="num">${res.activePath.join("→")}</span></div>
        <div class="res-regimen">${escapeHtml(rc.regimen)}</div>
        <div class="res-dosing"><strong>Dosing/PK-PD:</strong> <span class="num">${escapeHtml(rc.dosing)}</span></div>
        <div class="res-lab"><strong>Lab Order:</strong> ${escapeHtml(rc.labOrder)}</div>
      </div>

      ${res.icmrContext ? `
        <div class="icmr-box">
          <div class="icmr-title"><span>🇮🇳 ${escapeHtml(res.icmrContext.headline)}</span></div>
          <div class="icmr-body">${escapeHtml(res.icmrContext.summary)}</div>
          <div class="icmr-stewardship"><strong>Stewardship:</strong> ${escapeHtml(res.icmrContext.stewardship)}</div>
          <div class="icmr-meta">${escapeHtml(C.ICMR_CONTEXT.surveillanceCaveat)}</div>
        </div>` : ""}

      <div class="verdict-cta-row no-print">
        <button type="button" class="btn-primary-sm" id="traceActivePathBtn">Trace Path (${res.activePath.length}) →</button>
        <button type="button" class="btn-secondary-sm" id="inspectPrimaryBtn">Inspect ${res.primaryNodeId}</button>
        <button type="button" class="btn-secondary-sm btn-copy-rounds" id="copyRoundsNoteBtn" title="Copy formatted bedside ID/Microbiology rounds note">Copy Rounds Note</button>
      </div>
    `;

    $("traceActivePathBtn").addEventListener("click", () => {
      state.focusActivePath = true;
      els.focusActivePathBtn.classList.add("is-active");
      els.focusActivePathBtn.setAttribute("aria-pressed", "true");
      if (isMobileViewport()) {
        state.mobileFlowActiveOnly = true;
        setMobileTab("flow");
        setView("flowchart");
      } else {
        setView("flowchart");
        renderFlowchartCanvas();
        fitCanvasToActivePath();
      }
      selectNode(res.primaryNodeId, { openMobile: false });
    });

    $("inspectPrimaryBtn").addEventListener("click", () => {
      selectNode(res.primaryNodeId, { openMobile: true });
    });

    $("copyRoundsNoteBtn").addEventListener("click", () => {
      copyRoundsNoteToClipboard();
    });

    els.triageVerdictCard.querySelectorAll("[data-jump-node]").forEach(btn => {
      btn.addEventListener("click", () => selectNode(btn.dataset.jumpNode, { openMobile: true }));
    });
  }

  // ============================================================================
  // INTERACTIVE FLOWCHART CANVAS (DESKTOP SVG + NODES)
  // ============================================================================
  function getNodePos(n) {
    return {
      x: LEFT_PAD + n.stage * COL_W,
      y: TOP_PAD + n.row * ROW_GAP
    };
  }

  function renderFlowchartCanvas() {
    const activeSet = new Set((state.triageResult && state.triageResult.activePath) || []);
    const activeOrder = {};
    ((state.triageResult && state.triageResult.activePath) || []).forEach((id, idx) => { activeOrder[id] = idx + 1; });

    const maxRows = Math.max(...F.NODES.map(n => n.row)) + 1;
    const worldW = LEFT_PAD * 2 + F.STAGES.length * COL_W;
    const worldH = TOP_PAD + maxRows * ROW_GAP + 40;

    els.canvasWorld.style.width = `${worldW}px`;
    els.canvasWorld.style.height = `${worldH}px`;

    // Stage column headers
    els.stageHeadersLayer.innerHTML = F.STAGES.map(s => {
      const countInPath = F.NODES.filter(n => n.stage === s.id && activeSet.has(n.id)).length;
      return `
        <div class="stage-lane-col" style="left:${LEFT_PAD + s.id * COL_W - 14}px;width:${COL_W}px;height:${worldH}px;">
          <div class="stage-lane-head">
            <div>
              <div class="stage-lane-code num">${s.code}</div>
              <div class="stage-lane-name">${escapeHtml(s.name)}</div>
            </div>
            ${countInPath ? `<span class="stage-active-count num">${countInPath}</span>` : ""}
          </div>
        </div>
      `;
    }).join("");

    const nodeMap = Object.fromEntries(F.NODES.map(n => [n.id, n]));

    // Determine active edges strictly along stage-forward transitions (never chaining parallel Stage 5 terminals!)
    const activeEdgePairs = new Set();
    const ap = (state.triageResult && state.triageResult.activePath) || [];
    const byStage = {};
    ap.forEach(id => {
      const n = nodeMap[id];
      if (!n) return;
      if (!byStage[n.stage]) byStage[n.stage] = [];
      byStage[n.stage].push(id);
    });

    // Highlight every declared edge whose endpoints are both on the active path (excluding same-stage Stage 5 chains)
    const declaredActivePairs = new Set();
    F.EDGES.forEach(e => {
      if (activeSet.has(e.from) && activeSet.has(e.to)) {
        const na = nodeMap[e.from], nb = nodeMap[e.to];
        if (na && nb && !(na.stage === 5 && nb.stage === 5)) {
          activeEdgePairs.add(`${e.from}->${e.to}`);
          declaredActivePairs.add(`${e.from}->${e.to}`);
        }
      }
    });

    // Only synthesize a bridge if an active stage has zero declared connections to the next populated active stage
    const renderedEdges = [...F.EDGES];
    const existingKeys = new Set(F.EDGES.map(e => `${e.from}->${e.to}`));
    const activeStages = Object.keys(byStage).map(Number).sort((a, b) => a - b);
    for (let sIdx = 0; sIdx < activeStages.length - 1; sIdx++) {
      const sA = activeStages[sIdx], sB = activeStages[sIdx + 1];
      const hasAnyBridge = byStage[sA].some(u => byStage[sB].some(v => declaredActivePairs.has(`${u}->${v}`)));
      if (!hasAnyBridge) {
        const u = byStage[sA][byStage[sA].length - 1];
        const v = byStage[sB][0];
        const key = `${u}->${v}`;
        activeEdgePairs.add(key);
        if (!existingKeys.has(key)) {
          renderedEdges.push({ from: u, to: v, label: "Active route", syntheticActive: true });
        }
      }
    }

    els.edgesSvgLayer.setAttribute("width", worldW);
    els.edgesSvgLayer.setAttribute("height", worldH);

    let svgHtml = `
      <defs>
        <marker id="arr-default" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
          <path d="M 0 1 L 10 5 L 0 9 z" fill="#94A3B8"/>
        </marker>
        <marker id="arr-active" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
          <path d="M 0 1 L 10 5 L 0 9 z" fill="#1D4ED8"/>
        </marker>
        <marker id="arr-warn" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
          <path d="M 0 1 L 10 5 L 0 9 z" fill="#BE123C"/>
        </marker>
      </defs>
    `;

    renderedEdges.forEach(edge => {
      const a = nodeMap[edge.from], b = nodeMap[edge.to];
      if (!a || !b) return;
      const p1 = getNodePos(a), p2 = getNodePos(b);
      const isDirectActive = activeEdgePairs.has(`${edge.from}->${edge.to}`);
      const dimmed = (state.focusActivePath && !isDirectActive) || (state.semanticFilter && a.type !== state.semanticFilter && b.type !== state.semanticFilter);

      let d, lx, ly;
      if (a.stage === b.stage) {
        if (Math.abs(b.row - a.row) === 1 && b.row > a.row) {
          // Immediately adjacent vertical neighbor
          const x1 = p1.x + NODE_W / 2;
          const y1 = p1.y + NODE_H;
          const x2 = p2.x + NODE_W / 2;
          const y2 = p2.y;
          d = `M ${x1} ${y1} L ${x2} ${y2}`;
          lx = x1 + 42; ly = (y1 + y2) / 2;
        } else {
          // Non-adjacent same-column jump: bow cleanly into right gutter so edge NEVER cuts through cards
          const x1 = p1.x + NODE_W;
          const y1 = p1.y + NODE_H * 0.65;
          const x2 = p2.x + NODE_W;
          const y2 = p2.y + NODE_H * 0.35;
          const bow = 36 + Math.abs(b.row - a.row) * 8;
          d = `M ${x1} ${y1} C ${x1 + bow} ${y1}, ${x2 + bow} ${y2}, ${x2} ${y2}`;
          lx = x1 + bow * 0.72; ly = (y1 + y2) / 2;
        }
      } else {
        const x1 = p1.x + NODE_W;
        const y1 = p1.y + NODE_H / 2;
        const x2 = p2.x;
        const y2 = p2.y + NODE_H / 2;
        const dx = Math.max(44, (x2 - x1) * 0.48);
        d = `M ${x1} ${y1} C ${x1 + dx} ${y1}, ${x2 - dx} ${y2}, ${x2} ${y2}`;
        lx = (x1 + x2) / 2; ly = (y1 + y2) / 2;
      }

      const cls = [
        "flow-edge",
        edge.warn ? "is-warning-edge" : "",
        isDirectActive ? "is-active-edge" : "",
        dimmed ? "is-dimmed" : ""
      ].filter(Boolean).join(" ");

      const marker = isDirectActive ? (edge.warn ? "url(#arr-warn)" : "url(#arr-active)") : (edge.warn ? "url(#arr-warn)" : "url(#arr-default)");
      svgHtml += `<path class="${cls}" d="${d}" marker-end="${marker}"/>`;

      if (edge.label && (isDirectActive || (!state.focusActivePath && !edge.syntheticActive && (edge.from === state.selectedNodeId || edge.to === state.selectedNodeId)))) {
        const tw = Math.min(126, edge.label.length * 6.3 + 14);
        svgHtml += `
          <g class="edge-label-g">
            <rect class="edge-label-pill" x="${lx - tw / 2}" y="${ly - 9}" width="${tw}" height="17" rx="4"/>
            <text class="edge-label-text" x="${lx}" y="${ly + 3}" text-anchor="middle">${escapeHtml(edge.label)}</text>
          </g>
        `;
      }
    });

    els.edgesSvgLayer.innerHTML = svgHtml;

    // Render Nodes (Strict 4-Zone Scannable Contract)
    els.nodesLayer.innerHTML = F.NODES.map(n => {
      const pos = getNodePos(n);
      const isActive = activeSet.has(n.id);
      const isSelected = state.selectedNodeId === n.id;
      const dimmed = (state.focusActivePath && !isActive) || (state.semanticFilter && n.type !== state.semanticFilter);
      const meta = F.SEMANTIC_META[n.type];

      return `
        <button type="button"
          class="flow-node ${isActive ? "is-active-path" : ""} ${isSelected ? "is-selected" : ""} ${dimmed ? "is-dimmed" : ""}"
          data-node-id="${n.id}"
          data-type="${n.type}"
          style="left:${pos.x}px;top:${pos.y}px;">
          <div class="node-meta-row">
            <span class="node-id-group">
              <span class="node-id-badge num">${n.id}</span>
              <span class="sem-badge" data-type="${n.type}">${semanticGlyph(n.type)} ${meta.label}</span>
            </span>
            ${isActive ? `<span class="path-step-dot num" title="Active Path Step ${activeOrder[n.id]}">${activeOrder[n.id]}</span>` : ""}
          </div>
          <div class="node-title">${escapeHtml(n.title)}</div>
          <div class="node-rule">${escapeHtml(n.rule)}</div>
          <div class="node-footer">
            <span class="node-tag num">${escapeHtml(n.microTag)}</span>
            <span class="node-next-cue">${escapeHtml(n.nextCue)}</span>
          </div>
        </button>
      `;
    }).join("");

    els.nodesLayer.querySelectorAll(".flow-node").forEach(btn => {
      btn.addEventListener("click", (ev) => {
        ev.stopPropagation();
        selectNode(btn.dataset.nodeId, { openMobile: true });
      });
      btn.addEventListener("dblclick", (ev) => {
        ev.stopPropagation();
        centerCanvasOnNode(btn.dataset.nodeId);
      });
    });

    applyCanvasTransform();
  }

  function applyCanvasTransform() {
    els.canvasWorld.style.transform = `translate(${state.viewport.panX}px, ${state.viewport.panY}px) scale(${state.viewport.zoom})`;
    els.zoomReset100Btn.textContent = `${Math.round(state.viewport.zoom * 100)}%`;
  }

  function fitCanvasToAll() {
    const vp = els.flowchartViewport.getBoundingClientRect();
    if (!vp.width || !vp.height) return;
    const maxRows = Math.max(...F.NODES.map(n => n.row)) + 1;
    const worldW = LEFT_PAD * 2 + F.STAGES.length * COL_W;
    const worldH = TOP_PAD + maxRows * ROW_GAP + 40;
    const scale = Math.min(1.0, Math.max(0.45, Math.min((vp.width - 28) / worldW, (vp.height - 68) / worldH)));
    state.viewport.zoom = scale;
    state.viewport.panX = Math.max(12, (vp.width - worldW * scale) / 2);
    state.viewport.panY = 10;
    applyCanvasTransform();
  }

  function fitCanvasToActivePath() {
    const ap = (state.triageResult && state.triageResult.activePath) || [];
    if (!ap.length) return fitCanvasToAll();
    const vp = els.flowchartViewport.getBoundingClientRect();
    if (!vp.width || !vp.height) return;
    const pts = ap.map(id => F.NODES.find(n => n.id === id)).filter(Boolean).map(getNodePos);
    const minX = Math.min(...pts.map(p => p.x)) - 24;
    const maxX = Math.max(...pts.map(p => p.x + NODE_W)) + 24;
    const minY = Math.min(...pts.map(p => p.y)) - 64;
    const maxY = Math.max(...pts.map(p => p.y + NODE_H)) + 50;
    const bw = maxX - minX, bh = maxY - minY;
    const scale = Math.min(1.02, Math.max(0.62, Math.min((vp.width - 36) / bw, (vp.height - 76) / bh)));
    state.viewport.zoom = scale;
    state.viewport.panX = Math.min(20, (vp.width - bw * scale) / 2 - minX * scale);
    state.viewport.panY = Math.max(10, (vp.height - bh * scale) / 2 - minY * scale);
    applyCanvasTransform();
  }

  function centerCanvasOnNode(nodeId) {
    const n = F.NODES.find(x => x.id === nodeId);
    if (!n) return;
    const vp = els.flowchartViewport.getBoundingClientRect();
    if (!vp.width || !vp.height) return;
    const p = getNodePos(n);
    const z = Math.max(0.85, state.viewport.zoom);
    state.viewport.zoom = z;
    state.viewport.panX = vp.width / 2 - (p.x + NODE_W / 2) * z;
    state.viewport.panY = vp.height / 2 - (p.y + NODE_H / 2) * z;
    applyCanvasTransform();
  }

  function panToStage(stageId) {
    const vp = els.flowchartViewport.getBoundingClientRect();
    if (!vp.width) return;
    const z = Math.max(0.82, state.viewport.zoom);
    state.viewport.zoom = z;
    state.viewport.panX = Math.min(20, 28 - (LEFT_PAD + stageId * COL_W) * z);
    state.viewport.panY = 8;
    applyCanvasTransform();
  }

  // ============================================================================
  // MOBILE ZERO-SQUISH STACKED STAGE FLOW (< 1024px)
  // ============================================================================
  function renderMobileFlowStack() {
    const activeSet = new Set((state.triageResult && state.triageResult.activePath) || []);
    const ap = (state.triageResult && state.triageResult.activePath) || [];
    const activeOrder = {};
    ap.forEach((id, idx) => { activeOrder[id] = idx + 1; });

    const stagePills = F.STAGES.map(s => {
      const cnt = F.NODES.filter(n => n.stage === s.id && activeSet.has(n.id)).length;
      return `<button type="button" class="mstage-pill ${cnt ? "has-active" : ""}" data-mstage="${s.id}">S${s.id} ${escapeHtml(s.name.split(" ")[0])}${cnt ? ` (${cnt})` : ""}</button>`;
    }).join("");

    const groupsHtml = F.STAGES.map(s => {
      let stageNodes = F.NODES.filter(n => n.stage === s.id);
      if (state.mobileFlowActiveOnly) stageNodes = stageNodes.filter(n => activeSet.has(n.id));
      if (!stageNodes.length) return "";
      const activeInStage = stageNodes.filter(n => activeSet.has(n.id)).length;
      return `
        <details class="mstage-group" id="mstage-group-${s.id}" ${activeInStage > 0 || s.id === 0 ? "open" : ""}>
          <summary>
            <span><span class="num mstage-code">${s.code}</span>${escapeHtml(s.name)}</span>
            <span class="num meta-hint">${activeInStage ? `${activeInStage} active · ` : ""}${stageNodes.length} nodes</span>
          </summary>
          <div class="mstage-cards">
            ${stageNodes.map((n, nIdx) => {
              const meta = F.SEMANTIC_META[n.type];
              const isAct = activeSet.has(n.id);
              const arrow = (state.mobileFlowActiveOnly && nIdx > 0) ? `<div class="mnode-step-arrow" aria-hidden="true">↓</div>` : "";
              return `${arrow}
                <button type="button" class="mnode-card ${isAct ? "is-active-path" : ""}" data-type="${n.type}" data-node-id="${n.id}">
                  <div class="node-meta-row">
                    <span class="node-id-group">
                      <span class="node-id-badge num">${n.id}</span>
                      <span class="sem-badge" data-type="${n.type}">${semanticGlyph(n.type)} ${meta.label}</span>
                    </span>
                    ${isAct ? `<span class="path-step-dot num">${activeOrder[n.id]}</span>` : `<span class="meta-hint">Tap ▸</span>`}
                  </div>
                  <div class="node-title">${escapeHtml(n.title)}</div>
                  <div class="node-rule">${escapeHtml(n.rule)}</div>
                  <div class="node-footer">
                    <span class="node-tag num">${escapeHtml(n.microTag)}</span>
                    <span class="node-next-cue">${escapeHtml(n.nextCue)}</span>
                  </div>
                </button>
              `;
            }).join("")}
          </div>
        </details>
      `;
    }).join("");

    els.mobileFlowStack.innerHTML = `
      <div class="mflow-controls">
        <div>
          <div class="eyebrow">DECISION WORKFLOW (STAGES 0–5)</div>
          <div class="meta-hint">Tap any node to open the bedside bottom-sheet inspector</div>
        </div>
        <button type="button" class="btn-xs ${state.mobileFlowActiveOnly ? "btn-accent-outline" : ""}" id="mflowActiveOnlyBtn">
          ${state.mobileFlowActiveOnly ? `Showing Active Path (${ap.length})` : `Active Path Only (${ap.length})`}
        </button>
      </div>
      <div class="mflow-stage-pills">${stagePills}</div>
      ${groupsHtml}
    `;

    $("mflowActiveOnlyBtn").addEventListener("click", () => {
      state.mobileFlowActiveOnly = !state.mobileFlowActiveOnly;
      renderMobileFlowStack();
    });
    els.mobileFlowStack.querySelectorAll("[data-mstage]").forEach(btn => {
      btn.addEventListener("click", () => {
        const g = $(`mstage-group-${btn.dataset.mstage}`);
        if (g) { g.open = true; g.scrollIntoView({ behavior: "smooth", block: "start" }); }
      });
    });
    els.mobileFlowStack.querySelectorAll(".mnode-card").forEach(btn => {
      btn.addEventListener("click", () => selectNode(btn.dataset.nodeId, { openMobile: true }));
    });
  }

  // ============================================================================
  // PRINT / PDF LINEARIZED STAGE OUTLINE
  // ============================================================================
  function renderPrintOutline() {
    const activeSet = new Set((state.triageResult && state.triageResult.activePath) || []);
    els.flowchartPrintOutline.innerHTML = F.STAGES.map(s => {
      const stageNodes = F.NODES.filter(n => n.stage === s.id);
      return `
        <div class="print-stage-block">
          <div class="print-stage-title num">${s.code}: ${escapeHtml(s.name)}</div>
          ${stageNodes.map(n => `
            <div class="print-node-item ${activeSet.has(n.id) ? "is-active-path" : ""}" data-type="${n.type}">
              <strong>${n.id} [${F.SEMANTIC_META[n.type].label}]${activeSet.has(n.id) ? " ★ ACTIVE PATH" : ""} — ${escapeHtml(n.title)}</strong>
              <div>${escapeHtml(n.rule)} <span class="num">(${escapeHtml(n.microTag)})</span></div>
            </div>
          `).join("")}
        </div>
      `;
    }).join("");
  }

  // ============================================================================
  // INSPECTOR RENDERING (DESKTOP DRAWER + MOBILE SLIDE-UP BOTTOM SHEET)
  // ============================================================================
  function buildInspectorMarkup(node, isMobileSheet) {
    const meta = F.SEMANTIC_META[node.type];
    const stageObj = F.STAGES.find(s => s.id === node.stage);
    const upstream = [...new Set(F.EDGES.filter(e => e.to === node.id).map(e => e.from))];
    const downstream = [...new Set(F.EDGES.filter(e => e.from === node.id).map(e => e.to))];
    const nodeMap = Object.fromEntries(F.NODES.map(n => [n.id, n]));

    const icmrNote = (node.icmrTrack && C.ICMR_CONTEXT && C.ICMR_CONTEXT.byTrack && C.ICMR_CONTEXT.byTrack[node.icmrTrack]) || null;

    const linksHtml = `
      ${upstream.length ? `
        <div>
          <div class="eyebrow eyebrow-mb">↑ UPSTREAM TRIGGERS</div>
          <div class="crosslink-group">
            ${upstream.map(id => `<button type="button" class="xlink-pill" data-nav-node="${id}"><span class="num">${id}</span> ${escapeHtml(nodeMap[id].title.slice(0, 26))}</button>`).join("")}
          </div>
        </div>` : ""}
      ${downstream.length ? `
        <div>
          <div class="eyebrow eyebrow-mb">↓ DOWNSTREAM NEXT STEPS</div>
          <div class="crosslink-group">
            ${downstream.map(id => `<button type="button" class="xlink-pill" data-nav-node="${id}"><span class="num">${id}</span> ${escapeHtml(nodeMap[id].title.slice(0, 26))}</button>`).join("")}
          </div>
        </div>` : `<div class="meta-hint">Terminal Stage 5 Actionable Closure Node — execute bedside regimen, reference dispatch, source control, or huddle.</div>`}
      ${(node.linkedTracks && node.linkedTracks.length) || (node.linkedPresets && node.linkedPresets.length) ? `
        <div>
          <div class="eyebrow eyebrow-mb">RELATED TRACKS, PITFALLS & PRESETS</div>
          <div class="crosslink-group">
            ${(node.linkedTracks || []).map(tid => `<button type="button" class="xlink-pill is-track" data-nav-track="${tid}">Track ${tid}</button>`).join("")}
            ${(node.linkedPitfalls || []).map(pid => `<button type="button" class="xlink-pill" data-nav-pitfall="${pid}">Pitfall ${pid}</button>`).join("")}
            ${(node.linkedPresets || []).map(pr => `<button type="button" class="xlink-pill is-preset" data-nav-preset="${pr}">⚡ Load ${pr}</button>`).join("")}
          </div>
        </div>` : ""}
    `;

    const ecBox = `
      <div class="eucast-clsi-grid">
        <div class="ec-col is-eucast">
          <div class="ec-col-head">EUCAST v16.0 / v16.1 (2026)</div>
          <div class="ec-col-val num">${escapeHtml(node.eucastBox)}</div>
        </div>
        <div class="ec-col is-clsi">
          <div class="ec-col-head">CLSI M100 Ed36 (2026)</div>
          <div class="ec-col-val num">${escapeHtml(node.clsiBox)}</div>
        </div>
      </div>
      <div class="ec-divergence-note"><strong>Why They Diverge / Converge:</strong> ${escapeHtml(node.whyDisagree)}</div>
    `;

    const pitfallList = `<ul class="insp-list">${(node.pitfalls || []).map(p => `<li>${escapeHtml(p)}</li>`).join("")}</ul>`;

    const icmrHtml = icmrNote ? `
      <div class="icmr-box">
        <div class="icmr-title"><span>🇮🇳 ${escapeHtml(icmrNote.headline)}</span></div>
        <div class="icmr-body">${escapeHtml(icmrNote.summary)}</div>
        <div class="icmr-stewardship"><strong>Stewardship:</strong> ${escapeHtml(icmrNote.stewardship)}</div>
        <div class="icmr-meta">${escapeHtml(C.ICMR_CONTEXT.labStandardNote)}</div>
      </div>` : "";

    if (isMobileSheet) {
      const openDosing = ["pkpd", "resolution"].includes(node.type);
      const openPitfalls = ["trap", "mechanism", "warning", "conflict"].includes(node.type);
      return `
        <div class="sheet-title-row">
          <h2 class="insp-title" id="sheetTitle">${escapeHtml(node.title)}</h2>
          <button type="button" class="btn-xs btn-copy-rounds-inline no-print" id="sheetCopyRoundsBtn">Copy Rounds Note</button>
        </div>
        <div class="insp-box sem-box" data-type="${node.type}">
          <div class="insp-box-title">EXECUTIVE BEDSIDE RULE</div>
          <p class="insp-body-text insp-action-text">${formatClinicalText(node.actionHeadline)}</p>
        </div>
        <div class="insp-box">
          <div class="insp-box-title">EUCAST vs. CLSI COMPARISON</div>
          ${ecBox}
        </div>
        <details class="sheet-details" ${openPitfalls ? "open" : ""}>
          <summary><span>Analytical &amp; Mechanism Traps (${node.pitfalls.length})</span><span>▾</span></summary>
          <div class="sheet-details-body">${pitfallList}</div>
        </details>
        <details class="sheet-details" ${openDosing ? "open" : ""}>
          <summary><span>Exact Bedside Dosing &amp; PK/PD Optimization</span><span>▾</span></summary>
          <div class="sheet-details-body"><p class="insp-body-text num">${formatClinicalText(node.dosing)}</p></div>
        </details>
        ${icmrHtml}
        <details class="sheet-details">
          <summary><span>Fallback if Lab / Molecular Data Incomplete</span><span>▾</span></summary>
          <div class="sheet-details-body"><p class="insp-body-text">${formatClinicalText(node.fallback)}</p></div>
        </details>
        <details class="sheet-details" open>
          <summary><span>Connected Pathway Steps &amp; Presets</span><span>▾</span></summary>
          <div class="sheet-details-body">${linksHtml}</div>
        </details>
      `;
    }

    return `
      <div class="insp-head">
        <div class="insp-head-top">
          <span class="node-id-group">
            <span class="node-id-badge num">${node.id}</span>
            <span class="sem-badge" data-type="${node.type}">${semanticGlyph(node.type)} ${meta.label}</span>
            <span class="meta-hint num">${stageObj ? stageObj.code : ""}</span>
          </span>
          <span class="insp-head-actions no-print">
            <button type="button" class="btn-xs btn-copy-rounds-inline" id="inspCopyRoundsBtn" title="Copy formatted clinical rounds note">Copy Note</button>
            <button type="button" class="btn-icon-xs" id="closeDesktopInspectorBtn" title="Hide Inspector" aria-label="Hide Inspector">×</button>
          </span>
        </div>
        <h2 class="insp-title">${escapeHtml(node.title)}</h2>
      </div>

      <div class="insp-box sem-box" data-type="${node.type}">
        <div class="insp-box-title">EXECUTIVE CLINICAL ACTION</div>
        <p class="insp-body-text insp-action-text">${formatClinicalText(node.actionHeadline)}</p>
      </div>

      <div class="insp-box">
        <div class="insp-box-title"><span>EUCAST vs. CLSI INTERPRETATION</span><span class="num">${escapeHtml(node.microTag)}</span></div>
        ${ecBox}
      </div>

      <div class="insp-box">
        <div class="insp-box-title">ANALYTICAL PITFALLS &amp; MECHANISM PEARLS</div>
        ${pitfallList}
      </div>

      <div class="insp-box dosing-box">
        <div class="insp-box-title">EXACT BEDSIDE DOSING &amp; PK/PD OPTIMIZATION</div>
        <p class="insp-body-text num insp-dosing-text">${formatClinicalText(node.dosing)}</p>
      </div>

      ${icmrHtml}

      <div class="insp-box fallback-box">
        <div class="insp-box-title">FALLBACK IF LAB / MOLECULAR DATA INCOMPLETE</div>
        <p class="insp-body-text">${formatClinicalText(node.fallback)}</p>
      </div>

      <div class="insp-box no-print">
        <div class="insp-box-title">BIDIRECTIONAL CROSS-LINKS</div>
        ${linksHtml}
      </div>
    `;
  }

  function wireInspectorLinks(container, insideSheet) {
    container.querySelectorAll("[data-nav-node]").forEach(btn => {
      btn.addEventListener("click", () => {
        if (insideSheet) state.sheetHistory.push(state.selectedNodeId);
        selectNode(btn.dataset.navNode, { openMobile: insideSheet, centerCanvas: !insideSheet, resetSheetHist: false });
      });
    });
    container.querySelectorAll("[data-nav-track]").forEach(btn => {
      btn.addEventListener("click", () => {
        closeMobileSheet();
        state.selectedTrackId = btn.dataset.navTrack;
        if (isMobileViewport()) setMobileTab("flow");
        setView("tracks", { pushHist: true });
        renderTracksView();
      });
    });
    container.querySelectorAll("[data-nav-pitfall]").forEach(btn => {
      btn.addEventListener("click", () => {
        closeMobileSheet();
        state.pitfallFilter = "ALL";
        if (isMobileViewport()) setMobileTab("reference");
        setView("pitfalls", { pushHist: true });
        renderPitfallsView(btn.dataset.navPitfall);
      });
    });
    container.querySelectorAll("[data-nav-preset]").forEach(btn => {
      btn.addEventListener("click", () => {
        closeMobileSheet();
        loadPreset(btn.dataset.navPreset, { pushHist: true, openSheet: false });
        if (isMobileViewport()) setMobileTab("triage");
        showToast(`Loaded Preset ${btn.dataset.navPreset}`);
      });
    });
    const closeBtn = $("closeDesktopInspectorBtn");
    if (closeBtn) {
      closeBtn.addEventListener("click", () => {
        state.inspectorOpenDesktop = false;
        els.inspectorDrawer.classList.add("is-collapsed");
      });
    }
    const inspCopyBtn = insideSheet ? $("sheetCopyRoundsBtn") : $("inspCopyRoundsBtn");
    if (inspCopyBtn) {
      inspCopyBtn.addEventListener("click", () => copyRoundsNoteToClipboard());
    }
  }

  function buildRoundsNoteText() {
    const res = state.triageResult;
    const node = F.NODES.find(n => n.id === state.selectedNodeId) || F.NODES[0];
    if (!res) return `${node.id} — ${node.title}\nAction: ${node.actionHeadline}\nDosing: ${node.dosing}`;
    const ent = res.entities;
    const rc = res.resolutionCard;
    const topAlerts = res.alerts.slice(0, 3).map(a => `- [${a.tier}] ${a.title}: ${a.summary}`).join("\n");
    const lines = [
      `AST DISCORDANCE & STEWARDSHIP ROUNDS NOTE (EUCAST v16.0/16.1 vs. CLSI M100 Ed36)`,
      `Case: ${ent.org.label} | ${ent.drug.label} | MIC: ${ent.micObj.label} (${ent.method.label})`,
      `Context: Marker=${ent.markerObj.label} | Site=${ent.siteObj.label} | Host=${ent.hostObj.label}`,
      `Interpretation: EUCAST v16 = ${res.eucast.label} [${res.eucast.ruleText}] | CLSI Ed36 = ${res.clsi.label} [${res.clsi.ruleText}] (${res.discordance.label})`,
      `±1 log2 Sensitivity: ${res.dilution.headline}`,
      topAlerts ? `Key Alerts:\n${topAlerts}` : null,
      `Actionable Regimen: ${rc.regimen}`,
      `Dosing / PK-PD: ${rc.dosing}`,
      `Confirmatory Lab Order: ${rc.labOrder}`,
      `Escalation / Fallback: ${rc.escalation} | Fallback: ${rc.fallbackPlan}`,
      res.icmrContext ? `ICMR AMRSN Context: ${res.icmrContext.headline} — ${res.icmrContext.stewardship}` : null,
      `Active Pathway: ${res.activePath.join(" -> ")} (Inspected Node: ${node.id} ${node.title})`
    ].filter(Boolean);
    return lines.join("\n");
  }

  function copyRoundsNoteToClipboard() {
    const text = buildRoundsNoteText();
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text)
        .then(() => showToast("Bedside Rounds Note copied to clipboard!"))
        .catch(() => fallbackCopyText(text));
    } else {
      fallbackCopyText(text);
    }
  }

  function fallbackCopyText(text) {
    try {
      const ta = document.createElement("textarea");
      ta.value = text;
      ta.setAttribute("readonly", "");
      ta.className = "sr-copy-buffer";
      document.body.appendChild(ta);
      ta.select();
      document.execCommand("copy");
      document.body.removeChild(ta);
      showToast("Bedside Rounds Note copied to clipboard!");
    } catch (_) {
      showToast("Copy unavailable in this browser — use Print / PDF");
    }
  }

  function renderInspector() {
    const node = F.NODES.find(n => n.id === state.selectedNodeId) || F.NODES[0];
    els.desktopInspectorContent.innerHTML = buildInspectorMarkup(node, false);
    wireInspectorLinks(els.desktopInspectorContent, false);

    if (state.sheetOpenMobile) {
      const meta = F.SEMANTIC_META[node.type];
      els.sheetHeaderMeta.innerHTML = `
        <span class="node-id-badge num">${node.id}</span>
        <span class="sem-badge" data-type="${node.type}">${semanticGlyph(node.type)} ${meta.label}</span>
        <span class="meta-hint num">Stage ${node.stage}</span>
      `;
      els.sheetBackBtn.hidden = state.sheetHistory.length === 0;
      els.mobileSheetContent.innerHTML = buildInspectorMarkup(node, true);
      wireInspectorLinks(els.mobileSheetContent, true);
    }
  }

  function openMobileSheetForNode(nodeId, { resetSheetHist = true } = {}) {
    if (!state.sheetOpenMobile) {
      state.sheetTriggerEl = document.activeElement;
    }
    if (resetSheetHist) state.sheetHistory = [];
    state.selectedNodeId = nodeId;
    state.sheetOpenMobile = true;
    els.sheetBackdrop.hidden = false;
    els.bottomSheetInspector.hidden = false;
    els.bottomSheetInspector.style.transform = "";
    document.body.style.overflow = "hidden";
    renderInspector();
    const closeBtn = $("sheetCloseBtn");
    if (closeBtn) closeBtn.focus();
  }

  function closeMobileSheet() {
    if (!state.sheetOpenMobile) return;
    state.sheetOpenMobile = false;
    state.sheetHistory = [];
    els.sheetBackdrop.hidden = true;
    els.bottomSheetInspector.hidden = true;
    els.bottomSheetInspector.style.transform = "";
    document.body.style.overflow = "";
    if (state.sheetTriggerEl && typeof state.sheetTriggerEl.focus === "function") {
      try { state.sheetTriggerEl.focus(); } catch (_) {}
    }
    state.sheetTriggerEl = null;
  }

  // ============================================================================
  // COMPANION VIEWS: TRACKS, PITFALLS, GENOTYPE-PHENOTYPE MATRIX, LEDGER
  // ============================================================================
  function renderTracksView() {
    const track = C.TRACKS.find(t => t.id === state.selectedTrackId) || C.TRACKS[0];
    const pills = C.TRACKS.map(t => `
      <button type="button" class="track-selector-btn ${t.id === track.id ? "is-active" : ""}" data-select-track="${t.id}">
        <span class="num">${t.id}</span>
        <span>${escapeHtml(t.title.split(" vs.")[0].split(" (")[0])}</span>
      </button>
    `).join("");

    els.tracksContainer.innerHTML = `
      <div class="view-header">
        <div>
          <div class="eyebrow">HIGH-CONTROVERSY BUG–DRUG TRACKS (T1–T7)</div>
          <h1>Pathogen–Antimicrobial Controversy Playbooks</h1>
          <p class="view-subtitle">Explicit EUCAST v16.0/v16.1 (2026) vs. CLSI M100 Ed36 (2026) divergences, assay landmines, and actionable bedside protocols across all 7 clinical domains.</p>
        </div>
      </div>

      <div class="tracks-pill-bar">${pills}</div>

      <article class="track-card">
        <div class="insp-head-top">
          <span class="node-id-group">
            <span class="node-id-badge num">${track.code}</span>
            <span class="sem-badge" data-type="${track.type}">${semanticGlyph(track.type)} ${F.SEMANTIC_META[track.type].label}</span>
          </span>
          <div class="crosslink-group">
            ${track.linkedPresets.map(pr => `<button type="button" class="xlink-pill is-preset" data-track-preset="${pr}">⚡ Simulate ${pr}</button>`).join("")}
          </div>
        </div>
        <div>
          <h2 class="track-heading">${escapeHtml(track.title)}</h2>
          <p class="view-subtitle track-sub">${escapeHtml(track.subtitle)}</p>
        </div>

        <div class="track-grid-2">
          <div class="insp-box">
            <div class="insp-box-title">EUCAST vs. CLSI KEY DIVERGENCES</div>
            <ul class="insp-list">${track.keyDivergences.map(x => `<li>${escapeHtml(x)}</li>`).join("")}</ul>
          </div>
          <div class="insp-box sem-box" data-type="trap">
            <div class="insp-box-title">METHODOLOGICAL &amp; RESISTANCE TRAPS</div>
            <ul class="insp-list">${track.analyticalTraps.map(x => `<li>${escapeHtml(x)}</li>`).join("")}</ul>
          </div>
        </div>

        <div class="insp-box dosing-box">
          <div class="insp-box-title">ACTIONABLE BEDSIDE &amp; PK/PD RESOLUTION</div>
          <ul class="insp-list">${track.bedsideResolution.map(x => `<li>${escapeHtml(x)}</li>`).join("")}</ul>
        </div>

        ${C.ICMR_CONTEXT && C.ICMR_CONTEXT.byTrack && C.ICMR_CONTEXT.byTrack[track.id] ? `
          <div class="icmr-box">
            <div class="icmr-title"><span>🇮🇳 ${escapeHtml(C.ICMR_CONTEXT.byTrack[track.id].headline)}</span></div>
            <div class="icmr-body">${escapeHtml(C.ICMR_CONTEXT.byTrack[track.id].summary)}</div>
            <div class="icmr-stewardship"><strong>Stewardship:</strong> ${escapeHtml(C.ICMR_CONTEXT.byTrack[track.id].stewardship)}</div>
            <div class="icmr-meta">${escapeHtml(C.ICMR_CONTEXT.labStandardNote)} · ${escapeHtml(C.ICMR_CONTEXT.surveillanceCaveat)}</div>
          </div>` : ""}

        <div>
          <div class="eyebrow eyebrow-mb">CONNECTED FLOWCHART NODES</div>
          <div class="crosslink-group">
            ${track.linkedNodes.map(nid => {
              const n = F.NODES.find(x => x.id === nid);
              return `<button type="button" class="xlink-pill" data-track-node="${nid}"><span class="num">${nid}</span> ${escapeHtml(n ? n.title : nid)}</button>`;
            }).join("")}
          </div>
        </div>
      </article>
    `;

    els.tracksContainer.querySelectorAll("[data-select-track]").forEach(b => {
      b.addEventListener("click", () => {
        state.selectedTrackId = b.dataset.selectTrack;
        pushHistory({ view: "tracks", nodeId: state.selectedNodeId, trackId: state.selectedTrackId, label: `Track ${state.selectedTrackId}` });
        renderTracksView();
        writeHash();
      });
    });
    els.tracksContainer.querySelectorAll("[data-track-node]").forEach(b => {
      b.addEventListener("click", () => {
        setView("flowchart");
        selectNode(b.dataset.trackNode, { openMobile: true, centerCanvas: true });
      });
    });
    els.tracksContainer.querySelectorAll("[data-track-preset]").forEach(b => {
      b.addEventListener("click", () => {
        loadPreset(b.dataset.trackPreset, { pushHist: true });
        if (isMobileViewport()) setMobileTab("triage");
        showToast(`Loaded ${b.dataset.trackPreset} into Live Triage`);
      });
    });
  }

  function renderPitfallsView(highlightId) {
    const types = ["ALL", "warning", "trap", "conflict", "resolution"];
    const filtered = state.pitfallFilter === "ALL" ? C.PITFALLS : C.PITFALLS.filter(p => p.type === state.pitfallFilter);

    els.pitfallsContainer.innerHTML = `
      <div class="view-header">
        <div>
          <div class="eyebrow">ANALYTICAL, PRE-ANALYTICAL &amp; STATISTICAL AUDIT (P1–P6)</div>
          <h1>Methodological Pitfalls &amp; Platform Bias Compendium</h1>
          <p class="view-subtitle">Inoculum effect, heteroresistance, media/cation chemistry, ±1 log2 variance &amp; EUCAST ATU, commercial platform errors, and reference gold standards.</p>
        </div>
        <div class="filter-toolbar">
          ${types.map(t => `<button type="button" class="stage-pill ${state.pitfallFilter === t ? "is-active" : ""}" data-pfilter="${t}">${t === "ALL" ? "All (6)" : F.SEMANTIC_META[t].label}</button>`).join("")}
        </div>
      </div>

      <div class="pitfalls-grid">
        ${filtered.map(p => `
          <article class="pitfall-card ${highlightId === p.id ? "card-is-highlighted" : ""}" id="pitfall-${p.id}" data-type="${p.type}">
            <div class="insp-head-top">
              <span class="node-id-group">
                <span class="node-id-badge num">${p.code}</span>
                <span class="sem-badge" data-type="${p.type}">${semanticGlyph(p.type)} ${F.SEMANTIC_META[p.type].label}</span>
              </span>
            </div>
            <h2 class="pitfall-heading">${escapeHtml(p.title)}</h2>
            <div class="kv-chip-row">
              <span class="kv-chip"><strong>Error:</strong> ${escapeHtml(p.errorDirection)}</span>
              <span class="kv-chip"><strong>Platforms:</strong> ${escapeHtml(p.platforms)}</span>
            </div>
            <p class="insp-body-text">${escapeHtml(p.mechanism)}</p>
            <ul class="insp-list">${p.highYieldPairs.map(h => `<li>${escapeHtml(h)}</li>`).join("")}</ul>
            <div class="insp-box dosing-box pitfall-res-box">
              <div class="insp-box-title">ACTIONABLE BENCH &amp; BEDSIDE RESOLUTION</div>
              <div class="pitfall-res-text">${formatClinicalText(p.resolution)}</div>
            </div>
            <div class="crosslink-group">
              ${p.linkedNodes.map(nid => `<button type="button" class="xlink-pill" data-pnode="${nid}"><span class="num">${nid}</span></button>`).join("")}
              ${p.linkedPresets.map(pr => `<button type="button" class="xlink-pill is-preset" data-ppreset="${pr}">⚡ ${pr}</button>`).join("")}
            </div>
          </article>
        `).join("")}
      </div>
    `;

    els.pitfallsContainer.querySelectorAll("[data-pfilter]").forEach(b => {
      b.addEventListener("click", () => { state.pitfallFilter = b.dataset.pfilter; renderPitfallsView(); });
    });
    els.pitfallsContainer.querySelectorAll("[data-pnode]").forEach(b => {
      b.addEventListener("click", () => {
        if (isMobileViewport()) setMobileTab("flow");
        setView("flowchart");
        selectNode(b.dataset.pnode, { openMobile: true, centerCanvas: true });
      });
    });
    els.pitfallsContainer.querySelectorAll("[data-ppreset]").forEach(b => {
      b.addEventListener("click", () => {
        loadPreset(b.dataset.ppreset, { pushHist: true });
        if (isMobileViewport()) setMobileTab("triage");
        showToast(`Loaded Preset ${b.dataset.ppreset}`);
      });
    });

    if (highlightId) {
      const card = $(`pitfall-${highlightId}`);
      if (card) card.scrollIntoView({ behavior: "smooth", block: "center" });
    }
  }

  function renderMatrixView(highlightId) {
    if (highlightId) state.highlightedMatrixId = highlightId;
    const hl = highlightId || state.highlightedMatrixId;
    const isNarrow = window.innerWidth < 768;
    const content = isNarrow
      ? `<div class="mobile-card-list">${C.MATRIX_ROWS.map(m => `
          <article class="ledger-mobile-card ${hl === m.id ? "card-is-highlighted" : ""}" id="matrix-${m.id}" role="button" tabindex="0" data-mnode="${m.linkedNodes[0]}">
            <div class="insp-head-top"><span class="node-id-badge num">${m.id}</span><span class="sem-badge" data-type="mechanism">${escapeHtml(m.precedence)}</span></div>
            <strong class="matrix-marker-title">${escapeHtml(m.marker)}</strong>
            <div class="card-detail-line"><strong>Expected Phenotype:</strong> ${escapeHtml(m.expectedPheno)}</div>
            <div class="card-detail-trap"><strong>Pitfall:</strong> ${escapeHtml(m.pitfall)}</div>
            <div class="card-detail-line"><strong>Confirm:</strong> ${escapeHtml(m.confirmation)}</div>
            <div class="card-detail-action"><strong>Action:</strong> ${escapeHtml(m.action)}</div>
            <div class="crosslink-group">
              ${m.linkedNodes.slice(0, 3).map(nid => `<button type="button" class="xlink-pill" data-mnode="${nid}">${nid}</button>`).join("")}
              ${m.linkedPreset ? `<button type="button" class="xlink-pill is-preset" data-mpreset="${m.linkedPreset}">⚡ ${m.linkedPreset}</button>` : ""}
            </div>
          </article>
        `).join("")}</div>`
      : `<div class="table-scroll-wrap">
          <table class="clinical-table">
            <thead>
              <tr>
                <th class="col-w-17">Marker / Mechanism</th>
                <th class="col-w-15">Precedence Rule</th>
                <th class="col-w-18">Expected Phenotype</th>
                <th class="col-w-18">Discordance / Trap</th>
                <th class="col-w-15">Confirmatory Assay</th>
                <th class="col-w-17">Bedside Action</th>
              </tr>
            </thead>
            <tbody>
              ${C.MATRIX_ROWS.map(m => `
                <tr id="matrix-${m.id}" class="${hl === m.id ? "row-is-highlighted" : ""}" data-mnode="${m.linkedNodes[0]}">
                  <td><span class="node-id-badge num badge-mr">${m.id}</span><strong>${escapeHtml(m.marker)}</strong></td>
                  <td><span class="sem-badge" data-type="mechanism">${escapeHtml(m.precedence)}</span></td>
                  <td class="num">${escapeHtml(m.expectedPheno)}</td>
                  <td>${escapeHtml(m.pitfall)}</td>
                  <td>${escapeHtml(m.confirmation)}</td>
                  <td><strong>${escapeHtml(m.action)}</strong></td>
                </tr>
              `).join("")}
            </tbody>
          </table>
        </div>`;

    els.matrixContainer.innerHTML = `
      <div class="view-header">
        <div>
          <div class="eyebrow">GENOTYPE–PHENOTYPE PRECEDENCE MATRIX (M1–M8)</div>
          <h1>When Molecular Detection Overrides 'S' vs. When Phenotype Overrides Negative PCR</h1>
          <p class="view-subtitle">Click any row to inspect the corresponding decision gate in the side-drawer / bottom-sheet inspector.</p>
        </div>
      </div>
      ${content}
    `;

    els.matrixContainer.querySelectorAll("[data-mnode]").forEach(el => {
      el.addEventListener("click", (ev) => { ev.stopPropagation(); selectNode(el.dataset.mnode, { openMobile: true }); });
    });
    els.matrixContainer.querySelectorAll("[data-mpreset]").forEach(el => {
      el.addEventListener("click", (ev) => {
        ev.stopPropagation();
        loadPreset(el.dataset.mpreset, { pushHist: true });
        if (isMobileViewport()) setMobileTab("triage");
      });
    });
    if (highlightId) {
      const target = $(`matrix-${highlightId}`);
      if (target) target.scrollIntoView({ behavior: "smooth", block: "center" });
    }
  }

  function buildLedgerBodyMarkup(rows) {
    const isNarrow = window.innerWidth < 768;
    if (!rows.length) {
      return `<div class="insp-box empty-state-box">No breakpoint rows match the current filter.</div>`;
    }
    return isNarrow
      ? `<div class="mobile-card-list">${rows.map(r => `
          <article class="ledger-mobile-card" role="button" tabindex="0" data-lnode="${r.node}">
            <div class="insp-head-top">
              <span class="node-id-badge num">${r.track}</span>
              ${r.discordant ? `<span class="discord-badge">⚡ DISCORDANT</span>` : `<span class="discord-badge is-concordant">ALIGNED</span>`}
            </div>
            <strong>${escapeHtml(r.org)} · ${escapeHtml(r.drug)}</strong>
            <div class="eucast-clsi-grid">
              <div class="ec-col is-eucast"><div class="ec-col-head">EUCAST v16.0/16.1</div><div class="ec-col-val num">${escapeHtml(r.eucast)}</div></div>
              <div class="ec-col is-clsi"><div class="ec-col-head">CLSI Ed36 / FDA</div><div class="ec-col-val num">${escapeHtml(r.clsi)}</div></div>
            </div>
            <div class="card-detail-line"><strong>Clash:</strong> ${escapeHtml(r.clash)}</div>
            <div class="card-detail-muted"><strong>Bedside Rule:</strong> ${escapeHtml(r.rule)}</div>
            <div class="meta-hint num card-inspect-cue">Inspect ${r.node} ▸</div>
          </article>
        `).join("")}</div>`
      : `<div class="table-scroll-wrap">
          <table class="clinical-table">
            <thead>
              <tr>
                <th class="col-w-6">Track</th>
                <th class="col-w-15">Organism</th>
                <th class="col-w-13">Antimicrobial</th>
                <th class="th-eucast col-w-18">EUCAST v16.0 / v16.1 (mg/L)</th>
                <th class="th-clsi col-w-18">CLSI M100 Ed36 / FDA (µg/mL)</th>
                <th class="col-w-14">Major Discordance</th>
                <th class="col-w-16">Assay / PK-PD Rule</th>
              </tr>
            </thead>
            <tbody>
              ${rows.map(r => `
                <tr data-lnode="${r.node}">
                  <td class="num"><strong>${r.track}</strong></td>
                  <td><strong>${escapeHtml(r.org)}</strong></td>
                  <td><strong>${escapeHtml(r.drug)}</strong></td>
                  <td class="num">${escapeHtml(r.eucast)}</td>
                  <td class="num">${escapeHtml(r.clsi)}</td>
                  <td>${r.discordant ? `<span class="discord-badge badge-mb">⚡ CLASH</span><br/>` : ""}${escapeHtml(r.clash)}</td>
                  <td>${escapeHtml(r.rule)}</td>
                </tr>
              `).join("")}
            </tbody>
          </table>
        </div>`;
  }

  function updateLedgerRowsOnly() {
    const q = state.ledgerFilter.q.toLowerCase();
    const rows = C.LEDGER.filter(r => {
      if (state.ledgerFilter.track !== "ALL" && r.track !== state.ledgerFilter.track) return false;
      if (state.ledgerFilter.discordantOnly && !r.discordant) return false;
      if (q && !`${r.org} ${r.drug} ${r.eucast} ${r.clsi} ${r.clash} ${r.rule}`.toLowerCase().includes(q)) return false;
      return true;
    });
    const countEl = $("ledgerRowCount");
    if (countEl) countEl.textContent = `(${rows.length} / ${C.LEDGER.length})`;
    const slot = $("ledgerBodySlot");
    if (slot) {
      slot.innerHTML = buildLedgerBodyMarkup(rows);
      slot.querySelectorAll("[data-lnode]").forEach(el => {
        el.addEventListener("click", () => selectNode(el.dataset.lnode, { openMobile: true }));
        el.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); selectNode(el.dataset.lnode, { openMobile: true }); } });
      });
    }
  }

  function renderLedgerView() {
    els.ledgerContainer.innerHTML = `
      <div class="view-header">
        <div>
          <div class="eyebrow">EXACT DISCREPANCY LEDGER (EUCAST v16.0/16.1 vs. CLSI M100 Ed36 [2026] · M24S 2nd ed. · WHO)</div>
          <h1>Comparative Breakpoint &amp; Category Ontology Ledger <span id="ledgerRowCount" class="num"></span></h1>
          <p class="view-subtitle">All MIC values in mg/L (= µg/mL). Click any row to open its linked clinical decision gate in the Inspector.</p>
        </div>
        <div class="filter-toolbar">
          <input type="search" class="filter-input" id="ledgerSearchInput" placeholder="Filter bug, drug, MIC, ATU, SDD…" value="${escapeHtml(state.ledgerFilter.q)}" />
          <select class="filter-select" id="ledgerTrackSelect">
            <option value="ALL">All Tracks (T1–T7)</option>
            ${C.TRACKS.map(t => `<option value="${t.id}" ${state.ledgerFilter.track === t.id ? "selected" : ""}>${t.id}: ${escapeHtml(t.title.slice(0, 26))}</option>`).join("")}
          </select>
          <label class="inline-check inline-check-md">
            <input type="checkbox" id="ledgerDiscordantOnly" ${state.ledgerFilter.discordantOnly ? "checked" : ""} />
            <span>Discordant only</span>
          </label>
        </div>
      </div>

      <div class="ontology-strip">
        ${C.ONTOLOGY.map(o => `
          <div class="onto-card">
            <div class="onto-head">
              <strong class="num onto-title">Category: ${escapeHtml(o.code)}</strong>
            </div>
            <div><strong class="onto-eucast">EUCAST:</strong> ${escapeHtml(o.eucast)}</div>
            <div class="onto-clsi-row"><strong class="onto-clsi">CLSI:</strong> ${escapeHtml(o.clsi)}</div>
            <div class="onto-trap-row"><strong>Trap:</strong> ${escapeHtml(o.trap)}</div>
          </div>
        `).join("")}
      </div>

      ${C.ICMR_CONTEXT ? `
        <div class="icmr-box">
          <div class="icmr-title"><span>🇮🇳 INDIAN LAB STANDARDS &amp; ICMR AMRSN SURVEILLANCE CAVEAT</span></div>
          <div class="icmr-body">${escapeHtml(C.ICMR_CONTEXT.labStandardNote)}</div>
          <div class="icmr-stewardship">${escapeHtml(C.ICMR_CONTEXT.surveillanceCaveat)}</div>
        </div>` : ""}

      <div id="ledgerBodySlot"></div>
    `;

    $("ledgerSearchInput").addEventListener("input", (e) => {
      state.ledgerFilter.q = e.target.value;
      updateLedgerRowsOnly();
    });
    $("ledgerTrackSelect").addEventListener("change", (e) => { state.ledgerFilter.track = e.target.value; updateLedgerRowsOnly(); });
    $("ledgerDiscordantOnly").addEventListener("change", (e) => { state.ledgerFilter.discordantOnly = e.target.checked; updateLedgerRowsOnly(); });
    updateLedgerRowsOnly();
  }

  function renderAllViews() {
    renderTracksView();
    renderPitfallsView();
    renderMatrixView();
    renderLedgerView();
    setMobileTab(state.mobileTab);
    setView(state.activeView, { pushHist: false });
  }

  // ============================================================================
  // NAVIGATION, VIEWS, HISTORY, STEP MODE & URL HASH SYNC
  // ============================================================================
  function selectNode(nodeId, { openMobile = false, centerCanvas = false, pushHist = true, resetSheetHist = true } = {}) {
    const node = F.NODES.find(n => n.id === nodeId);
    if (!node) return;
    state.selectedNodeId = node.id;

    // Keep Step Mode synchronized with manual node clicks
    if (state.stepMode && state.triageResult) {
      const idxInPath = state.triageResult.activePath.indexOf(node.id);
      if (idxInPath !== -1) {
        state.stepIndex = idxInPath;
        els.stepDockCounter.textContent = `Step ${idxInPath + 1} / ${state.triageResult.activePath.length}`;
        els.stepDockLabel.textContent = `${node.id}: ${node.title}`;
        const prevBtn = $("stepPrevBtn"), nextBtn = $("stepNextBtn");
        if (prevBtn) prevBtn.disabled = idxInPath === 0;
        if (nextBtn) nextBtn.disabled = idxInPath >= state.triageResult.activePath.length - 1;
      } else {
        exitStepMode();
      }
    }

    if (!isMobileViewport()) {
      state.inspectorOpenDesktop = true;
      els.inspectorDrawer.classList.remove("is-collapsed");
    } else if (openMobile) {
      openMobileSheetForNode(node.id, { resetSheetHist });
    }

    if (pushHist) {
      pushHistory({ view: state.activeView, nodeId: node.id, trackId: state.selectedTrackId, label: `${node.id} · ${node.title.slice(0, 22)}` });
    }

    renderFlowchartCanvas();
    renderInspector();
    renderBreadcrumbs();
    if (centerCanvas && !isMobileViewport()) centerCanvasOnNode(node.id);
    writeHash();
  }

  function setView(viewName, { pushHist = false } = {}) {
    if (viewName !== "flowchart" && state.stepMode) exitStepMode();
    state.activeView = viewName;
    document.querySelectorAll(".nav-tab").forEach(t => {
      const act = t.dataset.view === viewName;
      t.classList.toggle("is-active", act);
      t.setAttribute("aria-selected", act ? "true" : "false");
    });
    document.querySelectorAll(".workspace-view").forEach(v => {
      v.classList.toggle("is-active", v.dataset.viewPanel === viewName);
    });
    renderMobileSubbar();
    if (pushHist) {
      pushHistory({ view: viewName, nodeId: state.selectedNodeId, trackId: state.selectedTrackId, label: viewName.toUpperCase() });
    }
    writeHash();
  }

  function setMobileTab(tab) {
    state.mobileTab = tab;
    document.body.dataset.mobileTab = tab;
    document.querySelectorAll("[data-mobile-tab]").forEach(btn => {
      btn.classList.toggle("is-active", btn.dataset.mobileTab === tab);
    });
    if (tab === "flow" && !["flowchart", "tracks"].includes(state.activeView)) {
      setView("flowchart");
    } else if (tab === "reference" && !["pitfalls", "matrix", "ledger"].includes(state.activeView)) {
      setView("pitfalls");
    }
    renderMobileSubbar();
  }

  function renderMobileSubbar() {
    if (!isMobileViewport()) { els.mobileSubbar.innerHTML = ""; return; }
    if (state.mobileTab === "flow") {
      els.mobileSubbar.innerHTML = `
        <button type="button" class="msub-btn ${state.activeView === "flowchart" ? "is-active" : ""}" data-mview="flowchart">Stage Flowchart (30)</button>
        <button type="button" class="msub-btn ${state.activeView === "tracks" ? "is-active" : ""}" data-mview="tracks">Controversy Tracks (7)</button>
      `;
    } else if (state.mobileTab === "reference") {
      els.mobileSubbar.innerHTML = `
        <button type="button" class="msub-btn ${state.activeView === "pitfalls" ? "is-active" : ""}" data-mview="pitfalls">Method Pitfalls (${C.PITFALLS.length})</button>
        <button type="button" class="msub-btn ${state.activeView === "matrix" ? "is-active" : ""}" data-mview="matrix">Geno–Pheno Matrix (${C.MATRIX_ROWS.length})</button>
        <button type="button" class="msub-btn ${state.activeView === "ledger" ? "is-active" : ""}" data-mview="ledger">Breakpoint Ledger (${C.LEDGER.length})</button>
      `;
    } else {
      els.mobileSubbar.innerHTML = "";
    }
    els.mobileSubbar.querySelectorAll("[data-mview]").forEach(b => {
      b.addEventListener("click", () => setView(b.dataset.mview));
    });
  }

  function pushHistory(snap) {
    const cur = state.history.present;
    if (cur && cur.view === snap.view && cur.nodeId === snap.nodeId && cur.label === snap.label) return;
    state.history.past.push(cur);
    if (state.history.past.length > 35) state.history.past.shift();
    state.history.present = snap;
    state.history.future = [];
    renderBreadcrumbs();
  }

  function goBack() {
    if (!state.history.past.length) return;
    state.history.future.unshift(state.history.present);
    const prev = state.history.past.pop();
    state.history.present = prev;
    applySnapshot(prev);
  }

  function goForward() {
    if (!state.history.future.length) return;
    state.history.past.push(state.history.present);
    const next = state.history.future.shift();
    state.history.present = next;
    applySnapshot(next);
  }

  function applySnapshot(snap) {
    state.selectedNodeId = snap.nodeId || state.selectedNodeId;
    state.selectedTrackId = snap.trackId || state.selectedTrackId;
    const view = snap.view || "flowchart";
    if (isMobileViewport()) {
      setMobileTab(["flowchart", "tracks"].includes(view) ? "flow" : "reference");
    }
    setView(view, { pushHist: false });
    if (view === "tracks") renderTracksView();
    else if (view === "pitfalls") renderPitfallsView();
    else if (view === "matrix") renderMatrixView();
    else if (view === "ledger") renderLedgerView();
    renderFlowchartCanvas();
    renderInspector();
    renderBreadcrumbs();
  }

  function renderBreadcrumbs() {
    els.historyBackBtn.disabled = state.history.past.length === 0;
    els.historyForwardBtn.disabled = state.history.future.length === 0;
    const trail = [...state.history.past.slice(-4), state.history.present];
    els.breadcrumbTrail.innerHTML = trail.map((item, idx) => {
      const isLast = idx === trail.length - 1;
      return `${idx > 0 ? '<span class="crumb-sep">›</span>' : ""}<button type="button" class="crumb-btn ${isLast ? "is-current" : ""}" data-crumb-node="${item.nodeId}" data-crumb-view="${item.view}" data-crumb-track="${item.trackId || state.selectedTrackId}">${escapeHtml(item.label)}</button>`;
    }).join("");
    els.breadcrumbTrail.querySelectorAll(".crumb-btn").forEach(b => {
      b.addEventListener("click", () => {
        applySnapshot({ view: b.dataset.crumbView, nodeId: b.dataset.crumbNode, trackId: b.dataset.crumbTrack });
      });
    });
  }

  // Step-Through Path Mode
  function enterStepMode(idx = 0) {
    const ap = (state.triageResult && state.triageResult.activePath) || [];
    if (!ap.length) return;
    state.stepMode = true;
    state.stepIndex = Math.max(0, Math.min(ap.length - 1, idx));
    state.focusActivePath = true;
    els.focusActivePathBtn.classList.add("is-active");
    els.focusActivePathBtn.setAttribute("aria-pressed", "true");
    setView("flowchart");
    syncStepDock();
  }

  function exitStepMode() {
    state.stepMode = false;
    els.stepDock.hidden = true;
  }

  function syncStepDock() {
    const ap = (state.triageResult && state.triageResult.activePath) || [];
    if (!state.stepMode || !ap.length) { els.stepDock.hidden = true; return; }
    state.stepIndex = Math.max(0, Math.min(ap.length - 1, state.stepIndex));
    const nid = ap[state.stepIndex];
    const node = F.NODES.find(n => n.id === nid);
    els.stepDock.hidden = false;
    els.stepDockCounter.textContent = `Step ${state.stepIndex + 1} / ${ap.length}`;
    els.stepDockLabel.textContent = node ? `${node.id}: ${node.title}` : nid;
    const prevBtn = $("stepPrevBtn"), nextBtn = $("stepNextBtn");
    if (prevBtn) prevBtn.disabled = state.stepIndex === 0;
    if (nextBtn) nextBtn.disabled = state.stepIndex >= ap.length - 1;
    selectNode(nid, { centerCanvas: true, pushHist: false });
  }

  // Shareable URL Hash Sync
  function writeHash() {
    try {
      const i = state.triageInputs;
      const triageStr = [i.organism, i.drug, i.mic, i.method, i.marker, i.site, i.host].join("|");
      const hash = `#view=${state.activeView}&node=${state.selectedNodeId}&track=${state.selectedTrackId}&triage=${encodeURIComponent(triageStr)}`;
      if (window.location.hash !== hash) {
        history.replaceState(null, "", hash);
      }
    } catch (_) { /* ignore file:// restricted history environments */ }
  }

  function hydrateFromHash() {
    let raw = "";
    try { raw = (window.location.hash || "").replace(/^#/, ""); } catch (_) { return false; }
    if (!raw) return false;
    let params;
    try {
      // Guard against malformed percent-encoding before URLSearchParams parsing
      params = new URLSearchParams(raw);
    } catch (_) {
      showToast("Malformed URL hash ignored — loaded default overview");
      return false;
    }

    if (params.has("preset")) {
      const pid = params.get("preset");
      if (C.PRESETS.some(p => p.id === pid)) {
        loadPreset(pid, { pushHist: false });
        return true;
      }
      showToast("Preset not found — loaded default overview");
      return false;
    }

    let hydrated = false;
    let invalidTokens = false;

    if (params.has("triage")) {
      try {
        const rawTriage = params.get("triage") || "";
        let decoded = rawTriage;
        try { decoded = decodeURIComponent(rawTriage); } catch (_) { invalidTokens = true; }
        const parts = decoded.split("|");
        if (parts.length === 7 && C.ORGANISMS.some(o => o.id === parts[0]) && C.DRUGS.some(d => d.id === parts[1])) {
          const micOk = C.MIC_LADDER.some(m => m.id === parts[2]) ? parts[2] : "16";
          const methodOk = C.METHODS.some(m => m.id === parts[3]) ? parts[3] : "BMD";
          const markerOk = C.MARKERS.some(m => m.id === parts[4]) ? parts[4] : "NONE";
          const siteOk = C.SITES.some(s => s.id === parts[5]) ? parts[5] : "BLOOD_IE";
          const hostOk = C.HOSTS.some(h => h.id === parts[6]) ? parts[6] : "STANDARD";
          if (micOk !== parts[2] || methodOk !== parts[3] || markerOk !== parts[4] || siteOk !== parts[5] || hostOk !== parts[6]) invalidTokens = true;
          state.selectedPresetId = null;
          state.triageInputs = { organism: parts[0], drug: parts[1], mic: micOk, method: methodOk, marker: markerOk, site: siteOk, host: hostOk };
          syncTriageFormValues();
          hydrated = true;
        } else {
          invalidTokens = true;
        }
      } catch (_) {
        invalidTokens = true;
      }
    }

    if (params.has("track")) {
      if (C.TRACKS.some(t => t.id === params.get("track"))) {
        state.selectedTrackId = params.get("track");
        hydrated = true;
      } else invalidTokens = true;
    }
    if (params.has("node")) {
      if (F.NODES.some(n => n.id === params.get("node"))) {
        state.selectedNodeId = params.get("node");
        hydrated = true;
      } else invalidTokens = true;
    }
    if (params.has("pitfall") && C.PITFALLS.some(p => p.id === params.get("pitfall"))) {
      state.activeView = "pitfalls";
      state.pitfallFilter = "ALL";
      hydrated = true;
    }
    if (params.has("matrix") && C.MATRIX_ROWS.some(m => m.id === params.get("matrix"))) {
      state.activeView = "matrix";
      state.highlightedMatrixId = params.get("matrix");
      hydrated = true;
    }
    if (params.has("view") && ["flowchart", "tracks", "pitfalls", "matrix", "ledger"].includes(params.get("view"))) {
      state.activeView = params.get("view");
      hydrated = true;
    }

    if (invalidTokens) showToast("Some URL parameters were invalid — sanitized safely");
    if (hydrated) {
      runTriageAndRender({ selectPrimary: false, syncHash: false });
      return true;
    }
    return false;
  }

  // ============================================================================
  // GLOBAL SEARCH MODAL
  // ============================================================================
  function openSearch() {
    state.searchTriggerEl = document.activeElement;
    els.searchModalBackdrop.hidden = false;
    els.globalSearchInput.value = "";
    state.searchHighlightIdx = 0;
    renderSearchResults("");
    setTimeout(() => els.globalSearchInput.focus(), 20);
  }

  function closeSearch() {
    if (els.searchModalBackdrop.hidden) return;
    els.searchModalBackdrop.hidden = true;
    if (state.searchTriggerEl && typeof state.searchTriggerEl.focus === "function") {
      try { state.searchTriggerEl.focus(); } catch (_) {}
    }
    state.searchTriggerEl = null;
  }

  function highlightMatch(text, query) {
    const safe = escapeHtml(text);
    const terms = (query || "").trim().split(/\s+/).filter(Boolean);
    if (!terms.length) return safe;
    const escTerms = terms.map(t => t.replace(/[.*+?^${}()|[\]\\]/g, "\\$&"));
    return safe.replace(new RegExp(`(${escTerms.join("|")})`, "gi"), "<mark>$1</mark>");
  }

  function renderSearchResults(q) {
    state.searchResults = E.searchStudio(q, state.searchIndex);
    state.searchHighlightIdx = 0;
    if (!state.searchResults.length) {
      els.searchResultsList.innerHTML = `<div class="empty-state-box">No matching nodes, breakpoints, genes, or traps found for "${escapeHtml(q)}".</div>`;
      return;
    }
    let lastKind = "";
    els.searchResultsList.innerHTML = state.searchResults.map((hit, idx) => {
      const grp = hit.kind !== lastKind ? `<div class="search-group-label">${escapeHtml(hit.kind)}</div>` : "";
      lastKind = hit.kind;
      return `${grp}<button type="button" class="search-hit ${idx === 0 ? "is-highlighted" : ""}" data-hit-idx="${idx}">
        <div class="search-hit-top">
          <span class="search-hit-title">${highlightMatch(hit.title, q)}</span>
          <span class="node-id-badge num">${escapeHtml(hit.id)}</span>
        </div>
        <div class="search-hit-sub">${highlightMatch(hit.sub, q)}</div>
      </button>`;
    }).join("");

    els.searchResultsList.querySelectorAll(".search-hit").forEach(btn => {
      btn.addEventListener("click", () => executeSearchHit(state.searchResults[Number(btn.dataset.hitIdx)]));
    });
  }

  function executeSearchHit(hit) {
    if (!hit) return;
    closeSearch();
    const act = hit.action;
    if (act.type === "preset") {
      loadPreset(act.id, { pushHist: true });
      if (isMobileViewport()) setMobileTab("triage");
      showToast(`Loaded Preset ${act.id}`);
    } else if (act.type === "node") {
      if (isMobileViewport()) setMobileTab("flow");
      setView("flowchart");
      selectNode(act.id, { openMobile: true, centerCanvas: true });
    } else if (act.type === "track") {
      state.selectedTrackId = act.id;
      if (isMobileViewport()) setMobileTab("flow");
      setView("tracks", { pushHist: true });
      renderTracksView();
    } else if (act.type === "pitfall") {
      state.pitfallFilter = "ALL";
      if (isMobileViewport()) setMobileTab("reference");
      setView("pitfalls", { pushHist: true });
      renderPitfallsView(act.id);
    } else if (act.type === "matrix") {
      if (isMobileViewport()) setMobileTab("reference");
      setView("matrix", { pushHist: true });
      renderMatrixView(act.id);
      if (act.nodeId) selectNode(act.nodeId, { openMobile: false, pushHist: false });
    } else if (act.type === "ledger") {
      state.ledgerFilter.q = act.query || "";
      state.ledgerFilter.track = "ALL";
      state.ledgerFilter.discordantOnly = false;
      if (isMobileViewport()) setMobileTab("reference");
      setView("ledger", { pushHist: true });
      renderLedgerView();
      if (act.nodeId) selectNode(act.nodeId, { openMobile: false, pushHist: false });
    }
  }

  function updatePrintTimestamp() {
    const el = $("printTimestamp");
    if (el) el.textContent = `Generated ${new Date().toLocaleDateString()} · Clinical Decision Support Reference (Verify Local Lab Validation)`;
  }

  // ============================================================================
  // EVENT BINDINGS (Triage, Pan/Zoom, Resize, Keyboard, Mobile Sheet)
  // ============================================================================
  function bindEvents() {
    // Triage control mutations
    const onTriageChange = (changedField) => {
      state.selectedPresetId = null;
      els.topPresetSelect.value = "";
      state.triageInputs = {
        organism: els.triageOrganism.value,
        drug: els.triageDrug.value,
        mic: els.triageMic.value,
        method: els.triageMethod.value,
        marker: els.triageMarker.value,
        site: els.triageSite.value,
        host: els.triageHost.value
      };
      if (changedField === "organism") {
        const org = C.ORGANISMS.find(o => o.id === state.triageInputs.organism);
        if (org && !state.showAllDrugs && !org.primaryDrugs.includes(state.triageInputs.drug)) {
          state.triageInputs.drug = org.primaryDrugs[0];
        }
        refreshDependentSelects();
      }
      populatePresets();
      runTriageAndRender({ selectPrimary: false });
    };

    els.triageOrganism.addEventListener("change", () => onTriageChange("organism"));
    els.triageDrug.addEventListener("change", () => onTriageChange("drug"));
    els.triageMic.addEventListener("change", () => onTriageChange("mic"));
    els.triageMethod.addEventListener("change", () => onTriageChange("method"));
    els.triageMarker.addEventListener("change", () => onTriageChange("marker"));
    els.triageSite.addEventListener("change", () => onTriageChange("site"));
    els.triageHost.addEventListener("change", () => onTriageChange("host"));

    els.showAllDrugsToggle.addEventListener("change", (e) => {
      state.showAllDrugs = e.target.checked;
      refreshDependentSelects();
    });

    $("resetTriageBtn").addEventListener("click", () => {
      loadPreset(C.PRESETS[0].id);
      showToast("Reset to Master Preset PR01");
    });

    // Presets
    els.topPresetSelect.addEventListener("change", (e) => {
      if (e.target.value) loadPreset(e.target.value, { pushHist: true });
    });
    els.presetChipsContainer.addEventListener("click", (e) => {
      const btn = e.target.closest("[data-preset]");
      if (btn) loadPreset(btn.dataset.preset, { pushHist: true });
    });

    // Desktop Nav Tabs
    document.querySelectorAll(".nav-tab").forEach(btn => {
      btn.addEventListener("click", () => setView(btn.dataset.view, { pushHist: true }));
    });
    $("brandHomeBtn").addEventListener("click", () => {
      setView("flowchart");
      state.focusActivePath = false;
      state.semanticFilter = null;
      els.focusActivePathBtn.classList.remove("is-active");
      updateFilterChipStates();
      renderFlowchartCanvas();
      if (!isMobileViewport()) fitCanvasToAll();
    });

    // Mobile & Tablet 3-Segment Switcher
    document.querySelectorAll("[data-mobile-tab]").forEach(btn => {
      btn.addEventListener("click", () => setMobileTab(btn.dataset.mobileTab));
    });

    // Left Rail Collapse / Expand & Inspector Toggle
    $("collapseLeftRailBtn").addEventListener("click", () => {
      state.leftRailCollapsed = true;
      els.triageRail.classList.add("is-collapsed");
    });
    $("expandLeftRailBtn").addEventListener("click", () => {
      state.leftRailCollapsed = false;
      els.triageRail.classList.remove("is-collapsed");
    });
    $("toggleInspectorBtn").addEventListener("click", () => {
      state.inspectorOpenDesktop = !state.inspectorOpenDesktop;
      els.inspectorDrawer.classList.toggle("is-collapsed", !state.inspectorOpenDesktop);
    });

    // Stage Jump & Semantic Filters
    els.stageJumpPills.addEventListener("click", (e) => {
      const btn = e.target.closest("[data-stage-jump]");
      if (!btn) return;
      setView("flowchart");
      panToStage(Number(btn.dataset.stageJump));
    });
    els.semanticFilterChips.addEventListener("click", (e) => {
      const btn = e.target.closest("[data-sem-filter]");
      if (!btn) return;
      state.semanticFilter = state.semanticFilter === btn.dataset.semFilter ? null : btn.dataset.semFilter;
      updateFilterChipStates();
      setView("flowchart");
      renderFlowchartCanvas();
    });
    $("clearFiltersBtn").addEventListener("click", () => {
      state.semanticFilter = null;
      state.focusActivePath = false;
      els.focusActivePathBtn.classList.remove("is-active");
      els.focusActivePathBtn.setAttribute("aria-pressed", "false");
      updateFilterChipStates();
      renderFlowchartCanvas();
    });

    // History & Step Mode
    els.historyBackBtn.addEventListener("click", goBack);
    els.historyForwardBtn.addEventListener("click", goForward);
    $("stepPathToggleBtn").addEventListener("click", () => {
      if (state.stepMode) exitStepMode(); else enterStepMode(0);
    });
    $("stepPrevBtn").addEventListener("click", () => {
      if (state.stepIndex > 0) { state.stepIndex--; syncStepDock(); }
    });
    $("stepNextBtn").addEventListener("click", () => {
      const ap = (state.triageResult && state.triageResult.activePath) || [];
      if (state.stepIndex < ap.length - 1) { state.stepIndex++; syncStepDock(); }
    });
    $("stepExitBtn").addEventListener("click", exitStepMode);

    // Canvas Toolbar & Pan/Zoom
    $("zoomInBtn").addEventListener("click", () => { state.viewport.zoom = Math.min(1.8, state.viewport.zoom + 0.14); applyCanvasTransform(); });
    $("zoomOutBtn").addEventListener("click", () => { state.viewport.zoom = Math.max(0.42, state.viewport.zoom - 0.14); applyCanvasTransform(); });
    els.zoomReset100Btn.addEventListener("click", () => { state.viewport.zoom = 1.0; applyCanvasTransform(); });
    $("fitCanvasBtn").addEventListener("click", fitCanvasToAll);
    $("fitActivePathBtn").addEventListener("click", fitCanvasToActivePath);
    els.focusActivePathBtn.addEventListener("click", () => {
      state.focusActivePath = !state.focusActivePath;
      els.focusActivePathBtn.classList.toggle("is-active", state.focusActivePath);
      els.focusActivePathBtn.setAttribute("aria-pressed", state.focusActivePath ? "true" : "false");
      renderFlowchartCanvas();
      if (state.focusActivePath) fitCanvasToActivePath();
    });

    // Pointer Drag Panning on Flowchart Viewport
    let isDragging = false, startX = 0, startY = 0, origPanX = 0, origPanY = 0;
    els.flowchartViewport.addEventListener("pointerdown", (e) => {
      if (e.target.closest("button") || e.target.closest(".canvas-toolbar") || e.target.closest(".step-dock")) return;
      isDragging = true;
      startX = e.clientX; startY = e.clientY;
      origPanX = state.viewport.panX; origPanY = state.viewport.panY;
      els.flowchartViewport.classList.add("is-panning");
      els.flowchartViewport.setPointerCapture(e.pointerId);
    });
    els.flowchartViewport.addEventListener("pointermove", (e) => {
      if (!isDragging) return;
      state.viewport.panX = origPanX + (e.clientX - startX);
      state.viewport.panY = origPanY + (e.clientY - startY);
      applyCanvasTransform();
    });
    els.flowchartViewport.addEventListener("pointerup", () => {
      isDragging = false;
      els.flowchartViewport.classList.remove("is-panning");
    });
    els.flowchartViewport.addEventListener("wheel", (e) => {
      e.preventDefault();
      if (e.ctrlKey || e.metaKey) {
        const delta = e.deltaY < 0 ? 0.08 : -0.08;
        state.viewport.zoom = Math.min(1.8, Math.max(0.42, state.viewport.zoom + delta));
      } else {
        state.viewport.panX -= e.deltaX;
        state.viewport.panY -= e.deltaY;
      }
      applyCanvasTransform();
    }, { passive: false });

    // Resizable Desktop Inspector
    const resizeHandle = $("inspectorResizeHandle");
    let resizing = false;
    resizeHandle.addEventListener("pointerdown", (e) => { resizing = true; resizeHandle.setPointerCapture(e.pointerId); });
    resizeHandle.addEventListener("pointermove", (e) => {
      if (!resizing) return;
      const newW = Math.min(540, Math.max(330, window.innerWidth - e.clientX));
      document.documentElement.style.setProperty("--inspector-w", `${newW}px`);
    });
    resizeHandle.addEventListener("pointerup", () => { resizing = false; });

    // Mobile Bottom Sheet controls + live drag-down feedback
    $("sheetCloseBtn").addEventListener("click", closeMobileSheet);
    els.sheetBackdrop.addEventListener("click", closeMobileSheet);
    els.sheetBackBtn.addEventListener("click", () => {
      const prevId = state.sheetHistory.pop();
      if (prevId) selectNode(prevId, { openMobile: true, pushHist: false, resetSheetHist: false });
    });
    let sheetTouchY = 0;
    const dragHeader = $("sheetDragHeader");
    dragHeader.addEventListener("touchstart", (e) => { sheetTouchY = e.touches[0].clientY; }, { passive: true });
    dragHeader.addEventListener("touchmove", (e) => {
      const dy = Math.max(0, e.touches[0].clientY - sheetTouchY);
      els.bottomSheetInspector.style.transform = `translateY(${dy}px)`;
    }, { passive: true });
    dragHeader.addEventListener("touchend", (e) => {
      const dy = e.changedTouches[0].clientY - sheetTouchY;
      if (dy > 65) closeMobileSheet();
      else els.bottomSheetInspector.style.transform = "";
    });

    // Global Search, Share, Theme & Print
    $("openSearchBtn").addEventListener("click", openSearch);
    $("closeSearchBtn").addEventListener("click", closeSearch);
    els.searchModalBackdrop.addEventListener("click", (e) => { if (e.target === els.searchModalBackdrop) closeSearch(); });
    els.globalSearchInput.addEventListener("input", (e) => renderSearchResults(e.target.value));
    els.globalSearchInput.addEventListener("keydown", (e) => {
      if (e.key === "ArrowDown") {
        e.preventDefault();
        state.searchHighlightIdx = Math.min(state.searchResults.length - 1, state.searchHighlightIdx + 1);
        updateSearchHighlight();
      } else if (e.key === "ArrowUp") {
        e.preventDefault();
        state.searchHighlightIdx = Math.max(0, state.searchHighlightIdx - 1);
        updateSearchHighlight();
      } else if (e.key === "Enter") {
        e.preventDefault();
        executeSearchHit(state.searchResults[state.searchHighlightIdx]);
      }
    });

    $("copyShareLinkBtn").addEventListener("click", () => {
      writeHash();
      const url = window.location.href;
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(url).then(() => showToast("Shareable bedside case link copied!")).catch(() => showToast("Link updated in browser URL bar"));
      } else {
        showToast("Link updated in browser URL bar");
      }
    });

    $("themeToggleBtn").addEventListener("click", () => {
      const isDark = document.documentElement.getAttribute("data-theme") === "dark";
      document.documentElement.setAttribute("data-theme", isDark ? "light" : "dark");
      showToast(isDark ? "Daylight Clinical Mode" : "Reading-Room Dark Mode");
    });

    $("printBtn").addEventListener("click", () => {
      updatePrintTimestamp();
      window.print();
    });

    // Global Keyboard Shortcuts & Hashchange Listener
    window.addEventListener("hashchange", () => {
      if (hydrateFromHash()) renderAllViews();
    });

    document.addEventListener("keydown", (e) => {
      const inField = ["INPUT", "SELECT", "TEXTAREA"].includes(document.activeElement && document.activeElement.tagName);
      if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "k") {
        e.preventDefault();
        openSearch();
        return;
      }
      if (e.key === "Escape") {
        if (!els.searchModalBackdrop.hidden) return closeSearch();
        if (state.sheetOpenMobile) return closeMobileSheet();
        if (state.stepMode) return exitStepMode();
        if (!isMobileViewport() && state.inspectorOpenDesktop) {
          state.inspectorOpenDesktop = false;
          els.inspectorDrawer.classList.add("is-collapsed");
        }
        return;
      }
      if (inField) return;
      if (e.key === "/") { e.preventDefault(); openSearch(); }
      else if (e.key === "f" || e.key === "F") { els.focusActivePathBtn.click(); }
      else if (e.key === "p" || e.key === "P") { e.preventDefault(); updatePrintTimestamp(); window.print(); }
      else if (e.key === "+" || e.key === "=") { state.viewport.zoom = Math.min(1.8, state.viewport.zoom + 0.14); applyCanvasTransform(); }
      else if (e.key === "-") { state.viewport.zoom = Math.max(0.42, state.viewport.zoom - 0.14); applyCanvasTransform(); }
      else if (e.key === "0") { fitCanvasToAll(); }
      else if (e.altKey && e.key === "ArrowLeft") { e.preventDefault(); goBack(); }
      else if (e.altKey && e.key === "ArrowRight") { e.preventDefault(); goForward(); }
      else if (e.key === "ArrowRight" && (state.activeView === "flowchart" || state.stepMode)) {
        e.preventDefault();
        if (!state.stepMode) enterStepMode(0);
        else { const ap = state.triageResult.activePath; if (state.stepIndex < ap.length - 1) { state.stepIndex++; syncStepDock(); } }
      } else if (e.key === "ArrowLeft" && (state.activeView === "flowchart" || state.stepMode)) {
        e.preventDefault();
        if (state.stepMode && state.stepIndex > 0) { state.stepIndex--; syncStepDock(); }
      }
    });

    // Responsive re-render, 1024px desktop/mobile transition & narrow-desktop rail management
    let lastNarrow = window.innerWidth < 768;
    let lastIsMobile = isMobileViewport();
    let lastNarrowDesktop = window.innerWidth >= 1024 && window.innerWidth < 1220;
    window.addEventListener("resize", () => {
      const nowMobile = isMobileViewport();
      const nowNarrowDesktop = window.innerWidth >= 1024 && window.innerWidth < 1220;

      if (lastIsMobile && !nowMobile) {
        // Crossed <1024px -> >=1024px (entering Desktop Workbench)
        closeMobileSheet();
        state.leftRailCollapsed = nowNarrowDesktop;
        els.triageRail.classList.toggle("is-collapsed", nowNarrowDesktop);
        if (state.activeView === "flowchart") {
          requestAnimationFrame(() => fitCanvasToActivePath());
        }
      } else if (!lastIsMobile && nowMobile) {
        // Crossed >=1024px -> <1024px (entering Bedside Lookup Mode)
        exitStepMode();
        state.leftRailCollapsed = false;
        els.triageRail.classList.remove("is-collapsed");
        setMobileTab(["flowchart", "tracks"].includes(state.activeView) ? "flow" : "reference");
      } else if (!nowMobile && nowNarrowDesktop !== lastNarrowDesktop) {
        // Crossed 1220px threshold inside desktop mode
        state.leftRailCollapsed = nowNarrowDesktop;
        els.triageRail.classList.toggle("is-collapsed", nowNarrowDesktop);
      }

      lastIsMobile = nowMobile;
      lastNarrowDesktop = nowNarrowDesktop;
      renderMobileSubbar();

      const nowNarrow = window.innerWidth < 768;
      if (nowNarrow !== lastNarrow) {
        lastNarrow = nowNarrow;
        renderMatrixView();
        renderLedgerView();
      }
    });
  }

  function updateFilterChipStates() {
    els.semanticFilterChips.querySelectorAll("[data-sem-filter]").forEach(btn => {
      btn.classList.toggle("is-active", btn.dataset.semFilter === state.semanticFilter);
    });
  }

  function updateSearchHighlight() {
    els.searchResultsList.querySelectorAll(".search-hit").forEach((el, idx) => {
      el.classList.toggle("is-highlighted", idx === state.searchHighlightIdx);
      if (idx === state.searchHighlightIdx) el.scrollIntoView({ block: "nearest" });
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
