/* Ward Focus-Cycle QI Tracker — Client Application */

(() => {
  "use strict";

  const STORAGE_KEYS = {
    PIN: "wfqi_ward_pin",
    QUEUE: "wfqi_offline_queue",
    META: "wfqi_last_meta"
  };

  const CHECK_STATES = [
    { label: "Yes", value: "Yes" },
    { label: "No", value: "No" },
    { label: "Equip N/A", value: "Equip_NA" },
    { label: "Contraindicated", value: "Contraindicated" }
  ];
  const BARRIER_TRIGGER_STATES = new Set(["No", "Equip_NA"]);

  const state = {
    config: null,
    moduleId: null,
    mode: "modeA", // "modeA" | "modeB"
    modeBIndex: 0,
    ward: null,
    shift: null,
    role: null,
    checks: { C1: null, C2: null, C3: null, C4: null },
    barrier: null,
    freeNote: "",
    isSubmitting: false,
    isSyncing: false
  };

  const el = {
    offlineBanner: document.getElementById("offline-banner"),
    offlineBannerText: document.getElementById("offline-banner-text"),
    activeModuleBadge: document.getElementById("active-module-badge"),
    activePhasePill: document.getElementById("active-phase-pill"),
    moduleSelector: document.getElementById("module-selector"),
    activeModuleTitle: document.getElementById("active-module-title"),
    tabModeA: document.getElementById("tab-mode-a"),
    tabModeB: document.getElementById("tab-mode-b"),
    submodeBar: document.getElementById("submode-bar"),
    wardSelector: document.getElementById("ward-selector"),
    shiftSelector: document.getElementById("shift-selector"),
    roleSelector: document.getElementById("role-selector"),
    checksHeading: document.getElementById("checks-heading"),
    checksProgress: document.getElementById("checks-progress"),
    checksContainer: document.getElementById("checks-container"),
    barrierSection: document.getElementById("barrier-section"),
    barrierOptions: document.getElementById("barrier-options"),
    freeNote: document.getElementById("free-note"),
    noteCounter: document.getElementById("note-counter"),
    formHint: document.getElementById("form-hint"),
    btnSubmit: document.getElementById("btn-submit"),
    auditForm: document.getElementById("audit-form"),
    toast: document.getElementById("toast"),

    // PIN modal
    btnChangePin: document.getElementById("btn-change-pin"),
    pinModal: document.getElementById("pin-modal"),
    pinModalTitle: document.getElementById("pin-modal-title"),
    btnPinClose: document.getElementById("btn-pin-close"),
    btnPinCancel: document.getElementById("btn-pin-cancel"),
    pinForm: document.getElementById("pin-form"),
    pinInput: document.getElementById("pin-input"),
    pinError: document.getElementById("pin-error"),

    // Standard Card modal
    btnStandardCard: document.getElementById("btn-standard-card"),
    standardModal: document.getElementById("standard-modal"),
    stdModuleId: document.getElementById("std-module-id"),
    stdModalTitle: document.getElementById("std-modal-title"),
    stdModalBody: document.getElementById("std-modal-body"),
    btnStdClose: document.getElementById("btn-std-close")
  };

  let toastTimer = null;

  /* ---------------- Utilities ---------------- */

  function generateUUID() {
    if (window.crypto && typeof window.crypto.randomUUID === "function") {
      return window.crypto.randomUUID();
    }
    return "xxxxxxxx-xxxx-4xxx-yxxx-xxxxxxxxxxxx".replace(/[xy]/g, (c) => {
      const r = (Math.random() * 16) | 0;
      const v = c === "x" ? r : (r & 0x3) | 0x8;
      return v.toString(16);
    });
  }

  function suggestShiftFromClock(shifts) {
    const hour = new Date().getHours();
    let preferred = "Night";
    if (hour >= 7 && hour < 14) {
      preferred = "Morning";
    } else if (hour >= 14 && hour < 21) {
      preferred = "Evening";
    }
    return shifts.includes(preferred) ? preferred : shifts[0] || null;
  }

  function getStoredPin() {
    try {
      const pin = localStorage.getItem(STORAGE_KEYS.PIN);
      return pin && /^\d{4}$/.test(pin) ? pin : null;
    } catch {
      return null;
    }
  }

  function setStoredPin(pin) {
    try {
      localStorage.setItem(STORAGE_KEYS.PIN, pin);
    } catch {
      // Ignore storage quota errors
    }
  }

  function loadSavedMeta() {
    try {
      const raw = localStorage.getItem(STORAGE_KEYS.META);
      return raw ? JSON.parse(raw) : {};
    } catch {
      return {};
    }
  }

  function saveMeta() {
    try {
      localStorage.setItem(
        STORAGE_KEYS.META,
        JSON.stringify({
          ward: state.ward,
          role: state.role
        })
      );
    } catch {
      // Ignore storage errors
    }
  }

  function getOfflineQueue() {
    try {
      const raw = localStorage.getItem(STORAGE_KEYS.QUEUE);
      const parsed = raw ? JSON.parse(raw) : [];
      return Array.isArray(parsed) ? parsed : [];
    } catch {
      return [];
    }
  }

  function setOfflineQueue(items) {
    try {
      localStorage.setItem(STORAGE_KEYS.QUEUE, JSON.stringify(items));
    } catch {
      // Ignore storage errors
    }
    renderOfflineBanner();
  }

  function enqueueOffline(payload) {
    const queue = getOfflineQueue();
    if (!queue.some((item) => item.Submission_ID === payload.Submission_ID)) {
      queue.push(payload);
      setOfflineQueue(queue);
    }
  }

  function showToast(message, durationMs = 2600) {
    el.toast.textContent = message;
    el.toast.classList.remove("hidden");
    if (toastTimer) {
      clearTimeout(toastTimer);
    }
    toastTimer = setTimeout(() => {
      el.toast.classList.add("hidden");
    }, durationMs);
  }

  function getActiveModule() {
    if (!state.config || !Array.isArray(state.config.modules)) return null;
    return (
      state.config.modules.find((m) => m.id === state.moduleId) ||
      state.config.modules[0] ||
      null
    );
  }

  function getActiveSubCard() {
    const mod = getActiveModule();
    if (!mod) return null;
    if (state.mode === "modeA") {
      return mod.modes.modeA;
    }
    const modeBList = mod.modes.modeB || [];
    return modeBList[state.modeBIndex] || modeBList[0] || null;
  }

  function isBarrierRequired() {
    return Object.values(state.checks).some((val) =>
      BARRIER_TRIGGER_STATES.has(val)
    );
  }

  /* ---------------- Rendering ---------------- */

  function renderOfflineBanner() {
    const queue = getOfflineQueue();
    if (queue.length === 0) {
      el.offlineBanner.classList.add("hidden");
      return;
    }
    const noun = queue.length === 1 ? "entry" : "entries";
    el.offlineBannerText.textContent = state.isSyncing
      ? `Syncing ${queue.length} offline ${noun}...`
      : `${queue.length} ${noun} saved offline — Tap to Sync`;
    el.offlineBanner.classList.remove("hidden");
  }

  function renderModuleSelector() {
    el.moduleSelector.replaceChildren();
    state.config.modules.forEach((mod) => {
      const opt = document.createElement("option");
      opt.value = mod.id;
      opt.textContent = `${mod.id} · ${mod.shortName}`;
      if (mod.id === state.moduleId) {
        opt.selected = true;
      }
      el.moduleSelector.appendChild(opt);
    });
  }

  function renderContextHeader() {
    const mod = getActiveModule();
    if (!mod) return;

    el.activeModuleBadge.textContent = mod.id;
    el.activePhasePill.textContent = state.config.activePhase || "Baseline";
    el.activeModuleTitle.textContent = mod.title;

    const isModeA = state.mode === "modeA";
    el.tabModeA.classList.toggle("active", isModeA);
    el.tabModeA.setAttribute("aria-selected", String(isModeA));
    el.tabModeB.classList.toggle("active", !isModeA);
    el.tabModeB.setAttribute("aria-selected", String(!isModeA));

    // Sub-card pills when Mode B is active
    const modeBList = mod.modes.modeB || [];
    if (!isModeA && modeBList.length > 1) {
      el.submodeBar.replaceChildren();
      modeBList.forEach((sub, idx) => {
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = "submode-pill" + (idx === state.modeBIndex ? " active" : "");
        btn.textContent = sub.label;
        btn.setAttribute("aria-pressed", String(idx === state.modeBIndex));
        btn.addEventListener("click", () => {
          if (state.modeBIndex !== idx) {
            state.modeBIndex = idx;
            resetChecksOnly();
            renderContextHeader();
            renderChecks();
            updateValidationState();
          }
        });
        el.submodeBar.appendChild(btn);
      });
      el.submodeBar.classList.remove("hidden");
    } else {
      el.submodeBar.classList.add("hidden");
      el.submodeBar.replaceChildren();
    }
  }

  function renderSegmentedGroup(container, options, currentValue, onSelect) {
    container.replaceChildren();
    options.forEach((opt) => {
      const btn = document.createElement("button");
      btn.type = "button";
      const isSelected = currentValue === opt;
      btn.className = "seg-btn" + (isSelected ? " active" : "");
      btn.textContent = opt;
      btn.setAttribute("role", "radio");
      btn.setAttribute("aria-checked", String(isSelected));
      btn.addEventListener("click", () => {
        onSelect(opt);
      });
      container.appendChild(btn);
    });
  }

  function renderMetadataSelectors() {
    renderSegmentedGroup(
      el.wardSelector,
      state.config.wards || [],
      state.ward,
      (val) => {
        state.ward = val;
        saveMeta();
        renderMetadataSelectors();
        updateValidationState();
      }
    );

    renderSegmentedGroup(
      el.shiftSelector,
      state.config.shifts || [],
      state.shift,
      (val) => {
        state.shift = val;
        saveMeta();
        renderMetadataSelectors();
        updateValidationState();
      }
    );

    renderSegmentedGroup(
      el.roleSelector,
      state.config.roles || [],
      state.role,
      (val) => {
        state.role = val;
        saveMeta();
        renderMetadataSelectors();
        updateValidationState();
      }
    );
  }

  function renderChecks() {
    const subCard = getActiveSubCard();
    if (!subCard) return;

    const modePrefix = state.mode === "modeA" ? "Mode A" : "Mode B";
    el.checksHeading.textContent = `${modePrefix} · ${subCard.label}`;
    el.checksContainer.replaceChildren();

    subCard.checks.forEach((check) => {
      const card = document.createElement("article");
      card.className = "card check-card";

      const header = document.createElement("div");
      header.className = "check-header";

      const code = document.createElement("span");
      code.className = "check-code";
      code.textContent = check.id;

      const text = document.createElement("p");
      text.className = "check-text";
      text.textContent = check.text;

      header.appendChild(code);
      header.appendChild(text);

      const optionsRow = document.createElement("div");
      optionsRow.className = "check-options";
      optionsRow.setAttribute("role", "radiogroup");
      optionsRow.setAttribute("aria-label", `${check.id}: ${check.text}`);

      CHECK_STATES.forEach((opt) => {
        const btn = document.createElement("button");
        btn.type = "button";
        const isSelected = state.checks[check.id] === opt.value;
        btn.className = "state-btn" + (isSelected ? " selected" : "");
        btn.dataset.state = opt.label;
        btn.textContent = opt.label;
        btn.setAttribute("role", "radio");
        btn.setAttribute("aria-checked", String(isSelected));
        btn.addEventListener("click", () => {
          state.checks[check.id] = opt.value;
          renderChecks();
          renderBarrierSection();
          updateValidationState();
        });
        optionsRow.appendChild(btn);
      });

      card.appendChild(header);
      card.appendChild(optionsRow);
      el.checksContainer.appendChild(card);
    });

    const answered = Object.values(state.checks).filter((v) => v !== null).length;
    el.checksProgress.textContent = `${answered} / 4`;
  }

  function renderBarrierSection() {
    const required = isBarrierRequired();
    if (!required) {
      state.barrier = null;
      el.barrierSection.classList.add("hidden");
      return;
    }

    el.barrierSection.classList.remove("hidden");
    el.barrierOptions.replaceChildren();

    (state.config.barriers || []).forEach((item) => {
      const btn = document.createElement("button");
      btn.type = "button";
      const isSelected = state.barrier === item.code;
      btn.className = "barrier-btn" + (isSelected ? " selected" : "");
      btn.setAttribute("role", "radio");
      btn.setAttribute("aria-checked", String(isSelected));

      const codeSpan = document.createElement("span");
      codeSpan.className = "barrier-code";
      codeSpan.textContent = item.code.split("_")[0];

      const labelSpan = document.createElement("span");
      labelSpan.textContent = item.label;

      btn.appendChild(codeSpan);
      btn.appendChild(labelSpan);

      btn.addEventListener("click", () => {
        state.barrier = item.code;
        renderBarrierSection();
        updateValidationState();
      });

      el.barrierOptions.appendChild(btn);
    });
  }

  function updateValidationState() {
    const unanswered = Object.values(state.checks).filter((v) => v === null).length;
    const barrierNeeded = isBarrierRequired();
    const missingMeta = !state.ward || !state.shift || !state.role;

    let hint = "";
    let canSubmit = true;

    if (missingMeta) {
      hint = "Select Ward, Shift, and Role.";
      canSubmit = false;
    } else if (unanswered > 0) {
      const itemWord = unanswered === 1 ? "check" : "checks";
      hint = `${unanswered} ${itemWord} remaining.`;
      canSubmit = false;
    } else if (barrierNeeded && !state.barrier) {
      hint = "Select a Primary Barrier to submit.";
      canSubmit = false;
    } else {
      hint = "Ready to log.";
    }

    el.formHint.textContent = hint;
    el.btnSubmit.disabled = !canSubmit || state.isSubmitting;
    el.btnSubmit.textContent = state.isSubmitting ? "Submitting..." : "Log Audit Entry";
  }

  function resetChecksOnly() {
    state.checks = { C1: null, C2: null, C3: null, C4: null };
    state.barrier = null;
    state.freeNote = "";
    el.freeNote.value = "";
    el.noteCounter.textContent = "0 / 140";
    renderBarrierSection();
  }

  /* ---------------- Modals ---------------- */

  function openPinModal(allowCancel) {
    const hasPin = Boolean(getStoredPin());
    const canDismiss = allowCancel && hasPin;

    el.pinModalTitle.textContent = hasPin ? "Update Ward PIN" : "Enter Ward PIN";
    el.btnPinClose.classList.toggle("hidden", !canDismiss);
    el.btnPinCancel.classList.toggle("hidden", !canDismiss);
    el.pinError.classList.add("hidden");
    el.pinError.textContent = "";
    el.pinInput.value = "";
    el.pinModal.classList.remove("hidden");
    setTimeout(() => el.pinInput.focus(), 50);
  }

  function closePinModal() {
    if (!getStoredPin()) return;
    el.pinModal.classList.add("hidden");
  }

  function openStandardCard() {
    const mod = getActiveModule();
    if (!mod || !mod.standardCard) return;

    el.stdModuleId.textContent = mod.id;
    el.stdModalTitle.textContent = mod.title;

    const sc = mod.standardCard;
    el.stdModalBody.replaceChildren();

    const goal = document.createElement("p");
    goal.className = "std-goal";
    goal.textContent = sc.goal;
    el.stdModalBody.appendChild(goal);

    const rulesHeading = document.createElement("h3");
    rulesHeading.className = "std-section-title";
    rulesHeading.textContent = "Clinical Standard Rules";
    el.stdModalBody.appendChild(rulesHeading);

    const ul = document.createElement("ul");
    ul.className = "std-list";
    (sc.rules || []).forEach((rule) => {
      const li = document.createElement("li");
      li.textContent = rule;
      ul.appendChild(li);
    });
    el.stdModalBody.appendChild(ul);

    const legendHeading = document.createElement("h3");
    legendHeading.className = "std-section-title";
    legendHeading.textContent = "Check State Definitions";
    el.stdModalBody.appendChild(legendHeading);

    const legend = document.createElement("div");
    legend.className = "std-legend";
    const defs = [
      ["yes", "Yes — Observed compliant"],
      ["no", "No — Not met"],
      ["na", "Equip N/A — Supply missing"],
      ["ci", "Contraindicated — Clinical exception"]
    ];
    defs.forEach(([cls, label]) => {
      const row = document.createElement("div");
      row.className = "std-legend-item";
      const dot = document.createElement("span");
      dot.className = `legend-dot ${cls}`;
      const text = document.createElement("span");
      text.textContent = label;
      row.appendChild(dot);
      row.appendChild(text);
      legend.appendChild(row);
    });
    el.stdModalBody.appendChild(legend);

    if (sc.scoringNotes) {
      const notes = document.createElement("p");
      notes.className = "std-notes";
      notes.textContent = sc.scoringNotes;
      el.stdModalBody.appendChild(notes);
    }

    el.standardModal.classList.remove("hidden");
  }

  function closeStandardCard() {
    el.standardModal.classList.add("hidden");
  }

  /* ---------------- Network & Offline Sync ---------------- */

  async function postPayload(payload) {
    const endpoint = (state.config && state.config.endpointUrl || "").trim();
    if (!endpoint) {
      return { ok: false, reason: "no_endpoint" };
    }

    const pin = getStoredPin();
    const body = JSON.stringify({
      ...payload,
      ward_pin: pin || payload.ward_pin || ""
    });

    try {
      const res = await fetch(endpoint, {
        method: "POST",
        headers: {
          "Content-Type": "text/plain;charset=utf-8"
        },
        body,
        redirect: "follow"
      });

      if (!res.ok) {
        return { ok: false, reason: "network" };
      }

      const data = await res.json();
      if (data && data.status === "ok") {
        return { ok: true };
      }
      const msg = (data && data.message) || "Submission rejected";
      if (/pin/i.test(msg)) {
        return { ok: false, reason: "invalid_pin", message: msg };
      }
      return { ok: false, reason: "server_error", message: msg };
    } catch {
      return { ok: false, reason: "network" };
    }
  }

  async function syncOfflineQueue(showFeedback = false) {
    if (state.isSyncing) return;
    const queue = getOfflineQueue();
    if (queue.length === 0) return;

    const endpoint = (state.config && state.config.endpointUrl || "").trim();
    if (!endpoint) {
      if (showFeedback) {
        showToast("Set endpointUrl in modules.json to sync.");
      }
      return;
    }

    if (!navigator.onLine) {
      if (showFeedback) {
        showToast("Device is offline. Will sync when connected.");
      }
      return;
    }

    state.isSyncing = true;
    renderOfflineBanner();

    const remaining = [];
    let syncedCount = 0;
    let skippedCount = 0;
    let pinFailed = false;

    for (let i = 0; i < queue.length; i += 1) {
      const item = queue[i];
      const result = await postPayload(item);
      if (result.ok) {
        syncedCount += 1;
      } else if (result.reason === "invalid_pin") {
        pinFailed = true;
        remaining.push(...queue.slice(i));
        break;
      } else if (result.reason === "network" || result.reason === "no_endpoint") {
        remaining.push(...queue.slice(i));
        break;
      } else if (result.reason === "server_error") {
        // Drop malformed item to prevent head-of-line blocking of valid entries
        skippedCount += 1;
      } else {
        remaining.push(...queue.slice(i));
        break;
      }
    }

    state.isSyncing = false;
    setOfflineQueue(remaining);

    if (pinFailed) {
      showToast("Invalid Ward PIN. Update PIN and tap sync.", 3400);
      openPinModal(true);
    } else if (syncedCount > 0 && skippedCount > 0) {
      const skippedNoun = skippedCount === 1 ? "entry" : "entries";
      showToast(`${syncedCount} synced, ${skippedCount} invalid ${skippedNoun} skipped.`, 3400);
    } else if (syncedCount > 0) {
      const noun = syncedCount === 1 ? "entry" : "entries";
      showToast(`${syncedCount} offline ${noun} synced.`);
    } else if (skippedCount > 0) {
      const skippedNoun = skippedCount === 1 ? "entry" : "entries";
      showToast(`${skippedCount} invalid offline ${skippedNoun} skipped.`, 3400);
    } else if (showFeedback) {
      showToast("Sync unavailable. Entries remain saved offline.");
    }
  }

  async function handleSubmit(event) {
    event.preventDefault();
    if (state.isSubmitting) return;

    const pin = getStoredPin();
    if (!pin) {
      openPinModal(false);
      return;
    }

    const mod = getActiveModule();
    const subCard = getActiveSubCard();
    if (!mod || !subCard) return;

    const payload = {
      ward_pin: pin,
      Submission_ID: generateUUID(),
      Module_ID: mod.id,
      Sub_Mode: subCard.subMode,
      Phase: state.config.activePhase || "Baseline",
      Ward: state.ward,
      Shift: state.shift,
      Role: state.role,
      C1: state.checks.C1,
      C2: state.checks.C2,
      C3: state.checks.C3,
      C4: state.checks.C4,
      Barrier: isBarrierRequired() ? state.barrier : "",
      Free_Note: state.freeNote.trim().slice(0, 140)
    };

    state.isSubmitting = true;
    updateValidationState();

    const result = await postPayload(payload);

    state.isSubmitting = false;

    if (result.ok) {
      showToast("Entry logged.");
      resetForNextBed();
      // Opportunistically flush any older offline entries
      if (getOfflineQueue().length > 0) {
        syncOfflineQueue(false);
      }
    } else if (result.reason === "invalid_pin") {
      updateValidationState();
      showToast("Invalid Ward PIN. Update PIN and resubmit.", 3400);
      openPinModal(true);
    } else if (result.reason === "server_error") {
      updateValidationState();
      showToast(result.message || "Submission error. Check entry.", 3400);
    } else {
      // Offline, network failure, or endpointUrl not yet set
      enqueueOffline(payload);
      const msg =
        result.reason === "no_endpoint"
          ? "Saved locally. Configure endpointUrl in modules.json."
          : "Saved offline for sync.";
      showToast(msg, 3000);
      resetForNextBed();
    }
  }

  function resetForNextBed() {
    resetChecksOnly();
    renderChecks();
    updateValidationState();
    el.checksHeading.scrollIntoView({ behavior: "smooth", block: "start" });
  }

  /* ---------------- Event Wiring ---------------- */

  function bindEvents() {
    el.moduleSelector.addEventListener("change", (e) => {
      state.moduleId = e.target.value;
      state.mode = "modeA";
      state.modeBIndex = 0;
      resetChecksOnly();
      renderContextHeader();
      renderChecks();
      updateValidationState();
    });

    el.tabModeA.addEventListener("click", () => {
      if (state.mode !== "modeA") {
        state.mode = "modeA";
        resetChecksOnly();
        renderContextHeader();
        renderChecks();
        updateValidationState();
      }
    });

    el.tabModeB.addEventListener("click", () => {
      if (state.mode !== "modeB") {
        state.mode = "modeB";
        state.modeBIndex = 0;
        resetChecksOnly();
        renderContextHeader();
        renderChecks();
        updateValidationState();
      }
    });

    el.freeNote.addEventListener("input", (e) => {
      state.freeNote = e.target.value.slice(0, 140);
      el.noteCounter.textContent = `${state.freeNote.length} / 140`;
    });

    el.auditForm.addEventListener("submit", handleSubmit);

    el.offlineBanner.addEventListener("click", () => {
      syncOfflineQueue(true);
    });

    window.addEventListener("online", () => {
      syncOfflineQueue(false);
    });

    // PIN Modal events
    el.btnChangePin.addEventListener("click", () => openPinModal(true));
    el.btnPinClose.addEventListener("click", closePinModal);
    el.btnPinCancel.addEventListener("click", closePinModal);

    el.pinInput.addEventListener("input", (e) => {
      e.target.value = e.target.value.replace(/\D/g, "").slice(0, 4);
      el.pinError.classList.add("hidden");
    });

    el.pinForm.addEventListener("submit", (e) => {
      e.preventDefault();
      const val = el.pinInput.value.trim();
      if (!/^\d{4}$/.test(val)) {
        el.pinError.textContent = "Enter exactly 4 numeric digits.";
        el.pinError.classList.remove("hidden");
        return;
      }
      setStoredPin(val);
      el.pinModal.classList.add("hidden");
      showToast("Ward PIN saved.");
      if (getOfflineQueue().length > 0 && navigator.onLine) {
        syncOfflineQueue(false);
      }
    });

    // Standard Card Modal events
    el.btnStandardCard.addEventListener("click", openStandardCard);
    el.btnStdClose.addEventListener("click", closeStandardCard);
    el.standardModal.addEventListener("click", (e) => {
      if (e.target === el.standardModal) {
        closeStandardCard();
      }
    });

    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") {
        if (!el.standardModal.classList.contains("hidden")) {
          closeStandardCard();
        } else if (!el.pinModal.classList.contains("hidden") && getStoredPin()) {
          closePinModal();
        }
      }
    });
  }

  /* ---------------- Initialization ---------------- */

  async function init() {
    bindEvents();

    try {
      const response = await fetch("./modules.json", { cache: "no-cache" });
      if (!response.ok) {
        throw new Error(`HTTP ${response.status}`);
      }
      state.config = await response.json();
    } catch {
      el.activeModuleTitle.textContent =
        "Unable to load modules.json. Serve this app over HTTP or HTTPS.";
      el.formHint.textContent = "Configuration unavailable.";
      return;
    }

    state.moduleId = state.config.activeModuleId || state.config.modules[0].id;
    state.mode = "modeA";
    state.modeBIndex = 0;

    const savedMeta = loadSavedMeta();
    const wards = state.config.wards || [];
    const shifts = state.config.shifts || [];
    const roles = state.config.roles || [];

    state.ward = wards.includes(savedMeta.ward) ? savedMeta.ward : wards[0] || null;
    state.shift = suggestShiftFromClock(shifts);
    state.role = roles.includes(savedMeta.role) ? savedMeta.role : roles[0] || null;

    renderModuleSelector();
    renderContextHeader();
    renderMetadataSelectors();
    renderChecks();
    renderBarrierSection();
    renderOfflineBanner();
    updateValidationState();

    if (!getStoredPin()) {
      openPinModal(false);
    } else if (getOfflineQueue().length > 0 && navigator.onLine) {
      syncOfflineQueue(false);
    }
  }

  init();
})();
