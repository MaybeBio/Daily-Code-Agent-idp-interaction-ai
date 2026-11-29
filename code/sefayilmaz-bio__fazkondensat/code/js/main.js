// js/main.js — FazKondensat application controller & reactive UI wiring

import { createI18n } from "./i18n.js";
import { PRESETS, getPresetById } from "./presets.js";
import {
  MUTATE_PALETTE,
  getResidueCategory,
  cleanFastaInput,
  analyzeSequence,
  applyPhosphomimetic,
  applyArgToLys,
  applyStickerAblation,
  countMutations,
} from "./biophysics.js";
import { DropletSimulation } from "./canvas_droplets.js";
import { AnalyticalDiagram } from "./canvas_diagram.js";

const i18n = createI18n("tr");

// Application state
const app = {
  presetId: PRESETS[0].id,
  isCustom: false,
  customName: "",
  baselineSeq: PRESETS[0].sequence,
  currentSeq: PRESETS[0].sequence,
  selectedPos: 0, // 0-based index
  env: {
    concUm: 25,
    saltMm: 150,
    tempC: 25,
  },
  currentAnalysis: null,
  baselineAnalysis: null,
  toastTimer: null,
};

// DOM references
const $ = (id) => document.getElementById(id);

let dropletSim = null;
let analyticalDiag = null;

function showToast(msg) {
  const el = $("toast-el");
  if (!el) return;
  el.textContent = msg;
  el.hidden = false;
  clearTimeout(app.toastTimer);
  app.toastTimer = setTimeout(() => {
    el.hidden = true;
  }, 3200);
}

function getActiveMeta() {
  const lang = i18n.getLang();
  if (app.isCustom) {
    return {
      title: app.customName || i18n.t("customSequenceTitle"),
      origin: i18n.t("customOriginBadge"),
      desc: i18n.t("modalDesc"),
    };
  }
  const preset = getPresetById(app.presetId);
  return {
    title: preset.title[lang] || preset.title.tr,
    origin: preset.uniprot,
    desc: preset.description[lang] || preset.description.tr,
  };
}

function populatePresetSelect() {
  const sel = $("preset-select");
  const lang = i18n.getLang();
  sel.innerHTML = "";
  for (const p of PRESETS) {
    const opt = document.createElement("option");
    opt.value = p.id;
    opt.textContent = p.title[lang] || p.title.tr;
    if (!app.isCustom && p.id === app.presetId) opt.selected = true;
    sel.appendChild(opt);
  }
  if (app.isCustom) {
    const opt = document.createElement("option");
    opt.value = "__custom__";
    opt.textContent = `★ ${app.customName || i18n.t("customSequenceTitle")}`;
    opt.selected = true;
    sel.appendChild(opt);
  }
}

function applyStaticTranslations() {
  document.documentElement.lang = i18n.getLang();
  $("app-title").textContent = i18n.t("appTitle");
  $("app-subtitle").textContent = i18n.t("appSubtitle");
  $("preset-label").textContent = i18n.t("presetLabel");
  $("btn-custom-seq").querySelector("span").textContent = i18n.t("customSeqBtn");
  $("btn-export").querySelector("span").textContent = i18n.t("exportBtn");
  $("export-fasta").textContent = i18n.t("exportFasta");
  $("export-csv").textContent = i18n.t("exportCsv");
  $("export-json").textContent = i18n.t("exportJson");
  $("btn-lang").textContent = i18n.t("langToggle");
  $("btn-lang").setAttribute("aria-label", i18n.t("langAria"));

  // KPIs headings
  $("kpi-csat-title").textContent = i18n.t("kpiCsatTitle");
  $("kpi-charge-title").textContent = i18n.t("kpiChargeTitle");
  $("kpi-sticker-title").textContent = i18n.t("kpiStickerTitle");
  $("kpi-region-title").textContent = i18n.t("kpiRegionTitle");

  // Microscopy stage
  $("stage-title").textContent = i18n.t("stageTitle");
  $("stage-subtitle").textContent = i18n.t("stageSubtitle");
  $("btn-play-pause").textContent = dropletSim && !dropletSim.running ? i18n.t("btnPlay") : i18n.t("btnPause");
  $("btn-renucleate").textContent = i18n.t("btnRenucleate");
  $("stage-hint").textContent = i18n.t("stageHint");
  $("hud-droplets-label").textContent = i18n.t("hudDroplets");
  $("hud-enrichment-label").textContent = i18n.t("hudEnrichment");
  $("hud-radius-label").textContent = i18n.t("hudRadius");
  $("hud-frap-label").textContent = i18n.t("hudFrap");

  // Environment & Engineering
  $("env-title").textContent = i18n.t("envTitle");
  $("label-conc").textContent = i18n.t("sliderConc");
  $("label-salt").textContent = i18n.t("sliderSalt");
  $("label-temp").textContent = i18n.t("sliderTemp");
  $("eng-title").textContent = i18n.t("engTitle");

  const setEngBtn = (id, textKey, tipKey) => {
    const btn = $(id);
    btn.querySelector(".eng-text").textContent = i18n.t(textKey);
    btn.title = i18n.t(tipKey);
  };
  setEngBtn("btn-phospho", "btnPhospho", "btnPhosphoTip");
  setEngBtn("btn-rtok", "btnRtoK", "btnRtoKTip");
  setEngBtn("btn-ablate", "btnAblate", "btnAblateTip");
  setEngBtn("btn-reset", "btnReset", "btnResetTip");

  $("forces-title").textContent = i18n.t("forcesTitle");

  // Analytical 2-Panel
  $("diag-title").textContent = i18n.t("diagTitle");
  $("diag-subtitle").textContent = i18n.t("diagSubtitle");

  // Sequence strip & mutator
  $("seq-title").textContent = i18n.t("seqTitle");
  $("seq-subtitle").textContent = i18n.t("seqSubtitle");
  $("mut-prompt").textContent = i18n.t("mutRolePrompt");
  $("btn-revert-pos").textContent = i18n.t("mutRevertPos");

  // Methodology & footer
  $("method-title").textContent = i18n.t("methodTitle");
  $("method1-title").textContent = i18n.t("method1Title");
  $("method1-body").textContent = i18n.t("method1Body");
  $("method2-title").textContent = i18n.t("method2Title");
  $("method2-body").textContent = i18n.t("method2Body");
  $("method3-title").textContent = i18n.t("method3Title");
  $("method3-body").textContent = i18n.t("method3Body");
  $("refs-heading").textContent = i18n.t("refsHeading");
  $("footer-note").textContent = i18n.t("footerNote");

  // Modal
  $("modal-title").textContent = i18n.t("modalTitle");
  $("modal-desc").textContent = i18n.t("modalDesc");
  $("modal-name-label").textContent = i18n.t("modalNameLabel");
  $("input-seq-name").placeholder = i18n.t("modalNamePlaceholder");
  $("modal-seq-label").textContent = i18n.t("modalSeqLabel");
  $("input-seq-text").placeholder = i18n.t("modalSeqPlaceholder");
  $("btn-modal-cancel").textContent = i18n.t("modalCancel");
  $("btn-modal-apply").textContent = i18n.t("modalApply");

  populatePresetSelect();
  renderLegend();
}

function renderLegend() {
  const items = [
    ["cat-aromatic", "legendAro", "#7C3AED"],
    ["cat-positive", "legendPos", "#0284C7"],
    ["cat-negative", "legendNeg", "#E11D48"],
    ["cat-polar", "legendPolar", "#D97706"],
    ["cat-phospho", "legendPhospho", "#0D9488"],
    ["cat-spacer", "legendSpacer", "#94A3B8"],
  ];
  const container = $("seq-legend");
  container.innerHTML = "";
  for (const [, key, col] of items) {
    const span = document.createElement("span");
    span.className = "legend-item";
    const dot = document.createElement("span");
    dot.className = "legend-dot";
    dot.style.background = col;
    span.appendChild(dot);
    span.appendChild(document.createTextNode(i18n.t(key)));
    container.appendChild(span);
  }
}

function formatDelta(val, unit = "", digits = 2, invertGood = false) {
  if (Math.abs(val) < 1e-3) return { text: "", cls: "" };
  const sign = val > 0 ? "+" : "−";
  const text = `Δ ${sign}${Math.abs(val).toFixed(digits)}${unit}`;
  let cls = "delta-neutral";
  if (invertGood) {
    cls = val > 0 ? "delta-down" : "delta-up";
  } else {
    cls = val > 0 ? "delta-up" : "delta-down";
  }
  return { text, cls };
}

function getResidueRoleLabel(aa) {
  if (aa === "Y" || aa === "F" || aa === "W") return i18n.t("roleAro");
  if (aa === "R") return i18n.t("roleArg");
  if (aa === "K") return i18n.t("roleLys");
  if (aa === "D" || aa === "E") return i18n.t("roleNeg");
  if (aa === "S" || aa === "T") return i18n.t("rolePhospho");
  if (aa === "Q" || aa === "N") return i18n.t("rolePrion");
  return i18n.t("roleFlex");
}

function renderForcesBreakdown(a) {
  const container = $("forces-bars");
  const maxRef = Math.max(
    2.5,
    a.forces.piPi,
    a.forces.catPi,
    a.forces.coac,
    a.forces.spacer,
    a.forces.repulsion
  );
  const rows = [
    { key: "forcePiPi", val: a.forces.piPi, color: "#7C3AED", sign: "+" },
    { key: "forceCatPi", val: a.forces.catPi, color: "#0EA5E9", sign: "+" },
    { key: "forceCoac", val: a.forces.coac, color: "#6366F1", sign: "+" },
    { key: "forceSpacer", val: a.forces.spacer, color: "#0D9488", sign: "+" },
    { key: "forceRep", val: a.forces.repulsion, color: "#DC2626", sign: "−" },
  ];
  container.innerHTML = "";
  for (const r of rows) {
    const pct = Math.min(100, (r.val / maxRef) * 100);
    const rowEl = document.createElement("div");
    rowEl.className = "force-row";
    rowEl.innerHTML = `
      <span class="force-name">${i18n.t(r.key)}</span>
      <div class="force-track"><div class="force-fill" style="width:${pct.toFixed(1)}%;background:${r.color}"></div></div>
      <span class="force-val mono">${r.val > 0.01 ? r.sign + r.val.toFixed(2) : "0.00"}</span>
    `;
    container.appendChild(rowEl);
  }
}

function renderMutatorPanel() {
  const pos = Math.max(0, Math.min(app.currentSeq.length - 1, app.selectedPos));
  app.selectedPos = pos;
  const curAA = app.currentSeq[pos];
  const origAA = app.baselineSeq[pos] || curAA;

  $("mut-selected-label").textContent = i18n.t("mutSelected", pos + 1, curAA, origAA);
  $("mut-role-badge").textContent = getResidueRoleLabel(curAA);

  const revertBtn = $("btn-revert-pos");
  revertBtn.hidden = curAA === origAA;

  const group = $("mut-buttons");
  group.innerHTML = "";
  for (const aa of MUTATE_PALETTE) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = `mut-aa-btn${aa === curAA ? " is-current" : ""}`;
    btn.textContent = aa;
    btn.title = `${origAA}${pos + 1}${aa} · ${getResidueRoleLabel(aa)}`;
    btn.addEventListener("click", () => {
      if (app.currentSeq[pos] === aa) return;
      const arr = app.currentSeq.split("");
      arr[pos] = aa;
      app.currentSeq = arr.join("");
      recalculateAndRender();
    });
    group.appendChild(btn);
  }
}

function renderResidueStrip() {
  const strip = $("residue-strip");
  strip.innerHTML = "";
  const seq = app.currentSeq;
  const base = app.baselineSeq;
  const frag = document.createDocumentFragment();

  for (let i = 0; i < seq.length; i++) {
    const aa = seq[i];
    const orig = base[i] || aa;
    const cat = getResidueCategory(aa);
    const tile = document.createElement("button");
    tile.type = "button";
    tile.className = `res-tile cat-${cat}${aa !== orig ? " is-mutated" : ""}${i === app.selectedPos ? " is-selected" : ""}`;
    tile.setAttribute("role", "option");
    tile.setAttribute("aria-selected", i === app.selectedPos ? "true" : "false");
    tile.title = aa !== orig ? `${orig}${i + 1}${aa}` : `${aa}${i + 1}`;
    tile.innerHTML = `<span class="res-aa">${aa}</span><span class="res-idx">${i + 1}</span>`;
    tile.addEventListener("click", () => {
      app.selectedPos = i;
      updateSelectedTileHighlight();
      renderMutatorPanel();
      if (analyticalDiag) analyticalDiag.setSelectedResidue(i);
    });
    frag.appendChild(tile);
  }
  strip.appendChild(frag);
}

function updateSelectedTileHighlight() {
  const strip = $("residue-strip");
  const tiles = strip.children;
  for (let i = 0; i < tiles.length; i++) {
    const sel = i === app.selectedPos;
    tiles[i].classList.toggle("is-selected", sel);
    tiles[i].setAttribute("aria-selected", sel ? "true" : "false");
  }
}

function renderKPIsAndBanner() {
  const a = app.currentAnalysis;
  const b = app.baselineAnalysis;
  const meta = getActiveMeta();
  const nMut = countMutations(app.currentSeq, app.baselineSeq);

  // Banner
  $("banner-name").textContent = meta.title;
  $("banner-origin").textContent = meta.origin;
  $("banner-length").textContent = `${a.length} ${i18n.t("lengthUnit")}`;
  const mutBadge = $("banner-mut-badge");
  mutBadge.textContent = nMut === 0 ? i18n.t("wildType") : i18n.t("mutatedCount", nMut);
  mutBadge.classList.toggle("is-mutated", nMut > 0);
  $("banner-desc").textContent = meta.desc;

  const pill = $("banner-state-pill");
  pill.className = `state-pill state-${a.materialState}`;
  pill.textContent = i18n.t(`state_${a.materialState}`);
  $("banner-state-desc").textContent = i18n.t(`stateDesc_${a.materialState}`);

  // KPI 1: c_sat
  const csatText = a.cSatUm >= 499 ? ">500 µM" : `${a.cSatUm.toFixed(1)} µM`;
  $("kpi-csat-val").textContent = csatText;
  const dCsat = formatDelta(a.cSatUm - b.cSatUm, " µM", 1, true);
  const elDCsat = $("kpi-csat-delta");
  elDCsat.textContent = nMut > 0 ? dCsat.text : "";
  elDCsat.className = `kpi-delta mono ${nMut > 0 ? dCsat.cls : ""}`;
  $("kpi-csat-sub").textContent = i18n.t("kpiCsatSub", a.supersaturation);
  const b1 = $("kpi-csat-badge");
  b1.textContent = i18n.t(`state_${a.materialState}`);
  b1.className = `kpi-badge ${
    a.materialState === "soluble"
      ? "badge-cyan"
      : a.materialState === "gel_amyloid"
      ? "badge-amber"
      : "badge-violet"
  }`;

  // KPI 2: Kappa & SCD
  $("kpi-charge-val").textContent = a.isUnipolar ? "κ = 0.00" : `κ = ${a.kappa.toFixed(3)}`;
  const dKappa = formatDelta(a.kappa - b.kappa, "", 3, false);
  const elDK = $("kpi-charge-delta");
  elDK.textContent = nMut > 0 && !a.isUnipolar ? dKappa.text : "";
  elDK.className = `kpi-delta mono ${nMut > 0 && !a.isUnipolar ? dKappa.cls : ""}`;
  $("kpi-charge-sub").textContent = a.isUnipolar
    ? `${i18n.t("kpiKappaUnipolar")} · ${i18n.t("kpiChargeSub", a.fcr, a.ncpr)}`
    : i18n.t("kpiChargeSub", a.fcr, a.ncpr);
  const b2 = $("kpi-charge-badge");
  b2.textContent = `SCD ${a.scd >= 0 ? "+" : ""}${a.scd.toFixed(2)}`;
  b2.className = `kpi-badge mono ${a.scd < -1.0 ? "badge-violet" : a.scd > 2.5 ? "badge-crimson" : "badge-neutral"}`;

  // KPI 3: Stickers (Y/F/W & R)
  $("kpi-sticker-val").textContent = `${a.stickers.nAro} Aro · ${a.stickers.nR} R`;
  const dAro = a.stickers.nAro - b.stickers.nAro;
  const dR = a.stickers.nR - b.stickers.nR;
  const elDS = $("kpi-sticker-delta");
  if (nMut > 0 && (dAro !== 0 || dR !== 0)) {
    const parts = [];
    if (dAro !== 0) parts.push(`${dAro > 0 ? "+" : ""}${dAro} Aro`);
    if (dR !== 0) parts.push(`${dR > 0 ? "+" : ""}${dR} R`);
    elDS.textContent = parts.join(", ");
    elDS.className = "kpi-delta mono delta-neutral";
  } else {
    elDS.textContent = "";
    elDS.className = "kpi-delta mono";
  }
  $("kpi-sticker-sub").textContent = i18n.t("kpiStickerSub", a.stickers.meanSpacing, a.stickers.omegaAro);
  $("kpi-sticker-badge").textContent = `Y:${a.stickers.nY} F:${a.stickers.nF} W:${a.stickers.nW}`;

  // KPI 4: Das-Pappu Region & Material Risk
  $("kpi-region-val").textContent = i18n.t(`region_${a.region}_short`);
  const dRisk = formatDelta(a.maturationRisk - b.maturationRisk, "", 0, false);
  const elDR = $("kpi-region-delta");
  elDR.textContent = nMut > 0 && Math.abs(a.maturationRisk - b.maturationRisk) >= 1 ? dRisk.text : "";
  elDR.className = `kpi-delta mono ${nMut > 0 ? dRisk.cls : ""}`;
  $("kpi-region-sub").textContent = i18n.t("kpiRegionSub", a.maturationRisk);
  const b4 = $("kpi-region-badge");
  b4.textContent = a.region;
  b4.className = `kpi-badge mono ${
    a.maturationRisk >= 64 ? "badge-crimson" : a.region === "R3" ? "badge-violet" : "badge-neutral"
  }`;

  // Solution slider readouts & Debye length
  $("val-conc").textContent = `${app.env.concUm} µM`;
  $("val-salt").textContent = `${app.env.saltMm} mM`;
  $("val-temp").textContent = `${app.env.tempC} °C`;
  $("debye-note").textContent = i18n.t("debyeNote", a.env.debyeNm);

  renderForcesBreakdown(a);
}

function recalculateAndRender(resetDroplets = false) {
  app.currentAnalysis = analyzeSequence(app.currentSeq, app.env);
  app.baselineAnalysis = analyzeSequence(app.baselineSeq, app.env);

  renderKPIsAndBanner();
  renderResidueStrip();
  renderMutatorPanel();

  if (analyticalDiag) {
    analyticalDiag.setData(app.currentAnalysis, app.baselineAnalysis, app.selectedPos);
  }
  if (dropletSim) {
    dropletSim.updateBiophysics(app.currentAnalysis);
    if (resetDroplets) dropletSim.resetParticles(true);
  }
}

function loadPreset(id) {
  const preset = getPresetById(id);
  app.presetId = preset.id;
  app.isCustom = false;
  app.customName = "";
  app.baselineSeq = preset.sequence;
  app.currentSeq = preset.sequence;
  app.selectedPos = 0;
  populatePresetSelect();
  recalculateAndRender(true);
}

/* Export Utilities */
function triggerDownload(filename, content, mimeType) {
  const blob = new Blob([content], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function exportFasta() {
  const meta = getActiveMeta();
  const a = app.currentAnalysis;
  const slug = (app.isCustom ? "custom_idp" : app.presetId).replace(/[^a-z0-9_-]/gi, "_");
  const header = `>${slug} | ${meta.title} | L=${a.length} | csat=${a.cSatUm.toFixed(2)}uM | kappa=${a.kappa.toFixed(3)} | SCD=${a.scd.toFixed(2)} | Region=${a.region}`;
  const wrapped = app.currentSeq.match(/.{1,60}/g).join("\n");
  triggerDownload(`${slug}_fazkondensat.fasta`, `${header}\n${wrapped}\n`, "text/plain;charset=utf-8");
  showToast(i18n.t("toastExported", "FASTA"));
}

function exportCsv() {
  const a = app.currentAnalysis;
  const slug = (app.isCustom ? "custom_idp" : app.presetId).replace(/[^a-z0-9_-]/gi, "_");
  const lines = ["pos,aa,wild_type_aa,mutated,charge,is_aromatic,is_arg,window_ncpr,window_aro_density"];
  for (let i = 0; i < a.profile.length; i++) {
    const p = a.profile[i];
    const wt = app.baselineSeq[i] || p.aa;
    lines.push(
      [
        p.pos,
        p.aa,
        wt,
        p.aa !== wt ? 1 : 0,
        p.charge,
        p.isAromatic ? 1 : 0,
        p.isArg ? 1 : 0,
        p.ncpr.toFixed(4),
        p.aroDensity.toFixed(4),
      ].join(",")
    );
  }
  triggerDownload(`${slug}_profile.csv`, lines.join("\n") + "\n", "text/csv;charset=utf-8");
  showToast(i18n.t("toastExported", "CSV"));
}

function exportJson() {
  const meta = getActiveMeta();
  const a = app.currentAnalysis;
  const slug = (app.isCustom ? "custom_idp" : app.presetId).replace(/[^a-z0-9_-]/gi, "_");
  const report = {
    tool: "FazKondensat",
    url: "https://sefayilmaz-bio.github.io/fazkondensat/",
    timestamp: new Date().toISOString(),
    protein: {
      id: app.isCustom ? "custom" : app.presetId,
      title: meta.title,
      origin: meta.origin,
      length: a.length,
      mutationsFromBaseline: countMutations(app.currentSeq, app.baselineSeq),
      sequence: app.currentSeq,
      baselineSequence: app.baselineSeq,
    },
    environment: a.env,
    dasPappuMetrics: {
      fPlus: Number(a.fPlus.toFixed(4)),
      fMinus: Number(a.fMinus.toFixed(4)),
      FCR: Number(a.fcr.toFixed(4)),
      NCPR: Number(a.ncpr.toFixed(4)),
      kappa: Number(a.kappa.toFixed(4)),
      isUnipolar: a.isUnipolar,
      SCD: Number(a.scd.toFixed(4)),
      phaseRegion: a.region,
    },
    stickerGrammar: {
      aromaticCount: a.stickers.nAro,
      Y: a.stickers.nY,
      F: a.stickers.nF,
      W: a.stickers.nW,
      R: a.stickers.nR,
      K: a.stickers.nK,
      Q: a.stickers.nQ,
      N: a.stickers.nN,
      meanAromaticSpacing: Number(a.stickers.meanSpacing.toFixed(2)),
      omegaAro: Number(a.stickers.omegaAro.toFixed(4)),
    },
    phasePrediction: {
      cSatUm: Number(a.cSatUm.toFixed(2)),
      supersaturationRatio: Number(a.supersaturation.toFixed(3)),
      materialState: a.materialState,
      maturationRiskScore: Number(a.maturationRisk.toFixed(1)),
      estimatedDenseEnrichment: Number(a.denseEnrichment.toFixed(1)),
      estimatedFrapRecoveryPct: a.frapRecoveryPct,
      drivingForces: a.forces,
    },
  };
  triggerDownload(`${slug}_report.json`, JSON.stringify(report, null, 2), "application/json;charset=utf-8");
  showToast(i18n.t("toastExported", "JSON"));
}

/* Custom Sequence Modal */
function openCustomModal() {
  const modal = $("custom-modal");
  $("input-seq-name").value = app.isCustom ? app.customName : "";
  $("input-seq-text").value = "";
  $("modal-seq-status").textContent = "";
  $("modal-seq-status").className = "modal-status mono";
  modal.hidden = false;
  $("input-seq-text").focus();
}

function closeCustomModal() {
  $("custom-modal").hidden = true;
}

function validateModalInput() {
  const raw = $("input-seq-text").value;
  const parsed = cleanFastaInput(raw);
  const statusEl = $("modal-seq-status");
  if (!parsed.sequence) {
    statusEl.textContent = "";
    statusEl.className = "modal-status mono";
    return { valid: false, parsed };
  }
  if (parsed.invalidChars.length > 0) {
    statusEl.textContent = i18n.t("errInvalidChars", parsed.invalidChars.join(", "));
    statusEl.className = "modal-status mono status-err";
    return { valid: false, parsed };
  }
  if (parsed.sequence.length < 20) {
    statusEl.textContent = `${i18n.t("errTooShort")} (${parsed.sequence.length} aa)`;
    statusEl.className = "modal-status mono status-err";
    return { valid: false, parsed };
  }
  if (parsed.sequence.length > 600) {
    statusEl.textContent = `${i18n.t("errTooLong")} (${parsed.sequence.length} aa)`;
    statusEl.className = "modal-status mono status-err";
    return { valid: false, parsed };
  }
  statusEl.textContent = `✓ ${i18n.t("modalValidCount", parsed.sequence.length)}`;
  statusEl.className = "modal-status mono status-ok";
  return { valid: true, parsed };
}

function wireEvents() {
  // Preset selector
  $("preset-select").addEventListener("change", (e) => {
    if (e.target.value !== "__custom__") {
      loadPreset(e.target.value);
    }
  });

  // Language toggle
  $("btn-lang").addEventListener("click", () => {
    i18n.toggleLang();
    applyStaticTranslations();
    renderKPIsAndBanner();
    renderMutatorPanel();
    if (analyticalDiag) analyticalDiag.render();
  });

  // Export dropdown
  const expBtn = $("btn-export");
  const expMenu = $("export-menu");
  expBtn.addEventListener("click", (e) => {
    e.stopPropagation();
    const open = expMenu.hidden;
    expMenu.hidden = !open;
    expBtn.setAttribute("aria-expanded", String(open));
  });
  document.addEventListener("click", () => {
    if (!expMenu.hidden) {
      expMenu.hidden = true;
      expBtn.setAttribute("aria-expanded", "false");
    }
  });
  $("export-fasta").addEventListener("click", exportFasta);
  $("export-csv").addEventListener("click", exportCsv);
  $("export-json").addEventListener("click", exportJson);

  // Sliders
  $("slider-conc").addEventListener("input", (e) => {
    app.env.concUm = Number(e.target.value);
    recalculateAndRender(false);
  });
  $("slider-salt").addEventListener("input", (e) => {
    app.env.saltMm = Number(e.target.value);
    recalculateAndRender(false);
  });
  $("slider-temp").addEventListener("input", (e) => {
    app.env.tempC = Number(e.target.value);
    recalculateAndRender(false);
  });

  // Stage buttons
  $("btn-play-pause").addEventListener("click", () => {
    if (!dropletSim) return;
    const running = dropletSim.toggleRunning();
    $("btn-play-pause").textContent = running ? i18n.t("btnPause") : i18n.t("btnPlay");
  });
  $("btn-renucleate").addEventListener("click", () => {
    if (!dropletSim) return;
    dropletSim.resetParticles(false);
  });

  // One-click biochemical engineering
  $("btn-phospho").addEventListener("click", () => {
    const res = applyPhosphomimetic(app.currentSeq);
    app.currentSeq = res.sequence;
    recalculateAndRender(false);
    showToast(i18n.t("toastPhospho", res.changed));
  });

  $("btn-rtok").addEventListener("click", () => {
    const res = applyArgToLys(app.currentSeq);
    app.currentSeq = res.sequence;
    recalculateAndRender(false);
    showToast(i18n.t("toastRtoK", res.changed));
  });

  $("btn-ablate").addEventListener("click", () => {
    const res = applyStickerAblation(app.currentSeq);
    app.currentSeq = res.sequence;
    recalculateAndRender(false);
    showToast(i18n.t("toastAblate", res.changed));
  });

  $("btn-reset").addEventListener("click", () => {
    app.currentSeq = app.baselineSeq;
    recalculateAndRender(false);
    showToast(i18n.t("toastReset"));
  });

  // Revert single position
  $("btn-revert-pos").addEventListener("click", () => {
    const pos = app.selectedPos;
    const orig = app.baselineSeq[pos];
    if (!orig || app.currentSeq[pos] === orig) return;
    const arr = app.currentSeq.split("");
    arr[pos] = orig;
    app.currentSeq = arr.join("");
    recalculateAndRender(false);
  });

  // Custom FASTA modal
  $("btn-custom-seq").addEventListener("click", openCustomModal);
  $("btn-modal-close").addEventListener("click", closeCustomModal);
  $("btn-modal-cancel").addEventListener("click", closeCustomModal);
  $("custom-modal").addEventListener("click", (e) => {
    if (e.target === $("custom-modal")) closeCustomModal();
  });
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape" && !$("custom-modal").hidden) closeCustomModal();
  });
  $("input-seq-text").addEventListener("input", validateModalInput);
  $("btn-modal-apply").addEventListener("click", () => {
    const { valid, parsed } = validateModalInput();
    if (!valid) {
      if (!parsed.sequence) {
        $("modal-seq-status").textContent = i18n.t("errTooShort");
        $("modal-seq-status").className = "modal-status mono status-err";
      }
      return;
    }
    const typedName = $("input-seq-name").value.trim();
    app.isCustom = true;
    app.customName = typedName || parsed.headerName || i18n.t("customSequenceTitle");
    app.baselineSeq = parsed.sequence;
    app.currentSeq = parsed.sequence;
    app.selectedPos = 0;
    closeCustomModal();
    populatePresetSelect();
    recalculateAndRender(true);
  });
}

function init() {
  applyStaticTranslations();

  dropletSim = new DropletSimulation($("droplet-canvas"), {
    onTelemetry: ({ dropletCount, avgRadiusUm, denseEnrichment, frapRecoveryPct }) => {
      $("hud-droplets-val").textContent = String(dropletCount);
      $("hud-enrichment-val").textContent = `${denseEnrichment.toFixed(1)}×`;
      $("hud-radius-val").textContent = dropletCount > 0 ? `${avgRadiusUm.toFixed(1)} µm` : "—";
      $("hud-frap-val").textContent = `${frapRecoveryPct}%`;
    },
    onHoverStatus: (zone) => {
      const pill = $("stage-hover-pill");
      if (!zone) {
        pill.hidden = true;
        return;
      }
      pill.hidden = false;
      const key =
        zone === "gel" ? "hudHoverGel" : zone === "droplet" ? "hudHoverDroplet" : "hudHoverSoluble";
      pill.textContent = i18n.t(key);
    },
  });

  analyticalDiag = new AnalyticalDiagram($("diagram-canvas"), i18n, {
    onSelectResidue: (idx) => {
      app.selectedPos = idx;
      updateSelectedTileHighlight();
      renderMutatorPanel();
      const tile = $("residue-strip").children[idx];
      if (tile) tile.scrollIntoView({ behavior: "smooth", block: "nearest" });
    },
  });

  wireEvents();
  recalculateAndRender(true);
}

document.addEventListener("DOMContentLoaded", init);
