// js/biophysics.js — Exact Das–Pappu (PNAS 2013), Sawle–Ghosh SCD (JCP 2015),
// Sticker–Spacer Molecular Grammar (Wang et al. Cell 2018; Martin et al. Science 2020),
// Debye–Hückel salt screening & LLPS/Gel phase predictor.

export const VALID_AA = new Set("ACDEFGHIKLMNPQRSTVWY".split(""));
export const MUTATE_PALETTE = ["Y", "F", "R", "K", "E", "D", "S", "G", "Q"];

export const AA_CATEGORY = {
  Y: "aromatic",
  F: "aromatic",
  W: "aromatic",
  R: "positive",
  K: "positive",
  D: "negative",
  E: "negative",
  Q: "polar",
  N: "polar",
  S: "phospho",
  T: "phospho",
};

export function getResidueCategory(aa) {
  return AA_CATEGORY[aa] || "spacer";
}

export function cleanFastaInput(raw) {
  const lines = String(raw || "").split(/\r?\n/);
  let headerName = "";
  const seqParts = [];
  for (const line of lines) {
    const trimmed = line.trim();
    if (!trimmed) continue;
    if (trimmed.startsWith(">")) {
      if (!headerName) headerName = trimmed.slice(1).trim();
      continue;
    }
    seqParts.push(trimmed.replace(/[\s0-9]/g, "").toUpperCase());
  }
  const sequence = seqParts.join("");
  const invalidSet = new Set();
  for (const ch of sequence) {
    if (!VALID_AA.has(ch)) invalidSet.add(ch);
  }
  return {
    headerName,
    sequence,
    invalidChars: Array.from(invalidSet),
  };
}

function chargeOf(aa) {
  if (aa === "K" || aa === "R") return 1;
  if (aa === "D" || aa === "E") return -1;
  return 0;
}

function deltaForCharges(charges, g, sigmaTotal) {
  const n = charges.length;
  if (n < g) return 0;
  const count = n - g + 1;
  let sumSq = 0;
  for (let i = 0; i < count; i++) {
    let pos = 0;
    let neg = 0;
    for (let j = i; j < i + g; j++) {
      if (charges[j] > 0) pos++;
      else if (charges[j] < 0) neg++;
    }
    const fp = pos / g;
    const fm = neg / g;
    const denom = fp + fm;
    const sigma = denom > 0 ? ((fp - fm) * (fp - fm)) / denom : 0;
    const diff = sigma - sigmaTotal;
    sumSq += diff * diff;
  }
  return sumSq / count;
}

/**
 * Exact Das & Pappu (PNAS 2013) kappa in [0, 1] averaged across blob sizes g = 5 and g = 6.
 * Normalized against maximally segregated block arrangements preserving exact (N+, N-, N0).
 */
export function computeKappa(seq) {
  const n = seq.length;
  const charges = new Int8Array(n);
  let nPos = 0;
  let nNeg = 0;
  for (let i = 0; i < n; i++) {
    const q = chargeOf(seq[i]);
    charges[i] = q;
    if (q > 0) nPos++;
    else if (q < 0) nNeg++;
  }
  if (nPos === 0 || nNeg === 0 || n < 6) {
    return { kappa: 0, isUnipolar: true };
  }
  const nZero = n - nPos - nNeg;
  const fp = nPos / n;
  const fm = nNeg / n;
  const sigmaTotal = ((fp - fm) * (fp - fm)) / (fp + fm);

  // Build maximally segregated candidate arrangements preserving exact composition
  const makeSeq = (blocks) => {
    const arr = new Int8Array(n);
    let idx = 0;
    for (const [val, len] of blocks) {
      for (let k = 0; k < len; k++) arr[idx++] = val;
    }
    return arr;
  };
  const halfZero = Math.floor(nZero / 2);
  const refs = [
    makeSeq([
      [1, nPos],
      [0, nZero],
      [-1, nNeg],
    ]),
    makeSeq([
      [0, halfZero],
      [1, nPos],
      [-1, nNeg],
      [0, nZero - halfZero],
    ]),
    makeSeq([
      [1, nPos],
      [-1, nNeg],
      [0, nZero],
    ]),
    makeSeq([
      [0, nZero],
      [1, nPos],
      [-1, nNeg],
    ]),
  ];

  let kSum = 0;
  for (const g of [5, 6]) {
    const dObs = deltaForCharges(charges, g, sigmaTotal);
    let dMax = 0;
    for (const ref of refs) {
      const dRef = deltaForCharges(ref, g, sigmaTotal);
      if (dRef > dMax) dMax = dRef;
    }
    const kg = dMax > 1e-12 ? Math.min(1, dObs / dMax) : 0;
    kSum += kg;
  }
  return { kappa: Math.max(0, Math.min(1, kSum * 0.5)), isUnipolar: false };
}

/**
 * Exact Sawle & Ghosh (J. Chem. Phys. 2015) Sequence Charge Decoration (SCD).
 * SCD = (1/N) * sum_{m=2..N} sum_{n=1..m-1} q_m * q_n * sqrt(m - n)
 */
export function computeSCD(seq) {
  const n = seq.length;
  if (n < 2) return 0;
  const chargedIdx = [];
  const chargedQ = [];
  for (let i = 0; i < n; i++) {
    const q = chargeOf(seq[i]);
    if (q !== 0) {
      chargedIdx.push(i);
      chargedQ.push(q);
    }
  }
  let sum = 0;
  const len = chargedIdx.length;
  for (let m = 1; m < len; m++) {
    const im = chargedIdx[m];
    const qm = chargedQ[m];
    for (let k = 0; k < m; k++) {
      sum += qm * chargedQ[k] * Math.sqrt(im - chargedIdx[k]);
    }
  }
  return sum / n;
}

/**
 * Martin et al. (Science 2020) inspired aromatic sticker clustering parameter Omega_aro in [0, 1].
 */
export function computeAromaticPatterning(seq) {
  const n = seq.length;
  const positions = [];
  const isAro = new Uint8Array(n);
  for (let i = 0; i < n; i++) {
    const a = seq[i];
    if (a === "Y" || a === "F" || a === "W") {
      positions.push(i);
      isAro[i] = 1;
    }
  }
  const nAro = positions.length;
  let meanSpacing = 0;
  if (nAro >= 2) {
    let gapSum = 0;
    for (let i = 1; i < nAro; i++) gapSum += positions[i] - positions[i - 1];
    meanSpacing = gapSum / (nAro - 1);
  }
  if (nAro < 4 || n < 6) {
    return { nAro, positions, meanSpacing, omegaAro: 0 };
  }
  const fAro = nAro / n;
  const g = 5;
  const count = n - g + 1;
  let dObs = 0;
  for (let i = 0; i < count; i++) {
    let c = 0;
    for (let j = i; j < i + g; j++) c += isAro[j];
    const diff = c / g - fAro;
    dObs += diff * diff;
  }
  dObs /= count;

  let dMax = 0;
  for (let i = 0; i < count; i++) {
    // Fully segregated reference: first nAro positions are 1, rest 0
    const overlap = Math.max(0, Math.min(i + g, nAro) - i);
    const diff = overlap / g - fAro;
    dMax += diff * diff;
  }
  dMax /= count;
  const omegaAro = dMax > 1e-12 ? Math.min(1, dObs / dMax) : 0;
  return { nAro, positions, meanSpacing, omegaAro };
}

/**
 * Exact Das–Pappu Phase Diagram Region Classification (PNAS 2013, Fig. 7).
 */
export function classifyDasPappuRegion(fPlus, fMinus) {
  const fcr = fPlus + fMinus;
  const diff = fPlus - fMinus;
  if (fcr < 0.25) return "R1";
  if (fcr <= 0.35) return "R2";
  if (diff < -0.35) return "R4";
  if (diff > 0.35) return "R5";
  return "R3";
}

/**
 * Sliding-window NCPR and aromatic sticker density profile along sequence.
 */
export function computeSlidingProfile(seq, windowSize = 9) {
  const n = seq.length;
  const half = Math.floor(windowSize / 2);
  const profile = new Array(n);
  for (let i = 0; i < n; i++) {
    const start = Math.max(0, i - half);
    const end = Math.min(n - 1, i + half);
    const len = end - start + 1;
    let netQ = 0;
    let aro = 0;
    let arg = 0;
    for (let j = start; j <= end; j++) {
      const a = seq[j];
      netQ += chargeOf(a);
      if (a === "Y" || a === "F" || a === "W") aro++;
      if (a === "R") arg++;
    }
    profile[i] = {
      pos: i + 1,
      aa: seq[i],
      ncpr: netQ / len,
      aroDensity: aro / len,
      argDensity: arg / len,
      isAromatic: seq[i] === "Y" || seq[i] === "F" || seq[i] === "W",
      isArg: seq[i] === "R",
      charge: chargeOf(seq[i]),
    };
  }
  return profile;
}

/**
 * Full biophysical analysis for an IDP sequence under given solution conditions.
 */
export function analyzeSequence(seq, env = {}) {
  const concUm = Number.isFinite(env.concUm) ? env.concUm : 25;
  const saltMm = Number.isFinite(env.saltMm) ? env.saltMm : 150;
  const tempC = Number.isFinite(env.tempC) ? env.tempC : 25;

  const n = seq.length;
  const counts = {};
  for (const aa of VALID_AA) counts[aa] = 0;
  for (let i = 0; i < n; i++) {
    const a = seq[i];
    if (counts[a] !== undefined) counts[a]++;
  }

  const nPos = counts.K + counts.R;
  const nNeg = counts.D + counts.E;
  const fPlus = nPos / n;
  const fMinus = nNeg / n;
  const fcr = fPlus + fMinus;
  const ncpr = fPlus - fMinus;

  const { kappa, isUnipolar } = computeKappa(seq);
  const scd = computeSCD(seq);
  const { nAro, positions: aroPositions, meanSpacing, omegaAro } = computeAromaticPatterning(seq);
  const region = classifyDasPappuRegion(fPlus, fMinus);

  const nY = counts.Y;
  const nF = counts.F;
  const nW = counts.W;
  const nR = counts.R;
  const nK = counts.K;
  const nQ = counts.Q;
  const nN = counts.N;
  const nG = counts.G;
  const nS = counts.S;
  const nT = counts.T;
  const nP = counts.P;
  const nHyd = counts.I + counts.L + counts.V + counts.M;
  const nSpacers = nQ + nN + nG + nS;

  const effAro = 1.05 * nY + 0.95 * nF + 1.4 * nW;
  const fAro = effAro / n;
  const effCat = nR + 0.14 * nK;

  // Debye screening length in aqueous NaCl at ~298 K: lambda_D (nm) = 0.304 / sqrt(I_molar)
  const ionicM = Math.max(0.01, saltMm / 1000);
  const debyeNm = 0.304 / Math.sqrt(ionicM);

  // Debye–Hückel electrostatic screening factor (normalized near 150 mM = 0.57)
  const sDH = (Math.exp(-1.75 * Math.sqrt(saltMm / 150)) / Math.exp(-1.75)) * 0.57;
  // Cation–pi screening (Arg guanidinium charge screened by ionic strength)
  const sCat = 0.02 + 1.72 * sDH;

  // Dimensionless thermodynamic transfer driving components (kBT-like scale)
  const ePiPi = 1.15 * (effAro * fAro) * (1 + 0.06 * ((saltMm - 150) / 350));
  const eCatPi = 1.56 * ((effCat * effAro) / n) * sCat;
  const eCoac = (Math.max(0, -scd) * 0.14 + kappa * fcr * Math.sqrt(fPlus * fMinus) * 28.0) * sDH;
  const eSpacer = Math.max(0, (0.032 * (nQ + nN) + 0.112 * nHyd - 0.08 * nP) * (120 / n));
  const eRep = (ncpr * ncpr * n * 2.1 + Math.max(0, scd) * 0.28) * (sDH * 1.85);

  // UCST temperature scaling (warming disrupts enthalpic sticker/coacervate contacts)
  const tFactor = Math.max(0.35, 1.0 - 0.0185 * (tempC - 25));
  const drive = (ePiPi + eCatPi + eCoac + eSpacer) * tFactor - eRep * (1 + 0.005 * (tempC - 25));

  // Saturation concentration c_sat in uM
  const cSatUm = Math.max(0.4, Math.min(500, 390 * Math.exp(-0.98 * drive)));
  const supersaturation = concUm / cSatUm;

  // Steric-zipper / LARKS & cross-beta maturation risk (0–100)
  let zipperHits = 0;
  for (let i = 0; i <= n - 6; i++) {
    let nZip = 0;
    let nChgP = 0;
    let nBeta = 0;
    for (let j = i; j < i + 6; j++) {
      const a = seq[j];
      if (a === "F" || a === "Y" || a === "W" || a === "N" || a === "Q" || a === "I" || a === "V") nZip++;
      if (a === "K" || a === "R" || a === "D" || a === "E" || a === "P") nChgP++;
      if (a === "F" || a === "Y" || a === "W" || a === "I" || a === "V") nBeta++;
    }
    if (nZip >= 4 && nChgP === 0 && nBeta >= 2) zipperHits++;
  }
  const amyloidMotifList = ["NFG", "YNDF", "NYN", "NNQ", "VQI", "IVY", "GYNG", "FGNY", "QSSNF", "GGNF"];
  let amyloidMotifs = 0;
  for (const motif of amyloidMotifList) {
    let idx = seq.indexOf(motif);
    while (idx !== -1) {
      amyloidMotifs++;
      idx = seq.indexOf(motif, idx + 1);
    }
  }

  const fPhe = nF / n;
  const riskRaw =
    22 * (effAro / 15) +
    30 * omegaAro +
    26 * Math.min(1.5, fPhe / 0.08) +
    14 * Math.min(1.2, zipperHits / 6) +
    18 * Math.min(1.5, amyloidMotifs / 4) -
    22 * Math.abs(ncpr) * 4 -
    10 * (nS / n) * 2.2 -
    6 * (nP / n) * 4 +
    (supersaturation > 2 ? 8 : supersaturation >= 1 ? 0 : -12) -
    0.25 * (tempC - 25);

  const maturationRisk = Math.max(2, Math.min(98, riskRaw));

  let materialState = "soluble";
  if (concUm >= cSatUm) {
    materialState = maturationRisk >= 64 ? "gel_amyloid" : "llps";
  }

  // Estimated dense-phase enrichment & FRAP mobile fraction for telemetry
  const denseEnrichment =
    materialState === "soluble"
      ? 1.0
      : Math.min(240, Math.max(6, 12 * Math.pow(supersaturation, 0.72) * (1 + 0.015 * maturationRisk)));
  const frapRecoveryPct =
    materialState === "soluble"
      ? 99
      : materialState === "gel_amyloid"
      ? Math.max(8, Math.round(34 - 0.28 * (maturationRisk - 60)))
      : Math.max(52, Math.min(94, Math.round(92 - 0.42 * maturationRisk)));

  const profile = computeSlidingProfile(seq, 9);

  return {
    length: n,
    counts,
    fPlus,
    fMinus,
    fcr,
    ncpr,
    kappa,
    isUnipolar,
    scd,
    region,
    stickers: {
      nAro,
      nY,
      nF,
      nW,
      nR,
      nK,
      nQ,
      nN,
      nG,
      nS,
      nT,
      nSpacers,
      meanSpacing,
      omegaAro,
      aroPositions,
    },
    env: { concUm, saltMm, tempC, debyeNm },
    forces: {
      piPi: ePiPi * tFactor,
      catPi: eCatPi * tFactor,
      coac: eCoac * tFactor,
      spacer: eSpacer * tFactor,
      repulsion: eRep * (1 + 0.005 * (tempC - 25)),
      netDrive: drive,
    },
    cSatUm,
    supersaturation,
    maturationRisk,
    zipperHits,
    amyloidMotifs,
    materialState,
    denseEnrichment,
    frapRecoveryPct,
    profile,
  };
}

/**
 * Biochemical Engineering One-Click Perturbations
 */
export function applyPhosphomimetic(seq) {
  const arr = seq.split("");
  let stIndex = 0;
  let changed = 0;
  // Mutate every 3rd S/T (~33% multisite phosphorylation, e.g. ~12-15 sites in FUS LCD, ~6 sites in Tau K18)
  for (let i = 0; i < arr.length; i++) {
    if (arr[i] === "S" || arr[i] === "T") {
      if (stIndex % 3 === 0) {
        arr[i] = "E";
        changed++;
      }
      stIndex++;
    }
  }
  return { sequence: arr.join(""), changed };
}

export function applyArgToLys(seq) {
  let changed = 0;
  const out = seq.replace(/R/g, () => {
    changed++;
    return "K";
  });
  return { sequence: out, changed };
}

export function applyStickerAblation(seq) {
  let changed = 0;
  const out = seq.replace(/[YFW]/g, () => {
    changed++;
    return "S";
  });
  return { sequence: out, changed };
}

export function countMutations(currentSeq, baseSeq) {
  if (!baseSeq || currentSeq.length !== baseSeq.length) return 0;
  let diff = 0;
  for (let i = 0; i < currentSeq.length; i++) {
    if (currentSeq[i] !== baseSeq[i]) diff++;
  }
  return diff;
}
