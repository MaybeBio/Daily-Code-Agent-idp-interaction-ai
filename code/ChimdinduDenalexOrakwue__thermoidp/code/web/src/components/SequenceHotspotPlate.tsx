import { useEffect, useState } from 'react';
import {
  AA20,
  parseMutantString,
  type MutationScore,
  type WTMacrostateSummary,
} from '../engine/thermoidp.ts';
import type { RegionAnnotation } from '../engine/presets.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

interface SequenceHotspotPlateProps {
  proteinName: string;
  shortLabel: string;
  sequence: string;
  offset: number;
  wtSummary: WTMacrostateSummary;
  results: MutationScore[];
  af2MeanPlddt: number | null;
  regions: RegionAnnotation[];
  positionTicks: number[];
  onQuickAddMutation: (mut: string) => void;
}

export function SequenceHotspotPlate({
  proteinName,
  shortLabel,
  sequence,
  offset,
  wtSummary,
  results,
  af2MeanPlddt,
  regions,
  positionTicks,
  onQuickAddMutation,
}: SequenceHotspotPlateProps) {
  const [showSequence, setShowSequence] = useState(false);
  const [selectedIdx, setSelectedIdx] = useState<number | null>(null);
  const [isNarrow, setIsNarrow] = useState(() =>
    typeof window !== 'undefined' ? window.innerWidth < 640 : false,
  );

  useEffect(() => {
    if (typeof window === 'undefined' || !window.matchMedia) return;
    const mq = window.matchMedia('(max-width: 639px)');
    const onChange = (e: MediaQueryListEvent) => setIsNarrow(e.matches);
    setIsNarrow(mq.matches);
    mq.addEventListener('change', onChange);
    return () => mq.removeEventListener('change', onChange);
  }, []);

  const L = sequence.length;
  const negGMix = wtSummary.residue_neg_g_mix;
  const pCore = wtSummary.residue_core_occupancy;

  // Map 0-based position -> strongest active mutation touching that site
  const posPinMap = new Map<number, { mutant: string; score: number }>();
  for (const r of results) {
    try {
      const subs = parseMutantString(r.mutant, offset, sequence, false);
      for (const [p] of subs) {
        const prev = posPinMap.get(p);
        if (prev === undefined || Math.abs(r.score) > Math.abs(prev.score)) {
          posPinMap.set(p, { mutant: r.mutant, score: r.score });
        }
      }
    } catch {
      // ignore invalid
    }
  }

  // Sort pins left-to-right and stagger stem direction to prevent label collisions
  const sortedPins = Array.from(posPinMap.entries())
    .sort((a, b) => a[0] - b[0])
    .slice(0, isNarrow ? 5 : 10);

  const W = isNarrow ? 440 : 1200;
  const H = isNarrow ? 142 : 140;
  const padL = isNarrow ? 14 : 22;
  const padR = isNarrow ? 14 : 22;
  const padTop = isNarrow ? 28 : 26;
  const padBot = isNarrow ? 26 : 26;
  const plotW = W - padL - padR;
  const plotH = H - padTop - padBot;

  let minVal = 0;
  let maxVal = 0;
  for (let i = 0; i < L; i++) {
    if (negGMix[i] < minVal) minVal = negGMix[i];
    if (negGMix[i] > maxVal) maxVal = negGMix[i];
  }
  const absRange = Math.max(Math.abs(minVal), Math.abs(maxVal), 0.35);
  const yMin = -absRange * (isNarrow ? 1.55 : 1.15);
  const yMax = absRange * 1.25;
  const xAt = (i: number) => (L <= 1 ? W / 2 : padL + (i / (L - 1)) * plotW);
  const yAt = (v: number) => padTop + ((yMax - v) / (yMax - yMin)) * plotH;
  const zeroY = yAt(0);
  const baseBottom = H - padBot;

  const linePath = negGMix
    .map((v, i) => `${i === 0 ? 'M' : 'L'}${xAt(i).toFixed(2)},${yAt(v).toFixed(2)}`)
    .join(' ');

  // Layered vertical-gradient core contour area
  const corePts = pCore
    .map((pc, i) => `${xAt(i).toFixed(2)},${(baseBottom - pc * plotH * 0.86).toFixed(2)}`)
    .join(' L');
  const coreAreaPath =
    L > 0 ? `M${xAt(0).toFixed(2)},${baseBottom} L${corePts} L${xAt(L - 1).toFixed(2)},${baseBottom} Z` : '';

  const ticks =
    positionTicks.length > 0
      ? positionTicks
      : [offset, offset + Math.floor(L * 0.25), offset + Math.floor(L * 0.5), offset + Math.floor(L * 0.75), offset + L - 1];

  return (
    <div className="plate hotspot-plate">
      <div className="plate-header">
        <div className="plate-title-group">
          <h3 className="plate-title plate-title-with-tip">
            <span className="desktop-only-inline">Clumping map of {proteinName}</span>
            <span className="mobile-only-inline">Clumping map ({shortLabel})</span>
            <InfoTooltip
              ariaLabel="Explain clumping map"
              align="left"
              content="Shows which parts of the protein are water-friendly (below the dashed line) and which parts are sticky (above it). Shaded peaks mark the sticky core where strands tend to lock together."
            />
          </h3>
          <span className="plate-meta">
            {L} amino acids
            <span className="desktop-only-inline">
              {af2MeanPlddt !== null && af2MeanPlddt < 75
                ? ' · naturally loose (no fixed 3D shape)'
                : af2MeanPlddt !== null
                  ? ` · AlphaFold confidence ${af2MeanPlddt.toFixed(1)}`
                  : ' · custom sequence'}
            </span>
          </span>
        </div>

        <div className="plate-legend">
          <span className="legend-item desktop-only-inline-flex">
            <span className="legend-line" />
            Clumping drive
          </span>
          <span className="legend-item desktop-only-inline-flex">
            <span className="legend-swatch" />
            Sticky core
          </span>
          <button
            type="button"
            className="seq-toggle-btn desktop-only-inline-flex"
            aria-expanded={showSequence}
            onClick={() => setShowSequence((v) => !v)}
          >
            {showSequence ? `Hide ${L}-letter sequence ▴` : `Show ${L}-letter sequence ▾`}
          </button>
        </div>
      </div>

      {/* Collapsible interactive amino-acid ribbon (collapsed by default per Rev 2) */}
      {showSequence && (
        <div className="collapsible-seq-wrap">
          {L <= 55 ? (
            <div
              className="seq-ribbon"
              style={{ gridTemplateColumns: `repeat(${L}, minmax(0, 1fr))` }}
              aria-label="Amino acid sequence ribbon"
            >
              {sequence.split('').map((aa, i) => {
                const pin = posPinMap.get(i);
                const cls =
                  pin === undefined
                    ? 'seq-tile'
                    : pin.score >= 0
                      ? 'seq-tile mut-pos'
                      : 'seq-tile mut-neg';
                return (
                  <button
                    key={i}
                    type="button"
                    className={`${cls}${selectedIdx === i ? ' selected' : ''}`}
                    title={`Position ${i + offset}: ${aa} — click to add a substitution`}
                    onClick={() => setSelectedIdx((cur) => (cur === i ? null : i))}
                  >
                    {aa}
                  </button>
                );
              })}
            </div>
          ) : (
            <div className="long-seq-box mono">{sequence}</div>
          )}

          {selectedIdx !== null && selectedIdx < L && (
            <div className="residue-quick-picker">
              <span className="plate-meta">
                Add substitution at{' '}
                <strong className="mono" style={{ color: '#14181F' }}>
                  {sequence[selectedIdx]}
                  {selectedIdx + offset}
                </strong>
                :
              </span>
              <div className="residue-aa-btns">
                {AA20.split('').map((aa) => {
                  const isWt = aa === sequence[selectedIdx];
                  const code = `${sequence[selectedIdx]}${selectedIdx + offset}${aa}`;
                  return (
                    <button
                      key={aa}
                      type="button"
                      disabled={isWt}
                      className={`aa-mini-btn${isWt ? ' wt' : ''}`}
                      onClick={() => {
                        onQuickAddMutation(code);
                        setSelectedIdx(null);
                      }}
                    >
                      {aa}
                    </button>
                  );
                })}
              </div>
            </div>
          )}
        </div>
      )}

      {/* Spacious Layered Topographical Landscape SVG */}
      <div className="hotspot-plot-wrap">
        <svg
          viewBox={`0 0 ${W} ${H}`}
          width="100%"
          className="landscape-svg"
          role="img"
          aria-label={`Clumping landscape profile along ${proteinName}`}
        >
          <defs>
            <linearGradient id="coreContourGrad" x1="0" y1="0" x2="0" y2="1">
              <stop offset="0%" stopColor="#C84B31" stopOpacity="0.26" />
              <stop offset="100%" stopColor="#C84B31" stopOpacity="0.03" />
            </linearGradient>
          </defs>

          {/* Dashed neutral baseline */}
          <line x1={padL} y1={zeroY} x2={W - padR} y2={zeroY} stroke="#C7C4B8" strokeWidth="1" strokeDasharray="3 3" />

          {/* Direction labels on left of baseline */}
          <text
            x={padL + 4}
            y={isNarrow ? padTop - 10 : zeroY - 7}
            fill="#646E7D"
            fontSize={isNarrow ? '10' : '11'}
            fontFamily="Instrument Sans, sans-serif"
          >
            More sticky ↑
          </text>
          <text
            x={padL + 4}
            y={isNarrow ? baseBottom - 5 : zeroY + 15}
            fill="#646E7D"
            fontSize={isNarrow ? '10' : '11'}
            fontFamily="Instrument Sans, sans-serif"
          >
            Water-friendly ↓
          </text>

          {/* Core contour gradient fill */}
          {coreAreaPath && <path d={coreAreaPath} fill="url(#coreContourGrad)" />}

          {/* Clumping drive solid copper line */}
          <path d={linePath} fill="none" stroke="#C84B31" strokeWidth="2.2" />

          {/* Annotated stem pins for active mutations */}
          {(() => {
            const labelMinGap = isNarrow ? 44 : 58;
            let lastAboveX = -999;
            let lastBelowX = -999;
            return sortedPins.map(([posIdx, pin]) => {
              const cx = xAt(posIdx);
              const cy = yAt(negGMix[posIdx]);
              const isPos = pin.score >= 0;
              const color = isPos ? '#C84B31' : '#2457C5';
              const textColor = isPos ? '#A63923' : '#2457C5';
              let placeAbove = cy > padTop + 28 && isPos;
              if (placeAbove && cx - lastAboveX < labelMinGap) {
                placeAbove = false;
              } else if (!placeAbove && cx - lastBelowX < labelMinGap) {
                placeAbove = true;
              }
              if (placeAbove) lastAboveX = cx;
              else lastBelowX = cx;
              const stemEndY = placeAbove ? Math.max(16, cy - 19) : Math.min(baseBottom - 12, cy + 19);
              const labelY = placeAbove ? stemEndY - 3 : stemEndY + 10;
              const clampedTextX = Math.max(padL + 18, Math.min(W - padR - 18, cx));

              return (
                <g key={posIdx}>
                  <line x1={cx} y1={cy} x2={cx} y2={stemEndY} stroke={color} strokeWidth="1" strokeOpacity="0.65" />
                  <rect x={cx - 3.5} y={cy - 3.5} width="7" height="7" fill={color} stroke="#FFFFFF" strokeWidth="1.2" />
                  <text
                    x={clampedTextX}
                    y={labelY}
                    textAnchor="middle"
                    fill={textColor}
                    fontSize={isNarrow ? '10.5' : '11.5'}
                    fontWeight="600"
                    fontFamily="IBM Plex Mono, monospace"
                  >
                    {pin.mutant.split(':')[0]}
                  </text>
                </g>
              );
            });
          })()}

          {/* Bottom axis baseline + numeric position ticks */}
          <line x1={padL} y1={baseBottom} x2={W - padR} y2={baseBottom} stroke="#E5E3DB" strokeWidth="1" />
          {(isNarrow && ticks.length > 5
            ? [ticks[0], ticks[Math.floor(ticks.length / 2)], ticks[ticks.length - 1]]
            : ticks
          ).map((pos) => {
            const idx = Math.max(0, Math.min(L - 1, pos - offset));
            const tx = xAt(idx);
            return (
              <text
                key={pos}
                x={tx}
                y={H - 8}
                textAnchor={idx === 0 ? 'start' : idx === L - 1 ? 'end' : 'middle'}
                fill="#646E7D"
                fontSize={isNarrow ? '10.5' : '11'}
                fontFamily="IBM Plex Mono, monospace"
              >
                {pos}
              </text>
            );
          })}
        </svg>
      </div>

      {regions.length > 0 && (
        <div className="hotspot-regions">
          {regions.map((reg) => (
            <span key={reg.label} className={`region-tag${reg.highlight ? ' highlight' : ''}`}>
              {reg.label}
            </span>
          ))}
        </div>
      )}
    </div>
  );
}
