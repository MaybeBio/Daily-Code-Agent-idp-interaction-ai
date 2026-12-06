import { useEffect, useMemo, useState } from 'react';
import { scanSingleMutants, type MutationScore } from '../engine/thermoidp.ts';
import { HEATMAP_AA_GROUPS, HEATMAP_AA_ORDER, type HeatmapBracket } from '../engine/presets.ts';
import {
  explainMutationPlain,
  exportScoresToCsv,
  formatSigned,
} from '../engine/utils.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

interface FullScanHeatmapProps {
  proteinName: string;
  shortLabel: string;
  sequence: string;
  offset: number;
  brackets: HeatmapBracket[];
  defaultSelectedMutant: string;
  mutationContexts: Record<string, { subtitle: string; explanation: string; shortExplanation: string }>;
  onAddMutation: (mut: string) => void;
}

function lerpRgb(a: [number, number, number], b: [number, number, number], t: number): string {
  const c = Math.max(0, Math.min(1, t));
  const r = Math.round(a[0] + (b[0] - a[0]) * c);
  const g = Math.round(a[1] + (b[1] - a[1]) * c);
  const bl = Math.round(a[2] + (b[2] - a[2]) * c);
  return `rgb(${r}, ${g}, ${bl})`;
}

const COL_NEG: [number, number, number] = [36, 87, 197];   // #2457C5
const COL_MID: [number, number, number] = [247, 246, 242]; // #F7F6F2
const COL_POS: [number, number, number] = [200, 75, 49];   // #C84B31

function scoreToColor(score: number): string {
  if (score >= 0) {
    return lerpRgb(COL_MID, COL_POS, Math.min(1, score / 3.5));
  }
  return lerpRgb(COL_MID, COL_NEG, Math.min(1, Math.abs(score) / 5.5));
}

export function FullScanHeatmap({
  proteinName,
  shortLabel,
  sequence,
  offset,
  brackets,
  defaultSelectedMutant,
  mutationContexts,
  onAddMutation,
}: FullScanHeatmapProps) {
  const scan = useMemo(() => {
    const list = scanSingleMutants(sequence, { mode: 'zs_additive', offset });
    const byKey = new Map<string, MutationScore>();
    for (const item of list) {
      byKey.set(item.mutant, item);
    }
    return { list, byKey };
  }, [sequence, offset]);

  const [selected, setSelected] = useState<MutationScore | null>(
    () => scan.byKey.get(defaultSelectedMutant) ?? scan.list[0] ?? null,
  );
  const [addedToast, setAddedToast] = useState<string | null>(null);

  useEffect(() => {
    setSelected(scan.byKey.get(defaultSelectedMutant) ?? scan.list[0] ?? null);
  }, [scan, defaultSelectedMutant]);

  const L = sequence.length;
  const rows = HEATMAP_AA_ORDER.split('');

  const cellW = L <= 50 ? 22 : 10;
  const cellH = 14;
  const gap = L <= 50 ? 2 : 1;
  const leftPad = 24;
  const rightBracketSpace = 166;
  const hasBrackets = brackets.length > 0 && L <= 160;
  const topPad = (hasBrackets ? 24 : 0) + (L <= 50 ? 18 : 6);
  const botPad = 22;
  const gridW = L * (cellW + gap) - gap;
  const svgW = leftPad + gridW + rightBracketSpace;
  const svgH = topPad + rows.length * (cellH + gap) + botPad;

  const handleDownload = () => {
    const csv = exportScoresToCsv(scan.list, null);
    const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `thermoidp_${shortLabel.toLowerCase().replace(/[^a-z0-9]+/g, '_')}_${scan.list.length}_scan.csv`;
    a.click();
    URL.revokeObjectURL(url);
  };

  const tickStep = L <= 50 ? 7 : 20;
  const selectedPlain = selected ? explainMutationPlain(selected, mutationContexts) : null;

  return (
    <div id="heatmap-scan" className="heatmap-section">
      <div className="heatmap-top">
        <h2 className="fusion-state-title heading-with-tip" style={{ marginBottom: 0 }}>
          <span>Every possible mutation at a glance</span>
          <InfoTooltip
            ariaLabel="Explain full mutational scan heatmap"
            align="left"
            content={`Scores every single-letter swap right in your browser (${scan.list.length.toLocaleString()} mutations for ${proteinName}). Each column is one site along the protein, each row tries a new letter, and dots mark the original letters. Click any square to inspect it.`}
          />
        </h2>

        <div className="heatmap-legend-wrap">
          <div className="heatmap-colorbar-row">
            <span style={{ color: '#2457C5', fontWeight: 500 }}>Blocks clumping</span>
            <span className="heatmap-colorbar" />
            <span style={{ color: '#A63923', fontWeight: 500 }}>Increases clumping</span>
          </div>
          <button type="button" className="primary-btn" onClick={handleDownload}>
            Download {scan.list.length.toLocaleString()}-row CSV ↓
          </button>
        </div>
      </div>

      <div className="plate">
        {L > 50 && (
          <div className="heatmap-scroll-hint">
            Scroll sideways to inspect all {L} positions →
          </div>
        )}
        <div className="heatmap-scroll">
          <svg
            width={L <= 50 ? '100%' : svgW}
            height={L <= 50 ? undefined : svgH}
            viewBox={`0 0 ${svgW} ${svgH}`}
            style={{
              display: 'block',
              maxWidth: L <= 50 ? `${svgW}px` : undefined,
              marginInline: L <= 50 ? 'auto' : undefined,
            }}
            role="img"
            aria-label={`Annotated 19 by ${L} mutational heatmap for ${proteinName}`}
          >
            {/* Top architectural region brackets */}
            {hasBrackets &&
              brackets.map((br) => {
                const x1 = leftPad + br.startCol * (cellW + gap) + 1;
                const x2 = leftPad + br.endCol * (cellW + gap) + cellW - 1;
                const midX = (x1 + x2) / 2;
                const lineY = 17;
                const strokeCol = br.color ?? '#646E7D';
                return (
                  <g key={br.label}>
                    <text
                      x={midX}
                      y={11}
                      textAnchor="middle"
                      fill={strokeCol}
                      fontSize="10"
                      fontWeight="500"
                      fontFamily="Instrument Sans, sans-serif"
                    >
                      {br.label}
                    </text>
                    <path
                      d={`M${x1},${lineY + 3} L${x1},${lineY} L${x2},${lineY} L${x2},${lineY + 3}`}
                      fill="none"
                      stroke={strokeCol}
                      strokeOpacity="0.6"
                      strokeWidth="1"
                    />
                  </g>
                );
              })}

            {/* Top WT residue letters (for L <= 50) */}
            {L <= 50 &&
              sequence.split('').map((wtAa, col) => (
                <text
                  key={`top-${col}`}
                  x={leftPad + col * (cellW + gap) + cellW / 2}
                  y={topPad - 5}
                  textAnchor="middle"
                  fill="#47505E"
                  fontSize="9.5"
                  fontWeight="500"
                  fontFamily="IBM Plex Mono, monospace"
                >
                  {wtAa}
                </text>
              ))}

            {/* Row labels + cells */}
            {rows.map((mutAa, rowIdx) => {
              const y = topPad + rowIdx * (cellH + gap);
              return (
                <g key={mutAa}>
                  <text
                    x={leftPad - 7}
                    y={y + cellH - 3}
                    textAnchor="end"
                    fill="#47505E"
                    fontSize="9.5"
                    fontWeight="500"
                    fontFamily="IBM Plex Mono, monospace"
                  >
                    {mutAa}
                  </text>
                  {sequence.split('').map((wtAa, col) => {
                    const x = leftPad + col * (cellW + gap);
                    const isWt = wtAa === mutAa;
                    if (isWt) {
                      return (
                        <g key={`${rowIdx}-${col}`}>
                          <rect x={x} y={y} width={cellW} height={cellH} fill="#F7F6F2" stroke="#E5E3DB" strokeWidth="0.5" />
                          <circle cx={x + cellW / 2} cy={y + cellH / 2} r="1.5" fill="#14181F" />
                        </g>
                      );
                    }
                    const mutKey = `${wtAa}${col + offset}${mutAa}`;
                    const item = scan.byKey.get(mutKey);
                    const sc = item?.score ?? 0;
                    const isSel = selected?.mutant === mutKey;
                    return (
                      <rect
                        key={`${rowIdx}-${col}`}
                        x={x}
                        y={y}
                        width={cellW}
                        height={cellH}
                        fill={scoreToColor(sc)}
                        stroke={isSel ? '#14181F' : 'none'}
                        strokeWidth={isSel ? 1.8 : 0}
                        style={{ cursor: 'pointer' }}
                        onMouseEnter={() => item && setSelected(item)}
                        onClick={() => {
                          if (item) {
                            setSelected(item);
                            onAddMutation(item.mutant);
                            setAddedToast(item.mutant);
                            window.setTimeout(() => setAddedToast((cur) => (cur === item.mutant ? null : cur)), 1800);
                          }
                        }}
                      />
                    );
                  })}
                </g>
              );
            })}

            {/* Right-side amino-acid chemistry group brackets */}
            {HEATMAP_AA_GROUPS.map((grp) => {
              const y1 = topPad + grp.startRow * (cellH + gap) + 2;
              const y2 = topPad + grp.endRow * (cellH + gap) + cellH - 2;
              const midY = (y1 + y2) / 2;
              const bx = leftPad + gridW + 10;
              return (
                <g key={grp.label}>
                  <path
                    d={`M${bx},${y1} L${bx + 4},${y1} L${bx + 4},${y2} L${bx},${y2}`}
                    fill="none"
                    stroke={grp.color}
                    strokeWidth="1.3"
                  />
                  <text
                    x={bx + 12}
                    y={midY - 2}
                    fill={grp.color}
                    fontSize="10.5"
                    fontWeight="600"
                    fontFamily="Instrument Sans, sans-serif"
                  >
                    {grp.label}
                  </text>
                  <text
                    x={bx + 12}
                    y={midY + 11}
                    fill="#646E7D"
                    fontSize="9.5"
                    fontFamily="Instrument Sans, sans-serif"
                  >
                    {grp.sublabel}
                  </text>
                </g>
              );
            })}

            {/* Bottom position ticks */}
            {Array.from({ length: L }, (_, col) => {
              const pos = col + offset;
              const show = col === 0 || col === L - 1 || (col + 1) % tickStep === 0;
              if (!show) return null;
              return (
                <text
                  key={`tick-${col}`}
                  x={leftPad + col * (cellW + gap) + cellW / 2}
                  y={topPad + rows.length * (cellH + gap) + 15}
                  textAnchor="middle"
                  fill="#646E7D"
                  fontSize="10"
                  fontFamily="IBM Plex Mono, monospace"
                >
                  {pos}
                </text>
              );
            })}
          </svg>
        </div>

        {/* Selected-Cell Plain-English Inspector Bar (Artboard 2 Bottom v2) */}
        {selected && selectedPlain && (
          <div className="heatmap-selected-bar">
            <div className="heatmap-selected-left">
              <span
                className={`heatmap-badge mono ${selected.score >= 0 ? 'pos' : 'neg'}`}
              >
                {selected.mutant} · {formatSigned(selected.score, 2)} kcal/mol
              </span>
              <span className="heatmap-selected-desc">
                <strong>{selectedPlain.subtitle}:</strong> {selectedPlain.explanation}.
              </span>
            </div>
            {addedToast === selected.mutant && (
              <span className="heatmap-selected-toast">Added {selected.mutant} to table ✓</span>
            )}
          </div>
        )}
      </div>
    </div>
  );
}
