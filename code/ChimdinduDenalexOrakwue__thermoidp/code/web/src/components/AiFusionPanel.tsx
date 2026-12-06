import { useMemo, useRef, useState, type ChangeEvent } from 'react';
import {
  fuseAf2Gated,
  fusePlmScores,
  scoreMutations,
  type FusionResult,
  type MutationScore,
} from '../engine/thermoidp.ts';
import { exportScoresToCsv, formatSigned, parseFusionTable } from '../engine/utils.ts';
import { InfoTooltip } from './InfoTooltip.tsx';

interface AiFusionPanelProps {
  proteinName: string;
  shortLabel: string;
  sequence: string;
  offset: number;
  af2MeanPlddt: number | null;
  csvText: string;
  demoCsv: string;
  fusionMode: 'af2_gated' | 'ungated';
  onChangeCsv: (val: string) => void;
  onChangeFusionMode: (mode: 'af2_gated' | 'ungated') => void;
}

/**
 * Rev-4 2-Tier Structural-Spectrum AlphaFold Gating Visual (520 x 218px):
 * Top tier: 3 aligned structural cards (Flexible ensemble, Partial smooth fade, Rigid fold).
 * Bottom tier: Piecewise verdigris gating ramp (100% / 50% / 0%) with 4 verified ProteinGym v1.3 anchors.
 */
function StructuralTransitionGatingSvg({
  meanPlddt,
}: {
  meanPlddt: number | null;
}) {
  const xOf = (p: number) => 38 + (p / 100) * 468;
  const yOf = (w: number) => 186 - w * 84;

  const isTdp = meanPlddt !== null && Math.abs(meanPlddt - 42.0) < 0.5;
  const isAbeta = meanPlddt !== null && Math.abs(meanPlddt - 46.4) < 0.5;
  const isSyn = meanPlddt !== null && Math.abs(meanPlddt - 71.8) < 0.5;

  const tdpX = xOf(42.0);
  const abetaX = xOf(46.4);
  const synX = xOf(71.8);
  const synY = yOf((75 - 71.8) / 25);
  const foldedX = xOf(90.0);

  return (
    <svg
      viewBox="0 0 520 218"
      width="100%"
      style={{ display: 'block' }}
      role="img"
      aria-label="Two-tier structural spectrum diagram pairing flexible ensemble, partial fold, and rigid fold graphics with the piecewise AlphaFold pLDDT gating curve and ProteinGym anchors TDP-43, Aβ42, α-Synuclein, and 161 folded cores"
    >
      <defs>
        <linearGradient id="gateFillGrad" x1="0" y1="0" x2="0" y2="1">
          <stop offset="0%" stopColor="#1E6B52" stopOpacity="0.18" />
          <stop offset="100%" stopColor="#1E6B52" stopOpacity="0.02" />
        </linearGradient>
      </defs>

      {/* Tier 1: 3 Structural Spectrum Cards aligned exactly to pLDDT 0-50, 50-75, 75-100 */}
      {/* Card 1: 0-50 Flexible ensemble */}
      <rect x={xOf(0)} y="4" width={xOf(50) - xOf(0) - 5} height="68" rx="3" fill="#FCF3F0" stroke="#ECD3CB" />
      <path
        d={`M${xOf(3)} 34 C${xOf(11)} 16, ${xOf(19)} 48, ${xOf(28)} 24 C${xOf(36)} 14, ${xOf(42)} 42, ${xOf(46.5)} 30`}
        stroke="#B99C95"
        strokeWidth="1"
        strokeDasharray="2.2 2.2"
        fill="none"
        opacity="0.7"
      />
      <path
        d={`M${xOf(3)} 28 C${xOf(10)} 44, ${xOf(18)} 18, ${xOf(27)} 36 C${xOf(35)} 46, ${xOf(42)} 20, ${xOf(46.5)} 34`}
        stroke="#B99C95"
        strokeWidth="0.95"
        strokeDasharray="2.2 2.2"
        fill="none"
        opacity="0.55"
      />
      <path
        d={`M${xOf(4)} 34 C${xOf(10)} 22, ${xOf(17)} 40, ${xOf(24)} 30 C${xOf(31)} 19, ${xOf(37)} 40, ${xOf(46)} 28`}
        stroke="#313947"
        strokeWidth="1.7"
        fill="none"
        strokeLinecap="round"
      />
      {[
        [6, 31, '#47505E'],
        [12, 29, '#C84B31'],
        [18, 35, '#2457C5'],
        [25, 29, '#C84B31'],
        [32, 25, '#C84B31'],
        [39, 34, '#2457C5'],
        [45, 29, '#C84B31'],
      ].map(([p, cy, col]) => (
        <circle key={String(p)} cx={xOf(Number(p))} cy={Number(cy)} r="2.6" fill={String(col)} stroke="#FCF3F0" strokeWidth="0.7" />
      ))}
      <text
        x={(xOf(0) + xOf(50) - 5) / 2}
        y="62"
        textAnchor="middle"
        fill="#A63923"
        fontSize="9.2"
        fontWeight="600"
        fontFamily="Instrument Sans, sans-serif"
      >
        Low conf. (&lt;50) · 100% chemistry
      </text>

      {/* Card 2: 50-75 Moderate confidence smooth fade */}
      <rect x={xOf(50) + 1} y="4" width={xOf(75) - xOf(50) - 6} height="68" rx="3" fill="#EEF6F2" stroke="#CEE2D9" />
      {/* 2-turn shaded nascent α-helix */}
      <path d={`M${xOf(53.5)} 40 L${xOf(55.5)} 23`} stroke="#7BB59F" strokeWidth="3.2" strokeLinecap="round" />
      <path d={`M${xOf(56.5)} 40 L${xOf(58.5)} 23`} stroke="#7BB59F" strokeWidth="3.2" strokeLinecap="round" />
      <path d={`M${xOf(53)} 24 L${xOf(56.2)} 40`} stroke="#1E6B52" strokeWidth="3.4" strokeLinecap="round" />
      <path d={`M${xOf(56)} 24 L${xOf(59.2)} 40`} stroke="#1E6B52" strokeWidth="3.4" strokeLinecap="round" />
      {/* Transitioning flexible dashed bead tail */}
      <path
        d={`M${xOf(59.5)} 34 C${xOf(62.5)} 24, ${xOf(65.5)} 42, ${xOf(68.5)} 29 C${xOf(70.5)} 23, ${xOf(71.8)} 35, ${xOf(73)} 30`}
        stroke="#1E6B52"
        strokeWidth="1.5"
        strokeDasharray="2.5 2"
        fill="none"
        strokeLinecap="round"
      />
      {[
        [63.5, 31],
        [67.5, 32],
        [71.5, 30],
      ].map(([p, cy]) => (
        <circle key={String(p)} cx={xOf(Number(p))} cy={Number(cy)} r="2.2" fill="#1E6B52" />
      ))}
      <text
        x={(xOf(50) + xOf(75) - 4) / 2}
        y="62"
        textAnchor="middle"
        fill="#1E6B52"
        fontSize="9.2"
        fontWeight="600"
        fontFamily="Instrument Sans, sans-serif"
      >
        Moderate · smooth fade
      </text>

      {/* Card 3: 75-100 High model confidence */}
      <rect x={xOf(75) + 1} y="4" width={xOf(100) - xOf(75) - 1} height="68" rx="3" fill="#F2F6FC" stroke="#D5DFF2" />
      {/* 3D shaded α-helix ribbon */}
      <path d={`M${xOf(79.5)} 41 L${xOf(81.5)} 23`} stroke="#82A3E0" strokeWidth="3.2" strokeLinecap="round" />
      <path d={`M${xOf(82.5)} 41 L${xOf(84.5)} 23`} stroke="#82A3E0" strokeWidth="3.2" strokeLinecap="round" />
      <path d={`M${xOf(79)} 24 L${xOf(82.2)} 41`} stroke="#2457C5" strokeWidth="3.4" strokeLinecap="round" />
      <path d={`M${xOf(82)} 24 L${xOf(85.2)} 41`} stroke="#2457C5" strokeWidth="3.4" strokeLinecap="round" />
      {/* Loop to antiparallel β-sheet */}
      <path d={`M${xOf(85.2)} 25 C${xOf(86.8)} 18, ${xOf(88.2)} 19, ${xOf(89.5)} 23`} stroke="#657BA6" strokeWidth="1.15" fill="none" />
      {/* Dotted H-bonds between β-strands */}
      <line x1={xOf(91.5)} y1="24" x2={xOf(91.5)} y2="41" stroke="#2457C5" strokeOpacity="0.4" strokeWidth="0.9" strokeDasharray="1.5 1.5" />
      <line x1={xOf(94.8)} y1="24" x2={xOf(94.8)} y2="41" stroke="#2457C5" strokeOpacity="0.4" strokeWidth="0.9" strokeDasharray="1.5 1.5" />
      {/* 3-strand antiparallel β-sheet arrows */}
      <rect x={xOf(89)} y="21.5" width={xOf(96.5) - xOf(89)} height="4.2" fill="#2457C5" />
      <polygon points={`${xOf(96.5)},20 ${xOf(98.3)},23.6 ${xOf(96.5)},27.2`} fill="#2457C5" />
      <rect x={xOf(90.8)} y="30" width={xOf(98.2) - xOf(90.8)} height="4.2" fill="#4A74CE" />
      <polygon points={`${xOf(90.8)},28.5 ${xOf(89)},32.1 ${xOf(90.8)},35.7`} fill="#4A74CE" />
      <rect x={xOf(89)} y="38.5" width={xOf(96.5) - xOf(89)} height="4.2" fill="#2457C5" />
      <polygon points={`${xOf(96.5)},37 ${xOf(98.3)},40.6 ${xOf(96.5)},44.2`} fill="#2457C5" />
      {/* White-ringed active-site marker */}
      <circle cx={xOf(93.5)} cy="32.1" r="2.7" fill="#14181F" stroke="#FFFFFF" strokeWidth="1.2" />
      <text
        x={(xOf(75) + xOf(100)) / 2}
        y="62"
        textAnchor="middle"
        fill="#2457C5"
        fontSize="9.2"
        fontWeight="600"
        fontFamily="Instrument Sans, sans-serif"
      >
        High conf. · 0% physics
      </text>

      {/* Tier 2: Piecewise Linear Gating Plot */}
      <rect x={xOf(0)} y="86" width={xOf(100) - xOf(0)} height="110" fill="#FAF9F6" stroke="#E5E3DB" />
      {/* Horizontal guide lines at 100%, 50%, 0% */}
      <line x1={xOf(0)} y1={yOf(1)} x2={xOf(100)} y2={yOf(1)} stroke="#EAE8E0" strokeWidth="1" />
      <line x1={xOf(0)} y1={yOf(0.5)} x2={xOf(100)} y2={yOf(0.5)} stroke="#ECEAE3" strokeWidth="1" strokeDasharray="2 3" />
      <line x1={xOf(0)} y1={yOf(0)} x2={xOf(100)} y2={yOf(0)} stroke="#C7C4B8" strokeWidth="1" />
      {/* Vertical guide lines at 50 & 75 */}
      <line x1={xOf(50)} y1="86" x2={xOf(50)} y2="196" stroke="#DFDDD5" strokeWidth="1" strokeDasharray="3 3" />
      <line x1={xOf(75)} y1="86" x2={xOf(75)} y2="196" stroke="#C7C4B8" strokeWidth="1" strokeDasharray="3 3" />

      {/* Patina gradient polygon under ramp */}
      <polygon
        points={`${xOf(0)},${yOf(0)} ${xOf(0)},${yOf(1)} ${xOf(50)},${yOf(1)} ${xOf(75)},${yOf(0)} ${xOf(100)},${yOf(0)}`}
        fill="url(#gateFillGrad)"
      />

      {/* Piecewise verdigris gating line */}
      <polyline
        points={`${xOf(0)},${yOf(1)} ${xOf(50)},${yOf(1)} ${xOf(75)},${yOf(0)} ${xOf(100)},${yOf(0)}`}
        fill="none"
        stroke="#1E6B52"
        strokeWidth="2.4"
      />

      {/* Anchor 1: TDP-43 (42.0) on 100% plateau */}
      <line x1={tdpX} y1={yOf(1) + 4} x2={tdpX - 15} y2="120" stroke="#C84B31" strokeWidth="0.95" strokeOpacity="0.65" />
      {isTdp && <rect x={tdpX - 6} y={yOf(1) - 6} width="12" height="12" fill="none" stroke="#C84B31" strokeWidth="1" />}
      <rect x={tdpX - 3.5} y={yOf(1) - 3.5} width="7" height="7" fill="#C84B31" stroke="#FFFFFF" strokeWidth="1.1" />
      <text x={tdpX - 19} y="123" textAnchor="end" fill="#A63923" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        TDP-43 (42.0)
      </text>

      {/* Anchor 2: Aβ42 (46.4) on 100% plateau */}
      <line x1={abetaX} y1={yOf(1) + 4} x2={abetaX - 14} y2="146" stroke="#C84B31" strokeWidth="0.95" strokeOpacity="0.65" />
      {isAbeta && <rect x={abetaX - 6} y={yOf(1) - 6} width="12" height="12" fill="none" stroke="#C84B31" strokeWidth="1" />}
      <rect x={abetaX - 3.5} y={yOf(1) - 3.5} width="7" height="7" fill="#C84B31" stroke="#FFFFFF" strokeWidth="1.1" />
      <text x={abetaX - 18} y="149" textAnchor="end" fill="#A63923" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        Aβ42 (46.4)
      </text>

      {/* Anchor 3: α-Syn (71.8) on taper ramp — label placed cleanly upper-right with zero line overlap */}
      <line x1={synX + 3} y1={synY - 3} x2={synX + 21} y2="147" stroke="#1E6B52" strokeWidth="0.95" strokeOpacity="0.7" />
      {isSyn && <circle cx={synX} cy={synY} r="6.5" fill="none" stroke="#1E6B52" strokeWidth="1" />}
      <circle cx={synX} cy={synY} r="3.8" fill="#1E6B52" stroke="#FFFFFF" strokeWidth="1.2" />
      <text x={synX + 25} y="150" textAnchor="start" fill="#1E6B52" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        α-Syn (71.8)
      </text>

      {/* Anchor 4: 161 high-pLDDT assays diamond on 0% baseline */}
      <polygon
        points={`${foldedX},${yOf(0) - 4.5} ${foldedX + 4.5},${yOf(0)} ${foldedX},${yOf(0) + 4.5} ${foldedX - 4.5},${yOf(0)}`}
        fill="#2457C5"
        stroke="#FFFFFF"
        strokeWidth="1.1"
      />
      <text x={foldedX - 2} y="172" textAnchor="middle" fill="#2457C5" fontSize="9.0" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        161 high-pLDDT (≥85)
      </text>

      {/* Y-axis labels */}
      <text x="31" y={yOf(1) + 3.5} textAnchor="end" fill="#646E7D" fontSize="9.8" fontFamily="IBM Plex Mono, monospace">
        100%
      </text>
      <text x="31" y={yOf(0.5) + 3.5} textAnchor="end" fill="#646E7D" fontSize="9.8" fontFamily="IBM Plex Mono, monospace">
        50%
      </text>
      <text x="31" y={yOf(0) + 3.5} textAnchor="end" fill="#646E7D" fontSize="9.8" fontFamily="IBM Plex Mono, monospace">
        0%
      </text>

      {/* X-axis ticks */}
      <text x={xOf(0)} y="212" textAnchor="start" fill="#646E7D" fontSize="9.5" fontFamily="IBM Plex Mono, monospace">
        0
      </text>
      <text x={xOf(50)} y="212" textAnchor="middle" fill="#646E7D" fontSize="9.5" fontFamily="IBM Plex Mono, monospace">
        50 · Low
      </text>
      <text x={xOf(75)} y="212" textAnchor="middle" fill="#14181F" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        75 · Cutoff
      </text>
      <text x={xOf(100)} y="212" textAnchor="end" fill="#646E7D" fontSize="9.5" fontFamily="IBM Plex Mono, monospace">
        100 · High
      </text>
    </svg>
  );
}

export function AiFusionPanel({
  shortLabel,
  sequence,
  offset,
  af2MeanPlddt,
  csvText,
  demoCsv,
  fusionMode,
  onChangeCsv,
  onChangeFusionMode,
}: AiFusionPanelProps) {
  const fileRef = useRef<HTMLInputElement | null>(null);
  const [scoreColumnChoice, setScoreColumnChoice] = useState<{ headerKey: string; column: string }>({
    headerKey: '',
    column: '',
  });
  const [confidenceColumnChoice, setConfidenceColumnChoice] = useState<{
    headerKey: string;
    column: string;
  }>({
    headerKey: '',
    column: '',
  });

  const cleanedCsv = useMemo(
    () =>
      csvText
        .split(/\r?\n/)
        .filter((ln) => !ln.trim().startsWith('#'))
        .join('\n'),
    [csvText],
  );

  const headerKey = useMemo(() => {
    const firstNonEmpty = cleanedCsv
      .split(/\r?\n/)
      .map((ln) => ln.trim())
      .find((ln) => ln.length > 0);
    return firstNonEmpty ?? '';
  }, [cleanedCsv]);

  const activeScoreColumn =
    scoreColumnChoice.headerKey === headerKey ? scoreColumnChoice.column : '';
  const activeConfidenceColumn =
    confidenceColumnChoice.headerKey === headerKey ? confidenceColumnChoice.column : '';

  const computed = useMemo(() => {
    const parseOptions =
      activeScoreColumn || activeConfidenceColumn
        ? {
            ...(activeScoreColumn ? { scoreColumn: activeScoreColumn } : {}),
            ...(activeConfidenceColumn ? { confidenceColumn: activeConfidenceColumn } : {}),
          }
        : undefined;
    const parsed = parseFusionTable(cleanedCsv, parseOptions);
    if (parsed.rows.length === 0) {
      return {
        parsed,
        scored: [] as MutationScore[],
        plmScores: [] as number[],
        plddtScores: [] as Array<number | null>,
        plddtSources: [] as Array<'input' | 'preset_mean' | 'default_fallback' | 'unused'>,
        fusion: null as FusionResult | null,
        errors: parsed.errors,
        fallbackKind: null as 'preset_mean' | 'default_fallback' | null,
      };
    }

    const plmScores: number[] = [];
    const plddtScores: Array<number | null> = [];
    const plddtSources: Array<'input' | 'preset_mean' | 'default_fallback' | 'unused'> = [];
    const rowErrors: string[] = [...parsed.errors];
    const scored: MutationScore[] = [];
    let fallbackKind: 'preset_mean' | 'default_fallback' | null = null;

    for (const row of parsed.rows) {
      try {
        const [res] = scoreMutations(sequence, [row.mutant], { offset, validateWt: true });
        scored.push(res);
        plmScores.push(row.plmScore);
        if (fusionMode === 'ungated') {
          plddtScores.push(row.plddt);
          plddtSources.push('unused');
        } else if (row.plddt !== null) {
          plddtScores.push(row.plddt);
          plddtSources.push('input');
        } else if (af2MeanPlddt !== null) {
          plddtScores.push(af2MeanPlddt);
          plddtSources.push('preset_mean');
          fallbackKind = 'preset_mean';
        } else {
          plddtScores.push(85.0);
          plddtSources.push('default_fallback');
          fallbackKind = 'default_fallback';
        }
      } catch (err) {
        rowErrors.push(err instanceof Error ? err.message : String(err));
      }
    }

    if (scored.length === 0) {
      return {
        parsed,
        scored: [],
        plmScores: [],
        plddtScores: [],
        plddtSources: [],
        fusion: null,
        errors: rowErrors.length > 0 ? rowErrors : ['No valid mutations found for this sequence.'],
        fallbackKind: null as 'preset_mean' | 'default_fallback' | null,
      };
    }

    const thermoVals = scored.map((s) => s.score);
    const fusion =
      fusionMode === 'af2_gated'
        ? fuseAf2Gated(plmScores, thermoVals, plddtScores)
        : fusePlmScores(plmScores, thermoVals, { weight: 0.2 });

    return {
      parsed,
      scored,
      plmScores,
      plddtScores,
      plddtSources,
      fusion,
      errors: rowErrors,
      fallbackKind,
    };
  }, [cleanedCsv, activeScoreColumn, activeConfidenceColumn, sequence, offset, af2MeanPlddt, fusionMode]);

  const handleUpload = (e: ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = () => {
      if (typeof reader.result === 'string') onChangeCsv(reader.result);
    };
    reader.readAsText(file);
    e.target.value = '';
  };

  const handleDownloadFused = () => {
    if (!computed.fusion || !computed.plmScores || !computed.plddtScores) return;
    const csv = exportScoresToCsv(computed.scored, {
      plmScores: computed.plmScores,
      plddtScores: computed.plddtScores,
      plddtSources: computed.plddtSources,
      result: computed.fusion,
    });
    const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `thermoidp_${shortLabel.toLowerCase().replace(/[^a-z0-9]+/g, '_')}_fused.csv`;
    a.click();
    URL.revokeObjectURL(url);
  };

  return (
    <div className="fusion-panel">
      <h2 className="fusion-state-title">Boost AI models where confidence is low</h2>

      <div className="fusion-grid">
        <div className="plate">
          <div className="fusion-card-top">
            <span className="plate-title">1. Paste or upload AI scores</span>
            <div style={{ display: 'flex', gap: 8 }}>
              <button type="button" className="fusion-demo-btn" onClick={() => onChangeCsv(demoCsv)}>
                Load sample data
              </button>
              <button type="button" className="secondary-btn" onClick={() => fileRef.current?.click()}>
                Upload CSV ↑
              </button>
              <input
                ref={fileRef}
                type="file"
                accept=".csv,.tsv,.txt"
                onChange={handleUpload}
                style={{ display: 'none' }}
              />
            </div>
          </div>

          <textarea
            className="fusion-textarea"
            value={csvText}
            onChange={(e) => onChangeCsv(e.target.value)}
            spellCheck={false}
            aria-label="Paste AI model scores CSV"
          />

          {computed.parsed.candidateScoreColumns.length >= 2 && (
            <div
              className={`fusion-column-picker${!computed.parsed.selectedScoreColumn ? ' needs-selection' : ''}`}
            >
              <label htmlFor="fusion-score-column-select" className="fusion-column-label">
                AI prediction column
              </label>
              <select
                id="fusion-score-column-select"
                className="fusion-column-select mono"
                value={computed.parsed.selectedScoreColumn ?? ''}
                onChange={(e) =>
                  setScoreColumnChoice({ headerKey, column: e.target.value })
                }
                aria-label="Select AI prediction column"
              >
                <option value="">— Select one AI score column —</option>
                {computed.parsed.candidateScoreColumns.map((col, idx) => (
                  <option key={`${col}-${idx}`} value={col}>
                    {col}
                  </option>
                ))}
              </select>
            </div>
          )}

          {computed.parsed.candidateConfidenceColumns.length >= 2 && (
            <div
              className={`fusion-column-picker${!computed.parsed.selectedConfidenceColumn ? ' needs-selection' : ''}`}
            >
              <label htmlFor="fusion-confidence-column-select" className="fusion-column-label">
                Confidence / pLDDT column
              </label>
              <select
                id="fusion-confidence-column-select"
                className="fusion-column-select mono"
                value={computed.parsed.selectedConfidenceColumn ?? ''}
                onChange={(e) =>
                  setConfidenceColumnChoice({ headerKey, column: e.target.value })
                }
                aria-label="Select confidence or pLDDT column"
              >
                {!computed.parsed.selectedConfidenceColumn && (
                  <option value="">— Select one confidence column —</option>
                )}
                {computed.parsed.candidateConfidenceColumns.map((col, idx) => (
                  <option key={`${col}-${idx}`} value={col}>
                    {col}
                  </option>
                ))}
              </select>
            </div>
          )}

          <div className="fusion-mode-options vertical">
            <div className="fusion-option-row">
              <label className="fusion-radio">
                <input
                  type="radio"
                  name="fusion-mode"
                  checked={fusionMode === 'af2_gated'}
                  onChange={() => onChangeFusionMode('af2_gated')}
                />
                <span>Only adjust low-confidence sites</span>
              </label>
              <InfoTooltip
                ariaLabel="Explain AlphaFold confidence gating"
                align="left"
                content="Adds chemistry only where AlphaFold2 confidence (pLDDT) is under 75, using w = clip((75 − pLDDT)/25, 0, 1). At pLDDT ≥ 75, each variant keeps its own standardized AI score untouched (0% chemistry weight). In a mixed table, shifted low-confidence sites can still change relative order."
              />
            </div>
            <div className="fusion-option-row">
              <label className="fusion-radio">
                <input
                  type="radio"
                  name="fusion-mode"
                  checked={fusionMode === 'ungated'}
                  onChange={() => onChangeFusionMode('ungated')}
                />
                <span>Blend everywhere</span>
              </label>
              <InfoTooltip
                ariaLabel="Explain ungated sequence-only blend"
                align="left"
                content="Adds 20% chemistry weight at every site using z-scored values: z(AI) + 0.2·z(ThermoIDP). Works even without AlphaFold confidence scores."
              />
            </div>
          </div>

          {computed.errors.length > 0 && (
            <div className="inline-error" role="alert">
              {computed.errors.slice(0, 3).map((msg, idx) => (
                <div key={idx}>{msg}</div>
              ))}
              {computed.errors.length > 3 && (
                <div>…and {computed.errors.length - 3} more validation error(s).</div>
              )}
            </div>
          )}
        </div>

        <div className="plate gating-plate">
          <div className="fusion-card-top">
            <span className="plate-title plate-title-with-tip">
              2. How the confidence gate works
              <InfoTooltip
                ariaLabel="Explain automatic gating curve"
                align="left"
                content="pLDDT is AlphaFold2's 0–100 confidence score at each site. Low scores (< 50, often loose strands) get 100% chemistry weight. Scores from 50 to 75 fade smoothly to 0%. At ≥ 75, each variant keeps its own standardized AI score untouched (0% chemistry), though low-confidence shifts can still change relative order in a mixed table."
              />
            </span>
          </div>
          <div className="gating-svg-center">
            <StructuralTransitionGatingSvg meanPlddt={af2MeanPlddt} />
          </div>
        </div>
      </div>

      {(!computed.fusion || computed.scored.length === 0) && computed.errors.length === 0 && (
        <div className="empty-state-box">
          Paste or upload a CSV of AI mutation scores above, or click <strong>Load sample data</strong> to preview how
          confidence gating works.
        </div>
      )}

      {computed.fusion && computed.plmScores && computed.plddtScores && computed.scored.length > 0 && (
        <div>
          {fusionMode === 'af2_gated' && computed.fallbackKind !== null && (
            <div className="polarity-banner" style={{ marginBottom: 10 }}>
              {computed.fallbackKind === 'preset_mean' && af2MeanPlddt !== null ? (
                <>
                  <strong>Using fallback confidence:</strong> Your table has no pLDDT column, so gating uses the{' '}
                  {shortLabel} average (<span className="mono">{af2MeanPlddt.toFixed(1)}</span>) instead of per-site
                  AlphaFold2 scores.
                </>
              ) : (
                <>
                  <strong>Using fallback confidence:</strong> Your table has no pLDDT column, so gating uses a safe
                  default (<span className="mono">85.0</span>, not AlphaFold2). That sets chemistry weight to{' '}
                  <span className="mono">0%</span> while keeping z-scored AI values.
                </>
              )}
            </div>
          )}

          <div className="fusion-meta-row">
            <span>
              <strong className="mono">{computed.scored.length}</strong> mutations combined
              {computed.parsed.selectedScoreColumn ? (
                <>
                  {' '}· AI column <strong className="mono">{computed.parsed.selectedScoreColumn}</strong>
                </>
              ) : null}
              {fusionMode === 'af2_gated' && computed.parsed.selectedConfidenceColumn ? (
                <>
                  {' '}· confidence <strong className="mono">{computed.parsed.selectedConfidenceColumn}</strong>
                </>
              ) : null}{' '}
              · sign match <strong className="mono">r = {formatSigned(computed.fusion.r_bt, 3)}</strong> ·{' '}
              <strong className="mono">{computed.fusion.n_untouched_variants}</strong> high-pLDDT sites (≥75) at 0%
              physics weight
            </span>
            <button type="button" className="secondary-btn" onClick={handleDownloadFused}>
              Download combined CSV ↓
            </button>
          </div>

          <div className="results-table-wrap fusion-results-table-wrap">
            <table className="results-table">
              <thead>
                <tr>
                  <th>Mutation</th>
                  <th className="num">
                    {computed.parsed.selectedScoreColumn
                      ? `AI score (${computed.parsed.selectedScoreColumn})`
                      : 'AI score'}
                  </th>
                  <th className="num">
                    Chemistry <span style={{ textTransform: 'none' }}>(ΔF)</span>
                  </th>
                  <th className="num">
                    {fusionMode === 'ungated'
                      ? 'Confidence (unused)'
                      : computed.fallbackKind === null
                        ? computed.parsed.selectedConfidenceColumn
                          ? `Input pLDDT (${computed.parsed.selectedConfidenceColumn})`
                          : 'Input pLDDT (confidence)'
                        : 'Confidence (fallback)'}
                  </th>
                  <th className="num">Chemistry weight</th>
                  <th className="num">Combined score (z)</th>
                </tr>
              </thead>
              <tbody>
                {computed.scored.map((r, i) => {
                  const gate = computed.fusion!.gate_weights[i];
                  const fusedVal = computed.fusion!.scores[i];
                  const plddtVal = computed.plddtScores![i];
                  const plddtSource = computed.plddtSources![i];
                  let confidenceCell = '—';
                  if (fusionMode === 'af2_gated') {
                    if (plddtSource === 'input' && plddtVal !== null) {
                      confidenceCell = plddtVal.toFixed(1);
                    } else if (plddtSource === 'preset_mean' && plddtVal !== null) {
                      confidenceCell = `${plddtVal.toFixed(1)} (preset mean fallback)`;
                    } else {
                      confidenceCell = '85.0 (default fallback)';
                    }
                  }
                  return (
                    <tr key={`${r.mutant}-${i}`} className="result-row" style={{ cursor: 'default' }}>
                      <td>
                        <span className="mut-code">{r.mutant}</span>
                      </td>
                      <td className="num mono-cell">{formatSigned(computed.plmScores![i], 3)}</td>
                      <td className="num mono-cell" style={{ color: r.score >= 0 ? '#A63923' : '#2457C5' }}>
                        {formatSigned(r.score, 2)}
                      </td>
                      <td
                        className="num mono-cell"
                        style={plddtSource !== 'input' && fusionMode === 'af2_gated' ? { color: '#7A5218' } : undefined}
                      >
                        {confidenceCell}
                      </td>
                      <td className="num mono-cell" style={{ color: gate > 0 ? '#16735B' : '#646E7D' }}>
                        {Math.round(gate * 100)}%
                      </td>
                      <td className="num">
                        <span
                          className={`score-val ${fusedVal > 0.0005 ? 'pos' : fusedVal < -0.0005 ? 'neg' : 'zero'}`}
                        >
                          {formatSigned(fusedVal, 3)}
                        </span>
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>

          {/* Mobile Stacked Fusion Cards (visible < 640px) */}
          <div className="mobile-fusion-list">
            {computed.scored.map((r, i) => {
              const gate = computed.fusion!.gate_weights[i];
              const fusedVal = computed.fusion!.scores[i];
              const plddtVal = computed.plddtScores![i];
              const plddtSource = computed.plddtSources![i];
              let confShort = 'unused';
              if (fusionMode === 'af2_gated') {
                if (plddtSource === 'input' && plddtVal !== null) {
                  confShort = `pLDDT ${plddtVal.toFixed(1)}`;
                } else if (plddtSource === 'preset_mean' && plddtVal !== null) {
                  confShort = `pLDDT ${plddtVal.toFixed(1)} (fallback)`;
                } else {
                  confShort = 'pLDDT 85.0 (fallback)';
                }
              }
              return (
                <div key={`m-${r.mutant}-${i}`} className="mobile-result-card">
                  <div className="mobile-result-top">
                    <span className="mut-code">{r.mutant}</span>
                    <span
                      className={`score-val ${fusedVal > 0.0005 ? 'pos' : fusedVal < -0.0005 ? 'neg' : 'zero'}`}
                    >
                      z {formatSigned(fusedVal, 3)}
                    </span>
                  </div>
                  <div className="mobile-fusion-stats mono">
                    <span>AI {formatSigned(computed.plmScores![i], 2)}</span>
                    <span style={{ color: r.score >= 0 ? '#A63923' : '#2457C5' }}>
                      Chem {formatSigned(r.score, 2)}
                    </span>
                    <span style={{ color: gate > 0 ? '#16735B' : '#646E7D' }}>
                      {confShort} · {Math.round(gate * 100)}% wt
                    </span>
                  </div>
                </div>
              );
            })}
          </div>
        </div>
      )}
    </div>
  );
}
