import { Fragment, useState } from 'react';
import type { MutationScore } from '../engine/thermoidp.ts';
import {
  explainMutationPlain,
  formatChargeDelta,
  formatSigned,
  interpretScorePlain,
} from '../engine/utils.ts';
import { EffectArrow } from './Icons.tsx';
import { InfoTooltip } from './InfoTooltip.tsx';

interface ResultsTableProps {
  results: MutationScore[];
  mutationContexts: Record<string, { subtitle: string; explanation: string; shortExplanation: string }>;
  showFullChemistry: boolean;
  copiedPython: boolean;
  onCopyPython: () => void;
  onDownloadCsv: () => void;
}

function DivergingBar({ score }: { score: number }) {
  const clamped = Math.max(-3.0, Math.min(3.0, score));
  const half = 58;
  const barW = Math.max(Math.abs(clamped) > 0.02 ? 3 : 0, (Math.abs(clamped) / 3.0) * (half - 3));
  const x = clamped >= 0 ? half : half - barW;
  const fill = clamped >= 0 ? '#C84B31' : '#2457C5';
  return (
    <svg width="116" height="14" viewBox="0 0 116 14" aria-hidden="true" style={{ display: 'block', flexShrink: 0 }}>
      <line x1={half} y1="1" x2={half} y2="13" stroke="#C7C4B8" strokeWidth="1" />
      {barW > 0 && <rect x={x} y="3.5" width={barW} height="7" fill={fill} />}
    </svg>
  );
}

export function ResultsTable({
  results,
  mutationContexts,
  showFullChemistry,
  copiedPython,
  onCopyPython,
  onDownloadCsv,
}: ResultsTableProps) {
  const [expandedRow, setExpandedRow] = useState<string | null>(null);

  const colSpan = showFullChemistry ? 8 : 4;

  return (
    <div>
      {results.length === 0 ? (
        <div className="empty-state-box">
          Enter one or more mutations above (like <span className="mono">E22G</span> or{' '}
          <span className="mono">F19P</span>), or click a preset button to score them.
        </div>
      ) : (
        <>
          {/* Desktop Progressive-Disclosure Flat Hairline Table directly on rag-paper ground */}
          <div className="results-table-wrap chemistry-results-table-wrap">
            <table className="results-table">
              <thead>
                <tr>
                  <th style={{ width: '21%' }}>Mutation</th>
                  <th style={{ width: showFullChemistry ? '20%' : '25%' }}>
                    Clumping shift <span style={{ textTransform: 'none' }}>(kcal/mol)</span>{' '}
                    <InfoTooltip
                      ariaLabel="Explain clumping shift score"
                      title="Clumping shift (ΔF, kcal/mol)"
                      align="left"
                      content="Estimated shift in clumping energy from basic amino-acid chemistry (stickiness, helix tendency, and electric charge). Positive (+) means more clumping. Negative (−) means less clumping."
                    />
                  </th>
                  <th>What it does</th>
                  {showFullChemistry && (
                    <>
                      <th className="num">
                        Stickiness <span style={{ textTransform: 'none' }}>(β)</span>
                      </th>
                      <th className="num">
                        Helix <span style={{ textTransform: 'none' }}>(α)</span>
                      </th>
                      <th className="num">Charge</th>
                      <th className="num">
                        <span style={{ textTransform: 'none' }}>Δq</span>
                      </th>
                    </>
                  )}
                  <th className="num" style={{ width: 92 }}>
                    Energy
                  </th>
                </tr>
              </thead>
              <tbody>
                {results.map((r) => {
                  const eff = interpretScorePlain(r.score);
                  const plain = explainMutationPlain(r, mutationContexts);
                  const valClass = r.score > 0.005 ? 'pos' : r.score < -0.005 ? 'neg' : 'zero';
                  const isOpen = expandedRow === r.mutant;
                  return (
                    <Fragment key={r.mutant}>
                      <tr
                        className="result-row"
                        onClick={() => setExpandedRow(isOpen ? null : r.mutant)}
                      >
                        <td>
                          <span className="mut-code">{r.mutant}</span>
                          <span className="mut-context">{plain.subtitle}</span>
                        </td>
                        <td>
                          <div className="score-cell-inner">
                            <span className={`score-val ${valClass}`}>{formatSigned(r.score, 2)}</span>
                            <DivergingBar score={r.score} />
                          </div>
                        </td>
                        <td>
                          <div className="what-it-does-cell">
                            <span className={`effect-cell ${eff.direction}`}>
                              <EffectArrow direction={eff.direction} />
                              {eff.label}
                            </span>
                            <span className="what-explanation">{plain.explanation}</span>
                          </div>
                        </td>
                        {showFullChemistry && (
                          <>
                            <td className="num mono-cell">{formatSigned(r.d_phi_mix_beta, 3)}</td>
                            <td className="num mono-cell">{formatSigned(r.d_phi_amph_alpha, 3)}</td>
                            <td className="num mono-cell">{formatSigned(r.d_neg_core_elec, 3)}</td>
                            <td className="num mono-cell">{formatChargeDelta(r.breakdown.delta_charge)}</td>
                          </>
                        )}
                        <td className="num">
                          <button
                            type="button"
                            className="details-link-btn"
                            aria-expanded={isOpen}
                            onClick={(e) => {
                              e.stopPropagation();
                              setExpandedRow(isOpen ? null : r.mutant);
                            }}
                          >
                            {isOpen ? 'Hide −' : 'Details +'}
                          </button>
                        </td>
                      </tr>
                      {isOpen && (
                        <tr className="detail-row">
                          <td colSpan={colSpan}>
                            <div className="detail-grid">
                              <span className="detail-item">
                                Exact ΔF:
                                <strong>{formatSigned(r.score, 3)} kcal/mol</strong>
                              </span>
                              <span className="detail-item">
                                Sheet stickiness (ΔΦ<sub>β</sub>):
                                <strong>{formatSigned(r.d_phi_mix_beta, 3)}</strong>
                              </span>
                              <span className="detail-item">
                                Helix tendency (ΔΦ<sub>α</sub>):
                                <strong>{formatSigned(r.d_phi_amph_alpha, 3)}</strong>
                              </span>
                              <span className="detail-item">
                                Charge barrier (−ΔG<sub>elec</sub>):
                                <strong>{formatSigned(r.d_neg_core_elec, 3)}</strong>
                              </span>
                              <span className="detail-item">
                                Δq:
                                <strong>{formatChargeDelta(r.breakdown.delta_charge)}</strong>
                              </span>
                              <span className="detail-item">
                                Octanol / Kyte–Doolittle:
                                <strong>
                                  {formatSigned(r.breakdown.octanol_transfer_kcal, 2)} /{' '}
                                  {formatSigned(r.breakdown.hydropathy_kd_kcal, 2)}
                                </strong>
                              </span>
                              <span className="detail-item">
                                Proline bend penalty:
                                <strong>{formatSigned(r.breakdown.proline_penalty_kcal, 2)}</strong>
                              </span>
                            </div>
                          </td>
                        </tr>
                      )}
                    </Fragment>
                  );
                })}
              </tbody>
            </table>
          </div>

          {/* Mobile Stacked Plain-English Rows */}
          <div className="mobile-results-list">
            {results.map((r) => {
              const eff = interpretScorePlain(r.score);
              const plain = explainMutationPlain(r, mutationContexts);
              const valClass = r.score > 0.005 ? 'pos' : r.score < -0.005 ? 'neg' : 'zero';
              return (
                <div key={r.mutant} className="mobile-result-card">
                  <div className="mobile-result-top">
                    <div>
                      <span className="mut-code" style={{ display: 'inline', marginRight: 7 }}>
                        {r.mutant}
                      </span>
                      <span className="mut-context" style={{ display: 'inline' }}>
                        {plain.subtitle}
                      </span>
                    </div>
                    <span className={`score-val ${valClass}`} style={{ textAlign: 'right' }}>
                      {formatSigned(r.score, 2)}
                    </span>
                  </div>
                  <div className="mobile-result-bottom">
                    <span className="mobile-plain-reason">{plain.shortExplanation}</span>
                    <span className={`effect-cell ${eff.direction}`} style={{ fontSize: 12 }}>
                      <EffectArrow direction={eff.direction} />
                      {eff.shortLabel}
                    </span>
                  </div>
                </div>
              );
            })}
          </div>
        </>
      )}

      <div className="table-footer">
        <InfoTooltip
          triggerText="How to read scores"
          ariaLabel="How to read scores"
          align="left"
          content="Positive orange scores (+kcal/mol) mean a mutation pushes strands to clump more. Negative blue scores (−kcal/mol) mean it keeps strands apart. Everything runs locally on your device."
        />
        <div className="table-footer-actions">
          <button type="button" className="copy-py-link" onClick={onDownloadCsv} disabled={results.length === 0}>
            Download CSV ↓
          </button>
          <button
            type="button"
            className="copy-py-link desktop-only-inline-flex"
            onClick={onCopyPython}
            disabled={results.length === 0}
          >
            {copiedPython ? 'Copied Python code ✓' : 'Copy Python code →'}
          </button>
        </div>
      </div>
    </div>
  );
}
