import { AMYLOID_BARS, GATED_FUSION_ROWS, UNGATED_FUSION_ROWS } from '../engine/presets.ts';
import { FixedFoldRegimeSvg, FlexibleStrandRegimeSvg } from './Icons.tsx';
import { InfoTooltip } from './InfoTooltip.tsx';

export function BenchmarksSection() {
  return (
    <section id="how-it-works" className="band-section">
      <div className="container">
        <div className="section-header-row" style={{ alignItems: 'flex-end' }}>
          <div>
            <h2 className="section-title">Why pair chemistry with AI protein models?</h2>
            <p className="section-subcopy">
              Tested across all 217 ProteinGym v1.3 mutation studies (2,465,767 mutations) in 88.6 seconds on one CPU.
            </p>
          </div>
          <span className="section-verdigris section-verdigris-tip">
            <span>6/6 positive shifts · 3/6 CIs &gt; 0</span>
            <InfoTooltip
              ariaLabel="Explain bootstrap confidence intervals"
              align="right"
              content="With pLDDT-gated blending across all 217 ProteinGym v1.3 studies (5,000 grouped bootstraps), all 6 AI baselines show positive point shifts. Grouped 95% CIs stay strictly above zero for 3/6 (ESMC-600M, GEMME, ESM2-650M) and cross zero for 3/6 (VenusREM, ProSST-2048, VespaG)."
            />
          </span>
        </div>

        {/* Two Illustrated Regime Cards (Crisp plain English + technical info tooltips) */}
        <div className="regime-grid">
          <div className="regime-card-v2 folded">
            <FixedFoldRegimeSvg />
            <div className="regime-card-v2-body">
              <h3 className="regime-title">AI leads on solid 3D shapes</h3>
              <p className="regime-copy">
                AI models shine on solid 3D folds. At high AlphaFold2 confidence (pLDDT ≥ 75), each variant keeps its
                own standardized AI score untouched (0% chemistry weight added). Chemistry only adjusts low-confidence
                sites. In a mixed table, those shifted sites can still change relative{' '}
                <span style={{ whiteSpace: 'nowrap' }}>
                  order.{' '}
                  <InfoTooltip
                    ariaLabel="Technical details for high-confidence sites"
                    align="left"
                    content="At pLDDT ≥ 75, ThermoIDP adds 0% chemistry weight so each site keeps its own standardized AI score (z-score) fixed. Low-confidence sites (< 75) still shift, so relative order can change in a mixed table (Δ|ρ| = −0.0003 across 161 high-confidence studies with mean pLDDT ≥ 85)."
                  />
                </span>
              </p>
            </div>
          </div>

          <div className="regime-card-v2 flexible">
            <FlexibleStrandRegimeSvg />
            <div className="regime-card-v2-body">
              <h3 className="regime-title">Chemistry helps on loose strands</h3>
              <p className="regime-copy">
                Loose strands have no fixed fold, so AI models often guess poorly. ThermoIDP ranks #1 of 97 on the 3
                amyloid benchmarks. Across all 217 tests, all 6 AI baselines show positive point shifts. Three of 6
                have grouped 95% CIs strictly above zero (ESMC-600M, GEMME, ESM2-650M); the other 3 cross{' '}
                <span style={{ whiteSpace: 'nowrap' }}>
                  zero.{' '}
                  <InfoTooltip
                    ariaLabel="Scope and statistical interval details"
                    align="right"
                    content="'#1 of 97' applies strictly to the 3 disordered amyloid benchmarks (Aβ42, TDP-43, α-Synuclein; mean |ρ|). Across all 217 studies, standalone ThermoIDP averages +0.1254. Under pLDDT-gated fusion, all 6 AI baselines show positive point shifts: grouped 95% CIs are strictly > 0 for 3/6 (ESMC-600M, GEMME, ESM2-650M) and cross zero for 3/6 (VenusREM, ProSST-2048, VespaG)."
                  />
                </span>
              </p>
            </div>
          </div>
        </div>

        {/* Verified Amyloid-3 Bar Chart + 217-Assay AI Fusion Table */}
        <div id="benchmarks" className="bench-grid">
          <div className="plate bench-card">
            <div className="bench-card-header">
              <h3 className="bench-card-title">
                Amyloid clumping benchmarks (3 studies)
                <InfoTooltip
                  ariaLabel="Explain amyloid clumping accuracy"
                  align="left"
                  content="Mean sign-invariant Spearman |ρ| strictly on the 3 ProteinGym v1.3 disordered amyloid benchmarks: Amyloid-β42 (A4_HUMAN, +0.475), TDP-43 (TADBP_HUMAN, −0.724), and α-Synuclein (SYUA_HUMAN, +0.513). '#1 of 97' applies strictly to these 3 benchmarks (all-217 standalone average is +0.1254). The '+ 3D sim' row adds offline CALVADOS-2 polymer simulation."
                />
              </h3>
              <span className="plate-meta">#1 of 97 (3 amyloid studies)</span>
            </div>

            <div className="bench-bar-list">
              {AMYLOID_BARS.map((d) => {
                const widthPct = Math.min(100, (d.value / 0.6) * 100);
                return (
                  <div key={d.label} className="bench-bar-row">
                    <div>
                      <div className={`bench-bar-name${d.isBold ? ' bold' : ''}`}>{d.label}</div>
                      <div className="bench-bar-sub">{d.sublabel}</div>
                    </div>
                    <div className="bench-bar-track">
                      <div
                        className="bench-bar-fill"
                        style={{ width: `${widthPct.toFixed(1)}%`, background: d.barColor }}
                      />
                    </div>
                    <div className="bench-bar-val" style={{ color: d.valueColor }}>
                      {d.value.toFixed(4)}
                    </div>
                  </div>
                );
              })}
            </div>

            <div className="bench-axis-row">
              <span>Accuracy |ρ| (higher = better)</span>
              <div className="bench-axis-ticks">
                <span>0</span>
                <span>0.30</span>
                <span>0.60</span>
              </div>
              <span />
            </div>

            <div className="bench-summary-strip">
              <div className="bench-pill-row">
                <span className="bench-pill mono">Aβ42: +0.475</span>
                <span className="bench-pill mono">TDP-43: −0.724*</span>
                <span className="bench-pill mono">α-Syn: +0.513</span>
              </div>
              <p className="bench-strip-note">
                Ranks #1 of 97 strictly on these 3 disordered amyloid benchmarks (all-217 standalone average:{' '}
                <span className="mono">+0.1254</span>). *TDP-43 clumping protects yeast cells, flipping the sign.
              </p>
            </div>
          </div>

          <div className="plate bench-card">
            <div className="bench-card-header">
              <h3 className="bench-card-title">Adding ThermoIDP to AI models (217 studies)</h3>
              <span className="plate-meta">5,000 bootstraps</span>
            </div>

            <div className="fusion-subhead">
              <span className="fusion-subhead-title">
                Sequence-only blend (no AlphaFold needed)
                <InfoTooltip
                  ariaLabel="Explain sequence-only AI model fusion"
                  align="left"
                  content="Simple ungated blend of z-scored predictions: z(AI) + 0.2·z(ThermoIDP). Uses sequence alone, with zero training on mutation lab data and no 3D structures. Values in parentheses (like 5.5σ) are paired 5,000-bootstrap z-scores."
                />
              </span>
            </div>

            <div style={{ overflowX: 'auto' }}>
              <table className="compact-table">
                <thead>
                  <tr>
                    <th>AI model</th>
                    <th>All 217 studies</th>
                    <th>Gain</th>
                    <th className="num hide-mobile-col">Studies won</th>
                    <th className="num hide-mobile-col">
                      <span style={{ display: 'inline-flex', alignItems: 'center', gap: 4 }}>
                        <span>Stability studies</span>
                        <InfoTooltip
                          ariaLabel="Explain Stability studies column"
                          align="right"
                          content="Accuracy gain (Δρ) on the ProteinGym protein-stability subset, separate from the 5,000-bootstrap z-scores shown in Gain."
                        />
                      </span>
                    </th>
                  </tr>
                </thead>
                <tbody>
                  {UNGATED_FUSION_ROWS.map((r) => (
                    <tr key={r.model}>
                      <td style={{ fontWeight: 600 }}>{r.model}</td>
                      <td className="mono">
                        <span className="muted-num">{r.before}</span> → <strong>{r.after}</strong>
                      </td>
                      <td className="mono gain-green">
                        {r.gain} {r.sig}
                      </td>
                      <td className="num mono hide-mobile-col">{r.won}</td>
                      <td className="num mono gain-green hide-mobile-col">{r.stability}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>

            <div className="fusion-subhead fusion-subhead-spaced">
              <span className="fusion-subhead-title">
                Confidence-gated blend (all 6 tested AI models)
                <InfoTooltip
                  ariaLabel="Explain structure-aware AI model fusion"
                  align="left"
                  content="Adds chemistry only where AlphaFold2 confidence (pLDDT) is under 75. Each variant at pLDDT ≥ 75 keeps its own standardized AI score untouched (0% chemistry weight), though shifted low-confidence sites can still change relative order in a mixed table. Across all 217 tests, all 6 baselines show positive point shifts: grouped 95% CIs are strictly > 0 for 3/6 (ESMC-600M, GEMME, ESM2-650M) and cross zero for 3/6 (VenusREM, ProSST-2048, VespaG)."
                />
              </span>
            </div>

            <div style={{ overflowX: 'auto' }}>
              <table className="compact-table">
                <thead>
                  <tr>
                    <th>AI model</th>
                    <th>All 217 studies</th>
                    <th>3 amyloid studies</th>
                    <th className="num hide-mobile-col">pLDDT &lt;70</th>
                    <th className="num hide-mobile-col">pLDDT ≥85</th>
                  </tr>
                </thead>
                <tbody>
                  {GATED_FUSION_ROWS.map((r) => (
                    <tr key={r.model}>
                      <td style={{ fontWeight: 600 }}>{r.model}</td>
                      <td className="mono">
                        <span className="muted-num">{r.allBefore}</span> →{' '}
                        <span className="gain-green">{r.allAfter}</span>
                      </td>
                      <td className="mono">
                        <span className="muted-num">{r.amyBefore}</span> →{' '}
                        <span className="gain-copper">{r.amyAfter}</span>
                      </td>
                      <td className="num mono gain-green hide-mobile-col">{r.flexible}</td>
                      <td className="num mono muted-num hide-mobile-col">{r.folded}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>

            <details className="tech-details-inline">
              <summary className="tech-details-summary">
                <span>Technical details &amp; confidence intervals (3/6 strictly &gt; 0)</span>
                <svg
                  className="tech-details-chevron"
                  width="12"
                  height="12"
                  viewBox="0 0 12 12"
                  fill="none"
                  aria-hidden="true"
                >
                  <path
                    d="M2.5 4.25L6 7.75L9.5 4.25"
                    stroke="currentColor"
                    strokeWidth="1.4"
                    strokeLinecap="round"
                    strokeLinejoin="round"
                  />
                </svg>
              </summary>
              <p className="tech-details-body">
                Across all 217 studies, all 6 pLDDT-gated blends show positive point shifts. Grouped 95% CIs (5,000
                draws) stay strictly above zero for 3/6 (<span className="mono">ESMC-600M</span>,{' '}
                <span className="mono">GEMME</span>, <span className="mono">ESM2-650M</span>) and cross zero for 3/6 (
                <span className="mono">VenusREM</span>, <span className="mono">ProSST-2048</span>,{' '}
                <span className="mono">VespaG</span>) because only 15 of 217 studies (&lt;7%) have mutated-site mean
                pLDDT &lt; 75. At pLDDT ≥ 75, each variant keeps its own standardized AI score untouched (0% chemistry
                weight), while chemistry adjusts only low-confidence sites (which can still change relative order in a
                mixed table). *<span className="mono">VenusREM</span> ranks #2 overall on ProteinGym v1.3 (
                <span className="mono">0.5182</span>, tied at <span className="mono">0.518</span> with #1 AIDO
                Protein-RAG 16B).
              </p>
            </details>
          </div>
        </div>
      </div>
    </section>
  );
}
