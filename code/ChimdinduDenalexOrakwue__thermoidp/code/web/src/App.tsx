import { useMemo, useState } from 'react';
import {
  cleanSequence,
  evaluateWT,
  scoreMutations,
  type MutationScore,
  type WTMacrostateSummary,
} from './engine/thermoidp.ts';
import { PRESETS, type PresetOption } from './engine/presets.ts';
import { exportScoresToCsv, generatePythonSnippet, parseMutationList } from './engine/utils.ts';
import { AiFusionPanel } from './components/AiFusionPanel.tsx';
import { BenchmarksSection } from './components/BenchmarksSection.tsx';
import { FullScanHeatmap } from './components/FullScanHeatmap.tsx';
import {
  GitHubIcon,
  HeroLithographDesktop,
  HeroLithographMobile,
  ThermoEmblem,
} from './components/Icons.tsx';
import { InfoTooltip } from './components/InfoTooltip.tsx';
import { PythonSdkSection } from './components/PythonSdkSection.tsx';
import { ReferenceDrawersAndFooter } from './components/ReferenceDrawers.tsx';
import { ResultsTable } from './components/ResultsTable.tsx';
import { SequenceHotspotPlate } from './components/SequenceHotspotPlate.tsx';

type PresetChoice = PresetOption['id'] | 'CUSTOM';
type WorkbenchMode = 'chemistry' | 'fusion';

const PRESET_LIST: PresetOption[] = [PRESETS.A4_HUMAN, PRESETS.TADBP_HUMAN, PRESETS.SYUA_HUMAN];

function getInitialQuery() {
  if (typeof window === 'undefined') {
    return { preset: 'A4_HUMAN' as PresetChoice, mode: 'chemistry' as WorkbenchMode, scan: false };
  }
  const q = new URLSearchParams(window.location.search);
  const p = q.get('preset');
  const preset: PresetChoice =
    p === 'TADBP_HUMAN' || p === 'SYUA_HUMAN' || p === 'A4_HUMAN' || p === 'CUSTOM' ? p : 'A4_HUMAN';
  const mode: WorkbenchMode = q.get('mode') === 'fusion' ? 'fusion' : 'chemistry';
  const scan = q.get('scan') === '1' || q.get('scan') === 'true';
  return { preset, mode, scan };
}

export default function App() {
  const initial = useMemo(() => getInitialQuery(), []);
  const [selectedPreset, setSelectedPreset] = useState<PresetChoice>(initial.preset);
  const [workbenchMode, setWorkbenchMode] = useState<WorkbenchMode>(initial.mode);
  const [showHeatmap, setShowHeatmap] = useState(initial.scan);
  const [showFullChemistry, setShowFullChemistry] = useState(false);

  const [customFasta, setCustomFasta] = useState(
    '>Custom_IDP\nDAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA',
  );
  const [customOffset, setCustomOffset] = useState(1);

  const initPresetObj = initial.preset !== 'CUSTOM' ? PRESETS[initial.preset] : PRESETS.A4_HUMAN;
  const [mutationInput, setMutationInput] = useState(initPresetObj.defaultMutations);
  const [fusionCsv, setFusionCsv] = useState(initPresetObj.demoFusionCsv);
  const [fusionMode, setFusionMode] = useState<'af2_gated' | 'ungated'>('af2_gated');
  const [copiedPython, setCopiedPython] = useState(false);

  const activePreset: PresetOption | null =
    selectedPreset === 'CUSTOM' ? null : PRESETS[selectedPreset];

  const seqState = useMemo(() => {
    if (activePreset) {
      return {
        sequence: activePreset.sequence,
        offset: activePreset.offset,
        error: null as string | null,
      };
    }
    try {
      const cleaned = cleanSequence(customFasta);
      if (cleaned.length < 13) {
        return {
          sequence: null,
          offset: customOffset,
          error: `Sequence has ${cleaned.length} building blocks — enter at least 13 amino acids.`,
        };
      }
      return { sequence: cleaned, offset: customOffset, error: null as string | null };
    } catch (err) {
      return {
        sequence: null,
        offset: customOffset,
        error: err instanceof Error ? err.message : 'Invalid FASTA sequence.',
      };
    }
  }, [activePreset, customFasta, customOffset]);

  const wtSummary: WTMacrostateSummary | null = useMemo(() => {
    if (!seqState.sequence) return null;
    return evaluateWT(seqState.sequence);
  }, [seqState.sequence]);

  const scoringState = useMemo(() => {
    if (!seqState.sequence) {
      return {
        results: [] as MutationScore[],
        error: null as string | null,
      };
    }
    const parsedMuts = parseMutationList(mutationInput);
    if (parsedMuts.length === 0) {
      return { results: [], error: null };
    }
    const validResults: MutationScore[] = [];
    const errors: string[] = [];
    for (const mut of parsedMuts) {
      try {
        const [scored] = scoreMutations(seqState.sequence, [mut], {
          mode: 'zs_additive',
          offset: seqState.offset,
          validateWt: true,
        });
        validResults.push(scored);
      } catch (err) {
        errors.push(err instanceof Error ? err.message : String(err));
      }
    }
    return {
      results: validResults,
      error: errors[0] ?? null,
    };
  }, [seqState.sequence, seqState.offset, mutationInput]);

  const handleSelectPreset = (choice: PresetChoice) => {
    setSelectedPreset(choice);
    if (choice !== 'CUSTOM') {
      const p = PRESETS[choice];
      setMutationInput(p.defaultMutations);
      setFusionCsv(p.demoFusionCsv);
    }
  };

  const handleQuickAddMutation = (mut: string) => {
    const existing = parseMutationList(mutationInput);
    if (!existing.includes(mut)) {
      setMutationInput(existing.length > 0 ? `${existing.join(', ')}, ${mut}` : mut);
    }
  };

  const handleDownloadCsv = () => {
    if (scoringState.results.length === 0) return;
    const csv = exportScoresToCsv(scoringState.results, null);
    const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    const tag = activePreset ? activePreset.id.toLowerCase() : 'custom';
    a.download = `thermoidp_${tag}_scores.csv`;
    a.click();
    URL.revokeObjectURL(url);
  };

  const handleCopyPython = () => {
    if (!seqState.sequence) return;
    const snippet = generatePythonSnippet({
      presetId: activePreset?.id ?? null,
      sequence: seqState.sequence,
      mutations: scoringState.results.map((r) => r.mutant),
      mode: 'zs_additive',
      offset: seqState.offset,
      scanAll: showHeatmap,
      fusionMode: workbenchMode === 'fusion' ? fusionMode : 'none',
    });
    navigator.clipboard?.writeText(snippet).catch(() => {});
    setCopiedPython(true);
    window.setTimeout(() => setCopiedPython(false), 1800);
  };

  const handleToggleHeatmap = () => {
    setShowHeatmap((prev) => {
      const next = !prev;
      if (next) {
        window.setTimeout(() => {
          document.getElementById('heatmap-scan')?.scrollIntoView({ behavior: 'smooth', block: 'start' });
        }, 50);
      }
      return next;
    });
  };

  const proteinName = activePreset ? activePreset.name : 'Custom protein';
  const shortLabel = activePreset ? activePreset.shortLabel : 'Custom';
  const totalSingles = seqState.sequence ? 19 * seqState.sequence.length : 0;

  return (
    <div className="page-shell">
      {/* Header (60px, ZERO PR references) */}
      <header className="site-header">
        <div className="container header-inner">
          <div className="header-left">
            <a href="#top" className="brand-link">
              <ThermoEmblem />
              <span>ThermoIDP.</span>
            </a>

            <nav className="nav-links" aria-label="Primary navigation">
              <a href="#try-scorer" className="nav-link active">
                Scorer
              </a>
              <a href="#how-it-works" className="nav-link">
                How it works
              </a>
              <a href="#benchmarks" className="nav-link">
                Benchmarks
              </a>
              <a href="#python" className="nav-link">
                Python
              </a>
              <a
                href="https://doi.org/10.5281/zenodo.24708774"
                target="_blank"
                rel="noreferrer"
                className="nav-link"
              >
                Paper
              </a>
            </nav>
          </div>

          <div className="header-right">
            <a
              href="https://github.com/ChimdinduDenalexOrakwue/thermoidp"
              target="_blank"
              rel="noreferrer"
              className="header-ext"
            >
              <GitHubIcon />
              <span>GitHub</span>
            </a>
          </div>

          <div className="mobile-header-links">
            <a href="https://doi.org/10.5281/zenodo.24708774" target="_blank" rel="noreferrer">
              Paper
            </a>
            <a
              href="https://github.com/ChimdinduDenalexOrakwue/thermoidp"
              target="_blank"
              rel="noreferrer"
              className="header-ext"
            >
              <GitHubIcon />
              <span>GitHub</span>
            </a>
          </div>
        </div>
      </header>

      <main id="top">
        {/* Serene Visual Hero (Zero Info Overload on First Load) */}
        <section className="hero-v2-section">
          <div className="container">
            <div className="hero-v2-grid">
              <div className="hero-v2-left">
                <p className="hero-kicker">Free, open-source protein scorer · runs in your browser</p>
                <h1 className="hero-v2-title">Predict when a mutation makes a protein clump</h1>
                <p className="hero-v2-body desktop-only-block">
                  Most proteins fold into one solid 3D shape. Others stay loose and flexible in water, like strands of
                  wet yarn. A single letter swap can make those loose strands stick together into disease plaques—a
                  shift AI models often miss. ThermoIDP scores that clumping risk straight from basic chemistry.
                </p>
                <p className="hero-v2-body mobile-only-block">
                  Loose proteins can clump into disease plaques after one letter swap. ThermoIDP predicts that shift
                  straight from basic chemistry.
                </p>

                <div className="hero-v2-actions desktop-only-flex">
                  <a href="#try-scorer" className="primary-btn">
                    Try a mutation ↓
                  </a>
                  <a
                    href="https://doi.org/10.5281/zenodo.24708774"
                    target="_blank"
                    rel="noreferrer"
                    className="facts-paper-link"
                  >
                    Read the paper ↗
                  </a>
                </div>
              </div>

              <div className="hero-v2-right">
                <div className="desktop-only-block">
                  <HeroLithographDesktop />
                  <div className="hero-why-row">
                    <InfoTooltip
                      triggerText="Why does protein clumping matter?"
                      ariaLabel="Why does protein clumping matter?"
                      align="right"
                      content="Protein clumping drives Alzheimer's, ALS, and Parkinson's. AI models trained on solid 3D folds often miss clumping in loose strands, so ThermoIDP scores them straight from amino-acid chemistry."
                    />
                  </div>
                </div>
                <div className="mobile-only-block">
                  <HeroLithographMobile />
                </div>
              </div>
            </div>
          </div>
        </section>

        {/* Interactive Scorer Workbench (Progressive Disclosure) */}
        <section id="try-scorer" className="workbench-v2-section">
          <div className="container">
            <div className="workbench-top-row">
              <div>
                <h2 className="section-title">Try a protein mutation</h2>
                <p className="section-subcopy desktop-only-block">
                  Pick a disease protein below, or paste your own sequence. Everything runs right in your browser.
                </p>
              </div>

              <div className="mode-switch desktop-mode-switch" role="tablist" aria-label="Scoring mode">
                <button
                  type="button"
                  role="tab"
                  aria-selected={workbenchMode === 'chemistry'}
                  className={`mode-tab${workbenchMode === 'chemistry' ? ' active' : ''}`}
                  onClick={() => setWorkbenchMode('chemistry')}
                >
                  Chemistry only
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={workbenchMode === 'fusion'}
                  className={`mode-tab${workbenchMode === 'fusion' ? ' active' : ''}`}
                  onClick={() => setWorkbenchMode('fusion')}
                >
                  Combine with AI
                </button>
              </div>
            </div>

            {/* 4 Preset Cards */}
            <div className="preset-grid-v2" role="group" aria-label="Select protein preset">
              {PRESET_LIST.map((p) => {
                const isActive = selectedPreset === p.id;
                return (
                  <button
                    key={p.id}
                    type="button"
                    className={`preset-card${isActive ? ' active' : ''}`}
                    onClick={() => handleSelectPreset(p.id)}
                  >
                    <div className="preset-card-top">
                      <span className="preset-card-title preset-name-full">{p.name}</span>
                      <span className="preset-card-title preset-name-short">{p.shortLabel}</span>
                      {isActive && <span className="preset-check">✓</span>}
                    </div>
                    <span className="preset-card-meta">{p.cardMeta}</span>
                  </button>
                );
              })}
              <button
                type="button"
                className={`preset-card dashed${selectedPreset === 'CUSTOM' ? ' active' : ''}`}
                onClick={() => handleSelectPreset('CUSTOM')}
              >
                <div className="preset-card-top">
                  <span className="preset-card-title">+ Custom protein</span>
                  {selectedPreset === 'CUSTOM' && <span className="preset-check">✓</span>}
                </div>
                <span className="preset-card-meta">Paste any sequence</span>
              </button>
            </div>

            {/* Mobile Mode Switch placed right below presets matching Artboard 3 v2 */}
            <div className="mode-switch mobile-mode-switch" role="tablist" aria-label="Scoring mode">
              <button
                type="button"
                role="tab"
                aria-selected={workbenchMode === 'chemistry'}
                className={`mode-tab${workbenchMode === 'chemistry' ? ' active' : ''}`}
                onClick={() => setWorkbenchMode('chemistry')}
              >
                Chemistry only
              </button>
              <button
                type="button"
                role="tab"
                aria-selected={workbenchMode === 'fusion'}
                className={`mode-tab${workbenchMode === 'fusion' ? ' active' : ''}`}
                onClick={() => setWorkbenchMode('fusion')}
              >
                Combine with AI
              </button>
            </div>

            {/* Custom FASTA input */}
            {selectedPreset === 'CUSTOM' && (
              <div className="custom-fasta-box">
                <div className="custom-fasta-header">
                  <span className="plate-title">Paste any protein sequence (FASTA or plain amino-acid letters)</span>
                  <label style={{ fontSize: 12.5, color: '#47505E', display: 'inline-flex', alignItems: 'center', gap: 6 }}>
                    Start position:
                    <input
                      type="number"
                      min={1}
                      value={customOffset}
                      onChange={(e) => setCustomOffset(Math.max(1, Number.parseInt(e.target.value, 10) || 1))}
                      className="mono"
                      style={{
                        width: 68,
                        padding: '3px 6px',
                        border: '1px solid #C7C4B8',
                        borderRadius: 4,
                        fontSize: 12,
                      }}
                    />
                  </label>
                </div>
                <textarea
                  className="custom-fasta-textarea"
                  value={customFasta}
                  onChange={(e) => setCustomFasta(e.target.value)}
                  spellCheck={false}
                  aria-label="Custom protein sequence"
                />
                {seqState.error && <div className="inline-error">{seqState.error}</div>}
              </div>
            )}

            {/* Subtle TDP-43 polarity note */}
            {activePreset?.polarityNote && <div className="polarity-banner">{activePreset.polarityNote}</div>}

            {/* Clumping Landscape Plate */}
            {seqState.sequence && wtSummary && workbenchMode === 'chemistry' && (
              <SequenceHotspotPlate
                proteinName={proteinName}
                shortLabel={shortLabel}
                sequence={seqState.sequence}
                offset={seqState.offset}
                wtSummary={wtSummary}
                results={scoringState.results}
                af2MeanPlddt={activePreset?.af2MeanPlddt ?? null}
                regions={activePreset?.regions ?? []}
                positionTicks={activePreset?.positionTicks ?? []}
                onQuickAddMutation={handleQuickAddMutation}
              />
            )}

            {/* Mode 1: Chemistry-only scorer */}
            {workbenchMode === 'chemistry' && seqState.sequence && (
              <>
                <div className="mutation-bar-row">
                  <div className="mutation-bar-left">
                    <div className="mutation-input-wrap">
                      <input
                        type="text"
                        className="mutation-input"
                        value={mutationInput}
                        onChange={(e) => setMutationInput(e.target.value)}
                        placeholder="E22G, D23N, K16A, F19P, I31D"
                        aria-label="Mutations to score"
                        spellCheck={false}
                      />
                      <span className="mutation-input-hint desktop-only-inline">Edit</span>
                    </div>

                    <div className="quick-panels desktop-only-flex">
                      {activePreset?.quickPanels.map((panel) => (
                        <button
                          key={panel.label}
                          type="button"
                          className={`secondary-btn${mutationInput.trim() === panel.mutations ? ' active' : ''}`}
                          onClick={() => setMutationInput(panel.mutations)}
                        >
                          {panel.label}
                        </button>
                      ))}
                    </div>

                    <button type="button" className="primary-btn scan-action-btn" onClick={handleToggleHeatmap}>
                      <span className="desktop-only-inline">
                        {showHeatmap ? 'Hide full scan' : `Scan all ${totalSingles.toLocaleString()} mutations →`}
                      </span>
                      <span className="mobile-only-inline">{showHeatmap ? 'Hide scan' : 'Scan all'}</span>
                    </button>
                  </div>

                  <label className="chemistry-toggle desktop-only-inline-flex">
                    <input
                      type="checkbox"
                      checked={showFullChemistry}
                      onChange={(e) => setShowFullChemistry(e.target.checked)}
                    />
                    <span>Show full chemistry breakdown</span>
                  </label>
                </div>

                {scoringState.error && (
                  <div className="inline-error" style={{ marginBottom: 12 }}>
                    {scoringState.error}
                  </div>
                )}

                <ResultsTable
                  results={scoringState.results}
                  mutationContexts={activePreset?.mutationContexts ?? {}}
                  showFullChemistry={showFullChemistry}
                  copiedPython={copiedPython}
                  onCopyPython={handleCopyPython}
                  onDownloadCsv={handleDownloadCsv}
                />
              </>
            )}

            {/* Mode 2: Combine with AI */}
            {workbenchMode === 'fusion' && seqState.sequence && (
              <AiFusionPanel
                proteinName={proteinName}
                shortLabel={shortLabel}
                sequence={seqState.sequence}
                offset={seqState.offset}
                af2MeanPlddt={activePreset?.af2MeanPlddt ?? null}
                csvText={fusionCsv}
                demoCsv={activePreset?.demoFusionCsv ?? PRESETS.A4_HUMAN.demoFusionCsv}
                fusionMode={fusionMode}
                onChangeCsv={setFusionCsv}
                onChangeFusionMode={setFusionMode}
              />
            )}

            {/* Full Scan: Annotated 19 x L Heatmap */}
            {showHeatmap && seqState.sequence && (
              <FullScanHeatmap
                proteinName={proteinName}
                shortLabel={shortLabel}
                sequence={seqState.sequence}
                offset={seqState.offset}
                brackets={activePreset?.heatmapBrackets ?? []}
                defaultSelectedMutant={activePreset?.defaultHeatmapMutant ?? ''}
                mutationContexts={activePreset?.mutationContexts ?? {}}
                onAddMutation={handleQuickAddMutation}
              />
            )}
          </div>
        </section>

        {/* How It Works & Verified ProteinGym v1.3 Benchmarks */}
        <BenchmarksSection />

        {/* Python SDK Console (uv + uvx + pip) */}
        <PythonSdkSection
          presetId={activePreset?.id ?? null}
          sequence={seqState.sequence ?? PRESETS.A4_HUMAN.sequence}
          mutations={scoringState.results.map((r) => r.mutant)}
          offset={seqState.offset}
        />

        {/* Expandable Reference Drawers & Exact ants-bench Footer */}
        <ReferenceDrawersAndFooter />
      </main>
    </div>
  );
}
