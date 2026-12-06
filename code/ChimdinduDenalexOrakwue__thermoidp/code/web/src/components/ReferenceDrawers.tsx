import { useState } from 'react';
import { BIBTEX_CITATION, GLOSSARY_ITEMS } from '../engine/presets.ts';
import { BookIcon, DocIcon, GitHubIcon, XLogoIcon } from './Icons.tsx';

export function ReferenceDrawersAndFooter() {
  const [limitationsOpen, setLimitationsOpen] = useState(false);
  const [glossaryOpen, setGlossaryOpen] = useState(false);
  const [copiedBib, setCopiedBib] = useState(false);

  const handleCopyBibtex = () => {
    navigator.clipboard?.writeText(BIBTEX_CITATION).catch(() => {});
    setCopiedBib(true);
    window.setTimeout(() => setCopiedBib(false), 1800);
  };

  return (
    <>
      <section className="drawers-section">
        <div className="container">
          {/* Drawer 1: Technical details & limitations */}
          <div className="drawer-row">
            <button
              type="button"
              className="drawer-trigger"
              aria-expanded={limitationsOpen}
              onClick={() => setLimitationsOpen((v) => !v)}
            >
              <span className="drawer-title-wrap">
                <DocIcon />
                <span className="drawer-title">Technical details &amp; limitations</span>
                <span className="drawer-sub">Equations, ProteinGym caveats, CIs &amp; BibTeX</span>
              </span>
              <span className="drawer-icon">{limitationsOpen ? '−' : '+'}</span>
            </button>

            {limitationsOpen && (
              <div className="drawer-body">
                <div className="limitations-grid">
                  <div>
                    <strong>How the chemistry score works:</strong> Each site is scored from four classic amino-acid
                    tables published between 1978 and 1999 (Wimley–White, Kyte–Doolittle, Chou–Fasman, Pace–Scholtz).
                    No parameters are fit to mutation data. The total score sums sheet stickiness (
                    <span className="mono">ΔΦ_β</span>) and membrane-helix drive (<span className="mono">ΔΦ_α</span>),
                    minus electric charge push-back (<span className="mono">ΔG_elec</span>), in{' '}
                    <span className="mono">O(L) + O(mk + m²)</span> time.
                  </div>
                  <div>
                    <strong>TDP-43 sign direction:</strong> In the Bolognesi (2019) yeast study, solid clumps actually
                    protect cells. That makes higher clumping scores point opposite to cell toxicity (TDP-43{' '}
                    <span className="mono">ρ = −0.715</span> to <span className="mono">−0.724</span>; 3-study amyloid
                    mean{' '}
                    <span className="mono" style={{ color: '#A63923' }}>
                      |ρ| = 0.538–0.571
                    </span>
                    ). AI blending aligns the sign automatically.
                  </div>
                  <div>
                    <strong>Rigid proteins &amp; limits:</strong> Chemistry alone averages{' '}
                    <span className="mono">+0.1254</span> across all 217 ProteinGym studies (
                    <span className="mono">+0.209</span> on stability, <span className="mono">+0.340</span> on membrane
                    helices). It cannot map conserved enzyme active sites. Use confidence gating on solid proteins: at{' '}
                    <span className="mono">pLDDT ≥ 75</span>, each variant keeps its own standardized AI score untouched
                    (<span className="mono">0%</span> chemistry weight), while chemistry only adjusts low-confidence
                    sites (which can still change relative order in a mixed table).
                  </div>
                  <div>
                    <strong>Confidence intervals &amp; data:</strong> Across all 217 studies, all 6 tested AI baselines
                    show positive pLDDT-gated point shifts. Grouped 95% CIs (5,000 draws) stay strictly above zero for
                    3/6 (<span className="mono">ESMC-600M</span>, <span className="mono">GEMME</span>,{' '}
                    <span className="mono">ESM2-650M</span>) and cross zero for 3/6 (
                    <span className="mono">VenusREM</span>, <span className="mono">ProSST-2048</span>,{' '}
                    <span className="mono">VespaG</span>) because only 15/217 studies have mean{' '}
                    <span className="mono">pLDDT &lt; 75</span>. Full files live in{' '}
                    <a
                      href="https://github.com/ChimdinduDenalexOrakwue/thermoidp/releases/tag/v0.1.0-eval-artifacts"
                      target="_blank"
                      rel="noreferrer"
                      style={{ textDecoration: 'underline' }}
                    >
                      release v0.1.0-eval-artifacts
                    </a>
                    .
                  </div>
                </div>
                <div style={{ marginTop: 16 }}>
                  <button type="button" className="secondary-btn" onClick={handleCopyBibtex}>
                    {copiedBib ? 'BibTeX citation copied ✓' : 'Copy BibTeX citation'}
                  </button>
                </div>
              </div>
            )}
          </div>

          {/* Drawer 2: Key terms explained */}
          <div className="drawer-row">
            <button
              type="button"
              className="drawer-trigger"
              aria-expanded={glossaryOpen}
              onClick={() => setGlossaryOpen((v) => !v)}
            >
              <span className="drawer-title-wrap">
                <BookIcon />
                <span className="drawer-title">Key terms explained</span>
                <span className="drawer-sub">Plain-English guide to every score and symbol</span>
              </span>
              <span className="drawer-icon">{glossaryOpen ? '−' : '+'}</span>
            </button>

            {glossaryOpen && (
              <div className="drawer-body">
                <div className="glossary-grid">
                  {GLOSSARY_ITEMS.map((item) => (
                    <div key={item.term}>
                      <div className="glossary-term">{item.term}</div>
                      <div className="glossary-def">{item.definition}</div>
                    </div>
                  ))}
                </div>
              </div>
            )}
          </div>
        </div>
      </section>

      {/* Centered Footer (Responsive wrapping on narrow screens) */}
      <footer className="site-footer">
        <div className="container">
          <div className="footer-ants-row">
            <a
              href="https://doi.org/10.5281/zenodo.24708774"
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <DocIcon color="currentColor" />
              <span className="desktop-only-inline">Paper (Zenodo)</span>
              <span className="mobile-only-inline">Paper</span>
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a
              href="https://github.com/ChimdinduDenalexOrakwue/thermoidp"
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <GitHubIcon />
              <span>GitHub</span>
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a
              href="https://thermoab.dev"
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <span>ThermoAb</span>
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a
              href="https://thermorna.com"
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <span>ThermoRNA</span>
            </a>
            <span className="footer-vrule" aria-hidden="true" />
            <a
              href="https://x.com/denalexorakwue"
              target="_blank"
              rel="noreferrer"
              className="footer-icon-link"
            >
              <XLogoIcon />
              <span>Denalex Orakwue</span>
            </a>
          </div>
        </div>
      </footer>
    </>
  );
}
