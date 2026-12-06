import { useState, type ReactNode } from 'react';
import { CheckIcon, ClipboardIcon } from './Icons.tsx';

interface PythonSdkSectionProps {
  presetId: string | null;
  sequence: string;
  mutations: string[];
  offset: number;
}

type SdkTab = 'combine' | 'score' | 'cli';
type PkgManager = 'uv' | 'uvx' | 'pip';

interface TerminalCommand {
  id: PkgManager;
  label: string;
  promptColor: string;
  cmd: string;
  renderCmd: () => ReactNode;
}

const TERMINAL_COMMANDS: TerminalCommand[] = [
  {
    id: 'uv',
    label: 'uv',
    promptColor: '#E07A5F',
    cmd: 'uv add thermoidp',
    renderCmd: () => (
      <>
        uv add <span className="tok-str">thermoidp</span>
      </>
    ),
  },
  {
    id: 'uvx',
    label: 'uvx',
    promptColor: '#81C9A8',
    cmd: 'uvx thermoidp score --preset A4_HUMAN E22G',
    renderCmd: () => <>uvx thermoidp score --preset A4_HUMAN E22G</>,
  },
  {
    id: 'pip',
    label: 'pip',
    promptColor: '#7D8899',
    cmd: 'pip install thermoidp',
    renderCmd: () => (
      <>
        pip install <span className="tok-str">thermoidp</span>
      </>
    ),
  },
];

export function PythonSdkSection({ presetId, sequence, mutations, offset }: PythonSdkSectionProps) {
  const [activeTab, setActiveTab] = useState<SdkTab>('combine');
  const [pkgManager, setPkgManager] = useState<PkgManager>('uv');
  const [copiedId, setCopiedId] = useState<string | null>(null);

  const activeTerminal = TERMINAL_COMMANDS.find((c) => c.id === pkgManager) ?? TERMINAL_COMMANDS[0];

  const sampleMuts = mutations.length > 0 ? mutations.slice(0, 4) : ['E22G', 'D23N', 'F19P', 'I31D'];
  const mutListPy = `[${sampleMuts.map((m) => `"${m}"`).join(', ')}]`;
  const seqExpr = presetId
    ? `PRESETS["${presetId}"].sequence`
    : `"${sequence.slice(0, 32)}${sequence.length > 32 ? '...' : ''}"`;
  const offsetArg = offset !== 1 ? `, offset=${offset}` : '';

  const rawCode: Record<SdkTab, string> = {
    combine: [
      `from thermoidp import ${presetId ? 'PRESETS, ' : ''}score_mutations, fuse_af2_gated`,
      ``,
      `# 1. Score mutations from basic chemistry`,
      `seq = ${seqExpr}`,
      `res = score_mutations(seq, ${mutListPy}${offsetArg})`,
      ``,
      `# 2. Blend with AI (0% physics weight at pLDDT >= 75)`,
      `thermo = [r.score for r in res]`,
      `fused = fuse_af2_gated(venusrem_scores, thermo, af2_plddt)`,
    ].join('\n'),
    score: [
      `from thermoidp import ${presetId ? 'PRESETS, ' : ''}score_mutations`,
      ``,
      `# Zero trained weights · exact match with browser scorer`,
      `seq = ${seqExpr}`,
      `res = score_mutations(seq, ${mutListPy}${offsetArg})`,
      `for r in res:`,
      `    print(f"{r.mutant:6s}  dF={r.score:+.3f}  beta={r.d_phi_mix_beta:+.3f}")`,
    ].join('\n'),
    cli: [
      `# Run right away with uvx (no install needed)`,
      `uvx thermoidp score ${presetId ? `--preset ${presetId}` : '--fasta protein.fa'} ${sampleMuts.join(' ')}`,
      ``,
      `# Combine a CSV of AI scores with AlphaFold gating`,
      `thermoidp fuse variants.csv ${presetId ? `--preset ${presetId}` : '--fasta protein.fa'} \\`,
      `    --plm-col VenusREM --plddt-col plddt -o fused.csv`,
    ].join('\n'),
  };

  const copyText = (text: string, id: string) => {
    navigator.clipboard?.writeText(text).catch(() => {});
    setCopiedId(id);
    window.setTimeout(() => setCopiedId((cur) => (cur === id ? null : cur)), 1500);
  };

  return (
    <section id="python" className="band-section">
      <div className="container">
        <div className="sdk-grid">
          <div>
            <h2 className="section-title">Run it in three lines of Python</h2>
            <p className="sdk-copy">
              Pure Python 3.9+ with zero extra libraries needed. Matches this page to 12 decimal places, and includes a
              command-line tool for CSV files.
            </p>

            {/* Single-Row Dark Terminal Window with Segmented [ uv | uvx | pip ] Switcher */}
            <div className="terminal-box">
              <div className="terminal-chrome">
                <div className="terminal-chrome-left">
                  <span className="terminal-dots" aria-hidden="true">
                    <span className="terminal-dot" />
                    <span className="terminal-dot" />
                    <span className="terminal-dot" />
                  </span>
                  <span className="terminal-title mono">terminal</span>
                </div>

                <div className="terminal-switcher" role="tablist" aria-label="Package manager">
                  {TERMINAL_COMMANDS.map((item) => {
                    const isActive = pkgManager === item.id;
                    return (
                      <button
                        key={item.id}
                        type="button"
                        role="tab"
                        aria-selected={isActive}
                        className={`terminal-switch-tab mono${isActive ? ' active' : ''}`}
                        onClick={() => setPkgManager(item.id)}
                      >
                        {item.label}
                      </button>
                    );
                  })}
                </div>
              </div>

              <div className="terminal-row" role="tabpanel" aria-label={`${activeTerminal.label} install command`}>
                <code className="terminal-cmd mono">
                  <span style={{ color: activeTerminal.promptColor }}>$ </span>
                  {activeTerminal.renderCmd()}
                </code>
                <button
                  type="button"
                  className="term-copy-btn"
                  aria-label="Copy install command"
                  title={copiedId === activeTerminal.id ? 'Copied' : 'Copy'}
                  onClick={() => copyText(activeTerminal.cmd, activeTerminal.id)}
                >
                  {copiedId === activeTerminal.id ? <CheckIcon /> : <ClipboardIcon />}
                </button>
              </div>
            </div>
          </div>

          <div className="console-box">
            <div className="console-tabs-bar">
              <div className="console-tabs" role="tablist">
                <button
                  type="button"
                  role="tab"
                  aria-selected={activeTab === 'combine'}
                  className={`console-tab${activeTab === 'combine' ? ' active' : ''}`}
                  onClick={() => setActiveTab('combine')}
                >
                  Combine with AI
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={activeTab === 'score'}
                  className={`console-tab${activeTab === 'score' ? ' active' : ''}`}
                  onClick={() => setActiveTab('score')}
                >
                  Score mutations
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={activeTab === 'cli'}
                  className={`console-tab${activeTab === 'cli' ? ' active' : ''}`}
                  onClick={() => setActiveTab('cli')}
                >
                  Command line
                </button>
              </div>
              <button
                type="button"
                className="console-copy-icon-btn"
                aria-label="Copy code"
                title={copiedId === 'console' ? 'Copied' : 'Copy'}
                onClick={() => copyText(rawCode[activeTab], 'console')}
              >
                {copiedId === 'console' ? <CheckIcon /> : <ClipboardIcon />}
              </button>
            </div>

            <pre className="console-pre">
              {activeTab === 'combine' && (
                <code>
                  <span className="tok-kw">from</span> thermoidp <span className="tok-kw">import</span>{' '}
                  {presetId ? 'PRESETS, ' : ''}score_mutations, fuse_af2_gated
                  {'\n\n'}
                  <span className="tok-com"># 1. Score mutations from basic chemistry</span>
                  {'\n'}
                  seq ={' '}
                  {presetId ? (
                    <>
                      PRESETS[<span className="tok-str">&quot;{presetId}&quot;</span>].sequence
                    </>
                  ) : (
                    <span className="tok-str">&quot;{sequence.slice(0, 32)}...&quot;</span>
                  )}
                  {'\n'}
                  res = score_mutations(seq, [
                  {sampleMuts.map((m, i) => (
                    <span key={m}>
                      <span className="tok-str">&quot;{m}&quot;</span>
                      {i < sampleMuts.length - 1 ? ', ' : ''}
                    </span>
                  ))}
                  ]{offsetArg})
                  {'\n\n'}
                  <span className="tok-com"># 2. Blend with AI (0% physics weight at pLDDT &gt;= 75)</span>
                  {'\n'}
                  thermo = [r.score <span className="tok-kw">for</span> r <span className="tok-kw">in</span> res]
                  {'\n'}
                  fused = fuse_af2_gated(venusrem_scores, thermo, af2_plddt)
                </code>
              )}

              {activeTab === 'score' && (
                <code>
                  <span className="tok-kw">from</span> thermoidp <span className="tok-kw">import</span>{' '}
                  {presetId ? 'PRESETS, ' : ''}score_mutations
                  {'\n\n'}
                  <span className="tok-com"># Zero trained weights · exact match with browser scorer</span>
                  {'\n'}
                  seq ={' '}
                  {presetId ? (
                    <>
                      PRESETS[<span className="tok-str">&quot;{presetId}&quot;</span>].sequence
                    </>
                  ) : (
                    <span className="tok-str">&quot;{sequence.slice(0, 32)}...&quot;</span>
                  )}
                  {'\n'}
                  res = score_mutations(seq, [
                  {sampleMuts.map((m, i) => (
                    <span key={m}>
                      <span className="tok-str">&quot;{m}&quot;</span>
                      {i < sampleMuts.length - 1 ? ', ' : ''}
                    </span>
                  ))}
                  ]{offsetArg})
                  {'\n'}
                  <span className="tok-kw">for</span> r <span className="tok-kw">in</span> res:{'\n'}
                  {'    '}print(
                  <span className="tok-str">
                    f&quot;{'{r.mutant:6s}'}  dF={'{r.score:+.3f}'}  beta={'{r.d_phi_mix_beta:+.3f}'}&quot;
                  </span>
                  )
                </code>
              )}

              {activeTab === 'cli' && (
                <code>
                  <span className="tok-com"># Run right away with uvx (no install needed)</span>
                  {'\n'}
                  uvx thermoidp score {presetId ? `--preset ${presetId}` : '--fasta protein.fa'}{' '}
                  {sampleMuts.join(' ')}
                  {'\n\n'}
                  <span className="tok-com"># Combine a CSV of AI scores with AlphaFold gating</span>
                  {'\n'}
                  thermoidp fuse variants.csv {presetId ? `--preset ${presetId}` : '--fasta protein.fa'} \{'\n'}
                  {'    '}--plm-col VenusREM --plddt-col plddt -o fused.csv
                </code>
              )}
            </pre>
          </div>
        </div>
      </div>
    </section>
  );
}
