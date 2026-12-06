export function ThermoEmblem() {
  return (
    <svg
      className="brand-emblem"
      width="26"
      height="26"
      viewBox="0 0 44 44"
      fill="none"
      xmlns="http://www.w3.org/2000/svg"
      aria-hidden="true"
    >
      {/* Precision cryo-EM reticle corners */}
      <path d="M5 11V5H11M33 5H39V11M39 33V39H33M11 39H5V33" stroke="#9AA3B0" strokeWidth="1.15" strokeLinecap="square" />
      {/* Fine central 4.8A fibril axis meridian & ticks */}
      <line x1="22" y1="7" x2="22" y2="37" stroke="#9AA3B0" strokeWidth="0.75" strokeDasharray="1.5 2" />
      <path d="M20.5 7H23.5M20.5 37H23.5" stroke="#9AA3B0" strokeWidth="0.9" />
      {/* Left & right pleated beta-sheet backbones */}
      <path
        d="M13 8L16 12.5L13 17L16 21.5L13 26L16 30.5L13 36"
        stroke="#14181F"
        strokeWidth="2"
        strokeLinejoin="miter"
        strokeLinecap="square"
      />
      <path
        d="M31 8L28 12.5L31 17L28 21.5L31 26L28 30.5L31 36"
        stroke="#14181F"
        strokeWidth="2"
        strokeLinejoin="miter"
        strokeLinecap="square"
      />
      {/* Interdigitated hydrophobic steric-zipper side-chain prisms */}
      <path d="M16 12.5L20.8 11.1L23 12.5L20.8 13.9Z" fill="#C84B31" stroke="#9A321C" strokeWidth="0.7" />
      <path d="M16 21.5L20.8 20.1L23 21.5L20.8 22.9Z" fill="#C84B31" stroke="#9A321C" strokeWidth="0.7" />
      <path d="M16 30.5L20.8 29.1L23 30.5L20.8 31.9Z" fill="#C84B31" stroke="#9A321C" strokeWidth="0.7" />
      <path d="M28 17L23.2 15.6L21 17L23.2 18.4Z" fill="#14181F" stroke="#14181F" strokeWidth="0.6" />
      <path d="M28 26L23.2 24.6L21 26L23.2 27.4Z" fill="#14181F" stroke="#14181F" strokeWidth="0.6" />
      {/* Dry-interface steric contact stipples */}
      <line x1="17.5" y1="14.75" x2="26.5" y2="14.75" stroke="#C84B31" strokeWidth="0.65" opacity="0.55" strokeDasharray="1 1.5" />
      <line x1="17.5" y1="23.75" x2="26.5" y2="23.75" stroke="#C84B31" strokeWidth="0.65" opacity="0.55" strokeDasharray="1 1.5" />
      {/* Exterior polar / electrostatic gatekeeper diamonds */}
      <path d="M13 17H9.2" stroke="#2457C5" strokeWidth="1.35" />
      <polygon points="9.2,15.3 7.3,17 9.2,18.7 11.1,17" fill="#2457C5" />
      <path d="M31 26H34.8" stroke="#2457C5" strokeWidth="1.35" />
      <polygon points="34.8,24.3 32.9,26 34.8,27.7 36.7,26" fill="#2457C5" />
      {/* Backbone C-alpha terminal & inflection markers */}
      <rect x="12" y="7" width="2" height="2" fill="#14181F" />
      <rect x="30" y="7" width="2" height="2" fill="#14181F" />
      <rect x="12" y="35" width="2" height="2" fill="#14181F" />
      <rect x="30" y="35" width="2" height="2" fill="#14181F" />
      <circle cx="13" cy="26" r="1.35" fill="#F7F6F2" stroke="#14181F" strokeWidth="1" />
      <circle cx="31" cy="17" r="1.35" fill="#F7F6F2" stroke="#14181F" strokeWidth="1" />
    </svg>
  );
}

export function GitHubIcon() {
  return (
    <svg width="15" height="15" viewBox="0 0 24 24" fill="currentColor" aria-hidden="true">
      <path d="M12 1.5C6.2 1.5 1.5 6.2 1.5 12c0 4.64 3.01 8.57 7.18 9.96.52.1.72-.23.72-.5 0-.25-.01-1.08-.01-1.96-2.92.64-3.54-1.24-3.54-1.24-.48-1.21-1.17-1.53-1.17-1.53-.96-.65.07-.64.07-.64 1.06.08 1.62 1.09 1.62 1.09.94 1.61 2.47 1.15 3.07.88.09-.68.37-1.15.67-1.41-2.33-.27-4.78-1.17-4.78-5.19 0-1.15.41-2.08 1.08-2.82-.11-.26-.47-1.34.1-2.79 0 0 .88-.28 2.89 1.08a10.05 10.05 0 0 1 5.26 0c2-1.36 2.88-1.08 2.88-1.08.58 1.45.22 2.53.11 2.79.67.74 1.08 1.67 1.08 2.82 0 4.03-2.46 4.92-4.8 5.18.38.33.72.97.72 1.96 0 1.42-.01 2.56-.01 2.91 0 .28.19.61.73.5A10.51 10.51 0 0 0 22.5 12c0-5.8-4.7-10.5-10.5-10.5Z" />
    </svg>
  );
}

export function XLogoIcon() {
  return (
    <svg width="13.5" height="13.5" viewBox="0 0 24 24" fill="currentColor" aria-hidden="true">
      <path d="M18.244 2.25h3.308l-7.227 8.26 8.502 11.24H16.17l-5.214-6.817L4.99 21.75H1.68l7.73-8.835L1.254 2.25H8.08l4.713 6.231 5.45-6.231Zm-1.161 17.52h1.833L7.084 4.126H5.117L17.083 19.77Z" />
    </svg>
  );
}

export function InfoIcon() {
  return (
    <svg className="info-svg" width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <circle cx="8" cy="8" r="6.5" stroke="currentColor" strokeWidth="1.35" />
      <line x1="8" y1="7.2" x2="8" y2="11.2" stroke="currentColor" strokeWidth="1.35" strokeLinecap="round" />
      <circle cx="8" cy="4.8" r="0.6" fill="currentColor" />
    </svg>
  );
}

export function ClipboardIcon() {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="5.5" y="5.5" width="8.5" height="8.5" rx="1.5" stroke="currentColor" strokeWidth="1.35" />
      <path
        d="M10.5 5.5V3.5C10.5 2.7 9.8 2 9 2H3.5C2.7 2 2 2.7 2 3.5V9C2 9.8 2.7 10.5 3.5 10.5H5.5"
        stroke="currentColor"
        strokeWidth="1.35"
      />
    </svg>
  );
}

export function CheckIcon() {
  return (
    <svg width="14" height="14" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <path d="M3.2 8.4L6.4 11.6L12.8 4.8" stroke="#81C9A8" strokeWidth="1.6" strokeLinecap="square" />
    </svg>
  );
}

export function EffectArrow({ direction }: { direction: 'increase' | 'neutral' | 'decrease' }) {
  if (direction === 'increase') {
    return (
      <svg width="12" height="12" viewBox="0 0 12 12" fill="none" aria-hidden="true">
        <path d="M6 10V2.5M6 2.5L2.75 5.75M6 2.5L9.25 5.75" stroke="currentColor" strokeWidth="1.5" strokeLinecap="square" />
      </svg>
    );
  }
  if (direction === 'decrease') {
    return (
      <svg width="12" height="12" viewBox="0 0 12 12" fill="none" aria-hidden="true">
        <path d="M6 2V9.5M6 9.5L2.75 6.25M6 9.5L9.25 6.25" stroke="currentColor" strokeWidth="1.5" strokeLinecap="square" />
      </svg>
    );
  }
  return (
    <svg width="12" height="12" viewBox="0 0 12 12" fill="none" aria-hidden="true">
      <line x1="2.5" y1="6" x2="9.5" y2="6" stroke="currentColor" strokeWidth="1.5" />
    </svg>
  );
}

export function DocIcon({ color = '#646E7D' }: { color?: string }) {
  return (
    <svg width="14.5" height="14.5" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <rect x="2.5" y="1.75" width="11" height="12.5" rx="1" stroke={color} strokeWidth="1.2" />
      <line x1="5" y1="5.5" x2="11" y2="5.5" stroke={color} strokeWidth="1.2" />
      <line x1="5" y1="8.2" x2="11" y2="8.2" stroke={color} strokeWidth="1.2" />
      <line x1="5" y1="10.9" x2="9" y2="10.9" stroke={color} strokeWidth="1.2" />
    </svg>
  );
}

export function BookIcon() {
  return (
    <svg width="15" height="15" viewBox="0 0 16 16" fill="none" aria-hidden="true">
      <path
        d="M2 3.2C3.8 2.6 6 2.8 8 4C10 2.8 12.2 2.6 14 3.2V12.8C12.2 12.2 10 12.4 8 13.5C6 12.4 3.8 12.2 2 12.8V3.2Z"
        stroke="#646E7D"
        strokeWidth="1.2"
      />
      <line x1="8" y1="4" x2="8" y2="13.5" stroke="#646E7D" strokeWidth="1.2" />
    </svg>
  );
}

/**
 * Rev-4 Biophysical Hero Diagram (600 x 242px):
 * Stage 01: 16-bead flexible Aβ42 monomer ensemble + shifting ghosts + Debye-screened E22/D23 repulsion halos.
 * Transition: E22G 1-letter mutation.
 * Stage 02: 5-layer 3D beveled cryo-EM parallel cross-β steric-zipper fibril with H-bond ladders & 4.8Å caliper.
 */
export function HeroLithographDesktop() {
  const monomerBeads: Array<[number, number, 'neutral' | 'charge' | 'sticky']> = [
    [20, 128, 'neutral'],
    [32, 118, 'neutral'],
    [45, 111, 'neutral'],
    [59, 108, 'neutral'],
    [73, 114, 'neutral'],
    [86, 122, 'neutral'],
    [99, 122, 'neutral'],
    [111, 114, 'neutral'],
    [125, 111, 'charge'],
    [138, 124, 'charge'],
    [152, 128, 'neutral'],
    [167, 122, 'neutral'],
    [181, 110, 'sticky'],
    [195, 103, 'sticky'],
    [209, 102, 'sticky'],
    [224, 108, 'sticky'],
  ];

  const fibrilLayers = [96, 117, 138, 159, 180];

  return (
    <svg
      viewBox="0 0 600 242"
      width="100%"
      style={{ display: 'block' }}
      role="img"
      aria-label="Biophysical diagram comparing flexible Aβ42 monomers kept apart by negative E22 and D23 charges against an E22G mutated cryo-EM stacked cross-beta steric-zipper fibril with 4.8 angstrom spacing"
    >
      {/* Stage 01 Panel: Healthy Monomer Ensemble */}
      <rect x="0.5" y="0.5" width="248" height="241" rx="4" fill="#F4F7FC" stroke="#D9E2F2" />
      <text x="16" y="23" fill="#2457C5" fontSize="9.5" fontWeight="600" letterSpacing="0.06em" fontFamily="IBM Plex Mono, monospace">
        01 · HEALTHY PROTEIN
      </text>
      <text x="16" y="40" fill="#14181F" fontSize="12.5" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        Flexible strands stay dissolved
      </text>

      {/* Shifting dynamic-ensemble ghost conformations */}
      <path
        d="M18 112 C48 92, 74 134, 106 104 C138 78, 168 136, 200 116 C214 108, 224 114, 232 122"
        stroke="#9BA6B8"
        strokeWidth="1.2"
        strokeDasharray="2.5 2.5"
        fill="none"
        opacity="0.72"
      />
      <path
        d="M22 140 C56 124, 82 98, 118 124 C150 144, 182 94, 226 98"
        stroke="#9BA6B8"
        strokeWidth="1.15"
        strokeDasharray="2.5 2.5"
        fill="none"
        opacity="0.55"
      />

      {/* Debye-screened electrostatic repulsion aura around E22 / D23 */}
      <circle cx="131" cy="118" r="30" fill="#2457C5" fillOpacity="0.05" stroke="#2457C5" strokeOpacity="0.24" strokeWidth="0.9" strokeDasharray="2.5 2.5" />
      <circle cx="131" cy="118" r="19" fill="#2457C5" fillOpacity="0.11" />

      {/* Callout: E22 / D23 */}
      <text x="131" y="76" textAnchor="middle" fill="#2457C5" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        E22 / D23
      </text>
      <line x1="131" y1="80" x2="131" y2="102" stroke="#2457C5" strokeWidth="0.9" strokeOpacity="0.55" />

      {/* Callout: sticky tail */}
      <text x="206" y="88" textAnchor="middle" fill="#B6432B" fontSize="9.5" fontWeight="500" fontFamily="Instrument Sans, sans-serif">
        sticky tail
      </text>
      <line x1="205" y1="91" x2="205" y2="99" stroke="#B6432B" strokeWidth="0.9" strokeOpacity="0.6" />

      {/* Main 16-bead flexible Aβ42 monomer backbone */}
      <path
        d="M20 128 C36 112, 54 104, 73 114 C92 126, 108 112, 125 111 C138 111, 142 130, 158 127 C174 123, 186 102, 204 102 C214 102, 219 105, 224 108"
        stroke="#313947"
        strokeWidth="2"
        fill="none"
        strokeLinecap="round"
      />
      {/* Highlight sticky tail segment in copper */}
      <path
        d="M178 112 C188 104, 198 101, 209 102 C216 103, 220 106, 224 108"
        stroke="#C84B31"
        strokeWidth="2.1"
        fill="none"
        strokeLinecap="round"
      />

      {/* 16 Residue beads */}
      {monomerBeads.map(([cx, cy, kind], i) => {
        if (kind === 'charge') {
          const r = i === 8 ? 6.6 : 5.5;
          return (
            <g key={i}>
              <circle cx={cx} cy={cy} r={r} fill="#2457C5" stroke="#FFFFFF" strokeWidth="1.2" />
              <line x1={cx - 3.1} y1={cy} x2={cx + 3.1} y2={cy} stroke="#FFFFFF" strokeWidth="1.5" />
            </g>
          );
        }
        if (kind === 'sticky') {
          return <circle key={i} cx={cx} cy={cy} r="3.4" fill="#C84B31" stroke="#F4F7FC" strokeWidth="0.8" />;
        }
        return <circle key={i} cx={cx} cy={cy} r="2.7" fill="#47505E" stroke="#F4F7FC" strokeWidth="0.7" />;
      })}

      {/* Bidirectional electrostatic repulsion arrow */}
      <line x1="131" y1="138" x2="131" y2="167" stroke="#2457C5" strokeWidth="1.15" strokeDasharray="2.2 2" />
      <path d="M128.2 141.5 L131 137.2 L133.8 141.5" stroke="#2457C5" strokeWidth="1.15" fill="none" />
      <path d="M128.2 163.5 L131 167.8 L133.8 163.5" stroke="#2457C5" strokeWidth="1.15" fill="none" />
      <text x="140" y="156" fill="#2457C5" fontSize="9.5" fontWeight="500" fontFamily="Instrument Sans, sans-serif">
        repel
      </text>

      {/* Repelled neighboring monomer below */}
      <path
        d="M28 184 C62 172, 92 186, 131 178 C166 171, 194 176, 224 184"
        stroke="#8C97A8"
        strokeWidth="1.55"
        fill="none"
        strokeLinecap="round"
      />
      {[42, 68, 96, 166, 194, 214].map((x, idx) => (
        <circle key={x} cx={x} cy={idx % 2 === 0 ? 179 : 181} r="2.1" fill="#8C97A8" />
      ))}
      <circle cx="131" cy="178" r="5.3" fill="#3C69CC" stroke="#F4F7FC" strokeWidth="1" />
      <line x1="128.3" y1="178" x2="133.7" y2="178" stroke="#FFFFFF" strokeWidth="1.35" />

      {/* 2-line bottom caption */}
      <text x="16" y="213" fill="#47505E" fontSize="10.5" fontWeight="500" fontFamily="Instrument Sans, sans-serif">
        Negative charges push strands apart
      </text>
      <text x="16" y="227" fill="#7A8494" fontSize="9.5" fontFamily="Instrument Sans, sans-serif">
        Dashed lines show shifting shapes
      </text>

      {/* Center Mutation Transition */}
      <rect x="267" y="90" width="66" height="24" rx="2.5" fill="#FFFFFF" stroke="#C84B31" strokeWidth="1.2" />
      <text x="300" y="106" textAnchor="middle" fill="#A63923" fontSize="11.5" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        E22G
      </text>
      <line x1="259" y1="126" x2="337" y2="126" stroke="#47505E" strokeWidth="1.4" />
      <path d="M332.5 121.8 L338.8 126 L332.5 130.2" stroke="#47505E" strokeWidth="1.4" fill="none" />
      <text x="300" y="142" textAnchor="middle" fill="#646E7D" fontSize="10" fontFamily="Instrument Sans, sans-serif">
        1-letter
      </text>
      <text x="300" y="154" textAnchor="middle" fill="#646E7D" fontSize="10" fontFamily="Instrument Sans, sans-serif">
        mutation
      </text>

      {/* Stage 02 Panel: 5-Layer Cryo-EM Cross-Beta Steric-Zipper Fibril */}
      <rect x="351.5" y="0.5" width="248" height="241" rx="4" fill="#FCF3F0" stroke="#ECD3CB" />
      <text x="368" y="23" fill="#A63923" fontSize="9.5" fontWeight="600" letterSpacing="0.06em" fontFamily="IBM Plex Mono, monospace">
        02 · MUTATED PROTEIN
      </text>
      <text x="368" y="40" fill="#14181F" fontSize="12.5" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        Strands zip into stacked β-sheets
      </text>

      {/* Architectural fibril column labels */}
      <text x="383" y="75" textAnchor="middle" fill="#646E7D" fontSize="8.8" fontFamily="Instrument Sans, sans-serif">
        fuzzy coat
      </text>
      <text x="433" y="75" textAnchor="middle" fill="#A63923" fontSize="9" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        β1 (KLVFF)
      </text>
      <text x="476" y="75" textAnchor="middle" fill="#14181F" fontSize="9" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        G22
      </text>
      <text x="524" y="75" textAnchor="middle" fill="#A63923" fontSize="9" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        β2 core
      </text>

      {/* Vertical dotted backbone H-bond ladders across all 5 layers */}
      {[414, 444, 502, 532].map((hx) => (
        <line
          key={hx}
          x1={hx}
          y1="96"
          x2={hx}
          y2="180"
          stroke="#8C301C"
          strokeOpacity="0.48"
          strokeWidth="1.05"
          strokeDasharray="1.8 2.2"
        />
      ))}

      {/* Interdigitated copper diamond hydrophobic side-chain teeth between layers */}
      {fibrilLayers.slice(0, -1).map((y) => {
        const my = y + 10.5;
        return (
          <g key={`teeth-${y}`}>
            {[426, 452, 514, 540].map((tx) => (
              <polygon
                key={tx}
                points={`${tx},${my - 2.6} ${tx + 3.2},${my} ${tx},${my + 2.6} ${tx - 3.2},${my}`}
                fill="#C84B31"
                fillOpacity="0.58"
              />
            ))}
          </g>
        );
      })}

      {/* 5 Parallel 3D Beveled Cross-Beta Fibril Layers */}
      {fibrilLayers.map((y, idx) => {
        const mainFill = idx < 2 ? '#C84B31' : idx < 4 ? '#CE563D' : '#D46249';
        const shadowFill = '#9A331D';
        const hiFill = '#E3846F';
        return (
          <g key={y}>
            {/* Disordered fuzzy coat N-terminal tail + tiny grey beads */}
            <path
              d={`M367 ${y + (idx % 2 === 0 ? -2 : 2.2)} C376 ${y - 4.5}, 386 ${y + 3.5}, 398 ${y}`}
              stroke="#7A8494"
              strokeWidth="1.45"
              fill="none"
              strokeLinecap="round"
            />
            <circle cx="372" cy={y + (idx % 2 === 0 ? -1.5 : 1.5)} r="1.5" fill="#7A8494" />
            <circle cx="384" cy={y + (idx % 2 === 0 ? 0.5 : -0.5)} r="1.5" fill="#7A8494" />

            {/* Beveled β1 (KLVFF) ribbon arrow */}
            <rect x="398" y={y - 4} width="58" height="8" fill={mainFill} />
            <rect x="398" y={y + 2} width="58" height="2" fill={shadowFill} fillOpacity="0.55" />
            <rect x="398" y={y - 4} width="58" height="1.2" fill={hiFill} fillOpacity="0.55" />
            <polygon points={`456,${y - 6.2} 465,${y} 456,${y + 6.2}`} fill={mainFill} />

            {/* G22 neutral loop elbow connecting β1 to β2 */}
            <path
              d={`M464 ${y} Q476 ${y - 7.5} 488 ${y}`}
              stroke="#6B4C45"
              strokeWidth="1.8"
              fill="none"
            />

            {/* Beveled β2 core ribbon arrow */}
            <rect x="488" y={y - 4} width="60" height="8" fill={mainFill} />
            <rect x="488" y={y + 2} width="60" height="2" fill={shadowFill} fillOpacity="0.55" />
            <rect x="488" y={y - 4} width="60" height="1.2" fill={hiFill} fillOpacity="0.55" />
            <polygon points={`548,${y - 6.2} 558,${y} 548,${y + 6.2}`} fill={mainFill} />
          </g>
        );
      })}

      {/* Crisp white square G22 mutation marker on top strand */}
      <rect x="471.5" y="87" width="9" height="9" fill="#FFFFFF" stroke="#14181F" strokeWidth="1.4" />

      {/* Interior 4.8Å lattice caliper with generous right padding */}
      <line x1="566" y1="117" x2="566" y2="138" stroke="#646E7D" strokeWidth="1.05" />
      <line x1="562.5" y1="117" x2="569.5" y2="117" stroke="#646E7D" strokeWidth="1.05" />
      <line x1="562.5" y1="138" x2="569.5" y2="138" stroke="#646E7D" strokeWidth="1.05" />
      <text x="572" y="130.5" fill="#47505E" fontSize="9.2" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        4.8Å
      </text>

      {/* 2-line bottom caption */}
      <text x="368" y="213" fill="#47505E" fontSize="10.1" fontWeight="500" fontFamily="Instrument Sans, sans-serif">
        Losing charge locks cores (<tspan fill="#A63923" fontWeight="600">ΔF +2.56 kcal/mol</tspan>)
      </text>
      <text x="368" y="227" fill="#7A8494" fontSize="9.5" fontFamily="Instrument Sans, sans-serif">
        Vertical bonds lock the growing clump
      </text>
    </svg>
  );
}

/** Rev-4 Condensed Mobile Hero SVG (350 x 134px) */
export function HeroLithographMobile() {
  return (
    <svg
      viewBox="0 0 350 134"
      width="100%"
      style={{ display: 'block' }}
      role="img"
      aria-label="Healthy flexible monomers kept apart by charges versus E22G mutated cryo-EM stacked cross-beta sheets"
    >
      {/* Left: Healthy Monomer */}
      <rect x="0.5" y="0.5" width="145" height="133" rx="4" fill="#F4F7FC" stroke="#D9E2F2" />
      <text x="11" y="19" fill="#2457C5" fontSize="8.5" fontWeight="600" letterSpacing="0.06em" fontFamily="IBM Plex Mono, monospace">
        01 · HEALTHY
      </text>
      {/* Shifting ghost conformer */}
      <path d="M14 58 C36 42, 62 78, 92 52 C110 38, 122 66, 134 58" stroke="#9BA6B8" strokeWidth="1" strokeDasharray="2 2" fill="none" opacity="0.7" />
      {/* Debye repulsion aura */}
      <circle cx="72" cy="64" r="18" fill="#2457C5" fillOpacity="0.08" stroke="#2457C5" strokeOpacity="0.22" strokeWidth="0.8" strokeDasharray="2 2" />
      <circle cx="72" cy="64" r="11" fill="#2457C5" fillOpacity="0.12" />
      {/* Bead-chain monomer */}
      <path d="M14 66 C34 52, 52 74, 72 64 C94 54, 112 52, 132 62" stroke="#313947" strokeWidth="1.8" fill="none" strokeLinecap="round" />
      <path d="M104 56 C114 54, 124 56, 132 62" stroke="#C84B31" strokeWidth="1.9" fill="none" strokeLinecap="round" />
      {[20, 34, 48, 94].map((x, idx) => (
        <circle key={x} cx={x} cy={idx === 1 ? 60 : idx === 2 ? 66 : 63} r="2.2" fill="#47505E" />
      ))}
      {[112, 124, 132].map((x, idx) => (
        <circle key={x} cx={x} cy={idx === 0 ? 55 : idx === 1 ? 58 : 62} r="2.5" fill="#C84B31" />
      ))}
      <circle cx="72" cy="64" r="5.5" fill="#2457C5" stroke="#FFFFFF" strokeWidth="1" />
      <line x1="69.2" y1="64" x2="74.8" y2="64" stroke="#FFFFFF" strokeWidth="1.4" />
      {/* Repulsion arrow + lower strand */}
      <line x1="72" y1="74" x2="72" y2="91" stroke="#2457C5" strokeWidth="1" strokeDasharray="2 1.8" />
      <path d="M20 98 C50 91, 86 101, 128 94" stroke="#8C97A8" strokeWidth="1.35" fill="none" />
      <circle cx="72" cy="96" r="4.2" fill="#3C69CC" />
      <line x1="69.8" y1="96" x2="74.2" y2="96" stroke="#FFFFFF" strokeWidth="1.15" />
      <text x="11" y="121" fill="#646E7D" fontSize="9.3" fontFamily="Instrument Sans, sans-serif">
        Charges repel monomers
      </text>

      {/* Center Transition */}
      <text x="175" y="57" textAnchor="middle" fill="#A63923" fontSize="9.5" fontWeight="600" fontFamily="IBM Plex Mono, monospace">
        E22G
      </text>
      <line x1="155" y1="66" x2="193" y2="66" stroke="#47505E" strokeWidth="1.3" />
      <path d="M189 62.5 L194.2 66 L189 69.5" stroke="#47505E" strokeWidth="1.3" fill="none" />

      {/* Right: 4-Layer Cryo-EM Cross-Beta Sheets */}
      <rect x="204.5" y="0.5" width="145" height="133" rx="4" fill="#FCF3F0" stroke="#ECD3CB" />
      <text x="215" y="19" fill="#A63923" fontSize="8.2" fontWeight="600" letterSpacing="0.05em" fontFamily="IBM Plex Mono, monospace">
        02 · MUTATED (ΔF +2.56)
      </text>
      {[246, 266, 304, 322].map((hx) => (
        <line key={hx} x1={hx} y1="43" x2={hx} y2="91" stroke="#8C301C" strokeOpacity="0.42" strokeWidth="0.9" strokeDasharray="1.5 1.8" />
      ))}
      {[43, 59, 75, 91].map((y, idx) => (
        <g key={y}>
          <path d={`M214 ${y + (idx % 2 === 0 ? -1 : 1)} C220 ${y - 2.5}, 225 ${y + 2}, 232 ${y}`} stroke="#7A8494" strokeWidth="1.15" fill="none" />
          <rect x="232" y={y - 3} width="38" height="6" fill="#C84B31" />
          <polygon points={`270,${y - 4.8} 276,${y} 270,${y + 4.8}`} fill="#C84B31" />
          <path d={`M275 ${y} Q283 ${y - 5.5} 291 ${y}`} stroke="#6B4C45" strokeWidth="1.4" fill="none" />
          <rect x="291" y={y - 3} width="38" height="6" fill="#C84B31" />
          <polygon points={`329,${y - 4.8} 336,${y} 329,${y + 4.8}`} fill="#C84B31" />
        </g>
      ))}
      <rect x="279.5" y="36.5" width="7" height="7" fill="#FFFFFF" stroke="#14181F" strokeWidth="1.25" />
      <text x="215" y="121" fill="#646E7D" fontSize="9.3" fontFamily="Instrument Sans, sans-serif">
        Cores zip into β-sheets
      </text>
    </svg>
  );
}

/** Rev-4 Regime Card 1 SVG: 3D shaded α-helix + 3-strand antiparallel β-sheet miniature (Fixed 3D Shape) */
export function FixedFoldRegimeSvg() {
  return (
    <svg viewBox="0 0 560 96" width="100%" style={{ display: 'block' }} aria-hidden="true">
      <rect x="0.5" y="0.5" width="559" height="95" rx="3" fill="#F2F6FC" stroke="#DCE5F4" />
      {/* Emblem box: 3D shaded α-helix + antiparallel β-sheet */}
      <rect x="22" y="18" width="60" height="60" rx="3" fill="#FFFFFF" stroke="#D5DFF2" />
      {/* Shaded α-helix ribbon on left */}
      <path d="M29 55 L34 39" stroke="#7EA0DF" strokeWidth="3.2" strokeLinecap="round" />
      <path d="M35 55 L40 39" stroke="#7EA0DF" strokeWidth="3.2" strokeLinecap="round" />
      <path d="M28 41 L35 55" stroke="#2457C5" strokeWidth="3.4" strokeLinecap="round" />
      <path d="M34 41 L41 55" stroke="#2457C5" strokeWidth="3.4" strokeLinecap="round" />
      {/* Connecting loop */}
      <path d="M41 41 C45 34, 48 34, 51 39" stroke="#6478A3" strokeWidth="1.2" fill="none" />
      {/* 3-strand antiparallel β-sheet arrows on right */}
      <rect x="50" y="37" width="21" height="4.2" fill="#2457C5" />
      <polygon points="71,35.5 76,39.1 71,42.7" fill="#2457C5" />
      <rect x="55" y="46" width="21" height="4.2" fill="#4A74CE" />
      <polygon points="55,44.5 50,48.1 55,51.7" fill="#4A74CE" />
      <rect x="50" y="55" width="21" height="4.2" fill="#2457C5" />
      <polygon points="71,53.5 76,57.1 71,60.7" fill="#2457C5" />
      {/* Active site marker */}
      <circle cx="62" cy="48" r="2.6" fill="#14181F" stroke="#FFFFFF" strokeWidth="1.1" />

      <text x="102" y="35" fill="#2457C5" fontSize="10.5" fontWeight="600" letterSpacing="0.06em" fontFamily="IBM Plex Mono, monospace">
        HIGH CONFIDENCE · ALPHAFOLD pLDDT ≥ 75
      </text>

      {/* Weight bar: z-scored AI model (0% physics) */}
      <rect x="102" y="45" width="432" height="10" fill="#2457C5" />
      <text x="102" y="72" fill="#14181F" fontSize="12" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        z-scored AI model
      </text>
      <text x="534" y="72" textAnchor="end" fill="#646E7D" fontSize="11.5" fontFamily="Instrument Sans, sans-serif">
        Physics weight = 0%
      </text>
    </svg>
  );
}

/** Rev-4 Regime Card 2 SVG: Stacked cross-β fibril + fuzzy-coat miniature (Flexible Strand) */
export function FlexibleStrandRegimeSvg() {
  return (
    <svg viewBox="0 0 560 96" width="100%" style={{ display: 'block' }} aria-hidden="true">
      <rect x="0.5" y="0.5" width="559" height="95" rx="3" fill="#FDF8F6" stroke="#EDD7D0" />
      {/* Emblem box: 3-layer stacked cross-β fibril + H-bonds */}
      <rect x="22" y="18" width="60" height="60" rx="3" fill="#FFFFFF" stroke="#E8C9C0" />
      {[46, 60].map((hx) => (
        <line key={hx} x1={hx} y1="35" x2={hx} y2="61" stroke="#8C301C" strokeOpacity="0.45" strokeWidth="1" strokeDasharray="1.5 1.8" />
      ))}
      {[36, 48, 60].map((y, idx) => (
        <g key={y}>
          <path d={`M27 ${y + (idx % 2 === 0 ? -1 : 1)} C31 ${y - 2.5}, 34 ${y + 2}, 38 ${y}`} stroke="#7A8494" strokeWidth="1.2" fill="none" />
          <rect x="38" y={y - 2.6} width="32" height="5.2" fill={idx === 1 ? '#A63923' : '#C84B31'} />
          <polygon points={`70,${y - 4.4} 76,${y} 70,${y + 4.4}`} fill={idx === 1 ? '#A63923' : '#C84B31'} />
        </g>
      ))}
      <rect x="50" y="32.5" width="6" height="6" fill="#FFFFFF" stroke="#14181F" strokeWidth="1.15" />

      <text x="102" y="35" fill="#A63923" fontSize="10.5" fontWeight="600" letterSpacing="0.06em" fontFamily="IBM Plex Mono, monospace">
        LOW CONFIDENCE · ALPHAFOLD pLDDT &lt; 75
      </text>

      {/* Weight bar: AI + ThermoIDP chemistry active */}
      <rect x="102" y="45" width="248" height="10" fill="#2457C5" />
      <rect x="352" y="45" width="182" height="10" fill="#C84B31" />
      <text x="102" y="72" fill="#14181F" fontSize="12" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        AI model
      </text>
      <text x="534" y="72" textAnchor="end" fill="#A63923" fontSize="12" fontWeight="600" fontFamily="Instrument Sans, sans-serif">
        + ThermoIDP chemistry active
      </text>
    </svg>
  );
}
