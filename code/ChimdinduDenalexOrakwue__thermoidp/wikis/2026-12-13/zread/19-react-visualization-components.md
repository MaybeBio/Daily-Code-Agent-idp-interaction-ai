

This page explains how the ThermoIDP browser demo turns raw physics numbers into interactive graphics. The entire frontend lives in `web/src`, where a single `App.tsx` orchestrates four hand-built visualization components — a full mutational-scan heatmap, a per-residue clumping landscape, a mutation results table, and an AI-fusion gating diagram — all rendered with plain SVG and React state, with zero charting libraries. By the end, you will understand how each visual is constructed, how it stays in sync with the scoring engine, and the beginner-friendly React patterns (memoized derived data, key-indexed maps, portals) that keep it fast.

Sources: [App.tsx](/web/src/App.tsx#L1-L24), [FullScanHeatmap.tsx](/web/src/components/FullScanHeatmap.tsx#L41-L58)

## Architecture at a Glance

`App.tsx` is the only stateful orchestrator: it holds the selected preset, workbench mode (`chemistry` or `fusion`), mutation input text, and heatmap visibility, then passes data down as props. Every visualization component is a pure renderer — it receives sequences, scores, and callbacks, and it computes its own SVG geometry internally. This one-way data flow means you can read any component in isolation and know exactly where its data comes from.

```mermaid
graph TD
    APP["App.tsx - state owner + orchestrator"]
    APP -->|"chemistry mode"| SHP["SequenceHotspotPlate<br/>per-residue clumping landscape"]
    APP -->|"chemistry mode"| RT["ResultsTable<br/>scored mutations"]
    APP -->|"scan toggled"| FSH["FullScanHeatmap<br/>19 x L mutation grid"]
    APP -->|"fusion mode"| AFP["AiFusionPanel<br/>gating diagram + fusion"]
    SHP --> IT["InfoTooltip<br/>portal popover"]
    RT --> IT
    FSH --> IT
    AFP --> IT
    ENG["engine/ - thermoidp.ts, presets.ts, utils.ts"]
    SHP --> ENG
    FSH --> ENG
    RT --> ENG
    AFP --> ENG
```

The catalog below summarizes each file's role so you can jump straight to the section that interests you.

| File | Role | Visual output | Engine functions consumed |
|---|---|---|---|
| `App.tsx` | State owner, mode switching, URL params | Page layout + section wiring | `evaluateWT`, `scoreMutations`, `cleanSequence` |
| `FullScanHeatmap.tsx` | Every single-site mutation at once | 19 × L SVG heatmap with chemistry brackets | `scanSingleMutants`, `exportScoresToCsv` |
| `SequenceHotspotPlate.tsx` | Where clumping happens along the chain | Landscape line + core gradient + mutation pins | `parseMutantString`, `AA20` |
| `ResultsTable.tsx` | Your chosen mutations, explained | Table with diverging bars + expandable rows | `interpretScorePlain`, `explainMutationPlain` |
| `AiFusionPanel.tsx` | Blend AI scores with chemistry | Two-tier pLDDT gating diagram + fused table | `parseFusionTable`, `fuseAf2Gated`, `fusePlmScores` |
| `InfoTooltip.tsx` | Shared "?" popover | Portal-rendered, viewport-aware tooltip | none (pure UI) |

Sources: [App.tsx](/web/src/App.tsx#L26-L29), [ResultsTable.tsx](/web/src/components/ResultsTable.tsx#L12-L19), [AiFusionPanel.tsx](/web/src/components/AiFusionPanel.tsx#L28-L30)

## The Data Pipeline: From Engine Call to Pixel

Nothing in this app fetches scores from a server — the TypeScript engine is called directly inside `useMemo` hooks, so visuals recompute synchronously when inputs change. In `App.tsx`, three derived states form a pipeline: `seqState` (validated sequence + offset), `wtSummary` (per-residue physics from `evaluateWT`), and `scoringState` (each parsed mutation scored via `scoreMutations`). Because these hooks declare their dependencies (`[seqState.sequence]`, etc.), React only recomputes when the sequence or mutation text actually changes, and the components below never re-run the engine on unrelated re-renders.

The app also reads its initial state from URL query parameters (`?preset=`, `?mode=`, `?scan=`) in `getInitialQuery`, so a finished analysis — say, a heatmap open on α-Synuclein in fusion mode — can be shared as a link that restores the exact view.

```mermaid
graph LR
    Q["URL params<br/>preset / mode / scan"] --> ST["App state<br/>selectedPreset, workbenchMode,<br/>mutationInput, showHeatmap"]
    ST -->|"useMemo"| SEQ["seqState<br/>cleaned sequence + offset"]
    SEQ -->|"evaluateWT"| WT["wtSummary<br/>residue_neg_g_mix,<br/>residue_core_occupancy"]
    SEQ -->|"scoreMutations loop"| SC["scoringState<br/>MutationScore array"]
    WT --> SHP["SequenceHotspotPlate"]
    SC --> SHP
    SC --> RT["ResultsTable"]
    SEQ --> FSH["FullScanHeatmap"]
    SC -->|"quick-add callback"| ST
```

Notice the feedback loop in the diagram: visualization components call `onAddMutation` / `onQuickAddMutation`, which append mutation codes back into `App`'s input string — clicking graphics and typing are treated identically. This "visuals write back to state" pattern is why the heatmap and the results table always stay consistent.

Sources: [App.tsx](/web/src/App.tsx#L31-L42), [App.tsx](/web/src/App.tsx#L71-L123), [App.tsx](/web/src/App.tsx#L428-L445)

## FullScanHeatmap: Every Possible Mutation in One Grid

The heatmap is the app's most data-dense visual: a grid of 19 rows (each replacement amino acid, in a fixed chemistry-grouped order) × L columns (every position in the protein), covering roughly 19·L mutations — about 1,700 for the 88-residue Aβ42 preset. All of it is computed in one `useMemo` that calls `scanSingleMutants` with the `zs_additive` mode and builds two structures: a `list` array for CSV export and a `byKey` Map keyed by mutation strings like `"A21G"` for instant lookup during rendering.

| Geometry decision | Short sequences (L ≤ 50) | Long sequences (L > 50) |
|---|---|---|
| Cell width / gap | 22 px / 2 px | 10 px / 1 px |
| Top WT letters shown | Yes, above grid | No (space) |
| Region brackets | Shown up to L ≤ 160 | Hidden |
| Scroll behavior | SVG scales to container width | Horizontal scroll with hint text |
| Position tick step | Every 7 residues | Every 20 residues |

Color is where the physics becomes intuition: a tiny helper (`lerpRgb`) linearly interpolates RGB channels between three anchor colors, and `scoreToColor` maps each ΔF value onto that scale — negative scores (less clumping) blend the paper mid-tone toward blue, positive scores toward copper red, saturating at +3.5 / −5.5 kcal/mol. Wild-type cells never get a color at all; they are drawn as a small dot on the paper background so the "original letter" reads as neutral ground.

| Score sign | Meaning | Color path | Saturation limit |
|---|---|---|---|
| score ≥ 0 | More clumping | `#F7F6F2` → `#C84B31` (copper) | full red at +3.5 |
| score < 0 | Less clumping | `#F7F6F2` → `#2457C5` (blue) | full blue at −5.5 |
| wild-type cell | Reference | dot on `#F7F6F2` | n/a |

Interaction follows the same plain-language philosophy: hovering a cell selects that mutant, and clicking both selects it and fires `onAddMutation(item.mutant)`, which appends the code to the results table's input and shows a short "Added … to table ✓" toast that clears itself after 1.8 seconds via `setTimeout`. Below the grid, an inspector bar translates the selected cell using `explainMutationPlain`, so a beginner can click any square and read a sentence about what the substitution does rather than decode a number. A "Download N-row CSV" button streams the full scan through `exportScoresToCsv` and a temporary `Blob` URL, giving you the same data the picture shows.

> [!TIP]
> The `byKey` Map is the performance trick here: with ~1,700 possible cells, keying scores by their mutant string (`byKey.set(item.mutant, item)`) lets each cell resolve its color with one O(1) lookup instead of scanning an array per render — a pattern worth copying whenever you draw large keyable datasets.

Sources: [FullScanHeatmap.tsx](/web/src/components/FullScanHeatmap.tsx#L22-L39), [FullScanHeatmap.tsx](/web/src/components/FullScanHeatmap.tsx#L51-L96), [FullScanHeatmap.tsx](/web/src/components/FullScanHeatmap.tsx#L200-L321)

## SequenceHotspotPlate: A Landscape of Sticky Regions

Where the heatmap answers "what would happen anywhere?", the plate answers "where does this protein want to clump?" It receives the wild-type summary from `evaluateWT` and draws two series per residue: `residue_neg_g_mix` as a solid copper line (the clumping drive — above the dashed zero line means sticky, below means water-friendly) and `residue_core_occupancy` as a layered vertical-gradient area rising from the baseline, shading the "sticky core" where strands tend to lock together. Direction labels ("More sticky ↑" / "Water-friendly ↓") replace axis numbers, keeping the chart readable without any physics background.

Active mutations are pinned onto this landscape: the component parses each scored result with `parseMutantString`, maps every touched position to its strongest mutation, sorts the pins left-to-right, and keeps only the top 5 (narrow screens) or 10 (desktop). A small stagger algorithm then alternates stem direction above or below the line whenever two labels would collide (checked against a `labelMinGap` of 44–58 px), which is a lightweight, dependency-free fix for the classic overlapping-label problem in custom charts.

The component is also the app's most responsive one: it tracks a `matchMedia('(max-width: 639px)')` query and swaps between a 440-px compact layout and a 1200-px desktop layout, halving the pin budget and trimming position ticks to the first/middle/last on phones. A collapsible amino-acid ribbon (enabled by a toggle button) renders the sequence as clickable tiles when L ≤ 55 — clicking a tile opens a 19-button substitution picker that calls `onQuickAddMutation` — while longer sequences fall back to a monospace text box. Region tags from the preset (for example TDP-43's annotated domains) appear beneath the plot as labeled chips.

Sources: [SequenceHotspotPlate.tsx](/web/src/components/SequenceHotspotPlate.tsx#L36-L49), [SequenceHotspotPlate.tsx](/web/src/components/SequenceHotspotPlate.tsx#L51-L108), [SequenceHotspotPlate.tsx](/web/src/components/SequenceHotspotPlate.tsx#L224-L354)

## ResultsTable: Progressive Disclosure, Not Data Dumping

The results table scores exactly the mutations you typed and refuses to overwhelm you: the default columns are Mutation, Clumping shift (ΔF in kcal/mol), a plain-English "What it does" summary, and a Details toggle. The signature element is `DivergingBar`, a 116 × 14 px inline SVG that draws a center hairline with a small rectangle growing left (blue, negative) or right (copper, positive), clamped to ±3.0 kcal/mol so one extreme mutation cannot flatten every other bar's scale.

Clicking a row (or its "Details +" button) expands a detail grid beneath it with the full energy channel breakdown — exact ΔF, sheet stickiness ΔΦβ, helix tendency ΔΦα, charge barrier, Δq, octanol/Kyte–Dohydropathy transfer terms, and the proline bend penalty — mirroring the additive channels documented in [Additive Energy Channels](8-additive-energy-channels). A "Show full chemistry breakdown" checkbox in `App.tsx` promotes those same columns into the table header for side-by-side comparison.

| Rendering path | Trigger | Output |
|---|---|---|
| Desktop table | default viewport | Flat hairline table, expandable detail rows |
| Mobile cards | `.mobile-results-list` media styles | Stacked plain-English cards per mutation |
| Empty state | zero parsed mutations | Hint box with example syntax (`E22G`, `F19P`) |

Every number is routed through formatting helpers (`formatSigned`, `formatChargeDelta`) and interpretation helpers (`interpretScorePlain`) from `engine/utils.ts`, so sign conventions and wording stay identical across the table, the heatmap inspector, and the fusion panel. This single-source formatting is what makes the cross-component experience feel like one product rather than four separate charts.

Sources: [ResultsTable.tsx](/web/src/components/ResultsTable.tsx#L21-L45), [ResultsTable.tsx](/web/src/components/ResultsTable.tsx#L58-L158), [ResultsTable.tsx](/web/src/components/ResultsTable.tsx#L160-L200)

## AiFusionPanel: Drawing the Confidence Gate

The fusion panel is where chemistry meets machine learning: you paste a CSV of zero-shot model scores, the panel re-scores each mutation with the local engine, and blends the two. Its centerpiece diagram, `StructuralTransitionGatingSvg` (520 × 218 px), is explicitly annotated in-source as a "Rev-4 2-Tier Structural-Spectrum" visual — the top tier shows three cards spanning pLDDT ranges (flexible ensemble < 50, partial fold 50–75, rigid fold ≥ 75) with schematic squiggle/helix art, and the bottom tier draws the piecewise gating ramp (100% chemistry weight below pLDDT 50, fading to 0% at 75) with four verified ProteinGym anchor points: TDP-43 (42.0), Aβ42 (46.4), α-Synuclein (71.8), and 161 high-pLDDT folded assays (≥ 85). Because the current preset's mean pLDDT is passed in, the diagram highlights the matching anchor with a ring or outline, connecting the abstract curve to the protein you are actually studying.

The blending pipeline is one large `useMemo`: `parseFusionTable` reads the pasted CSV, each row is re-scored locally with `scoreMutations`, a per-row pLDDT value is resolved through a documented fallback chain, and finally `fuseAf2Gated` or `fusePlmScores` produces the fused result. Missing confidence values are handled honestly and visibly — the panel tracks a `fallbackKind` so it can tell you whether it used the preset mean or a conservative default.

| Fallback situation | pLDDT used | Tracked as |
|---|---|---|
| CSV has a confidence column | Row value | `'input'` |
| Ungated mode (confidence unused) | Row value | `'unused'` |
| Missing cell, preset known | Preset mean pLDDT | `'preset_mean'` |
| Missing cell, custom sequence | 85.0 (folded default) | `'default_fallback'` |

The input UX auto-detects candidate columns: if a pasted table has more than one plausible score or confidence column, dropdown pickers appear (guarded by `headerKey` so switching tables resets your choices), and two radio options — "Only adjust low-confidence sites" (the gated mode) versus "Blend everywhere" (a flat 20% chemistry weight) — carry their formulas inside `InfoTooltip` text so the math is never hidden. Fused scores export through `handleDownloadFused`, preserving the raw AI score, the chemistry score, the pLDDT source, and the final blended value per row. The gating formula and its motivation are covered in depth in [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating) and [pLM Score Blending Rules](11-plm-score-blending-rules).

Sources: [AiFusionPanel.tsx](/web/src/components/AiFusionPanel.tsx#L28-L120), [AiFusionPanel.tsx](/web/src/components/AiFusionPanel.tsx#L200-L397), [AiFusionPanel.tsx](/web/src/components/AiFusionPanel.tsx#L440-L556)

## InfoTooltip: One Accessible Popover for Everything

Nearly every cryptic term on the page hides a small "?" button, and they all share one component. `InfoTooltip` renders its popover with `createPortal` into `document.body`, which frees the bubble from any parent's `overflow` clipping — essential inside scrollable heatmap containers. A `positionPopover` callback measures the trigger and popover rectangles, flips the bubble above the trigger when there is no room below, and clamps it inside the viewport with a 12 px margin; it re-runs on `resize` and (captured) `scroll` events.

Accessibility is treated as a first-class feature, not an afterthought: the trigger is a real `<button>` with `aria-expanded` and `aria-describedby`, the bubble carries `role="tooltip"`, Escape closes it, and it opens on hover, keyboard focus, or a click that "pins" it open. Coordination across the page is elegantly simple — opening one tooltip dispatches a `thermoidp-tooltip-open` CustomEvent carrying its React `useId()`, and every open tooltip listens for that event and closes itself when a different id arrives, guaranteeing exactly one popover is ever visible.

> [!TIP]
> When several floating widgets must be mutually exclusive, a window CustomEvent keyed by a stable id (here from `useId()`) is a minimal alternative to global state libraries — each widget only needs to listen and self-close, with no shared store to wire up.

Sources: [InfoTooltip.tsx](/web/src/components/InfoTooltip.tsx#L29-L73), [InfoTooltip.tsx](/web/src/components/InfoTooltip.tsx#L75-L127), [InfoTooltip.tsx](/web/src/components/InfoTooltip.tsx#L129-L167)

## Conventions Worth Stealing

Four transferable principles run through every file in this layer. First, **no charting libraries**: every visual is authored SVG built from `Array.map` over data, which keeps the bundle tiny, makes each mark inspectable in DevTools, and gives full control over typography and the paper-tone palette (blue `#2457C5` / copper `#C84B31` / paper `#F7F6F2` recur across all four components as a consistent semantic language). Second, **derive, don't duplicate**: all expensive computation lives in `useMemo` with explicit dependencies, so components re-render cheaply while results stay deterministic.

Third, **write for the non-expert**: each graphic pairs numbers with plain sentences ("Blocks clumping" / "Increases clumping", "More sticky ↑"), expandable details, and tooltips, an approach any scientific tool can adopt. Fourth, **respect all inputs**: SVGs carry `role="img"` and descriptive `aria-label`s, tooltips are keyboard-reachable, layout switches track media queries, and shareable URLs encode the workbench state — small habits that compound into a genuinely accessible product.

Sources: [FullScanHeatmap.tsx](/web/src/components/FullScanHeatmap.tsx#L99-L108), [SequenceHotspotPlate.tsx](/web/src/components/SequenceHotspotPlate.tsx#L110-L113), [AiFusionPanel.tsx](/web/src/components/AiFusionPanel.tsx#L513-L546)

## Where to Go Next

To see these components from a user's perspective, follow the click path in [Browser Demo Walkthrough](5-browser-demo-walkthrough); to understand the scores the visuals display, read [Additive Energy Channels](8-additive-energy-channels) and [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating). The numbers themselves come from the TypeScript engine — its fidelity guarantees are explained in the preceding page, [TypeScript Engine Parity](18-typescript-engine-parity), and the automated checks that keep all four implementations in agreement await you in [Cross-Language Parity Testing](20-cross-language-parity-testing).
