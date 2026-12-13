

The **Browser Demo** is ThermoIDP's interactive web workbench — a static Vite + React + TypeScript application that runs the exact same amino-acid chemistry scorer and AlphaFold2-gated AI fusion as the Python package, entirely on your device with no server round-trips. This walkthrough tours the demo end-to-end: launching it, picking a protein, scoring mutations, reading the results table and heatmap, blending in AI scores, and exporting your work back into Python. No prior web-development knowledge is required — if you can edit a text box, you can use every feature covered here.

![ThermoIDP hero figure](<https://github.com/ChimdinduDenalexOrakwue/thermoidp>/blob/main/docs/figures/thermoidp_hero.svg?raw=true)

Sources: [web/README.md](web/README.md#L1-L9), [web/src/App.tsx](web/src/App.tsx#L1-L25), [docs/figures/thermoidp_hero.svg](docs/figures/thermoidp_hero.svg)

## Launch the Demo in 60 Seconds

There are two ways to open the demo. The first is the deployed site: the app is a fully static build whose canonical home is [thermoidp.com](https://thermoidp.com/), and it deploys directly to Cloudflare Pages with `npm run build` producing a `dist/` folder. The second is running it locally from the `web/` directory — install dependencies once, then start the Vite dev server with hot reload.

| Command | What it does |
|---|---|
| `npm install` | Installs React, Vite, and TypeScript dependencies |
| `npm run dev` | Starts the local dev server for interactive use |
| `npm run test:parity` | Verifies < 1e-12 agreement with Python across 167 mutations × 3 modes + fusion |
| `npm run build` | Type-checks (`tsc -b`) and emits the static `dist/` app |
| `npm run preview` | Serves the built `dist/` folder locally |

The critical trust guarantee: the browser engine is not an approximation. It claims **< 1e-12 floating-point agreement** with the Python package, verified by a parity test on every build. Scores you see in the demo are the same numbers the Python CLI would produce.

Sources: [web/README.md](web/README.md#L1-L21), [web/package.json](web/package.json#L1-L24), [web/index.html](web/index.html#L15), [web/vite.config.ts](web/vite.config.ts#L1-L11)

## What You Are Looking At: Page Map

The page is a single scrolling workbench organized by **progressive disclosure** — a calm hero first, the interactive scorer second, and explanatory sections (how it works, benchmarks, Python SDK, references) below. All computation happens client-side: React state flows into the `engine/thermoidp.ts` module, which mirrors the Python scoring math using the same published chemistry scales (Wimley–White, Kyte–Doolittle, Chou–Fasman, Pace–Scholtz, CALVADOS-2, TOP-IDP).

```mermaid
flowchart TD
    H[Header nav<br/>Scorer · How it works · Benchmarks · Python] --> HERO[Hero<br/>'Predict when a mutation makes a protein clump']
    HERO -->|Try a mutation ↓| WB["Workbench #try-scorer<br/>Preset cards + mode switch"]
    WB -->|Chemistry only| CHEM["Mutation input → Results table<br/>+ Clumping Landscape Plate"]
    WB -->|Combine with AI| FUSION["AI Fusion panel<br/>CSV in → fused scores out"]
    CHEM -->|Scan all 19×L →| HEAT["Full-scan heatmap #heatmap-scan"]
    HEAT --> BENCH["How it works + ProteinGym benchmarks"]
    BENCH --> PY["Python SDK console #python"]
    PY --> REF[Reference drawers + footer]
```

| Page region | Anchor / element | Purpose |
|---|---|---|
| Header | `site-header` | Navigation links and GitHub |
| Hero | `hero-v2-section` | One-paragraph pitch; "Try a mutation ↓" button |
| Workbench | `#try-scorer` | Protein selection, mutation scoring, fusion, heatmap |
| Full scan | `#heatmap-scan` | All 19 × L single substitutions as a color grid |
| Education | `#how-it-works`, `#benchmarks` | Method summary and verified benchmark numbers |
| Bridge | `#python` | Install commands (`uv`, `uvx`, `pip`) and code |

Sources: [web/src/App.tsx](web/src/App.tsx#L189-L304), [web/src/App.tsx](web/src/App.tsx#L545-L557), [web/src/engine/thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16)

## Step 1 — Pick a Protein (or Paste Your Own)

Directly under the workbench title you'll see four cards: **Amyloid-β42** (linked to Alzheimer's plaques), **TDP-43** (linked to ALS & dementia), **α-Synuclein**, and a dashed **"+ Custom protein"** card. Clicking a preset card loads its sequence, residue-number offset, a curated default mutation list, and a demo fusion CSV — everything is pre-wired so the very first click already produces meaningful scores.

| Card | Preset ID | Domain range | Offset | Mean AF2 pLDDT | Seeded mutations |
|---|---|---|---|---|---|
| Amyloid-β42 | `A4_HUMAN` | 672–713 (42 aa) | 1 | 46.4 | `E22G, D23N, K16A, F19P, I31D` |
| TDP-43 | `TADBP_HUMAN` | 267–414 (148 aa) | 267 | 42.0 | `A321V, M337V, G294A, Q331K, I318P` |
| α-Synuclein | `SYUA_HUMAN` | — | — | 71.8 | preset-defined |
| Custom | `CUSTOM` | your FASTA | user-set | — | your own |

If you choose **Custom**, a FASTA box appears. Three rules apply: (1) the sequence must contain **at least 13 amino acids**, (2) only the **20 standard amino-acid letters** are accepted — the parser rejects anything else with a clear error naming the invalid symbols, and (3) the **Start position** field sets the offset used to label positions in mutations (important if your fragment starts mid-protein, like TDP-43's residue 267). FASTA headers (lines starting with `>`) and whitespace are stripped automatically.

Sources: [web/src/App.tsx](web/src/App.tsx#L29-L42), [web/src/App.tsx](web/src/App.tsx#L340-L370), [web/src/App.tsx](web/src/App.tsx#L394-L426), [web/src/engine/thermoidp.ts](web/src/engine/thermoidp.ts#L292-L313), [web/src/engine/presets.ts](web/src/engine/presets.ts#L91-L200)

> [!TIP]
> The workbench state is deep-linkable: append `?preset=TADBP_HUMAN&mode=fusion&scan=1` to the URL and the page loads exactly that configuration — useful for sharing a specific experiment with a colleague.

## Step 2 — Score Mutations in Chemistry-Only Mode

With the **"Chemistry only"** tab active (the default), scoring starts immediately: type mutations into the input bar using standard syntax — `E22G` means "position 22, glutamate → glycine" — separated by commas, semicolons, or new lines. There is **no "Score" button**: every keystroke re-runs the engine reactively, and the results table updates in well under the app's 2 ms budget for mutation lists.

Three helpers reduce typing for the preset proteins:

- **Quick panels** — one-click buttons such as *"Alzheimer's examples"* (`E22G, D23N, E22Q, K16A, A21G, F19P, I31D`) and *"Clump-blockers"* (`F19P, F20P, I31D, I31P, I32P, L34D, V40D`) that fill the input with curated, literature-anchored sets.
- **Landscape pins** — clicking a pin on the hotspot plate (next section) appends that mutation to your list without duplicates.
- **Wild-type validation** — each mutation is checked against the sequence (`validateWt: true`), so `F19P` fails politely with an explanatory error if position 19 is not an F.

The **Results table** is where you read outcomes. Each row shows the mutation, a colored **Clumping shift (ΔF) in kcal/mol** with a diverging bar, and a plain-English *"What it does"* explanation. The color convention is consistent everywhere in the app: **red/positive = more clumping, blue/negative = less clumping**, with a ±3 kcal/mol visual scale. Clicking a row expands it for more detail, and the **"Show full chemistry breakdown"** checkbox reveals per-channel columns — Stickiness (β), Helix (α), Charge, and Δq — that decompose the total into its physical contributions.

| Column | Meaning for beginners |
|---|---|
| Mutation | Variant label, with a context subtitle (e.g., *"Arctic · early Alzheimer's"*) |
| Clumping shift (kcal/mol) | Estimated ΔF of clumping energy; **+** = stickier, **−** = less sticky |
| What it does | Plain-language chemistry interpretation |
| Stickiness (β), Helix (α), Charge, Δq | Optional per-channel decomposition (toggle) |
| Energy | Diverging bar visualization of sign and magnitude |

Sources: [web/src/App.tsx](web/src/App.tsx#L97-L126), [web/src/App.tsx](web/src/App.tsx#L447-L511), [web/src/engine/utils.ts](web/src/engine/utils.ts#L8-L13), [web/src/components/ResultsTable.tsx](web/src/components/ResultsTable.tsx#L21-L110), [web/src/engine/thermoidp.ts](web/src/engine/thermoidp.ts#L152-L164)

> [!TIP]
> Most "invalid mutation" surprises with custom sequences are **offset mismatches**, not bad input: the position number in `E22G` is interpreted relative to your Start position, so pasting a fragment that begins at UniProt residue 267 requires offset 267 for positions to line up.

## Step 3 — Read the Clumping Landscape Plate

Above the results table, the **Clumping Landscape Plate** renders the wild-type protein as a per-residue free-energy profile. Two traces are drawn from the wild-type evaluation: the per-residue mixing free energy (local "stickiness") and the core occupancy probability — so you can see, at a glance, which stretches of the sequence are chemically prone to stacking before you mutate anything.

Your scored mutations are **pinned onto this landscape**: the strongest-scoring mutation touching each site gets a labeled pin (up to 10 on desktop, 5 on mobile), letting you connect a score like `+0.41 kcal/mol` back to its physical neighborhood. Preset proteins additionally show **region annotations** — for Amyloid-β42, shaded bands mark the *"Sticky middle patch" (17–21)* and the *"Primary clumping core" (29–42)*, the exact regions where familial Alzheimer's mutations cluster. A **"Show sequence"** toggle reveals the letter-by-letter sequence with per-residue detail, and a small **AlphaFold2 mean-pLDDT badge** reminds you how disordered the protein is (46.4 for Aβ42 — very low, hence "flexible").

Sources: [web/src/components/SequenceHotspotPlate.tsx](web/src/components/SequenceHotspotPlate.tsx#L11-L90), [web/src/App.tsx](web/src/App.tsx#L431-L445), [web/src/engine/presets.ts](web/src/engine/presets.ts#L91-L135), [web/src/engine/thermoidp.ts](web/src/engine/thermoidp.ts#L166-L181)

## Step 4 — Scan Every Possible Single Mutation as a Heatmap

The **"Scan all 798 mutations →"** button (the count is computed as 19 × L — every residue swapped to each of the 19 alternatives) opens the **full-scan heatmap** in seconds despite computing 798 scores. The grid is organized with sequence positions across the columns and the 20 amino acids down the rows in a chemistry-sorted order — `WFYILVMCAGTSNQHKRDEP` — grouped into **Water-repelling** (often increases clumping), **Neutral/polar**, and **Charged & proline** (usually blocks clumping) bands.

Cell color uses the same polarity language as the results table: white is neutral, shading toward **red for positive (clumpier)** and **blue for negative (less clumpy)** ΔF, with saturation capped at ±3.5 / ±5.5 kcal/mol respectively. Preset proteins overlay **bracket annotations** (e.g., *"Sticky patch"*, *"E22/D23"*), and clicking any cell shows a detail card with the plain-English explanation plus an **"Add to list"** action that pushes the mutation into your main input. A **Download CSV** button exports the entire scan (`thermoidp_<protein>_<n>_scan.csv`).

```mermaid
flowchart LR
    A["Scan all 19×L button"] --> B["scanSingleMutants<br/>(zs_additive, offset)"]
    B --> C["798 scores in < 6 ms"]
    C --> D["Color grid + brackets"]
    D --> E["Click cell → detail card"]
    E --> F["Add to mutation list"]
    D --> G["Download full-scan CSV"]
```

Sources: [web/src/App.tsx](web/src/App.tsx#L478-L483), [web/src/App.tsx](web/src/App.tsx#L529-L541), [web/src/components/FullScanHeatmap.tsx](web/src/components/FullScanHeatmap.tsx#L30-L93), [web/src/engine/presets.ts](web/src/engine/presets.ts#L62-L88)

## Step 5 — Combine Chemistry With AI Scores (Fusion Mode)

Switching to the **"Combine with AI"** tab swaps the mutation bar for the **AI Fusion panel**. This is where ThermoIDP addresses its core thesis — AI protein-language models miss disordered-region effects — by blending an external AI score with the physics score. You paste a CSV with (at minimum) two columns, `mutation` and an AI score; an optional `alphafold_confidence` column unlocks confidence gating. Header detection is forgiving: it recognizes synonyms like `mutant`, `variant`, or `mutation_id`, handles tab or comma delimiters, camelCase headers, and deliberately **never treats experimental ground-truth columns** (`dms_score`, `y_true`, etc.) as AI scores.

Each preset ships a working **demo CSV** pre-loaded into the panel, so you can explore fusion with zero setup:

```
# Example CSV columns (AlphaFold confidence is optional)
mutation, ai_score, alphafold_confidence
E22G, 0.41, 41.2
D23N, 0.58, 42.8
...
```

The panel offers two fusion modes with distinct behavior: **`af2_gated`** scales how much physics is mixed in based on per-residue AlphaFold pLDDT confidence (fully rigid, high-pLDDT regions trust the AI's own prediction and reduce the physics weight), while **`ungated`** applies a fixed blend weight to everything. An annotated SVG diagram in the panel visualizes the gating ramp — **100% / 50% / 0%** physics weight across pLDDT bands 0–50 / 50–75 / 75–100 — with the three preset proteins anchored on the flexible end (TDP-43 at 42.0, Aβ42 at 46.4) and α-Synuclein (71.8) partway up. Output includes fused scores, per-variant **gate weights**, and how many variants were gated versus untouched.

Sources: [web/src/App.tsx](web/src/App.tsx#L317-L336), [web/src/App.tsx](web/src/App.tsx#L513-L527), [web/src/components/AiFusionPanel.tsx](web/src/components/AiFusionPanel.tsx#L25-L40), [web/src/engine/utils.ts](web/src/engine/utils.ts#L98-L104), [web/src/engine/presets.ts](web/src/engine/presets.ts#L136-L142), [web/src/engine/thermoidp.ts](web/src/engine/thermoidp.ts#L197-L205)

## Step 6 — Export Results and Bridge Back to Python

Every workflow exits through two buttons on the results table: **Download CSV** and **Copy Python**. The CSV export is analysis-ready, carrying the score plus every chemistry channel at six-decimal precision:

| CSV column group | Columns |
|---|---|
| Identity & total | `mutant`, `thermoidp_score_kcal`, `mode` |
| Macrostate shifts | `cross_beta_shift`, `membrane_helix_shift`, `electrostatic_shift` |
| Chemistry channels | `dry_hydropathy_kcal`, `octanol_transfer_kcal`, `interface_transfer_kcal`, `beta_propensity_kcal`, `helix_propensity_kcal`, `proline_penalty_kcal` |
| Compositional | `delta_charge`, `delta_aromatic` |
| Fusion only | `plm_score`, `plddt_used`, `plddt_source`, `disorder_gate`, `fused_score` |

The **Copy Python** action is the demo's bridge back to the library: it inspects your current UI state — chosen preset (or custom sequence), the exact mutation list on screen, the mode, the offset, whether the full scan is open, and the fusion mode — and generates a matching `thermoidp` snippet. For example, a preset with fusion enabled produces:

```python
from thermoidp import PRESETS, score_mutations, fuse_af2_gated

seq = PRESETS["A4_HUMAN"].sequence
thermo = [r.score for r in score_mutations(seq, mutants)]
fused = fuse_af2_gated(plm_scores, thermo, plddt_scores)
```

The same state also feeds the **Python SDK section** near the page footer, which shows `uv` / `uvx` / `pip` install commands alongside your working snippet — so the demo doubles as an interactive code generator for the CLI workflow.

Sources: [web/src/engine/utils.ts](web/src/engine/utils.ts#L1455-L1519), [web/src/engine/utils.ts](web/src/engine/utils.ts#L1521-L1573), [web/src/App.tsx](web/src/App.tsx#L144-L171), [web/src/App.tsx](web/src/App.tsx#L548-L554)

## Deep Links, Troubleshooting, and Where to Go Next

Three URL parameters reproduce any demo configuration: `preset` (`A4_HUMAN`, `TADBP_HUMAN`, `SYUA_HUMAN`, or `CUSTOM`), `mode` (`chemistry` or `fusion`), and `scan` (`1` opens the heatmap). Anything unrecognized falls back safely to the defaults — Amyloid-β42, chemistry mode, no scan.

| Symptom | Cause | Fix |
|---|---|---|
| *"Invalid amino acid symbol(s): …"* | Non-standard letters (`B`, `X`, `Z`, `*`, `-`) in a custom sequence | Strip them; only the 20 standard residues are supported |
| *"Sequence has N building blocks — enter at least 13"* | Custom sequence too short for the macrostate model | Paste ≥ 13 residues |
| Mutation row fails to score | Position/residue mismatch, usually an offset issue | Verify the letter at that position matches your sequence and offset |
| Fusion table error on row 1 | Fewer than 2 columns, or malformed header | Keep at least `mutation, ai_score`; check delimiters |
| Heatmap brackets missing | Sequence longer than the annotation limit (L > 160) | Expected behavior for long custom sequences |

You have now completed the full user journey — launch, score, scan, fuse, export. To understand what the numbers mean and how the engine achieves them, follow this reading path: start with [Preset Proteins and Scoring Modes](4-preset-proteins-and-scoring-modes) to compare the demo proteins and the `zs_additive` / `zs_2macro` / `zs_3macro` modes, then [Additive Energy Channels](8-additive-energy-channels) for the chemistry columns you toggled in the results table, and [pLM Score Blending Rules](11-plm-score-blending-rules) plus [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating) for the fusion tab's mathematics. For the engineering side of what you just used, continue to [TypeScript Engine Parity](18-typescript-engine-parity) and [React Visualization Components](19-react-visualization-components).
