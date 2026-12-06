

This page documents `lis_to_cxc.py`, the toolkit's bridge from computed scores to 3D visualization. It reads one or more `*_lis_analysis.csv` files produced by the CLI pipeline, locates the referenced structure files, and emits ready-to-open ChimeraX command scripts (`.cxc`) that load a predicted complex and paint each chain's interface residues using the same visual conventions as the LIVIA web tool. The scope here covers the tool's input contracts, the anatomy of the generated scripts, the per-chain coloring model, the filtering pipeline, and the optional LIR-only partial-structure export. For how the scores themselves are computed, see [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview); for the meaning of each CSV column this tool consumes, see [CSV Output Column Reference](17-csv-output-column-reference).

Sources: [lis_to_cxc.py](lis_to_cxc.py#L1-L24)

## Position in the Toolkit

`lis_to_cxc.py` is a downstream consumer, fully decoupled from the scoring engine. It never recomputes anything geometric or statistical — it treats the CSV as the single source of truth, resolves each row's `structure_file` by recursive lookup under `--pdb-root`, and translates scores plus residue-index lists into ChimeraX commands. This separation means the visualizer works with any predictor the pipeline supports (ColabFold/AlphaFold-Multimer, AlphaFold 3, Boltz-2, Chai-1, OpenFold3) without modification.

```mermaid
flowchart LR
    subgraph Inputs["Inputs"]
        CSV["*_lis_analysis.csv<br/>(lis.py / LIVIA export)"]
        STR["*.cif / *.pdb models<br/>under --pdb-root (recursive)"]
        MD["--metadata TSV<br/>(optional passthrough)"]
    end
    subgraph Tool["lis_to_cxc.py"]
        R["read_lis_csv<br/>3-schema normalization"]
        FIL["Filters<br/>cutoff / pairs / top-n / best-rank"]
        GRP["Group by<br/>(fold, rank, model)"]
        EM["emit_cxc<br/>2-phase coloring emitter"]
        LX["LIR partial-PDB extractor"]
    end
    subgraph Out["Outputs (--out/)"]
        CXC["&lt;fold&gt;__rank&lt;N&gt;_model&lt;M&gt;_interface.cxc"]
        SUM["summary.tsv<br/>(opt-in via --summary)"]
        LPDB["*_LIR.pdb<br/>(opt-in via --save-lir-pdb)"]
    end
    CSV --> R --> FIL --> GRP --> EM --> CXC
    STR --> EM
    MD --> EM
    GRP --> LX --> LPDB
    EM -. opt-in .-> SUM
```

Because output is purely textual ChimeraX commands, every generated file is inspectable and reproducible: the header embeds provenance (absolute paths of source CSV, structure, and the cxc itself) plus the gap-fill setting used, so a figure can always be traced back to its inputs.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L3-L24), [lis_to_cxc.py](lis_to_cxc.py#L363-L373)

## Input Contracts: Schema Normalization

The reader accepts three CSV variants found in the wild and normalizes them into one internal representation. Variant detection is column-based, not filename-based: a file with `name` + `chain_i` is modern schema; a file with `Protein_1` + `Local Interaction Score (Interface)` is the old AF2-multimer batch format.

| Variant | Origin | Distinguishing features | Normalization applied |
|---|---|---|---|
| Modern CLI output | `lis.py` current schema | `rank`, `model`, `structure_file`, compact LIR ranges | None beyond passthrough |
| LIVIA web export | Web tool CSV download | `name` carries a ` (Platform)` suffix; no `rank` or `structure_file` | Suffix stripped; `rank` synthesized from the digit in `model` |
| Old schema | Legacy `*_lis_all_ranks.csv` | Long column names, `Protein_1`/`Protein_2`, chain-agnostic | Rows rewritten as chain A/B; **iLIS synthesized as `sqrt(LIS × cLIS)`** since no iLIS column exists |

Sources: [lis_to_cxc.py](lis_to_cxc.py#L1085-L1137), [lis_to_cxc.py](lis_to_cxc.py#L40-L42), [lis_to_cxc.py](lis_to_cxc.py#L1066-L1082)

Residue-index lists arrive in two encodings — the compact range form `[16-20,22-23,25-32,34]` and the legacy numpy array string `[ 16 17 18 ...]`. The parser handles both transparently and always returns a sorted, de-duplicated integer list. From there, three transformations prepare the indices for ChimeraX: **gap-fill** bridges separations of up to N residues (default 5) so the highlighted cartoon band reads as a continuous boundary; **segment pruning** drops contiguous runs shorter than `--lir-min-segment` (default 5), because isolated single residues render as disconnected fragments floating away from the interface; and **range compression** converts positions back into ChimeraX's atom-selector syntax — for example `[1,2,3,10,11,15]` on chain A becomes `/A:1-3,10-11,15`.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L139-L174), [lis_to_cxc.py](lis_to_cxc.py#L177-L212), [lis_to_cxc.py](lis_to_cxc.py#L215-L235), [lis_to_cxc.py](lis_to_cxc.py#L1253-L1261)

## Anatomy of a Generated .cxc

Each output file is one ChimeraX script per `(fold, rank, model)` group — not per chain pair. This matters for AF3-class predictors: a 3-chain fold produces CSV rows for A-B, A-C, and B-C, and all three interfaces are painted simultaneously in one script, so the structure loads once and every surviving interface is highlighted.

```mermaid
flowchart TD
    A["Comment header: provenance paths +<br/>sorted interface summary (iLIS desc)"] --> B["2dlabels create lis2cxc_reg + ~2dlabels<br/>(ChimeraX 1.12 command-registration workaround)"]
    B --> C["close"]
    C --> D['open "&lt;structure path&gt;" (quoted, spaces-safe)']
    D --> E["echo interface summary → Log panel<br/>(comments are discarded by the parser; echo is not)"]
    E --> F["hide cartoon / color white<br/>lighting soft / graphics silhouettes true"]
    F --> G["2dlabels overlay: title + per-pair lines<br/>+ per-chain LIR range lines"]
    G --> H["Per-pair comment blocks:<br/>scores + raw residue lists"]
    H --> I["Phase 1: show + color LIR<br/>(light shade, per chain)"]
    I --> J["Phase 2: color cLIR<br/>(dark shade, applied last → always wins)"]
    J --> K["Footer: ~select + commented<br/>pLDDT palette and PNG-save tips"]
```

Several details of this template solve real ChimeraX quirks. The script opens with a throwaway label plus `~2dlabels` because a fresh ChimeraX 1.12 session only registers the delete-form command after `2dlabels` has been used once — calling `~2dlabels` first raises "unknown command" (documented as flyark/AFM-LIS#15). Since comments are silently discarded by ChimeraX's parser, the interface summary is duplicated as `echo` lines so scores appear in the Log panel at run time. The `open` path is always double-quoted so directory names containing spaces or parentheses (typical of macOS cloud-storage folders) don't break the tokenizer. All 2D labels are namespaced with a `lis2cxc_` prefix to avoid collisions with other tools, and the leading `2dlabels create` + `~2dlabels` pair clears leftovers from a previously opened cxc in the same session.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L363-L424), [lis_to_cxc.py](lis_to_cxc.py#L44-L49), [lis_to_cxc.py](lis_to_cxc.py#L624-L643)

The viewport overlay is deliberately space-budgeted: a title line, one line per chain pair (chain letters rendered in that chain's color, plus iLIS and ipTM), and one LIR-range line per chain — truncated at 40 characters to avoid overlapping the structure. At most 10 pairs are drawn before an `"... +N more pair(s) - see log"` placeholder appears, preventing large complexes (e.g. a 22-chain fold with 21 pairs) from overrunning the viewport. Per-pair residue lists stay in the log and header comments where there is room for them.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L810-L914), [lis_to_cxc.py](lis_to_cxc.py#L884-L889)

> [!TIP]
> The coloring phases enforce an invariant by *ordering*, not by set logic: **all LIR commands are emitted first, then all cLIR overrides** (lis_to_cxc.py#L1007-L1027). Because ChimeraX's last-paint-wins, every contact residue (cLIR) is guaranteed the dark shade regardless of which of the pairs in a multi-chain fold declared it — mirroring LIVIA's rendering convention without any per-pair conflict resolution.

## The Coloring Model: Per-Chain, LIVIA-Convention

Color assignment is **per chain, not per chain pair** — chain A receives one base color whether it appears in pair A-B, A-C, or A-B-C. Chains are collected as the sorted union of all `chain_i`/`chain_j` values in the group, and each gets a `(LIR, cLIR)` tuple: the cLIR (contact) shade is the palette base; the LIR (region) shade is that base lightened 50% toward white. This two-shades-of-one-hue scheme is lifted directly from the LIVIA web tool, so CLI output and web output look consistent.

```mermaid
flowchart TD
    A["Chains = sorted union of<br/>chain_i / chain_j in group"] --> B{"--plddt mode?"}
    B -- "yes" --> C["show per-chain LIR cartoon, then<br/>color bfactor palette alphafold<br/>(chain palette unused, labels stay black)"]
    B -- "no" --> D{"Color source"}
    D -- "--palette / --colors" --> E["cLIR = palette[i]<br/>LIR = lighten(cLIR, --lir-lighten)"]
    D -- "--clir-colors and/or --lir-colors" --> F["independent LIR / cLIR hexes,<br/>no derivation between them"]
    E --> G{"--single-color?"}
    G -- yes --> H["LIR = cLIR = base<br/>(LIVIA 'Solid' mode)"]
    G -- no --> E
    F --> I["Emit: Phase 1 LIR light,<br/>Phase 2 cLIR dark"]
    H --> I
    C --> I
```

Palettes cycle when a fold has more chains than colors, and every two-color LIVIA preset (e.g. default `teal-coral`) is silently extended with tab10 tail colors so a third or fourth chain still gets a unique hue. The built-in set:

| Palette | Base colors (chain order) | Notes |
|---|---|---|
| `teal-coral` (default) | `#00897B`, `#E64A19` | Matches LIVIA: dark teal / dark red |
| `blue-orange`, `purple-gold`, `slate-rose`, `indigo-tangerine`, `green-red` | 2 LIVIA-derived bases each | Tab10 tail auto-appended for 3+ chains |
| 4-color LIVIA presets | `cyan-navy-peach-crimson`, `sky-indigo-salmon-red`, etc. | For higher-order folds |
| `tab10` / `tab20` | Generic matplotlib sets | n-chain folds |
| `mono` | `#37474F` | Every chain identical |

Sources: [lis_to_cxc.py](lis_to_cxc.py#L238-L297), [lis_to_cxc.py](lis_to_cxc.py#L300-L356), [lis_to_cxc.py](lis_to_cxc.py#L113-L118)

Custom colors are hex-only and validated at parse time (`#abc` or `#aabbcc`, with a helpful diagnostic naming the offending flag). The override layering is explicit: `--colors` replaces the palette wholesale; `--clir-colors` overrides only the dark shade; `--lir-colors` breaks the lightness-derivation link entirely; `--single-color` collapses the two shades but is itself overridden by `--lir-colors`. `--list-palettes` prints the inventory without requiring any input files. One consistency rule is enforced after pruning: cLIR is intersected with the surviving LIR set (`cLIR ⊆ LIR`), so the tool never paints contact residues onto cartoon segments that pruning just hid.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L1034-L1052), [lis_to_cxc.py](lis_to_cxc.py#L1168-L1193), [lis_to_cxc.py](lis_to_cxc.py#L800-L808)

## The Filtering Pipeline

Filtering happens upstream of emission, in `main()`, so `emit_cxc` always receives the final surviving pair set. The filters compose: pair selection narrows folds, the iLIS cutoff narrows chain-pair rows within folds, and ranking modes collapse groups.

```mermaid
flowchart TD
    A["Load + normalize all CSV rows"] --> B{"--pairs / --pairs-file?"}
    B -- yes --> C["keep exact-matching fold names"]
    B -- no --> C
    C --> D{"--top-n N?"}
    D -- "yes" --> E["pre-scan pass: per-fold max iLIS,<br/>take top N names, union into selection"]
    D -- no --> F["Chain-pair cutoff:<br/>drop rows with iLIS &lt; --ilis-cutoff<br/>(default 0.223 = FPR 10%)"]
    E --> F
    F --> G{"--best-rank-only?"}
    G -- "yes" --> H["1 cxc per fold:<br/>(rank, model) with highest iLIS"]
    G -- no --> I["one cxc per<br/>(fold, rank, model) group"]
    H --> I
    I --> J{"any surviving pairs?"}
    J -- "no" --> K["skip group entirely:<br/>no cxc, structure not opened"]
    J -- yes --> L["emit_cxc"]
```

The default cutoff of 0.223 corresponds to a 10% false-positive rate on the ColabFold-calibrated Y2H reference ladder, with stricter tiers at 0.339 (FPR 5%) and 0.551 (FPR 1%) — the same ladder documented in the generated cxc headers. Because these thresholds are ColabFold-specific, the tool's own help text and the generated headers both warn that AF3/Boltz-2/Chai-1/OpenFold3 may need recalibration; `--ilis-cutoff 0` disables filtering entirely. For synthetic-rank platforms (AF3-class, where lis.py assigns `rank = model`), `--best-rank-only` compares using the iLIS-reordered rank, so "rank 1" is always the most confident model; the generated script notes any rank reassignment in a header comment and the on-screen title switches to `iLIS_rank=`.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L51-L58), [lis_to_cxc.py](lis_to_cxc.py#L1288-L1306), [lis_to_cxc.py](lis_to_cxc.py#L1204-L1230), [lis_to_cxc.py](lis_to_cxc.py#L1381-L1399), [lis_to_cxc.py](lis_to_cxc.py#L930-L943)

For threshold context and how to choose a tier, see [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds).

## Beyond Coloring: LIR-Only Partial Structure Export

Two opt-in flags turn the visualizer into a structure-preparation tool. `--save-lir-pdb` writes a partial PDB per emitted cxc containing only LIR-region atoms: per chain, the LIR sets from every pair that chain participates in are unioned, gap-filled, and pruned as a single cleaned set. PDB inputs are filtered record-by-record (ATOM/HETATM kept only when `(chain, resnum)` is in the LIR set, serials renumbered to keep the file valid, TER inserted between chains); mmCIF inputs are parsed from their `atom_site` loop and **always converted to PDB output** — a single canonical format for downstream tools. `--save-lir-cxc` additionally emits a companion script that opens this partial structure directly, so the interface can be studied as a standalone molecule rather than colored regions on the full multimer.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L434-L621), [lis_to_cxc.py](lis_to_cxc.py#L1231-L1252)

> [!TIP]
> The stated purpose of the partial export is **Foldseek-multimer input**: singleton residues add noise without forming a recognizable structural fragment, which is exactly why `--lir-min-segment` (default 5) prunes before filtering — the same cleanup benefits both the 3D view and the search query (lis_to_cxc.py#L190-L199, #L576-L595).

## CLI Reference

Core invocation requires a CSV source, the structure root, and an output folder; everything else is optional tuning.

```bash
# Smallest useful invocation
python lis_to_cxc.py --csv X_lis_analysis.csv --pdb-root . --out cxc/

# Batch a directory of CSVs, top 100 folds by best iLIS, with metadata attached
python lis_to_cxc.py --csv-dir lis_results/ --pdb-root structures/ \
    --out cxc_top100/ --top-n 100 --metadata pair_symbols.tsv

# Verify resolution without writing anything
python lis_to_cxc.py --csv X.csv --pdb-root . --out cxc/ --dry-run
```

| Flag | Default | Effect |
|---|---|---|
| `--csv` / `--csv-dir` | (one required) | Single CSV, or a folder of `*_lis_analysis.csv` processed together |
| `--pdb-root` / `--out` | (required) | Recursive structure lookup root; output folder, created if missing |
| `--ilis-cutoff` | `0.223` | Drop chain-pair rows below this iLIS; `0` disables; empty groups skipped |
| `--palette` | `teal-coral` | Named palette (`livia-*` aliases accepted); `--list-palettes` to discover |
| `--colors` / `--clir-colors` / `--lir-colors` | — | Hex lists; dark-shade, light-shade, or full-replacement overrides |
| `--single-color`, `--lir-lighten` | off / `0.5` | LIVIA Solid mode; lightening amount for the derived LIR shade |
| `--plddt` | off | Color by per-residue pLDDT spectrum instead of chain palette |
| `--gap-fill` / `--lir-min-segment` | `5` / `5` | LIR continuity bridging; minimum surviving run length |
| `--pairs`, `--pairs-file`, `--top-n`, `--best-rank-only` | — | Fold-level selection and group-collapsing filters (composable) |
| `--metadata` | — | TSV keyed by `name`; columns pass into cxc headers verbatim |
| `--summary` | off | Opt-in TSV, one row per chain-pair-in-cxc (~21 columns + metadata) |
| `--save-lir-pdb` / `--save-lir-cxc` | — | LIR-only partial PDB, and a companion cxc that opens it |
| `--relative` / `--dry-run` | off / off | Portable relative `open` paths; inspect without writing |

Sources: [lis_to_cxc.py](lis_to_cxc.py#L60-L106), [lis_to_cxc.py](lis_to_cxc.py#L1144-L1309)

## Portability and Troubleshooting

By default the emitted `open` line carries an **absolute** path — reliable for double-clicking on the machine that generated it. With `--relative`, the path is rewritten relative to the cxc's own folder (forward slashes throughout), exploiting ChimeraX's rule that a relative `open` resolves against the command file's location; the bundle then opens on any machine or OS as long as cxc and structure move together (flyark/AFM-LIS#17). If no relative path can exist (different Windows drives), the tool falls back to absolute.

| Symptom | Cause | Fix |
|---|---|---|
| `~2dlabels is an unknown command` on first run | ChimeraX 1.12 registers the delete-form only after one `2dlabels` use in-session | Already handled: generator emits a throwaway label first (#15) |
| cxc fails to open after moving machines/OS | Absolute `open` path | Regenerate with `--relative`; keep cxc + structure together |
| `open` breaks on paths with spaces | Unquoted paths | Not applicable — generator always quotes |
| Too few interfaces visible | Default cutoff 0.223 tuned for ColabFold | Lower `--ilis-cutoff` (e.g. 0.15) for AF3/Boltz-2/Chai-1/OF3, or `0` |
| Unrecognized schema error | CSV matches neither known variant | Check columns against [CSV Output Column Reference](17-csv-output-column-reference) |

Sources: [lis_to_cxc.py](lis_to_cxc.py#L384-L399), [lis_to_cxc.py](lis_to_cxc.py#L702-L722), [lis_to_cxc.py](lis_to_cxc.py#L1298-L1306), [lis_to_cxc.py](lis_to_cxc.py#L66-L72), [lis_to_cxc.py](lis_to_cxc.py#L1137)

## Where to Go Next

To understand the CSV columns this tool parses (`LIR_indices_i/j`, `cLIR_indices_i/j`, `structure_file`, and the rest), read [CSV Output Column Reference](17-csv-output-column-reference). For the provenance of the cutoff ladder and score semantics, see [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds) and the metric definitions in [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean). For the web-based counterpart of the same visual conventions — the palette, per-chain coloring, and Solid mode all mirror it — continue to [LIVIA Web Tool and FlyPredictome](20-livia-web-tool-and-flypredictome).