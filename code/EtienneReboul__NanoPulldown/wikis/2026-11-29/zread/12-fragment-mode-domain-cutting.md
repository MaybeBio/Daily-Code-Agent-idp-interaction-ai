

Fragment mode is NanoPulldown's answer to two problems that full-length folding screens hit quickly: scoring metrics interpret full-length × full-length folds poorly when interactions are domain-local, and long multidomain proteins simply exceed the fold engine's token ceiling. When `fragments.enabled` is true, Stage 1a cuts every bait and prey into its annotated domains — mirroring yeast two-hybrid practice, where constructs *are* domain fragments — and pairs fragments × fragments instead of proteins × proteins. It equally rescues proteins that exceed `esmfold2.max_tokens` at full length, letting them enter the screen through their domains.

This page explains the cutting rules, the two fragment sources (automatic annotation vs. hand-curated overrides), the fail-fast safety contract, and how the fragments flow into pairs, tables, and controls.

## Why Cut Proteins Into Domains

The motivation is stated directly in the module contract: the screen folds **domain × domain instead of full-length × full-length**, matching how two-hybrid constructs behave, and proteins exceeding `esmfold2.max_tokens` at full length get screened through their domains. The DNE1/DCP1/DCP2 IP run makes the cost concrete: at `max_tokens=1050` only 178 of 565 full-length pairs fit (228 at 1200), and both GYF-domain baits are ~1490 aa *alone* — so baits and preys are cut and only the domain × domain pairs fold, bringing the estimate from ~44 h of folding down to ~13 h.

Sources: [fragments.py](src/nanopulldown/inputs/fragments.py#L1-L9), [config_dne1_dcp_ip_fragments.yaml](config_dne1_dcp_ip_fragments.yaml#L4-L6)

## The Resolution Pipeline: One Spec, Many Fragments

Every bait/prey spec passes through `protein_fragments()`, which applies a fixed decision sequence. Each surviving fragment becomes an **ordinary AlphaPulldown region spec** (`ID:start-stop`, `ID:N:start-stop`), so every downstream stage — folding, minimization, PLIP, reports — treats it like any other region pair, with the domain names carried along for display.

```mermaid
flowchart TD
    S["bait/prey spec from the run config"] --> SIDE{"role in<br/>fragments.sides?"}
    SIDE -- "no" --> GIVEN["kept whole<br/>source: as_given"]
    SIDE -- "yes" --> EXPLICIT{"spec has explicit regions<br/>or is an isoform '-'?"}
    EXPLICIT -- "yes" --> GIVEN
    EXPLICIT -- "no" --> OVERRIDE{"accession listed in<br/>configs/fragment_domains.yaml?"}
    OVERRIDE -- "yes" --> CURATED["curated spans used as given<br/>source: override"]
    OVERRIDE -- "no" --> ANNOT["select_domains over the cached<br/>full-length InterPro hits"]
    ANNOT --> MERGE["merge_domains: glue adjacent +<br/>same-domain repeat hits"]
    MERGE --> LEN{"block &gt;= min_length?"}
    LEN -- "no" --> DROP["block dropped"]
    LEN -- "yes" --> PAD["add padding each side,<br/>clipped to protein length"]
    DROP --> ANY{"any fragment left?"}
    PAD --> ANY
    CURATED --> ANY
    ANY -- "no" --> NOWHAT{"fragments.without_domains"}
    NOWHAT -- "full_length" --> WHOLE["whole protein kept, named<br/>'full length' (source: full_length)"]
    NOWHAT -- "skip" --> SKIP["protein removed from the screen"]
    ANY -- "yes" --> DEDUP["collapse identical padded spans;<br/>prepend whole protein if include_full_length"]
```

The resulting fragment resolution priority is:

| Priority | Fragment source | `source` tag | Semantics |
| --- | --- | --- | --- |
| 1 | `fragments.overrides` → `configs/fragment_domains.yaml` | `override` | Hand-curated `{accession: [{name, start, end}]}` spans used as given; **replaces** all automatic fragments of that protein; padding still applied |
| 2 | InterPro/ScanProsite hits via `select_domains()` + `merge_domains()` | `interpro` | Merged blocks surviving `min_length`; exactly what the report domain figures show |
| 3 | No domain left | `full_length` | Whole protein kept (named "full length") or dropped, per `without_domains` |
| — | Not eligible (explicit regions, isoform, side excluded) | `as_given` | Kept whole, exactly as the spec says |
| — | Decoy draw (fragment mode) | `decoy` | Decoy fragments appear in the same fragments table |

Sources: [fragments.py](src/nanopulldown/inputs/fragments.py#L11-L34), [fragments.py](src/nanopulldown/inputs/fragments.py#L168-L219), [_schema.md](configs/_schema.md#L21-L33), [decoys.py](src/nanopulldown/inputs/decoys.py#L30-L40)

## Automatic Cutting from InterPro Annotations

When a protein has no override, fragment mode reuses the *exact* domain model the reports render: `merge_annotation`'s `select_domains()` over the full-length entry's InterPro hits (InterPro's representative domain set, plus uncovered InterPro domain/repeat entries; ScanProsite fallback when InterPro has nothing). Raw hits are then fused into foldable blocks by three rules:

| Rule | Knob (default) | Effect | Example from the code |
| --- | --- | --- | --- |
| Glue adjacent distinct domains | `merge_gap` (0) | Abutting or overlapping domains = one structural unit annotated by two signatures → one fragment | BTB/POZ + BACK |
| Glue same-domain repeats | `repeat_gap` (20) | Repeats of the same domain ≤ 20 aa apart → one fragment | WD40, UBA arrays |
| Drop short blocks | `min_length` (15) | Blocks shorter than 15 aa are dropped — **keep it low**: short motifs are often the interaction element | JAZ1's 26-aa Jas motif |
| Pad survivors | `padding` (10) | Residues added on each side, clipped to the protein | — |

Merged names concatenate readably: four consecutive WD40 hits become `WD40 repeat ×4`, distinct domains join with ` + `. Note that padding can fuse neighbors — two blocks padded into the same span collapse to one fragment, and an override listed twice collapses the same way.

Sources: [fragments.py](src/nanopulldown/inputs/fragments.py#L17-L34), [merge.py](src/nanopulldown/annotate/merge.py#L206-L229), [fragments.py](src/nanopulldown/inputs/fragments.py#L139-L156), [fragments.py](src/nanopulldown/inputs/fragments.py#L213-L219)

## Hand-Curated Overrides

`configs/fragment_domains.yaml` is the tracked, hand-edited place for constructs from the literature or a curated annotation. Entries are keyed by UniProt accession with 1-based inclusive full-length spans, and each carries a rationale comment. Two structural facts about this file matter when you edit it:

> [!TIP]
> An override **replaces every fragment** of the protein — so when you add one entry to fix an over-long protein (as the DNE1 IP run did for GNOM, CSI1, clathrin, TOR), the *unaffected* blocks must be listed too. Padding is still added on each side; set `fragments.padding: 0` in the run overlay to use the curated spans exactly.

Representative curated entries and why they exist:

| Accession | Protein | Curated cut | Rationale recorded in the file |
| --- | --- | --- | --- |
| Q42510 | GNOM (ARF-GEF, 1451 aa) | pre-Sec7 / Sec7 / post-Sec7 | The 353-1358 automatic hit is an envelope around the Sec7 domain; InterPro's own sub-hits give the real boundaries; target ≤ ~690 aa after padding so each block still pairs with whole DNE1 (489 aa) under `max_tokens` 1200 |
| F4IIM1 | CSI1 (2150 aa) | U-box-like ARM + Armadillo 1-2/3-4/5-6 + C2 | 444-2150 is six abutting Armadillo hits + C2 — merged pairwise |
| Q0WLB5 / Q0WNJ6 | Clathrin heavy chains (1703/1705 aa) | propeller / linker+CHCR1 / CHCR2-3 / CHCR4-6 | Same boundaries for both paralogs |
| Q9FR53 | TOR (2481 aa) | 8 fragments across HEAT, FAT, FRB, kinase, FATC | Only the N-terminal HEAT block is split manually; the rest follows InterPro |
| P20649 et al. | H+-ATPases AHA1/3/4/11, HA2 | TM1-2+A / P/N / TM3-10 / C-terminal R domain | InterPro's HAD hit spans the whole catalytic core; split at A-domain and P/N sub-hits; HA2 has no sub-hits so boundaries are AHA1's shifted +19 |

The file also documents cases where the automatic path cannot work at all: two accessions get HTTP 408 from InterPro's per-accession API, so their Pfam domains are pasted in by hand, and a myosin motor domain is deliberately *left* automatic because its 68-792 block is one fold.

Sources: [fragment_domains.yaml](configs/fragment_domains.yaml#L1-L19), [fragment_domains.yaml](configs/fragment_domains.yaml#L23-L71), [fragment_domains.yaml](configs/fragment_domains.yaml#L72-L94)

## The Fail-Fast Annotation Contract

Cutting from *partial* annotations would silently produce wrong fragments, so the module enforces a hard contract: `prefetch_annotation()` annotates every full-length accession first, in the rate-limited `annotate.web_workers` thread pool (the same path as batch annotation), caching results per sequence MD5. If any web service failed for a protein, `annotated_domains()` raises `AnnotationIncomplete`, and `cut_sides()` in the expander prints the failing accessions and **writes nothing** — while keeping all cached progress, so rerunning retries only the failures.

Sources: [fragments.py](src/nanopulldown/inputs/fragments.py#L90-L126), [expand.py](src/nanopulldown/inputs/expand.py#L129-L152), [fragments.py](src/nanopulldown/inputs/fragments.py#L128-L146)

## What Fragment Mode Never Touches

Fragment mode is deliberately conservative about three spec categories: specs whose role is not in `fragments.sides`, specs that already carry explicit regions (those are **explicit constructs** — human intent outranks annotation), and isoform specs (`ID-N`) which have no InterPro entry by accession. Additionally, `include_full_length: true` keeps every fragmented protein whole *as well*, as a full-length control next to its fragments — the DNE1 run turned this off explicitly, trading whole-protein baselines for a 3× time saving.

Sources: [fragments.py](src/nanopulldown/inputs/fragments.py#L170-L176), [fragments.py](src/nanopulldown/inputs/fragments.py#L36-L40), [config_dne1_dcp_ip_fragments.yaml](config_dne1_dcp_ip_fragments.yaml#L22-L24)

## Downstream Artifacts: How Fragments Reach the Pipeline

The expander wires cutting, controls, and pairing together in a fixed order — positives are resolved *before* cutting (so they get cut like any prey), decoys are drawn *after* the screen's preys are cut (so they can be matched against fragment strata):

```mermaid
flowchart TD
    subgraph RES["Resolve"]
        R1["run config inputs: or list files"] --> R2["UniProt sequences + metadata"]
        R2 --> R3["positive controls added BEFORE cutting"]
    end
    subgraph CUT["Cut"]
        C1["prefetch_annotation: batched, rate-limited, cached"] --> C2["cut_sides: protein_fragments per spec"]
        C2 --> C3["decoy_fragments: pool cut by the same<br/>fragments: rules, matched to screen fragments"]
    end
    subgraph PAIR["Pair"]
        P1["bait fragment x prey fragment combination"] --> P2{"n_tokens &lt;= max_tokens?"}
        P2 -- "no" --> P3["skipped_too_long_run.tsv<br/>with token counts"]
        P2 -- "yes" --> P4["pairs.parquet + run pairs_file"]
    end
    RES --> CUT --> PAIR
    C2 --> T["fragments_run.parquet"]
    P4 --> T
```

Module-level dependencies of the fragment machinery:

```mermaid
flowchart LR
    MG["annotate.merge<br/>select_domains"] --> FG["inputs.fragments"]
    AD["annotate.domains<br/>per-sequence cache"] --> FG
    UP["services.uniprot"] --> FG
    FG --> EX["inputs.expand"]
    FG --> DC["inputs.decoys"]
    CT["inputs.controls<br/>screen_prey_fragments"] --> DC
    CT --> EX
    EX --> OUT["pairs.parquet + fragments_run.parquet<br/>+ skipped_too_long_run.tsv"]
```

Fragment-mode pairs land in three artifacts:

| Artifact | Content | Fragment-specific fields |
| --- | --- | --- |
| `configs/pairs.parquet` | Every pair the runs fold; schema `pairs/2` | `bait_fragment` / `prey_fragment`: domain name(s), null otherwise; chains named `bait_<uniprot>_<a>-<b>` for fragments |
| `configs/fragments_<run>.parquet` | One row per bait/prey fragment | accession, role, spec, fragment name, start/end in **full-length numbering after padding**, length, source, merged domain names |
| `configs/skipped_too_long_<run>.tsv` | Pairs still over `max_tokens` after cutting | Pair spec + token count, e.g. `Q6NQ97x31-206__Q5S2C4 = 1601` |

> [!TIP]
> Fragment names are **display only**: they are left out of the pair spec digest, so renaming a fragment in the override file never re-folds an already-folded pair. Renaming changes figures and tables, not the fold cache.

Sources: [expand.py](src/nanopulldown/inputs/expand.py#L154-L225), [expand.py](src/nanopulldown/inputs/expand.py#L269-L318), [_schema.md](configs/_schema.md#L21-L33), [skipped_too_long_dne1_dcp_ip_fragments.tsv](configs/skipped_too_long_dne1_dcp_ip_fragments.tsv#L1-L10), [expand.py](src/nanopulldown/inputs/expand.py#L83-L120)

## Controls and Decoys in Fragment Space

Both control families operate on the cut fragments, which is what keeps calibration statistically meaningful. **Positive controls** (the baits' known direct partners) are added before cutting and are cut like any prey — so a two-hybrid partner is compared domain × domain exactly like a screen prey. **Decoys** are drawn after the screen's preys are cut, and pool proteins are cut by the run's *own* `fragments:` rules — so decoy fragments are domain blocks of the same kind as the preys' — then stratified against the screen's prey fragments on length bins × Cys+His richness. A subtle statistical coupling appears in the DNE1 overlay: with 8 bait fragments, 200 decoys are chosen instead of 500 so that 200 × 8 stays an affordable fold count while the smallest conformal p-value remains 1/201. The scoring side of this design is covered in [Matched Decoy Set Design](14-matched-decoy-set-design) and [Conformal Decoy Calibration](15-conformal-decoy-calibration).

Sources: [controls.py](src/nanopulldown/inputs/controls.py#L4-L16), [decoys.py](src/nanopulldown/inputs/decoys.py#L8-L10), [decoys.py](src/nanopulldown/inputs/decoys.py#L30-L40), [config_dne1_dcp_ip_fragments.yaml](config_dne1_dcp_ip_fragments.yaml#L26-L29)

## Running a Fragment-Mode Screen

The workflow is preview → expand → snakemake. Always preview first: the CLI prints fragments with length, source tag, and name, and warns when the chosen role is not in `fragments.sides`:

```bash
# 1. Preview the cut (writes nothing)
nanopulldown --run-config config_drm2_fragments.yaml inputs fragments Q9M548 O22607
# 2. Expand into pairs (fragment table + pairs.parquet + pairs_file + skipped tsv)
nanopulldown --run-config config_drm2_fragments.yaml inputs expand
# ...or force fragment mode without an overlay: nanopulldown inputs expand --fragments
# 3. Run the pipeline
NANOPULLDOWN_RUN_CONFIG=config_drm2_fragments.yaml snakemake --use-conda --cores 4 \
    --resources gpu=1 docker_heavy=2
```

Every knob lives in the `fragments:` config block (defaults from `DEFAULTS`):

| Key | Default | Meaning |
| --- | --- | --- |
| `enabled` | `false` | Fragment mode off unless enabled in the overlay (or `--fragments` on the CLI) |
| `sides` | `["bait", "prey"]` | Which roles are cut; other roles pass through `as_given` |
| `min_length` | `15` | Blocks shorter than this are dropped; keep low so interaction motifs survive |
| `merge_gap` | `0` | Glue distinct domains abutting/overlapping (one structural unit, two signatures) |
| `repeat_gap` | `20` | Glue same-domain repeats up to this distance apart (WD40, UBA) |
| `padding` | `10` | Residues added each side, clipped to the protein; set 0 for exact override spans |
| `without_domains` | `full_length` | Keep whole proteins with no domain (`full_length`) or drop them (`skip`) |
| `include_full_length` | `false` | Also fold each fragmented protein whole as a control |
| `overrides` | `configs/fragment_domains.yaml` | Path to the curated span file |

Real run overlays show the tuning patterns:

| Overlay | Key settings | Situation |
| --- | --- | --- |
| [config_drm2_fragments.yaml](config_drm2_fragments.yaml#L11-L17) | `enabled: true`, `max_tokens: 1200` | DRM2 × PPI-database interactors; AGO4/AGO6/TPR2/CYP65 too long to fold whole |
| [config_dne1_dcp_ip_fragments.yaml](config_dne1_dcp_ip_fragments.yaml#L20-L29) | `include_full_length: false`, decoys `n: 200` | 5 baits × 113 IP preys; whole-protein mode only fit 178/565 pairs; 13 h vs ~44 h |
| [config_bpm6_fragments.yaml](config_bpm6_fragments.yaml#L8-L11) | `enabled: true` only | BPM6 × 13 curated preys — defaults are enough for a small curated screen |

Note that cutting does not guarantee foldability: fragment pairs over the token limit are still excluded and listed in `skipped_too_long_<run>.tsv` with their counts — sizing the limit itself is the subject of [GPU Resource Guarding](24-gpu-resource-guarding) and [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine).

Sources: [fragments.py](src/nanopulldown/inputs/fragments.py#L54-L57), [fragments.py](src/nanopulldown/inputs/fragments.py#L254-L269), [config_drm2_fragments.yaml](config_drm2_fragments.yaml#L1-L35), [expand.py](src/nanopulldown/inputs/expand.py#L233-L249)

## Where to Go Next

The region-spec syntax fragments emit (`ID:start-stop`, `ID:N:start-stop`) and the `pairs.parquet` schema it feeds are specified in [Pair Specification Schema](11-pair-specification-schema); the annotation cache and `select_domains()` that automatic cutting reuses are built in [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing); how cut positive controls and fragment-matched decoys turn into calibrated scores is developed in [Positive Controls Evidence Tiers](13-positive-controls-evidence-tiers) and [Matched Decoy Set Design](14-matched-decoy-set-design). For the full `fragments:` and `controls:` option surface, see [Configuration Reference](22-configuration-reference) and [CLI Command Reference](23-cli-command-reference).
