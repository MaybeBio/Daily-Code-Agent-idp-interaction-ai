

This page documents NanoPulldown's **negative-control prey sets** — the matched decoys. A pulldown screen only becomes a statistical test once you know what "no interaction" looks like under the exact same folding engine and scoring metrics. NanoPulldown answers this by drawing a set of real Arabidopsis proteins that biologically cannot meet the bait, cutting them the same way the screen's preys are cut, and folding them against the same baits. The entire mechanism is Stage 1a of the pipeline and lives in one module, `nanopulldown.inputs.decoys`, with a single config block (`controls.decoys`) and one CLI command.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L2-L9), [cli.py](/src/nanopulldown/cli.py#L20-L28)

## Why Matched Decoys: Building a Per-Bait Null

A bait×prey screen produces interface scores for hundreds of pairs, but a score is uninterpretable without a null. The decoy design borrows the **DUD-E logic** from virtual screening: instead of fabricated random sequences (which would fold — and score — nothing like real preys), the decoys are *real, reviewed, folded proteins* that a nuclear bait never encounters in the cell, because UniProt localizes them to compartments the bait cannot reach. Folded against the same baits, their scores form the **per-bait empirical null** that `nanopulldown.report.calibration` converts into conformal p-values and BH FDR. This is the "unknown negative" half of the control design; the baits' *known direct partners* (positive controls) are the other half, covered in [Positive Controls Evidence Tiers](13-positive-controls-evidence-tiers).

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L2-L16), [cli.py](/src/nanopulldown/cli.py#L40-L49)

| Control family | Decoys | Positive controls |
| --- | --- | --- |
| Statistical role | empirical null → conformal p-values | enrichment anchor / recall check |
| Proteins | real off-compartment Arabidopsis proteins | baits' known direct partners |
| Selection | stratified random draw (this page) | evidence tiers: curated / high / medium / low |
| Pairing | with *every* bait of the run | with their own bait(s) |
| Input-source tag | `decoy` | `known` |

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L11-L16), [_schema.md](/configs/_schema.md#L52-L57)

## The Decoy Lifecycle

`nanopulldown.inputs.expand` calls `decoy_fragments()` for every run with `controls.decoys.enabled`, *after* the screen's preys have been cut, and then pairs the decoys with every bait exactly like any prey. The `decoy` source tag is what `calibration` later uses to find them in the results table.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L11-L16), [decoys.py](/src/nanopulldown/inputs/decoys.py#L359-L402)

```mermaid
flowchart TD
    A["controls.decoys config<br/>DEFAULTS < config < CLI overrides"] --> B["1 · Pool query<br/>reviewed Arabidopsis in off-limit compartments"]
    B --> C["2 · Exclusions<br/>baits, preys, controls, known partners, gene loci"]
    C --> D["3 · Fragmenting + feasibility<br/>run's fragment rules, token budget, dedup"]
    D --> E["4 · Stratified draw<br/>length quantile bins × Cys+His class"]
    E --> F["configs/decoys_{run}.txt<br/>data/decoys/decoys_{run}.parquet + .json"]
    F --> G["expand<br/>each decoy paired with every bait"]
    G --> H["Folding + metrics<br/>decoys scored like any prey"]
    H --> I["report.calibration<br/>per-bait null → conformal p + BH FDR"]
```

```mermaid
flowchart LR
    CFG["core.config"] --> DEC["inputs.decoys"]
    FRAG["inputs.fragments<br/>domain cutting"] --> DEC
    UNI["services.uniprot<br/>query / sequence / metadata"] --> DEC
    EXP["inputs.expand<br/>prepare()"] --> DEC
    DEC --> OUT["decoys txt / parquet / json<br/>list of Fragment objects"]
    OUT --> FOLD["fold engines (as ordinary preys)"]
    FOLD --> CAL["report.calibration<br/>nanopulldown calibrate"]
```

## The Four-Stage Selection Procedure

**Stage 1 — Pool.** The candidate pool is a UniProt query snapshotted like any `uniprot_query:` source (`data/uniprot_retrieval/decoy_pool_<run>.tsv`): reviewed entries of organism 3702 (Arabidopsis) localized to one of eight `compartments` (ORed, child terms included) that a nuclear bait never reaches — plastid stroma, thylakoid lumen, mitochondrial matrix, apoplast, vacuolar lumen, ER lumen, peroxisomal matrix, extracellular region — and to *none* of `exclude_go` (nucleus, cytosol). Because both OR and NOT constraints are applied, **dual-targeted proteins are dropped automatically**. The header of a written decoy file records the exact query, e.g. `(go:0009570 OR go:0031977 OR ...) AND (organism_id:3702) AND (reviewed:true) NOT (go:0005634) NOT (go:0005829)`.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L18-L28), [decoys.py](/src/nanopulldown/inputs/decoys.py#L156-L163), [decoys_bpm6_full.txt](/configs/decoys_bpm6_full.txt#L1-L3)

> [!TIP]
> Eight compartments, not five: the module's own comment records that the first five alone returned only ~800 reviewed proteins — too few Cys+His-rich blocks to match a RING/U-box-heavy E3 screen at n=500. The compartment list is a recall knob for the strata, not just a localization filter.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L95-L122)

**Stage 2 — Exclusions.** The pool is purged of everything with any reason to interact: the run's own baits and preys (controls included), its explicit `exclude:` entries, and — via `exclude_interactors` — *every* known partner of the baits in any PPI database, direct or not, taken from the controls' interactor snapshot (`data/interactors/interactors_<run>.tsv`). Exclusion also works at gene level: `_drop_excluded_genes` removes pool accessions whose AGI locus matches a `locus:<AGI>` exclusion, so a second UniProt entry of a screen protein is never a decoy.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L29-L32), [decoys.py](/src/nanopulldown/inputs/decoys.py#L344-L352)

**Stage 3 — Fragments and feasibility.** In fragment mode, pool proteins are cut by *the run's own* `fragments:` rules (`nanopulldown.inputs.fragments`), so decoy fragments are domain blocks of the same kind as the preys'; otherwise whole proteins are used. Candidates that cannot fold are dropped: fragments longer than the token budget minus the longest bait chain, duplicate sequences, and more than `max_per_protein` fragments per source protein. Proteins whose annotation is incomplete are skipped rather than guessed.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L33-L39), [decoys.py](/src/nanopulldown/inputs/decoys.py#L183-L194)

**Stage 4 — Stratified matching.** The draw is stratified on the run's screen prey fragments (positive controls left out, unless the run has no other preys): `length_bins` length quantile bins × Cys+His-rich class. Each stratum receives its share of `n` proportional to the preys' share, and a short stratum is back-filled from the nearest length bins of the *same* Cys+His class.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L40-L46), [decoys.py](/src/nanopulldown/inputs/decoys.py#L207-L300)

## Inside the Stratified Draw

The reference to match is a table of the prey fragments' `spec / accession / length / cys_his`, where the Cys+His feature is simply `(count(C) + count(H)) / length`. Strata labels have the form `L<i>|CH` or `L<i>|std`: the bin index comes from `length_bins` quantile edges of the *prey* length distribution (edges clamped to 0…∞), and the class flips to `CH` when the Cys+His fraction reaches `cys_his_cutoff` (default **0.08**). That second axis exists because zinc-binding RING / U-box / zinc-finger blocks score differently from large globular domains — a decoy pool of only globular proteins would give a null that is too easy for a cysteine-rich prey.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L40-L46), [decoys.py](/src/nanopulldown/inputs/decoys.py#L165-L171), [decoys.py](/src/nanopulldown/inputs/decoys.py#L173-L181)

Allocation of `n` across strata uses a **largest-remainder split** of the preys' stratum shares. Collection then proceeds batch-by-batch (`batch` = 100 pool proteins per round, annotated and cut), collecting `oversample` × 3 candidates per needed decoy until every stratum's target is covered. The final draw permutes each stratum's candidates under the seeded RNG (`seed`), honoring the per-protein fragment cap; shortfalls are filled from the nearest length bins within the same Cys+His class, and any residual shortfall is reported rather than hidden.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L199-L204), [decoys.py](/src/nanopulldown/inputs/decoys.py#L229-L284)

Every run of the draw prints a **match report**: per-stratum fractions of preys vs decoys with their length ranges, the median lengths, the **Kolmogorov–Smirnov distance** between the two length distributions, and the Cys+His-rich percentages on both sides. This is the acceptance check for the match — a KS distance near zero is what "matched" means quantitatively.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L168-L171), [decoys.py](/src/nanopulldown/inputs/decoys.py#L287-L299)

> [!TIP]
> The token budget is applied asymmetrically on purpose. The *reference* keeps only prey fragments that fit under `max_tokens` next to the shortest bait chain (preys fold only against their own bait), while *candidates* must fit next to the *longest* bait chain — because a decoy is paired with every bait of the run and must be foldable against all of them.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L369-L375), [decoys.py](/src/nanopulldown/inputs/decoys.py#L231-L236)

## Configuration Knobs

Everything that shapes the draw lives under `controls.decoys`, resolved as **module DEFAULTS < run-config block < non-None CLI overrides**.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L126-L129)

| Key | Default | Role in the draw |
| --- | --- | --- |
| `enabled` | `true` | `expand` only draws decoys when on |
| `n` | `500` | decoys per run; each is paired with every bait |
| `name` | `"decoy"` | input-source tag in the inputs / results tables |
| `seed` | `0` | seeds the pool shuffle and every per-stratum draw |
| `organism` | `3702` | UniProt organism filter (A. thaliana) |
| `reviewed` | `true` | Swiss-Prot entries only |
| `compartments` | 8 GO terms | ORed target compartments a nuclear bait never reaches |
| `exclude_go` | `GO:0005634`, `GO:0005829` | excludes nucleus and cytosol |
| `exclude_transmembrane` | `false` | `true` also drops `KW-0812` (soluble decoys only) |
| `exclude_interactors` | `true` | drops the baits' known PPI partners, any evidence |
| `length_bins` | `8` | number of length quantile bins |
| `cys_his_cutoff` | `0.08` | Cys+His fraction threshold for the `CH` class |
| `max_per_protein` | `2` | max fragments drawn per source protein |
| `oversample` | `3` | candidates collected per needed decoy, per stratum |
| `batch` | `100` | pool proteins annotated + cut per round |
| `max_tokens` | fold engine's | pin the draw's token budget independent of the fold limit |

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L95-L122), [decoys.py](/src/nanopulldown/inputs/decoys.py#L136-L141)

## Reuse Semantics: When a Decoy Set Is Redrawn

A drawn set is an expensive artifact — every decoy is folded against every bait — so it is **reused whenever its settings are unchanged**. The reuse key (`decoy_settings`) records the format marker, all draw knobs, the run's fragment-mode settings, and the effective token budget. Crucially, the *prey reference digest is deliberately excluded from the key*: growing a screen keeps its decoys, and their folds stay valid. If the prey set has changed since the draw, the loader prints a warning pointing at `--rebuild`, and independently prunes stored decoys whose gene has since become a screen protein or known partner.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L48-L49), [decoys.py](/src/nanopulldown/inputs/decoys.py#L143-L154), [decoys.py](/src/nanopulldown/inputs/decoys.py#L376-L389)

> [!TIP]
> The `.json` sidecar stores both the settings and the SHA-1 prey-reference digest — settings equality triggers reuse, while digest inequality triggers only a warning. To force a fresh matched draw after changing the screen, rerun with `--rebuild`; to pin a drawn set while later raising `esmfold2.max_tokens`, set `controls.decoys.max_tokens` to the old budget.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L355-L356), [decoys.py](/src/nanopulldown/inputs/decoys.py#L376-L392)

## Artifacts and Provenance

Three files record every draw. `configs/decoys_<run>.txt` is the human-readable list: a header with the run name, count, seed and pool query, then one explicit region spec per decoy (`ACC:start-stop`, or the bare accession for full-length) annotated with length, fragment and UniProt name. The provenance table `data/decoys/decoys_<run>.parquet` carries one row per decoy with self-describing column metadata; the `.json` sidecar carries the settings, prey digest, query and count.

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L50-L55), [decoys.py](/src/nanopulldown/inputs/decoys.py#L303-L341), [_schema.md](/configs/_schema.md#L125-L131)

| `decoys_<run>.parquet` column | Meaning |
| --- | --- |
| `spec` | AlphaPulldown region spec the decoy is paired as |
| `accession` | UniProt accession |
| `fragment` / `domains` | domain name(s) merged into the fragment; null = whole protein |
| `start` / `end` / `length` | region bounds (1-based inclusive) and residue count |
| `cys_his` | fraction of Cys + His residues |
| `source` | `interpro \| full_length \| as_given` (from the fragment rules) |
| `stratum` | matching stratum: `L<bin>\|CH` or `\|std` |
| `protein_name` / `subcellular_location` | UniProt metadata for reading |

In fragment mode the decoys additionally appear in `configs/fragments_<run>.parquet` with source `decoy`, and in `configs/inputs_<run>.parquet` their tag lands in the `sources` column — the same join path the results table uses. Note that `configs/decoys_<run>.txt` itself is *for reading only*; `expand` re-pairs from the returned `Fragment` objects, not from the file.

Sources: [_schema.md](/configs/_schema.md#L125-L131), [decoys.py](/src/nanopulldown/inputs/decoys.py#L399-L402)

A concrete example from the `bpm6_full` run — 500 decoys, seed 0, dominated by small secreted and chloroplastic proteins (defensins, CLE peptides, germin-like proteins, thioredoxins):

```
# bpm6_full: 500 decoy prey(s), written by nanopulldown.inputs.decoys (seed 0)
# pool query: (go:0009570 OR go:0031977 OR go:0005759 OR go:0048046 OR go:0005775 OR
#   go:0005788 OR go:0005782 OR go:0005576) AND (organism_id:3702) AND (reviewed:true)
#   NOT (go:0005634) NOT (go:0005829)
Q2V4A8  # 73 aa  full length  [Putative defensin-like protein 57]
P0CAX9  # 94 aa  full length  [Defensin-like protein 21]
```

Sources: [decoys_bpm6_full.txt](/configs/decoys_bpm6_full.txt#L1-L6)

## Drawing and Previewing from the CLI

The standalone entry point is `nanopulldown inputs decoys`, which re-runs the exact `expand` preparation (sequences, fragments, exclusions) but pairs nothing. `--dry-run` prints the match report and writes nothing; `--n` and `--seed` override the config for a redraw:

```bash
nanopulldown --run-config config_drm2_e3_fbox_fragments.yaml inputs decoys --dry-run
nanopulldown --run-config config_drm2_e3_fbox_fragments.yaml inputs decoys --n 300 --seed 1
```

Sources: [decoys.py](/src/nanopulldown/inputs/decoys.py#L57-L60), [decoys.py](/src/nanopulldown/inputs/decoys.py#L405-L420)

## Where Decoys Flow Next

Once drawn, decoys leave the inputs layer and become ordinary preys: `expand` pairs each one with every bait, the fold engine and metric stack score them identically to screen preys, and the per-bait decoy score distribution becomes the null for conformal p-values and BH FDR calibration (invoked as `nanopulldown calibrate`). The min-iPAE stage uses the same null — decoy pairs give a per-bait conformal p for SLiM segments. For the statistical machinery that consumes these scores, continue to [Conformal Decoy Calibration](15-conformal-decoy-calibration); for how decoy fragments inherit the screen's domain cutting, see [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting), and for the row-level mechanics of how any prey — decoy or not — becomes a foldable pair, see [Pair Specification Schema](11-pair-specification-schema).
