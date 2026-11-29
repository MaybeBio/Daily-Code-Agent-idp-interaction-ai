

A NanoPulldown screen cannot be interpreted from scores alone: every run is therefore seeded with **positive controls** — the bait's known interaction partners harvested from public PPI databases — and each partner is graded into an **evidence tier** (`curated > high > medium > low`) that decides whether it actually enters the run as a control. This page documents where the tiers come from, how a tier is assigned to a (bait, partner) pair, which columns the tiers propagate into the results tables, and how the calibration stage converts tiered partners into recall and AUC numbers.

Sources: [controls.py](/src/nanopulldown/inputs/controls.py#L1-L55), [interactors.py](/src/nanopulldown/services/interactors.py#L28-L43)

## Role in the Pipeline

Positive controls belong to **Stage 1a** (input expansion), implemented in `nanopulldown.inputs.controls` and backed by the PSICQUIC/REST gatherer `nanopulldown.services.interactors`. During `inputs expand`, `add_positives()` fetches every reported partner of the run's baits into one interactor snapshot (`data/interactors/interactors_<run>.tsv`), classifies each (bait, partner) pair into a tier, and injects the partners at or above `controls.positives.min_tier` into the run's preys under the source tag `known`, where they are paired with every bait and folded like ordinary pairs. The same snapshot also drives decoy exclusion — all reported partners are subtracted from the decoy pool — so one fetch serves both control sets.

```mermaid
flowchart LR
    subgraph DB["PPI databases"]
        U["UniProt INTERACTION"]
        P["PSICQUIC: IntAct, MINT, BioGRID"]
        S["STRING"]
        C["Complex Portal"]
    end
    subgraph S1A["Stage 1a — inputs/controls + services/interactors"]
        SNAP[("interactors_&lt;run&gt;.tsv<br/>snapshot")]
        SUM["summarize():<br/>tier per (bait, partner)"]
    end
    subgraph RUN["Run prey pool"]
        SC["Screen preys"]
        PC["Positive controls<br/>tag: known"]
    end
    subgraph REP["report/calibration"]
        CAL["decoy_calibration:<br/>conformal p, BH, AUC, recall"]
    end
    DB --> SNAP
    SNAP --> SUM
    SUM -->|"tier ≥ min_tier (default high)"| PC
    SUM -->|"known_* columns on any-tier<br/>partners already in the screen"| SC
    PC -->|"fold + score"| CAL
    SC --> CAL
```

Sources: [controls.py](/src/nanopulldown/inputs/controls.py#L1-L27), [expand.py](/src/nanopulldown/inputs/expand.py#L30-L40), [calibration.py](/src/nanopulldown/report/calibration.py#L1-L10)

## The Evidence-Tier Ladder

The ladder is defined once in `services/interactors.py` as `TIERS = ("curated", "high", "medium", "low")`, ordered best-first, and evaluated **per (query bait, partner)** pair — a partner can be `high` with one bait and `low` with another. A tier is computed from the raw evidence rows (one row per database hit, carrying detection method, interaction type, and PubMed ids), with `tier_of` recording the full `<bait>:<tier>` breakdown and `direct_of` listing only the baits a partner qualifies for under the run's `min_tier` — this latter column is what scopes a positive control to specific baits at calibration time.

| Tier | Qualifying evidence (per bait–partner pair) | Configurable knobs (defaults) |
|---|---|---|
| **curated** | Hand-listed under `controls.positives.curated` as `{bait: [{partner, pmids, note}]}`; needs no database backing and is exempt from `min_databases` | `curated` |
| **high** | A structure-method evidence row (X-ray / NMR); **or** direct evidence in ≥ 2 publications; **or** direct evidence in ≥ 1 publication with recomputed MIscore ≥ 0.6 | `structure_methods` `[MI:0114, MI:0077]`, `high_min_publications` `2`, `high_miscore` `0.6` |
| **medium** | Direct evidence in ≥ 1 publication | `min_direct_publications` `1` |
| **low** | Reported but nothing direct: co-IP, AP-MS, proximity assays alone, Complex Portal co-membership, STRING, UniProt INTERACTION comments | — |

The assignment logic lives in `summarize()`: a partner is `curated` if hand-listed, `high` if any bait-specific evidence row used a structure method or the publication/MIscore thresholds are met, `medium` on a single direct publication, otherwise `low`. Only partners with at least one query at or above `min_tier` survive the filter, and records are ranked by `(tier, MIscore, direct publications, databases, STRING score, evidence, partner)` so the best-attested partner surfaces first.

Sources: [interactors.py](/src/nanopulldown/services/interactors.py#L28-L43), [interactors.py](/src/nanopulldown/services/interactors.py#L643-L687), [controls.py](/src/nanopulldown/inputs/controls.py#L12-L17)

## What Counts as "Direct" Evidence

Only the PSICQUIC databases say *how* an interaction was observed, and tiering hinges on one predicate: `is_direct(row)`. An evidence row is direct when its **detection method** is a descendant of MI:0018 (two hybrid), or its **PSI-MI interaction type** is a descendant of MI:0407 (direct interaction: covalent binding, enzymatic reactions, …) — *unless* the method is FRET, BRET, or BiFC (MI:0055, MI:0012, MI:0809). The proximity carve-out exists because BioGRID labels FRET/BRET/BiFC as "direct interaction", but those assays only certify that two proteins sit within ~10 nm; a proximity-labeled row therefore never escalates past `low` on its own.

Term matching is ontology-aware: every configured MI term is expanded to its PSI-MI descendants via the EBI OLS API, cached in `<snapshot_dir>/psi_mi_*.json`, so e.g. any two-hybrid variant counts as direct without enumerating terms. All of these boundaries are configuration, not code: `controls.positives` accepts `direct_types`, `direct_methods`, `proximity_methods`, `structure_methods`, and the publication/MIscore thresholds as overrides merged over `DIRECT_DEFAULTS`/`TIER_DEFAULTS`.

Sources: [interactors.py](/src/nanopulldown/services/interactors.py#L39-L43), [interactors.py](/src/nanopulldown/services/interactors.py#L476-L480), [interactors.py](/src/nanopulldown/services/interactors.py#L456-L468), [interactors.py](/src/nanopulldown/services/interactors.py#L83-L134)

## MIscore: Quantifying Evidence Strength

Because a single direct publication is thin evidence, the **high** tier's third route requires a recomputed **MIscore** — a faithful port of IntAct's miscore (`github.com/EBI-IntAct/miscore`, Villaveces et al. 2015). One *evidence unit* is one (PubMed id, detection method) pair, merged across databases with its best-scoring interaction type, so a paper curated by both BioGRID and IntAct counts once; this differs from IntAct's own score (`intact_miscore`), which counts each of IntAct's evidence rows and is kept separately for comparison.

The score is the mean of three normalized category scores, each `min(1, log_b(a)/log_b(1 + evidence))` over IntAct's score tables — method categories (biophysical 1.00, protein complementation 0.66, imaging 0.33, genetic interference 0.10), type categories (direct interaction 1.00, physical association 0.66, association/colocalization 0.33, genetic 0.10), and a publication score saturating above 7 papers. Recomputing over *every* PSICQUIC database (rather than reading IntAct's column) is what gives BioGRID-only interactions a usable MIscore, making the `high` tier reachable without IntAct coverage.

Sources: [interactors.py](/src/nanopulldown/services/interactors.py#L45-L50), [interactors.py](/src/nanopulldown/services/interactors.py#L518-L534), [interactors.py](/src/nanopulldown/services/interactors.py#L112-L134)

## From Tiered Partners to Run Inputs

`nanopulldown.inputs.controls` wraps the tiering service with run-level policy. Defaults are strict by design: `min_tier: "high"` (so only well-attested partners become controls), `databases: [uniprot, intact, mint, biogrid, string, complexportal]`, `same_organism: true`, `include_self: true` (bait homo-oligomers count), `min_databases: 1`. Setting `min_tier: low` takes every partner the databases report — the behavior of the former `interactors:` input source — and the legacy `direct_only: true/false` switch is translated to `min_tier: medium`/`low` with a deprecation warning.

> [!TIP]
> Matching partners to the screen is done by **gene locus first, accession second** (UniProt metadata cached under `data/uniprot_meta/`): databases typically name the Swiss-Prot entry while an IP-MS prey list often contains a TrEMBL gene model of the same gene (e.g. AT5G43900 → Q9LKB9 vs F4K7C5). A partner whose gene is already in the screen tags the screen's own entry and keeps `<tag>_partner_accession` pointing at the database's accession — the gene is never folded twice.

This locus matching produces the two distinct propagation paths visible in the table columns. Partners injected as controls carry the full `known_*` column set; a *screen* prey that turns out to be a known partner at **any** tier also gets the `known_*` annotation columns (so you can read its database backing in the results), but **only** the injected controls receive the `known` source tag — keeping the screen population, the positive-control set, and the decoy-exclusion logic cleanly separated.

| Column (prefix `controls.positives.name`, default `known_`) | Content |
|---|---|
| `known_tier`, `known_tier_of` | Best tier over baits; full `<bait>:<tier>` breakdown |
| `known_miscore`, `known_intact_miscore` | MIscore recomputed over all databases; IntAct's own column-15 score |
| `known_databases`, `known_n_databases` | Reporting databases (incl. `curated` when hand-listed) |
| `known_string_score`, `known_string_escore/_dscore/_tscore` | STRING combined + experiment/database/text-mining channels (annotation only — STRING imports its experiments channel from BioGRID/IntAct and never counts as independent evidence) |
| `known_direct_databases`, `known_direct_methods`, `known_n_direct_publications` | Detail of the direct-evidence rows |
| `known_curated_pmids`, `known_curated_note` | Hand-picked curation (PMIDs, free-text note) |
| `known_direct_of` | **The baits this partner reaches `min_tier` with** — its positive-control scope at calibration |

Positives are cut like any prey in fragment mode, and both control sets can be disabled per run overlay via `controls.positives.enabled: false`. To preview the tiered partners without launching a run: `nanopulldown --run-config config_drm2_ppi.yaml inputs positives` (snapshot only) or `nanopulldown inputs interactors Q9M548 --min-tier high`.

Sources: [controls.py](/src/nanopulldown/inputs/controls.py#L62-L90), [controls.py](/src/nanopulldown/inputs/controls.py#L123-L183), [controls.py](/src/nanopulldown/inputs/controls.py#L1-L55), [interactors.py](/src/nanopulldown/services/interactors.py#L19-L26), [expand.py](/src/nanopulldown/inputs/expand.py#L30-L40)

## Consumption: Recall and AUC at Calibration

The fold results are scored against the controls in `nanopulldown.report.calibration` (Snakefile rule `decoy_calibration`): every pair's per-metric score becomes a **conformal p-value** against the bait's decoy null, `p = (1 + #{decoys ≥ s}) / (n + 1)`, Benjamini–Hochberg-corrected across the bait's real preys. Positives are treated as **per bait**: a known partner counts as a positive only for the baits listed in its `known_direct_of`; a control-only partner of another bait is dropped from that bait's evaluation, and pairs flagged `partial` (bait or partner less than 90% covered by the fragments actually folded) are reported separately since a miss there says little about a metric.

Because positives are real preys, they also sit inside the BH family — hits compete fairly — and three readouts summarize them:

| Calibration output | Granularity | Positive-control readout |
|---|---|---|
| `positives.csv` | bait protein × known partner | Best q + `recovered` per metric, bait/prey coverage, `partial` flag (< 0.9) |
| `recall.csv` | bait protein × metric | n positives, recovered, **recall** — recovered = any of the partner's pairs is a hit |
| `protein_auc.csv` | bait protein × metric | AUC positive vs decoy, `*_best` (best fragment, upward-biased) and `*_fair` (Sidak-adjusted min p) |
| `summary.csv` | bait × metric | `auc_positive_vs_decoy` per pair, `n_positives` |

> [!TIP]
> In fragment mode, most fragment pairs of a true partner miss the binding interface, so the **pair-level AUC systematically understates a metric** — read `recall` (protein-level) and `protein_auc.csv` instead; a partner binding through one domain is not diluted by its other fragments there.

Sources: [calibration.py](/src/nanopulldown/report/calibration.py#L1-L55), [calibration.py](/src/nanopulldown/report/calibration.py#L185-L199), [calibration.py](/src/nanopulldown/report/calibration.py#L343-L388), [calibration.py](/src/nanopulldown/report/calibration.py#L256-L267)

## Worked Example: the Curated BPM6 Run

The repository's `config_bpm6_curated.yaml` shows the curated end of the spectrum in practice: bait BPM6 (A1L4W5) paired against the 9 literature-annotated interactors of PXD013906 Table S3 (BPM1/2/4/5 paralogs, MYC2/3/4, JAZ1, NINJA — each listed in `configs/old_preys.txt` with its UniProt accession, AGI locus, and adjusted p-value from the source paper's spectral-counting analysis) plus 4 flat background binders as negative controls. This complements the database-driven tiers: where `controls.positives` automates evidence harvesting and grading, the `curated:` block and hand-picked prey lists let you assert partners with PMIDs and notes that no database row would justify — both paths converge in the same `known`-tagged, tier-annotated prey pool that `decoy_calibration` evaluates.

Sources: [config_bpm6_curated.yaml](/config_bpm6_curated.yaml#L1-L38), [old_preys.txt](/configs/old_preys.txt#L1-L33)

## Where to Go Next

The tier ladder defined here is the "ground truth" half of the calibration story. To understand the other half — how the matched decoy null and conformal p-values turn recovered positives into calibrated hit calls — continue to [Conformal Decoy Calibration](15-conformal-decoy-calibration) and [Matched Decoy Set Design](14-matched-decoy-set-design); for the YAML knobs that shape a run's input pool (including `controls.positives`), see [Configuration Reference](22-configuration-reference), and for the `inputs positives` / `inputs interactors` preview commands see [CLI Command Reference](23-cli-command-reference).