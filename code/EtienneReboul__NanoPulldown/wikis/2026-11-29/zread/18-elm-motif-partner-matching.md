

This page explains how NanoPulldown turns the ELM database (elm.eu.org; Kumar et al. 2024) into per-pair **motif–domain interaction hypotheses**: short linear motifs (SLiMs) found in the disordered regions of one side of a bait/prey pair, whose ELM-annotated binding Pfam domain sits on the *other* side. The entire feature lives in one module, `nanopulldown.annotate.elm` ("Stage 1d"), orchestrated by two Snakemake rules, `fetch_elm` and `annotate_elm`, and surfaced in three report channels: a ranked CSV, a datavzrd table, and the per-pair "PLIP contacts on ELM motifs" figures.

The design intent matters for interpretation: these are **sequence-level hypotheses only**. Whether the folded complex actually places the motif against its partner domain is verified later, structurally, by PLIP contact analysis ([PLIP Contact Analysis](10-plip-contact-analysis)) and min-iPAE support ([min-iPAE SLiM Detection](16-min-ipae-slim-detection)).

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L1-L53), [Snakefile](Snakefile#L46-L51), [elm.rst](report/captions/elm.rst#L1-L7)

## The Core Hypothesis: Motif on One Side, Domain on the Other

ELM fills the gap that globular-domain annotation cannot cover. The module's docstring states it directly: ELM provides "motif-domain interaction hypotheses for the disordered regions that CDD / InterPro domains do not cover". A bait carrying, say, a disordered `LIG_` motif is matched against a prey whose InterPro annotation contains the exact Pfam family ELM lists as that motif class's binding domain — and vice versa, since either side can carry the motif. Two hard constraints shape everything downstream: only **known** ELM classes are searched (no *de novo* motif discovery), and only interactions where **one side has a folded binding domain** are reported — this is not a tool for intrinsically-disordered/disordered pairs (that is SPARROW's job, [SPARROW IDR Complementarity](17-sparrow-idr-complementarity)).

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L1-L53)

## Three-Phase Architecture

The module is a deliberate three-phase pipeline, exposed as two CLI commands: `annotate elm-fetch` (Phase 1, run once per machine) and `annotate elm` (Phases 2+3, run per analysis). Separating the network-bound download from the compute-bound scan is what makes the scan step incremental and restartable. Phase 2 scans **full-length** proteins only — fragment chains are scanned through their parent entry and projected back — because ELM regexes anchor to protein termini (`^`/`$`) and literature instances use full-length numbering.

```mermaid
flowchart TD
    subgraph P1["Phase 1 — elm-fetch (network, cached)"]
        ELM["elm.eu.org"] --> T1["elms_index.tsv<br/>(motif classes + regex + probability)"]
        ELM --> T2["interaction_domains.tsv<br/>(ELM class → Pfam binder)"]
        ELM --> T3["instances.tsv<br/>(literature true positives)"]
    end
    subgraph P2["Phase 2 — scan (per unique full-length sequence)"]
        T1 --> RX["compiled lookahead regexes"]
        RX --> GATE{"≥ min_disorder_fraction<br/>of motif residues disordered?"}
        DIS["AIUPred disorder cache"] --> GATE
        BIND["AIUPred binding track"] --> MORF["MoRF segments"]
        GATE --> HITS["elm_motifs.parquet"]
        MORF --> HITS
        T3 --> HITS
    end
    subgraph P3["Phase 3 — per-pair matching"]
        HITS --> M{"motif side has class,<br/>other side has its Pfam?"}
        T2 --> M
        PFAM["InterPro Pfam domain cache"] --> M
        M --> OUT["elm_partner_matches.parquet"]
        OUT --> CSV["ranked CSV"]
        OUT --> DV["datavzrd elm_tables"]
    end
```

Before reading further, note the two external dependencies in this diagram: the AIUPred disorder/binding tracks come from the shared per-sequence annotation cache built by the preprocessing stage ([Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing)), and the partner Pfam hits come from the domain cache filled by `annotate domains` batch jobs.

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L1-L53), [batch.py](src/nanopulldown/annotate/batch.py#L46-L54)

## Phase 1 — Caching the ELM Reference Tables

`fetch_main()` downloads exactly three files into `<annotation>/_cache/elm/`, and the directory *is* the cache policy: delete it to refresh. The version (the `ELM_Classes_Download_Date` header field) is stamped into every output table's metadata, so results remain traceable to an ELM release even months later. Two production-hardening details are worth noting. First, the instances export is fetched with `?q=*` — without it the site serves only the 100 newest instances, which would silently bias known-instance ranking. Second, because the ELM site occasionally answers real errors with an HTML page and HTTP 200, the fetcher validates content by checking for the expected header keys (`ELMIdentifier` / `ELM identifier`) rather than trusting the status code, with 5 attempts and linear 30 s×attempt backoff.

| Download | Content | Consumed by |
| --- | --- | --- |
| `elms_index.tsv` | Motif classes: identifier, regex, probability | Regex compilation in `load_elm` |
| `interaction_domains.tsv` | ELM class → Pfam domain(s) that bind it | Partner-side matching (Phase 3) |
| `instances.tsv` | Literature instances (kept only when `InstanceLogic` = "true positive") | Known-instance evidence per hit |

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L58-L96), [elm.py](src/nanopulldown/annotate/elm.py#L115-L148)

`load_elm()` then compiles the class inventory under three filters: classes whose type prefix matches `annotate.elm.exclude_types` are dropped, classes above `annotate.elm.max_probability` are dropped, and classes whose regex fails Python compilation are reported and skipped rather than crashing the run. The regex is compiled as `(?=(regex))` — a zero-width lookahead wrapper.

> [!TIP]
> The lookahead wrapper `(?=(regex))` is what allows overlapping motif hits: a naive `re.finditer` consumes the matched span and can miss a second motif starting inside the first, while the lookahead yields one match per start position. For degenerate ELM classes this materially changes hit counts on repetitive disordered regions.

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L115-L148)

## Phase 2 — Disordered-Region Motif Scanning

`scan_protein()` runs every surviving class regex over every full-length sequence of the run and keeps only **disordered** hits. The gate is quantitative: a hit survives when at least `annotate.elm.min_disorder_fraction` (default 0.8) of its residues have AIUPred disorder ≥ `annotate.consensus.disorder_cutoff` — the same consensus cutoff the rest of preprocessing uses, so ELM hits and the domain map agree on what "disordered" means. Each surviving hit is enriched with structural-potential evidence rather than discarded otherwise: its overlap with MoRF segments (runs of the AIUPred binding track above `annotate.morfchibi` thresholds, computed identically to how the domain map draws MoRFs) and any literature ELM instance of the same class overlapping it on the same UniProt entry.

A precondition worth respecting: if the cached disorder track length does not equal the sequence length, the protein is skipped (and counted in a warning), never guessed at. Because fragment-mode runs annotate the *full-length* entries of fragment chains, `annotate_elm` ensures those entries are in the AIUPred cache itself — including runs whose disorder cache predates the batch covering them.

| Hit field | Meaning |
| --- | --- |
| `start` / `end` | Motif span, full-length 1-based inclusive numbering |
| `probability` | ELM's own expected rate of a *random* regex match (lower = more specific) |
| `disorder_fraction` | Fraction of motif residues passing the disorder cutoff |
| `morf_overlap` | Motif residues inside a MoRF segment (binding-track evidence) |
| `known_instance` | ELM instance accession(s) overlapping the hit on this entry; null if none |
| `binding_pfam` | Pfam families ELM lists as binding this class — the Phase 3 join key |

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L151-L208), [elm.py](src/nanopulldown/annotate/elm.py#L286-L305), [batch.py](src/nanopulldown/annotate/batch.py#L50-L54)

## Phase 3 — Per-Pair Partner Matching

For each requested pair, `main()` builds the chain inventory (roles, sequences, full-length source entries) from the pair specs ([Pair Specification Schema](11-pair-specification-schema)), pulls each chain's Pfam hits from the domain cache, and then performs a cross-side join: for every motif hit on a chain with a non-null `binding_pfam`, it looks for that Pfam family on **every chain of the opposite role**. The join is family-level, not instance-level: all partner hits of a wanted Pfam accession are grouped by accession, so domain repeats (WD40 blades, HEAT repeats…) contribute `partner_domain_copies > 1` with the span covering all copies, rather than emitting duplicate rows.

Fragment projection is conservative in a specific, important way. A full-length motif hit is projected onto the fragment's regions via `project_span`, and the hit is **dropped entirely** unless it maps to exactly one region that fully contains it — a motif cut by a fragment edge cannot be scored, because its full-length context (including `^`/`$`-anchored classes) is no longer verifiable inside the folded construct ([Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting)). Reported coordinates reflect this honestly: `start`/`end` are chain numbering, `full_start`/`full_end` full-length numbering, and the datavzrd view exposes both.

> [!TIP]
> When a fragment-mode match is missing, check containment first: the drop rule at the projection step (`len(span) != 1` or span shorter than the motif) silently removes edge-clipped motifs. This is by design — better a false negative in the hypothesis table than a motif asserted against a construct that cannot contain it — but it means fragment boundaries directly gate ELM sensitivity.

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L321-L371)

## Ranking and Output Contracts

Both output tables rank identically via `_rank_key`: known ELM instance first, then any MoRF overlap, then lower ELM probability (the less degenerate regex first). In the per-pair table this produces a `rank` column scoped *within the pair*; the human-readable CSV re-sorts run-wide (stable sort by rank key, then pair) and joins display names from the protein-names table so the report reads in biology terms rather than accessions. Parquet outputs carry full schema documentation — every column description in `MOTIF_COLUMNS`/`MATCH_COLUMNS` travels in the file's own metadata, along with the ELM citation and a parameter digest (ELM version, disorder gate, filters) sufficient to reproduce the run.

| Artifact | Path | Consumer |
| --- | --- | --- |
| Motif hits | `<annotation>/elm_motifs.parquet` | Downstream tools / audits |
| Pair matches | `<annotation>/elm_partner_matches.parquet` | `slim_minipae` (ELM support per fold) |
| Ranked CSV | `<reports>/preprocessing/elm_partner_matches.csv` | Human review |
| Interactive table | `<reports>/preprocessing/elm_tables` (datavzrd) | Report bundle |

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L211-L262), [elm.py](src/nanopulldown/annotate/elm.py#L372-L404), [elm.datavzrd.yaml](report/datavzrd/elm.datavzrd.yaml#L1-L50)

The datavzrd view mirrors the schema with curated labels and deep links — ELM classes link to `elm.eu.org/elms/<id>`, proteins to UniProt entries, Pfam accessions to InterPro — and pushes secondary coordinates (`full_start`, domain spans, copies) into detail mode so the top-level table stays scannable ([Datavzrd Report Bundle](19-datavzrd-report-bundle)).

Sources: [elm.datavzrd.yaml](report/datavzrd/elm.datavzrd.yaml#L36-L96)

## Pipeline Integration

In the Snakefile, the feature is feature-flagged and additive: `ELM_ON` defaults to true, and when disabled, `ELM_OUTPUTS` collapses to an empty list, so `rule all` simply stops requesting ELM artifacts — nothing else in the DAG changes. When enabled, the outputs feed two downstream consumers beyond the report: `slim_minipae` reads the match table to attach every ELM motif's min-iPAE onto its partner domain (the structural half of the hypothesis, [min-iPAE SLiM Detection](16-min-ipae-slim-detection)), and the per-pair `fig_plip_soi` figures render "PLIP contacts on ELM motifs" — one subsection per bait, where each motif residue gets a tick (filled when contacted, thick when the contact lands on the partner's binding domain).

```mermaid
flowchart LR
    SF["Snakefile<br/>fetch_elm / annotate_elm<br/>(ELM_ON gate)"] --> CMD["python -m nanopulldown annotate elm"]
    CMD --> E["annotate.elm"]
    E --> D["annotate.domains<br/>project_span / chain_record"]
    E --> A["annotate.disorder<br/>AIUPred cache (batch-filled)"]
    E --> S["core.specs<br/>load_pairs / protein_chains"]
    E --> IO["core.io<br/>parquet + metadata"]
    IO --> MP["slim_minipae<br/>minipae_elm_support.csv"]
    IO --> PLIP["fig_plip_soi<br/>PLIP contacts on ELM motifs"]
    IO --> DVZ["rule datavzrd_elm<br/>elm_tables"]
```

Like the rest of preprocessing, annotation work is keyed to **unique sequences**, not pairs — the shared caches mean a bait appearing in hundreds of pairs is scanned once, and per-pair jobs assemble from cache with no network access.

Sources: [Snakefile](Snakefile#L312-L327), [Snakefile](Snakefile#L346-L364), [Snakefile](Snakefile#L381-L421), [batch.py](src/nanopulldown/annotate/batch.py#L1-L20)

## Configuration Surface

All knobs live under `annotate.elm` in the run config, with the defaults below read from the module itself; the full config tree is documented in [Configuration Reference](22-configuration-reference) and the CLI entry points in [CLI Command Reference](23-cli-command-reference).

| Key | Default | Effect |
| --- | --- | --- |
| `enabled` | `true` | Master switch; false removes ELM outputs from the DAG |
| `base_url` | `http://elm.eu.org` | Download mirror/base for the three tables |
| `exclude_types` | *(none)* | Class-type prefixes to skip (e.g. `MOD_`, `CLV_`) |
| `max_probability` | *(none)* | Drop classes whose random-match probability exceeds this |
| `min_disorder_fraction` | `0.8` | Fraction of motif residues that must pass the disorder cutoff |
| *(inherited)* `annotate.consensus.disorder_cutoff` | shared | The disorder score threshold the gate applies |
| *(inherited)* `annotate.morfchibi` | shared | MoRF segment thresholds for `morf_overlap` |

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L284-L288), [Snakefile](Snakefile#L312-L314)

## Reading the Results Correctly

Three caveats from the module's own documentation should anchor any interpretation. First, **hits are hypotheses**: short degenerate classes (`MOD_` phosphosites, `CLV_` cleavage sites) match by chance often, and the `probability` column is precisely ELM's expected rate of a random match — treat ranking as prior evidence strength, not posterior proof. Second, coverage is one-directional by construction: only known classes are found, and only pairs with a folded binding domain on one side, so absence of a row is not evidence of absence of an interaction. Third, the sequence-level table says nothing about geometry; the per-pair PLIP subsections and min-iPAE support tables are the structural witnesses, and both depend on this stage's outputs. A sound review loop is therefore: scan the ranked CSV/datavzrd table run-wide, then open the flagged pairs' "PLIP contacts on ELM motifs" figures before drawing conclusions.

Sources: [elm.py](src/nanopulldown/annotate/elm.py#L44-L52), [elm.rst](report/captions/elm.rst#L1-L7), [Snakefile](Snakefile#L354-L364)

## Where to Go Next

To understand the inputs this stage reads, see [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing) (domain and disorder caches) and [Pair Specification Schema](11-pair-specification-schema); for fragment projection edge cases, [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting). For the structural validation of these hypotheses, continue to [min-iPAE SLiM Detection](16-min-ipae-slim-detection) and [PLIP Contact Analysis](10-plip-contact-analysis), and for how the tables reach the final report, [Datavzrd Report Bundle](19-datavzrd-report-bundle).