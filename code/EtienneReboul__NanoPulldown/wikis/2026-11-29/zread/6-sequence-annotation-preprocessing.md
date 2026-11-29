

This page documents Stage 1 of the NanoPulldown workflow: everything that happens to protein sequences **before** any folding engine runs. The stage takes already-resolved bait/prey sequences from `configs/pairs.parquet` (produced once by `nanopulldown inputs expand` — see [Pair Specification Schema](11-pair-specification-schema)) and annotates them with domains, disorder, coiled coils, short linear motifs, IDR-complementarity features, and conserved sites. Its outputs are one `annotation.yaml` per pair plus a set of run-wide parquet tables that later stages fold against and the report reads from. Crucially, this stage never blocks folding: the proposed domain blocks it emits are advisory until a human curates them.

Sources: [Snakefile](/Snakefile#L8-L21), [Snakefile](/Snakefile#L240-L243)

## Position in the Pipeline: What Stage 1 Produces

The Snakefile's header states the contract plainly: "for every pair in config.yaml's `pairs:` list, sequence annotation feeds straight into folding," and "Pairs themselves (bait/prey UniProt sequences resolved, chains assigned) come from `nanopulldown inputs expand`, run once ahead of Snakemake... This stage only annotates their already-resolved sequences." Stage 1 therefore has no responsibility for resolving accessions or assigning chains — that upstream work belongs to [Pair Specification Schema](11-pair-specification-schema). Its deliverables are: per-pair `data/annotation/<pair>/annotation.yaml`, run-wide tables (`cdd_sites.parquet`, `elm_motifs.parquet`, `elm_partner_matches.parquet`, `idr_features.parquet`, `idr_pair_scores.parquet`), and per-protein domain-map figures filed under `reports/preprocessing/`.

The DAG below shows the verified rule graph. The three `.done` sentinels are cache-fill checkpoints; the per-pair merge fans out from them, and the run-wide analyses (ELM, IDR, CDD) branch off the same caches independently.

```mermaid
flowchart TB
    subgraph batch["Cache-fill batch rules (priority 50, concurrent)"]
        A["annotate_domains_batch<br/>InterPro API + ScanProsite<br/>→ _cache/domains.done"]
        B["annotate_disorder_batch<br/>AIUPred container<br/>→ _cache/disorder.done"]
        C1["fetch_deepcoil_weights<br/>→ uniref50_v2 weights"]
        C2["deepcoil_fasta<br/>→ _cache/deepcoil_input.fasta"]
        C3["annotate_coils_batch<br/>DeepCoil 2 (own py3.7 env)<br/>→ _cache/deepcoil.done"]
    end
    M["merge_annotation<br/>per pair → data/annotation/&lt;pair&gt;/annotation.yaml"]
    A --> M
    B --> M
    C3 --> M
    E1["fetch_elm<br/>3 ELM TSVs (once)"] --> E2["annotate_elm<br/>→ elm_motifs.parquet<br/>elm_partner_matches.parquet"]
    A --> E2
    B --> E2
    I1["fetch_idr_reference<br/>background + controls FASTAs"] --> I2["idr_compatibility<br/>(envs/sparrow.yaml)"]
    B --> I2
    I2 --> OUT["idr_features / idr_pair_scores.parquet<br/>+ ranked CSVs + figures"]
    A --> CDD["annotate_cdd<br/>→ cdd_sites.parquet"]
    M --> FIG["fig_domain_bar<br/>per distinct protein"]
    E2 --> DV["datavzrd_elm / datavzrd_idr<br/>interactive tables"]
    I2 --> DV
```

Sources: [Snakefile](/Snakefile#L381-L404), [Snakefile](/Snakefile#L407-L420)

## The Unique-Sequence Cache Architecture

Stage 1's defining design decision is that annotation is keyed to **unique sequences, not pairs**. The Snakefile comments make the cost model explicit: "the bait is in every pair, so per-pair jobs would re-query the web services / re-run the AIUPred container ~2x per pair for work that is identical." Instead, two batch rules fill a per-sequence cache once, and the per-pair rules "just assemble from it." Both batch rules carry `priority: 50`, so Snakemake schedules them ahead of folding jobs.

The cache mechanics live in `src/nanopulldown/annotate/batch.py`:

| Cache directory | Keyed by | Written by | Failure behavior |
|---|---|---|---|
| `_cache/domains_v2/<md5>.json` | MD5 of sequence | `annotate domains` (thread pool of web calls) | circuit breaker aborts; missing sequences fall back to a live lookup in the per-pair job |
| `_cache/disorder/<md5>.json` | MD5 of sequence | `annotate disorder` (multi-FASTA AIUPred container chunks) | missing sequences fall back to single-sequence runs |
| `_cache/deepcoil/<md5>` | MD5 of sequence | `annotate_coils_batch` runner | chunked, cached per sequence |
| `_cache/elm/` | fixed table names | `annotate elm-fetch` (once; delete dir to refresh) | retry loop on HTTP 500 |
| `_cache/idr_pairs/` | parameter-encoded filenames | `annotate idr-reference` (once, shared by all runs) | fetched on the login node (CAIUS compute nodes are offline) |
| `_cache/sites_v1/<md5>.json` | MD5 of sequence | `annotate cdd` | — |

Two properties follow from this layout. **Incrementality**: both batch commands skip sequences whose `<md5>.json` already exists, so "a crash / rate-limit stall resumes where it stopped." **Rerun precision**: rules carry content digests as params (`SPEC_KEY` for chains/sequences/roles, `CUR_KEY` for curated domains) rather than taking a spec file as input, because "one shared table would make every job look outdated whenever a pair is added" — Snakemake's params rerun-trigger reruns exactly the jobs whose pair changed.

> [!TIP]
> The batch rules are deliberately CPU-only. `annotate_disorder_batch` claims `docker_heavy=1` — "never overlaps a run_esmfold2 model load" — and no `gpu=` resource, because AIUPred measures 0.12 s/sequence natively: the GPU stays free for ESMFold2.

Sources: [Snakefile](/Snakefile#L416-L455), [batch.py](/src/nanopulldown/annotate/batch.py#L12-L23), [Snakefile](/Snakefile#L176-L182), [Snakefile](/Snakefile#L51-L57)

## Domain Annotation: InterPro + ScanProsite

`nanopulldown.annotate.domains` queries two web services per chain and dumps every domain/family/motif hit to the cache: ScanProsite REST (PROSITE patterns + profiles) and InterPro precomputed matches by UniProt accession. The InterPro access has a two-tier strategy: the **fast path** queries precomputed matches by accession; a **fallback** submits the sequence itself to InterProScan v6, which "uses v6's MD5-hash match/caching mechanism instead of v5's submit-and-poll loop. Since InterProScan has already analysed most UniProt sequences at least once, submitting MD5(sequence) first usually returns cached matches immediately."

The cached record has version 2 shape `{"version": 2, "hits": [...], "features": {...}}` where `hits` carries every signature hit plus the InterPro entries themselves, and `features` holds `{disorder, coils, signal_peptide, tm}` interval tracks (MobiDB-lite, COILS, SignalP/Phobius, TMbed/Phobius). **Region chains** — fragments from `ID:start-stop` specs — are never looked up on their own: InterPro has no precomputed fragment matches, so they would each trigger a slow InterProScan submission. Instead they receive the full-length entry's cached record projected onto fragment numbering (`project_record`), with straddling hits clipped to the part inside the fragment.

Web politeness is engineered in, not hoped for: per-service `RateLimiter` objects read `annotate.rate_limits` (`interpro_per_s` default 1.0, `scanprosite_per_s` default 0.5, plus `ramp_s` and `max_throttle_events`), and a shared `STOP` circuit breaker aborts the batch when services keep throttling — with the cached progress making the retry cheap. The module closes with the caveat that "the raw hits are NOT authoritative — nanopulldown.annotate.merge turns them into a *proposed* `domains:` block."

Sources: [domains.py](/src/nanopulldown/annotate/domains.py#L1-L47), [domains.py](/src/nanopulldown/annotate/domains.py#L70-L83), [batch.py](/src/nanopulldown/annotate/batch.py#L92-L101)

## Disorder and MoRF Tracks: AIUPred

`nanopulldown.annotate.disorder` runs AIUPred's container image (`ghcr.io/doszilab/aiupred:cpu`) to produce per-residue disorder **and** MoRF/binding-propensity tracks. One container invocation covers both tracks because the `-b/--binding` flag "adds a 4th column to the SAME output file rather than needing a second run." The module documents its container contract precisely — the image "sets no ENTRYPOINT/CMD, so it must be invoked as `python3 -m aiupred.cli`" — verified against v2.1.0.

This module also consolidates what was previously a tool zoo: it "Replaces ab_initio_pipeline's three-way metapredict/IUPred3+ANCHOR2/AIUPred-optional split AND its separate MoRFchibi2 step... with a single tool run twice." One semantic rule matters downstream: **"linker" is never a raw predictor output** — it "stays a human call made in configs/curated_domains.yaml during curation." The merge stage only proposes `disordered` vs `linker` labels for gaps; the authoritative call is yours.

The batch path sends sequences in chunks of `annotate.aiupred.batch_size` (default 200) "so a failure costs one chunk, not the run," and — like everything in stage 1 — is CPU-only, so GPU jobs are never contended.

Sources: [disorder.py](/src/nanopulldown/annotate/disorder.py#L1-L28), [batch.py](/src/nanopulldown/annotate/batch.py#L108-L143)

## Coiled Coils: DeepCoil 2 Replaces InterPro COILS

A third sequence-level predictor, DeepCoil 2, runs once per run over every unique sequence and produces coiled-coil calls plus **heptad register**. Config gate: on unless `annotate.deepcoil.enabled` is false; when on, merge_annotation puts its calls "in place of InterPro COILS" in `annotation.yaml` — and downstream, "the geometry test (`coiled_coil_geometry`) reads them from there."

The wiring reflects an environment constraint: DeepCoil needs its own Python 3.7 conda env (`annotate.deepcoil.conda_env`, default `envs/deepcoil.yaml`), so it "imports nothing of nanopulldown" — the sequences cross the env boundary as a plain FASTA written by `deepcoil_fasta` (analysis env) and read by a standalone runner script (`annotate_coils_batch` shells out to `python -I src/nanopulldown/annotate/deepcoil_runner.py`). Its SeqVec weights are fetched separately (`fetch_deepcoil_weights` into a `weights_dir` shared by all runs) because "compute nodes are offline" on CAIUS — the same pattern as the ELM and IDR reference fetches. The rule requests `mem_mb=16000`, `docker_heavy=1`, `CUDA_VISIBLE_DEVICES=""`: another strictly CPU job.

Sources: [Snakefile](/Snakefile#L314-L322), [Snakefile](/Snakefile#L458-L521)

## The Per-Pair Merge: a Proposed `domains:` Block

`nanopulldown.annotate.merge` is where cached hits become a per-pair artifact. It reads the domain cache and AIUPred tracks "straight from the per-sequence annotation cache" and fuses them "into ONE proposed `domains:` block per protein chain, written to data/annotation/<pair>/annotation.yaml for a human to curate into configs/curated_domains.yaml whenever convenient -- folding does not wait on this." It also "emits a plain-text diff against whatever `domains:` the config already has."

The segment logic per chain, left to right:

1. **Folded domains** = InterPro's representative domain set. Cached hits carry the API's `representative` flag; hits from the InterProScan fallback (no flag) get the same selection recomputed locally — `representative_set()` reimplements InterProScan 6's `ProcessReprLocations`: group overlapping candidates, keep the 20 longest per group, then pick "the combination whose members pairwise overlap < 30% of the shorter and that covers the most residues (ties: more Pfam)."
2. **Plus uncovered entries**: InterPro domain/repeat *entries* no selected region covers (the docstring's example: MYC2's N-terminal JAZ-interaction domain, which Pfam types as a family and never enters the representative set).
3. **Naming**: each region is named after the best-matching InterPro domain/repeat entry (overlap ≥ half the shorter; best Jaccard × member-database consensus) — "so a Gene3D superfamily region reads 'BTB/POZ domain', not 'SKP1/BTB/POZ domain superfamily'".
4. **Gap classification**: gaps between domains become `kind: disordered` if mostly inside the AIUPred disorder mask (`disorder` track ≥ `disorder_cutoff`), else `kind: linker`.
5. **MoRF segments**: contiguous runs of AIUPred's binding track ≥ `morfchibi.score_threshold` and length ≥ `morfchibi.min_len` are added as separate `kind: morf` entries.

`annotation.yaml` additionally carries an `interpro:` block per chain (family, entries, unintegrated signatures, feature tracks) consumed by the domain-map figure.

> [!TIP]
> The merge rule's inputs are the three `.done` sentinels, and its rerun triggers are the `spec`/`curation` content digests — so editing your curated domains in `configs/curated_domains.yaml` reruns only the merges (and figures) whose pair's curation changed, never the web-service batches.

Sources: [merge.py](/src/nanopulldown/annotate/merge.py#L1-L43), [merge.py](/src/nanopulldown/annotate/merge.py#L135-L169), [merge.py](/src/nanopulldown/annotate/merge.py#L98-L118), [Snakefile](/Snakefile#L526-L544)

## CDD Conserved-Feature Sites

`nanopulldown.annotate.cdd` (Stage 1c) adds residue-level annotation for the report: each CDD domain hit plus the conserved-feature **sites** CDD curates per domain model ("dimer interface", "putative substrate binding site", "ATP binding site"), fetched from the InterPro API's `/protein/uniprot/<acc>?residues` endpoint.

Two design details are worth noting. First, sites are fetched in a **separate rule** from the domain batch, with an explicit justification in the Snakefile: "CDD sites are fetched here, not in annotate_domains_batch: that would rewrite domains.done and so rerun every merge_annotation and the figures under it." Second, site quality is guarded: "A site whose residue letters don't match the sequence (the pair's sequence is not the entry InterPro computed on) is dropped," and chains without a plain accession (isoforms, InterProScan-fallback sequences) "get spans, no sites." Fragments get the full-length entry's spans and sites projected onto fragment numbering, consistent with domain handling.

Output is `data/annotation/cdd_sites.parquet` in long format — one row per domain location (`site = null`) and one per curated site inside it — consumed by the results table's "PLIP contacts on CDD sites" section and the CDD figures (see [PLIP Contact Analysis](10-plip-contact-analysis)).

Sources: [cdd.py](/src/nanopulldown/annotate/cdd.py#L1-L28), [cdd.py](/src/nanopulldown/annotate/cdd.py#L60-L71), [Snakefile](/Snakefile#L547-L564)

## ELM Short Linear Motifs and Motif–Domain Matches

`nanopulldown.annotate.elm` (Stage 1d) finds known SLiMs in disordered regions and pairs them with partner binding domains — "motif-domain interaction hypotheses for the disordered regions that CDD / InterPro domains do not cover." It splits into one web rule and one offline rule:

- **`fetch_elm`** downloads three tables once into `_cache/elm/`: `elms_index.tsv` (motif classes with Regex and Probability), `interaction_domains.tsv` (ELM class → Pfam domains that bind it), `instances.tsv` (literature true positives). Delete the directory to refresh; the ELM version is recorded in output metadata.
- **`annotate_elm`** scans every ELM regex over every **full-length** protein — fragments are scanned through their full-length entry then projected, "the `^/$`-anchored classes mean the protein's termini, not a fragment's." A match is kept when at least `annotate.elm.min_disorder_fraction` of its residues have AIUPred disorder ≥ `annotate.consensus.disorder_cutoff`, and each hit records overlap with the MoRF segments and any known ELM instance on the same entry. Per pair, a motif on one side whose binding Pfam domain sits on the other side (from the projected domain cache) becomes a match row; "a motif cut by a fragment edge is dropped."

Ranking of both output tables: "known ELM instance > partner domain match > MoRF overlap > lower ELM probability (less degenerate regex)." The module is explicit about epistemic status: hits are **hypotheses** — "short degenerate classes (MOD_ phosphosites, CLV_ cleavage sites) match by chance often -- the probability column is the expected rate of a random match," and "Only KNOWN classes are found." The statistical treatment and reporting of these matches are covered in [ELM Motif Partner Matching](18-elm-motif-partner-matching).

Sources: [elm.py](/src/nanopulldown/annotate/elm.py#L1-L47), [Snakefile](/Snakefile#L567-L615)

## IDR–IDR Complementarity: SPARROW + ALBATROSS

`nanopulldown.annotate.idr_pairs` (Stage 1f) answers a question the motif and domain analyses cannot: "Are the disordered regions of bait and prey physicochemically complementary?" It targets motif-independent IDR-IDR binding — fuzzy complexes, electrostatic coupling, co-condensation — exemplified by the histone H1 (+) × prothymosin alpha (−) positive control (Borgia et al. 2018), and "Ranks candidates; it is not a binding energy."

The offline main step (`idr_compatibility`, in `envs/sparrow.yaml`) runs a six-step procedure, exactly as documented:

| Step | What happens |
|---|---|
| 1. IDRs | AIUPred disorder ≥ cutoff, gaps ≤ `max_gap` merged, ≥ `min_len` aa; called on the full-length protein, projected onto fragments; `metapredict_agreement` computed against SPARROW's own predictor |
| 2. Features | Per-IDR SPARROW features (charge, patterning, hydropathy, stickers, PScore) + ALBATROSS ensemble dimensions |
| 3. Scores | Per pair, every bait-IDR × prey-IDR combination scored by `idr_scores` |
| 4. Nulls | composition-preserving shuffles → z/p of local scores (does patterning matter?); background-proteome cross-scores → percentiles (is the pair better than a random partner?) |
| 5. Phosphorylation (optional) | sites from a TSV and/or SPARROW's S/T/Y predictors, pS/pT/pY = −2, charge scores recomputed |
| 6. Controls | listed protein pairs scored identically, pass/fail against expectation — defaults include H1.4/H1.0 × ProTalpha (expect high) and the both-basic/both-acidic negative pairs |

The reference fetch (`fetch_idr_reference`) downloads a background sample of `background.n` proteins of `background.taxon` (defaults: taxon 3702 — *A. thaliana*, n = 500) plus control sequences, into `_cache/idr_pairs/` under filenames that encode their parameters, shared by every run. Outputs: `idr_features.parquet` (one row per IDR), `idr_pair_scores.parquet` (one row per pair × bait IDR × prey IDR), ranked and controls CSVs, and a mechanism heatmap plus top-pair profile figures. The scoring math and calibration live in [SPARROW IDR Complementarity](17-sparrow-idr-complementarity) and [Conformal Decoy Calibration](15-conformal-decoy-calibration).

Sources: [idr_pairs.py](/src/nanopulldown/annotate/idr_pairs.py#L1-L76), [Snakefile](/Snakefile#L618-L673), [Snakefile](/Snakefile#L328-L345)

## Preprocessing Surfaces in the Report

Stage 1 does not disappear into intermediate files; it renders directly into the run's report bundle. `fig_domain_bar` draws one **domain map + AIUPred** figure per *distinct protein* — not per pair × chain — because "the bait is in every pair (and a homo-oligomer repeats its chain), so a per-chain figure repeated the same bait plot hundreds of times." A protein is keyed by `(role, sequence, curated domains)`, so the same UniProt with a different region or another pair's curation gets its own figure; they are filed under Baits / Preys. Each figure runs with `cutoff = annotate.consensus.disorder_cutoff`, and its rerun is driven by the `spec`, `curation`, and `label` digests — renaming a protein reruns the figure without re-annotating.

The two run-wide sequence analyses additionally get interactive Datavzrd tables (`datavzrd_elm`, `datavzrd_idr`) built from `report/datavzrd/*.yaml` configs and a shared dark CSS, reported under the "Short linear motifs (ELM)" and "IDR complementarity (SPARROW)" categories. All stage-1 human-readable artifacts land in `reports/preprocessing/` (`elm_partner_matches.csv`, `idr_pair_scores.csv`, `idr_controls.csv`, `domain_bar/`), with logs in `logs/preprocessing/`.

Sources: [Snakefile](/Snakefile#L267-L292), [Snakefile](/Snakefile#L676-L747), [Snakefile](/Snakefile#L240-L243)

## Configuration Surface

Every gate and knob below is read by the code paths documented above; all three analyses default to **on** and degrade independently.

| Key (under `annotate:`) | Default | Read by | Effect |
|---|---|---|---|
| `web_workers` | 4 | `annotate domains` | thread-pool size for web calls — "keep it polite -- EBI and ExPASy throttle" |
| `rate_limits.interpro_per_s` / `scanprosite_per_s` / `ramp_s` / `max_throttle_events` | 1.0 / 0.5 / 120 / 10 | domains.py rate limiters | per-service throttling; exhausting throttle events trips the circuit breaker |
| `interproscan.email` | — | User-Agent header | contact address sent to EBI services |
| `consensus.disorder_cutoff` | — | merge, ELM gate, domain-bar figure | residue count as disordered |
| `morfchibi.score_threshold` / `min_len` | — | merge binding-track extraction | MoRF segment calls |
| `aiupred.batch_size` | 200 | `annotate disorder` | sequences per multi-FASTA container run |
| `elm.enabled` / `min_disorder_fraction` / `base_url` | true / — / `http://elm.eu.org` | annotate_elm / elm-fetch | ELM scan on/off; disorder gate; alternate mirror |
| `deepcoil.enabled` / `conda_env` / `weights_dir` / `threads` / `chunk` | true / `envs/deepcoil.yaml` / `data/deepcoil_weights` / 8 / 100 | DeepCoil rules | replaces InterPro COILS when on |
| `idr_pairs.enabled` / `conda_env` / `threads` | true / `envs/sparrow.yaml` / 4 | idr_compatibility | SPARROW analysis on/off |
| `idr_pairs.background.{taxon, n, reviewed, seed, max_len}` | 3702 / 500 / true / 0 / 2000 | fetch_idr_reference | background-proteome null; encoded in the cache filename |
| `idr_pairs.controls` | 4 default pairs | fetch_idr_reference / idr_compatibility | control pairs hashed into the controls-cache filename |

Related run-wide gates outside `annotate:`: `minipae.enabled` governs the post-folding min-iPAE SLiM step, which "Reads the ELM matches when ELM is on" — see [min-iPAE SLiM Detection](16-min-ipae-slim-detection).

Sources: [Snakefile](/Snakefile#L312-L353), [domains.py](/src/nanopulldown/annotate/domains.py#L70-L83), [batch.py](/src/nanopulldown/annotate/batch.py#L56-L59), [batch.py](/src/nanopulldown/annotate/batch.py#L113-L115)

## Handoff: Where Stage 1 Ends

The conceptual dependency map of stage 1 is a hub-and-spoke around the per-sequence caches:

```mermaid
flowchart LR
    P["configs/pairs.parquet<br/>(inputs expand — upstream)"] --> CACHE["_cache/ md5-keyed<br/>domains_v2 · disorder · deepcoil · sites_v1"]
    CACHE --> ANN["annotation.yaml per pair<br/>proposed domains block"]
    ANN --> CUR["configs/curated_domains.yaml<br/>human curation (optional, non-blocking)"]
    CACHE --> ELM["elm_motifs / elm_partner_matches"]
    CACHE --> IDR["idr_features / idr_pair_scores"]
    CACHE --> CDDP["cdd_sites.parquet"]
    ANN --> FOLD["Stage 2: folding<br/>figures read curated + proposed domains"]
    ELM --> MINIPAE["slim_minipae (post-folding)<br/>min-iPAE on ELM motifs"]
    CDDP --> PLIP["PLIP contacts on CDD sites"]
    IDR --> REPORT["report figures + tables"]
```

Three verifiable handoff contracts define the stage's boundaries: (1) `annotation.yaml` proposals never gate folding — curation into `configs/curated_domains.yaml` is "whenever convenient"; (2) fragment projections keep every downstream consumer in **full-length numbering**, so ELM termini-anchored classes and CDD sites remain biologically meaningful (see [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting)); (3) the ELM table is the one stage-1 artifact read again *after* folding, by the min-iPAE rule. For the mechanics of running this stage, continue with [Quick Start](2-quick-start) and [Launching Long Runs Safely](4-launching-long-runs-safely); for the full key reference see [Configuration Reference](22-configuration-reference), and for the per-residue post-folding follow-up see [min-iPAE SLiM Detection](16-min-ipae-slim-detection).
