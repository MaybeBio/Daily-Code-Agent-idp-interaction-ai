

Every foldable unit in NanoPulldown is a **pair** — one bait protein crossed with one prey protein. This page documents the complete specification schema: the `<bait>__<prey>` name grammar, the `configs/pairs.parquet` table that stores resolved specs, how specs are generated and filtered, and how the pipeline consumes them at runtime. It sits between the input sources (run configs, bait/prey lists) and the folding DAG, so it is the contract every downstream stage depends on.

Sources: [config.yaml](config.yaml#L16-L21), [specs.py](src/nanopulldown/core/specs.py#L1-L8)

## The Pair Name Grammar: `<bait>__<prey>`

A pair's name is the two protein specs joined by a double underscore, and each side is an **AlphaPulldown-style protein spec**: an accession optionally qualified with copy counts and residue regions. The authoritative parser is `parse_protein_spec()` in `nanopulldown.core.specs`, which splits on `:`, treats the first colon-free token before any `-` as the copy count, and every remaining token as a `start-stop` region pair.

Sources: [specs.py](src/nanopulldown/core/specs.py#L26-L51), [pairs.txt](configs/pairs.txt#L1-L3)

| Spec form | Copies | Regions | Example | Use case |
|---|---|---|---|---|
| `ID` | 1 | full length | `Q39255` | Standard full-protein pair |
| `ID:N` | N | full length | `Q9FIP9:2` | Homo-oligomerization, avidity tests |
| `ID:start-stop[:s2-e2...]` | 1 | given (1-based, inclusive) | `Q9M548:42-235` | Domain-level constructs |
| `ID:N:start-stop[:s2-e2...]` | N | given | `Q8I2G6:2:1-100` | Multi-copy fragments |

Sources: [specs.py](src/nanopulldown/core/specs.py#L33-L51), [resolve.py](src/nanopulldown/inputs/resolve.py#L20-L21)

Region slicing is **1-based and inclusive**, mirroring AlphaPulldown's convention. A critical semantic detail: when a spec lists multiple discontinuous regions (e.g. `ID:10-60:80-120`), `apply_regions()` **concatenates** them — the residue-numbering gap is not preserved, because the pipeline has no mmCIF author-numbering step to carry it into the output structure. The cut sequence is what ESMFold2 folds.

Sources: [specs.py](src/nanopulldown/core/specs.py#L54-L61)

**Name encoding (the slug rule).** Before joining, each spec passes through `slug()`, which replaces every character outside `[A-Za-z0-9_.-]` with `x`. Colons become `x`; dashes survive because they are in the allowed set. This is why fragment-mode pairs read `Q9M548x42-235__Q9ZVD5x57-238` and multi-copy fragment specs like `Q8I2G6:2:1-100` become `Q8I2G6x2x1-100`. The pair name is therefore a deterministic, filesystem-safe function of its spec.

Sources: [expand.py](src/nanopulldown/inputs/expand.py#L86-L89), [pairs_drm2_fragments.txt](configs/pairs_drm2_fragments.txt#L1-L5)

> [!TIP]
> Pair names are not opaque labels — the pipeline parses them back apart by string splitting. The Snakefile identifies decoy prey with `p.split("__", 1)[-1].split("x", 1)[0]`, recovering the prey accession from the name alone. Hand-crafting pair names that violate the slug grammar will silently break control-tag detection.

## Chain Layout Inside a Spec

When a pair is built, `build_pair_spec()` fetches both sequences from UniProt and assigns chain ids **A, B, C… in a fixed order: all bait copies first, then all prey copies**. Chain names follow `bait_<uniprot>` / `prey_<uniprot>`, suffixed with `_<n>` when the side has multiple copies, and with the region ranges appended in fragment mode. The result is stored in the spec's `sequences` list — the exact input order the folding engine sees — plus `bait_chains`/`prey_chains` id lists that later stages (minimization, PLIP contact analysis) use to address each side.

Sources: [expand.py](src/nanopulldown/inputs/expand.py#L92-L127), [_schema.md](configs/_schema.md#L10-L23)

For example, `Q9M548:2__Q84VQ0` yields three chains: A and B are the two bait copies, C is the prey. The schema is explicitly **protein–protein only** — no RNA, DNA, or ligand chains are representable.

Sources: [expand.py](src/nanopulldown/inputs/expand.py#L102-L127), [_schema.md](configs/_schema.md#L34)

## The Storage Layer: `configs/pairs.parquet`

Every pair a run folds is one row of a single shared Parquet table, `configs/pairs.parquet`, written by `nanopulldown inputs expand`. The table is **reproducible and therefore gitignored**; its pair-list files (e.g. `configs/pairs_*.txt`) are the tracked, human-readable artifacts. Each column carries its own description in the Parquet schema metadata, so the table self-documents via `pyarrow.parquet.read_schema` or the repo's own `nanopulldown.core.io.read_schema_metadata`.

Sources: [_schema.md](configs/_schema.md#L3-L10)

| Column | Type | Meaning |
|---|---|---|
| `pair` | `string` | `<bait>__<prey>` name — the `pairs:` entry |
| `bait_uniprot` / `prey_uniprot` | `string` | UniProt accession |
| `bait_copies` / `prey_copies` | `int32` | Number of chains per side (the `ID:N` qualifier) |
| `bait_regions` / `prey_regions` | `list<list<int32>>`, nullable | `[[start, stop], ...]`, 1-based inclusive; null = full length |
| `chains` | `list<struct<id, name, role, sequence>>` | Chains in ESMFold2 input order; ids A, B, C… |
| `bait_chains` / `prey_chains` | `list<string>` | Chain ids belonging to each side |
| `n_tokens` | `int32` | Total residues the engine folds (checked against `<engine>.max_tokens`) |
| `bait_fragment` / `prey_fragment` | `string`, nullable | Fragment-mode domain name(s); null otherwise |

Sources: [_schema.md](configs/_schema.md#L12-L23), [specs.py](src/nanopulldown/core/specs.py#L64-L100)

The table is **append-only by contract**: re-running expansion only ADDS new pair rows and never rewrites existing ones, and the atomic write (temp file + rename, zstd-compressed) invalidates an in-process cache keyed on file mtime. The schema is versioned in its metadata — the current version `pairs/2` added the two `*_fragment` columns; tables written as `pairs/1` load with them as null, so consumers must treat fragment columns as optional.

Sources: [specs.py](src/nanopulldown/core/specs.py#L129-L160), [_schema.md](configs/_schema.md#L25-L26)

## Spec Lifecycle: From Input Sources to Fold Jobs

The diagram below traces how a pair spec comes into existence and reaches a fold job. Input selection (the `inputs:` block, or legacy `baits.txt` × `preys.txt`) happens in `nanopulldown.inputs.resolve`; expansion, fragment cutting, controls, and filtering happen in `nanopulldown.inputs.expand`; resolution against the config happens once at DAG-parse time in the Snakefile.

```mermaid
flowchart LR
    subgraph SRC["Input sources (config inputs: or list files)"]
        L["list: file<br/>AlphaPulldown specs"]
        A["accessions: inline"]
        Q["uniprot_query: GO/InterPro"]
        I["ipms: IP-MS table"]
    end
    subgraph EXP["nanopulldown inputs expand"]
        R["resolve + exclude<br/>+ same-gene collapse"]
        C["controls add<br/>positives + decoys"]
        T{"max_tokens filter<br/>(pair_tokens vs limit)"}
    end
    subgraph OUT["Artifacts"]
        W[("pairs.parquet<br/>append-only, gitignored")]
        P["pairs_&lt;run&gt;.txt<br/>(tracked pair list)"]
        S["skipped_too_long_&lt;run&gt;.tsv"]
    end
    subgraph SNAK["Snakefile (DAG parse time)"]
        PR["pairs_file: (wins)<br/>else inline pairs:"]
        D["SPEC_KEY / CUR_KEY<br/>content digests"]
    end
    JOB["fold & annotate rules<br/>load_pair(name)"]
    L --> R
    A --> R
    Q --> R
    I --> R
    R --> C --> T
    T -- "under limit" --> W
    T -- "over limit" --> S
    W --> P
    W --> JOB
    P --> PR --> D --> JOB
```

Sources: [expand.py](src/nanopulldown/inputs/expand.py#L4-L14), [resolve.py](src/nanopulldown/inputs/resolve.py#L4-L30)

The `max_tokens` gate exists because folding memory grows roughly **quadratically** with total token count, and past the GPU buffer cap a fold aborts the whole process — so over-limit pairs are never added to the table at all. They are listed with their token counts in `configs/skipped_too_long[_<run>].tsv` instead (the repo ships several real examples), and the limit defaults to the fold engine's `<engine>.max_tokens`, with `0` disabling the check entirely.

Sources: [expand.py](src/nanopulldown/inputs/expand.py#L38-L43), [skipped_too_long_bpm6_full.tsv](configs/skipped_too_long_bpm6_full.tsv)

Expansion writes three companion artifacts alongside the pair list: the run's pair list (`pairs_file:` by default `configs/pairs_<run>.txt`), the UniProt name table, and the per-run provenance table. A `--dry-run` resolves, cuts, and counts combinations while writing nothing — useful for sizing a screen before committing GPU hours.

Sources: [expand.py](src/nanopulldown/inputs/expand.py#L294-L328)

## Runtime Resolution and Rerun Semantics

At DAG-parse time the Snakefile resolves the run's pair list with a clear **precedence rule**: a `pairs_file:` (the file expansion wrote) wins over an inline `pairs:` list in config. Each listed name is looked up in the loaded table, and resolution is deliberately strict: a pair missing from `pairs.parquet` (not expanded, or skipped as too long) is dropped with a warning naming examples, and a pair whose `n_tokens` exceeds the configured limit is dropped likewise. This makes the pair list a filter over the table rather than a free-form definition.

Sources: [Snakefile](Snakefile#L144-L174)

Historically, rules took a spec *file* as input, but one shared table would flag every job outdated whenever any pair was added. Instead, each rule carries **content digests as Snakemake `params`**, so the params-rerun trigger re-runs exactly the jobs whose pair actually changed. Fragment names are deliberately excluded from the spec digest — they are display-only labels, so renaming a fragment never re-folds a pair.

Sources: [Snakefile](Snakefile#L176-L182), [specs.py](src/nanopulldown/core/specs.py#L200-L212), [_schema.md](configs/_schema.md#L26-L27)

| Snakemake param | Digest part | Content covered | Reruns a job when… |
|---|---|---|---|
| `SPEC_KEY` | `spec` | Every table column except `*_fragment` | Chains, sequences, or roles change |
| `CUR_KEY` | `curation` | `annotation_reviewed` + `domains` | Curated domain annotation is edited |
| `LABEL_KEY` | labels | Display names from `proteins.parquet` + `protein_names.yaml` | A protein is renamed |

Sources: [Snakefile](Snakefile#L176-L190), [specs.py](src/nanopulldown/core/specs.py#L205-L211)

Each digest is a 12-character SHA-1 prefix over a canonical JSON serialization of the spec slice (`sort_keys=True`), cheap enough to compute for every pair at parse time and stable across runs. Editing a curated domain therefore reruns only that pair's figures — never its fold.

Sources: [specs.py](src/nanopulldown/core/specs.py#L200-L212)

> [!TIP]
> Because `SPEC_KEY` excludes `*_fragment`, the digest deliberately ignores *metadata* but includes everything the folding engine sees — including `n_tokens`. If you re-expand a pair whose regions changed, the digest changes and the fold reruns; if you merely rename its fragment domain, nothing reruns. This is the mechanism that keeps curation cheap.

## The Consumer API

Downstream code never reads the Parquet table directly. The single access point is `nanopulldown.core.specs.load_pair(name)`, which returns the spec as a plain dict — deliberately the same shape the legacy per-pair `configs/<pair>.yaml` files had, so callers are insulated from the storage migration. Curated annotations from `configs/curated_domains.yaml` are merged in on load: every spec gains `annotation_reviewed` (default `False`) and `domains` (default `{}`) regardless of whether curation exists.

Sources: [_schema.md](configs/_schema.md#L36-L39), [specs.py](src/nanopulldown/core/specs.py#L163-L185)

The returned dict shape:

| Key | Type | Content |
|---|---|---|
| `name` | `str` | The `<bait>__<prey>` pair name |
| `bait` / `prey` | `dict` | `{uniprot, copies, regions, fragment}` |
| `sequences` | `list[dict]` | Chains in fold order: `{id, name, sequence, role}` |
| `bait_chains` / `prey_chains` | `list[str]` | Chain ids per side |
| `annotation_reviewed` | `bool` | Whether the domains block is human-curated |
| `domains` | `dict` | Per-chain-id curated segments (informational only — never gates folding) |

Sources: [specs.py](src/nanopulldown/core/specs.py#L174-L185), [_schema.md](configs/_schema.md#L36-L39)

A small accessor layer sits on top for common queries — `pair_tokens()` (total residues, reused by both the expansion filter and the Snakefile guard), `protein_chains()`, `chain_by_id()`, and the `bait_chain_ids()`/`prey_chain_ids()` helpers that PLIP and metric rules use to name each side. Loading is cached per (table, curated-file) mtime pair, and `load_pairs()` returns deep copies so callers may mutate freely without corrupting the cache.

Sources: [specs.py](src/nanopulldown/core/specs.py#L186-L249)

## Related Schemas in `configs/`

The pair table is one of four coordinated schemas, all documented in `configs/_schema.md`: **`curated_domains.yaml`** holds hand-edited domain annotation per pair (merged in by `load_pair`, digested as `CUR_KEY`); **`fragments_<run>.parquet`** lists one row per fragment when fragment mode is on, including provenance (`interpro | override | full_length | as_given | decoy`); **`inputs_<run>.parquet`** records which source selected each protein, with control tags and IP-MS columns; and **`proteins.parquet` + `protein_names.yaml`** supply display names while every path and key stays accession-based. Fragment names appearing in the pair table are joins into the fragments table, not self-contained definitions — hand-picked fragments belong in `configs/fragment_domains.yaml`.

Sources: [_schema.md](configs/_schema.md#L25-L39), [_schema.md](configs/_schema.md#L41-L84)

To add a new pair to a run you edit exactly two things: the `pairs:` list (or accept the generated `pairs_file:`) and — automatically — its row in `configs/pairs.parquet`, which `nanopulldown inputs expand` creates for you from the bait/prey sources. Domain curation is optional and never blocks folding; it only enriches the report figures.

Sources: [config.yaml](config.yaml#L16-L21), [_schema.md](configs/_schema.md#L41-L60)

## Where to Go Next

For the mechanics of how fragment-mode pairs get their regions (`Q9M548x42-235` style), continue to [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting). To understand why expansion silently adds `known` partners and `decoy` preys to every run's pair list, see [Positive Controls Evidence Tiers](13-positive-controls-evidence-tiers) and [Matched Decoy Set Design](14-matched-decoy-set-design). For sizing the `max_tokens` budget that filters pairs at expansion time, read [GPU Resource Guarding](24-gpu-resource-guarding) and [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine). For the surrounding config surface (`pairs_file:`, `pairs:`, `inputs:`, `controls:`), consult [Configuration Reference](22-configuration-reference), and for a hands-on first run, start at [Quick Start](2-quick-start).