

This page documents the **optional CSSS-guided LDRS** integration shipped under `integrations/`: a patch that extends upstream IDPConformerGenerator's `ldrs` conformer generator with probabilistic, user-defined secondary structure sampling, plus the X-EISD workflow machinery that invokes the patched executable. The coverage spans the patch anatomy, study-configuration wiring, the CSSS file contract, the fail-fast validation pipeline, probability-weighted sampling semantics, and the verification suite.

## Why the Integration Exists

The standard X-EISD installation uses the public IDPConformerGenerator release pinned in its package metadata. The integration directory instead provides an optional extension built against an exact upstream base — commit `0757fad0e172b387b9d4430566c500e6eebd62b1` (IDPConformerGenerator 0.7.20) — which extends `ldrs` while reusing IDPConformerGenerator's fragment sampler unchanged. This keeps the patched generator decoupled from X-EISD's own dependency tree.
Sources: [README.rst](integrations/README.rst#L1-L7)

Upstream, the `ldrs` client "fills in the tails of folded proteins with IDRs" from a torsion-angle and secondary-structure database. The patch replaces the default loop-sampling mode with **CSSS** — *custom secondary structure sampling* — where every modeled disordered position carries user-specified DSSP-class probabilities instead of an unrestricted draw.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L26-L40), [test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L1)

## Patch Anatomy: The Modified Surface

The patch touches exactly two upstream files. It widens `parse_CSSS` in `cli_build.py` to accept either a JSON path or an already-loaded dictionary, and it extends `cli_ldrs.py` with a new `-csss`/`--custom-sampling` argument plus five supporting functions: `prepare_csss_for_chains`, `local_csss_for_disorder`, `check_csss_fragments`, `match_csss_chains`, and `check_csss_sequence_alignment`.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L5-L22), [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L87-L97)

Two design details deserve attention. First, CSSS is declared *mutually exclusive* with `dloop`, `dstrand`, `dhelix`, `dany`, and `duser` — this is why the study configuration must pass `--dloop-off`: CSSS substitutes for, rather than combines with, the default loop-sampling strategy. Second, the argument help explicitly requires one-based **full-FASTA** positions, not local fragment indices.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L234-L248), [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L87-L97)

## End-to-End Architecture

The integration spans three process domains: the X-EISD study orchestrator resolves and journals a subprocess invocation; the patched generator validates, maps, and samples; and the native scorer consumes the resulting pool. The diagram below traces data flow (solid arrows) across those domains — read it as: `study.json` → patched `idpconfgen ldrs` → `pool/*.pdb` → per-branch `xeisd optimize` runs.

```mermaid
flowchart TD
    subgraph Orch["X-EISD orchestrator (components/study.py)"]
        CFG["study.json<br/>generator.command = 'ldrs'"]
        RES["Resolved argv:<br/>-seq -db -fld -csss -nc -of<br/>+ generator.args"]
        PRV["generator_inputs.json<br/>SHA-256 per input file"]
    end
    subgraph Patched["Patched IDPConformerGenerator 0.7.20"]
        LDRS["idpconfgen ldrs --dloop-off -csss ss.json"]
        VAL["CSSS validation gates<br/>(fail-fast, before modeling)"]
        MAP["local_csss_for_disorder<br/>full FASTA → fragment-window coords"]
        SAMP["probability-weighted<br/>fragment draws"]
    end
    IN["inputs/: sequence.fasta<br/>torsion DB, folded_core.pdb, ss.json"]
    POOL["pool/*.pdb"]
    OPT["xeisd optimize<br/>(per branch × ensemble size)"]

    CFG --> RES --> LDRS
    RES --> PRV
    IN --> LDRS
    LDRS --> VAL --> MAP --> SAMP --> POOL --> OPT
```

The orchestrator side is deliberately thin: it enforces that `generator.command` is either `build` (full IDP) or `ldrs` (folded template), resolves the `executable`, maps config keys to generator flags, and journals everything — but performs no CSSS-specific logic.
Sources: [study.py](src/xeisd/components/study.py#L210-L218), [study.py](src/xeisd/components/study.py#L224-L230)

## Installing the Patched Generator

The patched copy lives in a separate clone and its own Python environment, never inside X-EISD's environment. The recipe from the integration README: clone upstream, detach to the pinned commit, dry-run then apply the patch, install with the upstream requirements (a **C++ compiler** is required), and confirm the new flag appears in `idpconfgen ldrs --help`.
Sources: [README.rst](integrations/README.rst#L8-L26)

| Step | Command / requirement | Purpose |
|---|---|---|
| 1 | `git clone https://github.com/julie-forman-kay-lab/IDPConformerGenerator` | Fresh upstream copy |
| 2 | `git checkout --detach 0757fad0e172b387b9d4430566c500e6eebd62b1` | Pin to v0.7.20 base the patch was diffed against |
| 3 | `git apply --check` then `git apply .../idpconfgen-ldrs-csss.patch` | Validate and apply cleanly |
| 4 | Python 3.10 env + `pip install -r requirements.txt` + `pip install .` | Isolated install with C++ compiler available |
| 5 | `idpconfgen ldrs --help` | Verify `-csss` is exposed |

Sources: [README.rst](integrations/README.rst#L8-L26)

## Wiring the Study Configuration

Three generator keys activate the integration in `study.json`: `executable` points to the patched environment's `idpconfgen` (an absolute path; relative paths resolve against the config file's directory), `csss` names the probabilities file, and `--dloop-off` is appended to `args`.
Sources: [README.rst](integrations/README.rst#L27-L29), [workflow.rst](docs/workflow.rst#L34-L37)

| Config key | Role | Orchestrator behavior |
|---|---|---|
| `command` | Must be `"ldrs"` for folded templates | `build`/`ldrs` validated, otherwise rejected |
| `executable` | Path to patched `idpconfgen` | Default `"idpconfgen"`; paths containing `/` resolve against the config dir |
| `sequence` / `database` / `folded_structure` | `-seq` / `-db` / `-fld` inputs | Copied flags recorded with SHA-256 in `generator_inputs.json` |
| `csss` | `-csss` flag | Appended only when present; input hashed with the others |
| `count` | `-nc` and expected pool size | Pool later validated against this count |
| `args` | Extra CLI options (e.g. `--dloop-off`, `-n`, `-rs`) | Paths/size flags reserved; duplicates rejected |

Sources: [study.py](src/xeisd/components/study.py#L210-L236)

> [!TIP]
> The orchestrator reserves `-csss`/`--custom-sampling` in the `args` allow-list check, so a study config cannot smuggle a second CSSS file past the hashed, provenance-tracked `generator.csss` key — every scored conformer pool is traceably tied to exactly one CSSS input hash.

A minimal generator block differs from the stock `examples/study.json` in exactly these keys:

```json
"generator": {
  "command": "ldrs",
  "executable": "/opt/idpconfgen-csss/bin/idpconfgen",
  "sequence": "inputs/sequence.fasta",
  "database": "inputs/torsion_database.json",
  "folded_structure": "inputs/folded_core.pdb",
  "csss": "inputs/secondary_structure.json",
  "count": 10000,
  "args": ["-n", "4", "-rs", "0", "--dloop-off"]
}
```

Sources: [study.json](examples/study.json#L5-L10), [README.rst](integrations/README.rst#L27-L29)

## The CSSS File Contract

The probabilities file is a JSON dictionary with two accepted shapes. A **flat dictionary** of `"position": {"class": weight}` entries applies to all chains, and is only legal when every chain has an identical sequence; a **chain-keyed dictionary** (`"chainID": {"position": {...}}`) is required for distinct chain sequences and must contain exactly the FASTA chain IDs.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L106-L124), [test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L20-L37)

| Rule | Requirement | Failure mode |
|---|---|---|
| Positions | Digit strings, `1 ≤ pos ≤ len(chain sequence)`, one-based full FASTA | `ValueError` on invalid position |
| Coverage | Every modeled disordered position must be present | `ValueError: missing disordered residue` |
| Classes | DSSP letters valid in the torsion database, plus `X` (unrestricted) | `ValueError` on unknown class |
| Weights | Numeric, finite, ≥ 0, sum > 0; **normalized internally** — raw values need not sum to 1 | `ValueError` on invalid weights |
| Anchors | Folded-core positions outside disorder bounds stay unrestricted; CSSS entries there are ignored/overridden | N/A (by design) |

Normalization is inherited from upstream: `{'H': 2, 'L': 2}` becomes `{'H': 0.5, 'L': 0.5}` and `{'E': 1, 'L': 3}` becomes `E: 0.25`.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L129-L155), [test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L29-L37)

> [!TIP]
> The flat-dict broadcast deliberately deep-copies per chain — the test asserts `result['A']['1'] is not result['B']['1']` — so downstream per-window mutations during sampling can never alias between identical chains, and the source JSON file on disk is left byte-identical.

## Fail-Fast Validation Pipeline

Every check runs *before* any conformer is built ("The patch validates alignment and fragment coverage before modeling"), so a malformed CSSS file costs seconds, not a 10,000-conformer run. The pipeline below shows the gate order; each gate raises `ValueError` with a specific message the test suite asserts against.
Sources: [README.rst](integrations/README.rst#L31-L42)

```mermaid
flowchart LR
    A["Load & normalize CSSS<br/>prepare_csss_for_chains"] --> B["Match chains to FASTA IDs<br/>match_csss_chains"]
    B --> C["Anchor alignment<br/>check_csss_sequence_alignment"]
    C --> D["Map positions into<br/>fragment windows<br/>local_csss_for_disorder"]
    D --> E["Torsion-DB fragment coverage<br/>check_csss_fragments"]
    E --> F["Modeling starts"]
```

| Guard function | What it enforces | Diagnostic |
|---|---|---|
| `prepare_csss_for_chains` | Non-empty dict; shape (flat vs chain-keyed); positions, classes, weights | Empty input, invalid position/class/weight |
| `match_csss_chains` | For distinct chains, FASTA IDs must equal folded-template chain IDs; folded seq ⊆ chain FASTA | `matching the folded template` |
| `check_csss_sequence_alignment` | Folded core occurs **exactly once** in each full chain sequence (unambiguous anchor placement) | `exactly once` |
| `local_csss_for_disorder` | Full-position CSSS covers every disordered residue of the window | `missing disordered residue` |
| `check_csss_fragments` | Every requested class with weight > 0 has ≥ 1 database fragment for that residue context (including proline-following contexts) | `No database fragment` |

Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L106-L220), [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L176-L190), [test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L39-L108)

## Position Mapping and Anchor Semantics

The fragment sampler works in window-local coordinates, with two extra residues attached at each disorder boundary (`lower - 2` / `upper + 2`), because building needs flanking context at the junctions. `local_csss_for_disorder` therefore re-indexes the one-based full-FASTA CSSS onto this local frame: interior disorder positions keep their probabilities, while anchor positions inside the window but outside the disorder bounds receive `{all_valid_ss_codes: 1.0}` — fully unrestricted draws.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L325-L347), [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L158-L173)

The test suite pins this behavior with concrete cases: disorder bounds `(2, 5)` in window `(0, 5)` yields classes `['X', 'X', 'E', 'L', 'H']` — the first two local positions unrestricted — and the `'X'` code expands to the full DSSP alphabet everywhere it appears.
Sources: [test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L78-L96)

On the database side, the requested class set drives `dssp_regexes`: the sorted unique codes used in the CSSS file, plus an automatically appended unrestricted `'X'` so the junction-extension residues (which are not NMR-restrained) can still be sampled from any class.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L274-L286)

## Probability-Weighted Fragment Sampling

At sampling time the local CSSS dictionaries flow through two calls: `prepare_slice_dict` receives `csss=True` so its slice tables are organized by secondary-structure class per residue context, and the fragment-pool builder receives the local dictionary itself, replacing the hardcoded `csss=None` of upstream.
Sources: [idpconfgen-ldrs-csss.patch](integrations/idpconfgen-ldrs-csss.patch#L351-L380)

The probabilistic contract is verified statistically, not just structurally: with a seeded RNG, `get_adjacent_angles` is invoked with weights `{'H': 0.7, 'L': 0.3}` and the test asserts the helix-fragment draw frequency lands within 0.03 of 0.7 over 5,000 draws — evidence that fragment selection is *proportional* to CSSS weights, not merely class-masked.
Sources: [test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L110-L136)

## Verification Suite

The tests run inside the **patched** environment (they import `idpconfgen.cli_ldrs` and `cli_build` internals), after installing `pytest`. This is the acceptance gate for any future rebasing of the patch onto a newer upstream commit.
Sources: [README.rst](integrations/README.rst#L43-L45)

```bash
python -m pytest /path/to/X-EISDv2.2/integrations/test_cli_ldrs_csss.py
```

| Test group | Verifies |
|---|---|
| `test_cli_csss_argument` | `-csss` flag parses into `custom_sampling` |
| `test_flat_csss_for_identical_chains` | Flat-dict broadcast, per-chain deep copies, source file untouched |
| `test_chain_csss_for_different_sequences` | Chain-keyed dicts normalize independently |
| `test_distinct_chains_use_explicit_fasta_ids` | Explicit ID matching; unknown chain rejected |
| `test_csss_folded_sequence_must_align_once` | Zero or multiple folded-core matches rejected |
| `test_invalid_csss_rejected` (7 cases) | Out-of-range positions, negative/zero-sum weights, unknown classes |
| `test_disorder_csss_mapping` (3 cases) | Window re-indexing and unrestricted anchors |
| `test_missing_disordered_position_rejected` | Coverage completeness |
| `test_unavailable_fragment_class_rejected` | Database fragment coverage |
| `test_fragment_draws_follow_csss_probabilities` | Weighted sampling correctness |

Sources: [test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L14-L136)

## Licensing and Attribution

The patch modifies upstream IDPConformerGenerator code under its Apache 2.0 terms, and a full copy of that license ships alongside the patch as `LICENSE-IDPConformerGenerator`. The integration therefore adds no obligations to X-EISD's own license footprint, but redistributed patched builds inherit Apache 2.0 for the generator component.
Sources: [README.rst](integrations/README.rst#L43-L45)

## Where to Go Next

The generator block consumed here is specified fully in [JSON Study Configuration](14-json-study-configuration), and the surrounding generation-to-scoring machinery — pool staging, branch execution, and per-size ranking — is detailed in [Conformer Generation Pipeline](15-conformer-generation-pipeline). For how the SHA-256 journaling in `generator_inputs.json` fits the broader reproducibility contract, see [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees), and for the general verification philosophy that this integration's pytest suite follows, see [Testing and Validation Suite](22-testing-and-validation-suite).