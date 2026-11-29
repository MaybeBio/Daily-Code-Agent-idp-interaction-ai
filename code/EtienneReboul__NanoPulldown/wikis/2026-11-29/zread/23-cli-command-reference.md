

The `nanopulldown` command line interface is the single operator surface of the NanoPulldown screening pipeline: one dispatcher that routes every pre-Snakemake input step, every per-rule pipeline worker, and every report/plotting utility through a uniform `nanopulldown [--run-config CONFIG] <group> <command> [args]` grammar. This page is the authoritative inventory of every exposed command, its group, its options, and the dispatcher's selection and error behavior. It is deliberately *reference* style: for narrative walkthroughs start with [Quick Start](2-quick-start); for the config keys these commands read, see [Configuration Reference](22-configuration-reference).

Sources: [cli.py](/src/nanopulldown/cli.py#L1-L14), [pyproject.toml](/pyproject.toml#L21-L22)

## Invocation Model

The package exposes the same CLI through two entry points. An installed console script `nanopulldown` (declared in `[project.scripts]` as `nanopulldown.cli:main`), and the module form `python -m nanopulldown ...`, which `__main__.py` wires to the identical `main()` — so on a checkout without installation, `PYTHONPATH=src python -m nanopulldown ...` works interchangeably.

```bash
# installed controller env (envs/controller.yaml puts `nanopulldown` on PATH)
nanopulldown --run-config config_bpm6_curated.yaml inputs expand

# from a source checkout, no install
PYTHONPATH=src python -m nanopulldown inputs expand --dry-run

# long detached runs often use the environment-variable form of the global option
NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml snakemake --use-conda --cores 4 --resources gpu=1
```

Sources: [pyproject.toml](/pyproject.toml#L21-L22), [__main__.py](/src/nanopulldown/__main__.py#L1-L3), [README.md](/README.md#L64-L67), [README.md](/README.md#L110-L115)

## Dispatcher Architecture

The dispatcher is deliberately **stdlib-only** (the core dependency set is just `pyyaml` and `pyarrow`), and it lazy-loads: nothing below a command is imported until that command runs. This is what lets every per-rule conda env under `envs/*.yaml` — the minimize env has no plotting stack, for one — load the same dispatcher and pull in only its own dependencies. Each command is a module-level `main()` that parses `sys.argv[1:]` itself, so command modules also stay runnable standalone (e.g. `python -m nanopulldown.structure.minimize`).

```mermaid
flowchart LR
    A["nanopulldown<br/>(or python -m nanopulldown)"] --> B{"--run-config<br/>before command?"}
    B -->|yes| C["set $NANOPULLDOWN_RUN_CONFIG"]
    B -->|no / after| D{"argv[0] in<br/>top-level COMMANDS?"}
    C --> D
    D -->|yes| E["resolve module:function<br/>e.g. fold.esmfold2:main"]
    D -->|no| F{"argv[0] is a<br/>group name?"}
    F -->|yes| G{"argv[1] in<br/>group's subcommands?"}
    G -->|yes| H["resolve e.g.<br/>inputs.expand:main"]
    G -->|no| I["sys.exit: unknown command<br/>+ list of valid ones"]
    F -->|no| J["print usage<br/>exit 0 (help) / 2"]
    E --> K["rewrite sys.argv prog<br/>to 'nanopulldown &lt;command&gt;'"]
    H --> K
    K --> L["importlib lazy import<br/>+ call main()"]
```

The mapping from command names to `"module:function"` targets lives in one declarative table (`COMMANDS`), with a `None` key holding top-level commands and each group key holding its subcommands; group one-line descriptions live in `GROUP_HELP`. Both drive the generated usage text.

Sources: [cli.py](/src/nanopulldown/cli.py#L1-L14), [pyproject.toml](/pyproject.toml#L10-L12), [cli.py](/src/nanopulldown/cli.py#L22-L100), [cli.py](/src/nanopulldown/cli.py#L144-L149)

## Global Option: `--run-config`

`--run-config config_<run>.yaml` is the **per-run overlay selector** and the only dispatcher-level option. It is exactly equivalent to exporting `$NANOPULLDOWN_RUN_CONFIG`, and it must appear *before* the command token — the dispatcher consumes it while scanning the head of `argv`, accepting both `--run-config FILE` and `--run-config=FILE` forms, and exits with an error if the flag is given with no file. Subcommands themselves never re-declare it: every worker reads the overlay through `load_config()`, which consults the environment variable.

| Form | Scope | Example |
|---|---|---|
| `nanopulldown --run-config F <cmd>` | single command | `nanopulldown --run-config config_drm2_fragments.yaml inputs expand` |
| `$NANOPULLDOWN_RUN_CONFIG=F` | whole process / Snakemake run | detached long-run launcher, `snakemake --unlock` after a kill |
| omitted | main run, no overlay | `nanopulldown fold --pair X__Y --out-dir results/X__Y/raw` |

Sources: [cli.py](/src/nanopulldown/cli.py#L11-L13), [cli.py](/src/nanopulldown/cli.py#L134-L143), [README.md](/README.md#L110-L115), [README.md](/README.md#L135-L137)

## Command Inventory

The full surface is 8 top-level commands plus 6 groups. Group summaries come from `GROUP_HELP`; `nanopulldown` with no arguments prints this same catalog, and `nanopulldown <command> --help` prints a command's own argparse options.

| Group | Purpose (per `GROUP_HELP`) | Subcommands |
|---|---|---|
| *(top-level, `None`)* | per-pair pipeline workers, invoked by Snakemake rules | `fold`, `minimize`, `metrics`, `minipae`, `clashes`, `coiled-coil`, `pydock`, `calibrate` |
| `inputs` | build the run's pairs (before Snakemake; needs internet) | `expand`, `resolve`, `fragments`, `decoys`, `positives`, `interactors`, `uniprot` |
| `annotate` | sequence annotation (domains, disorder, ELM motifs) | `domains`, `disorder`, `merge`, `cdd`, `elm-fetch`, `elm`, `coils-fasta`, `coils-weights`, `idr-reference`, `idr-pairs`, `domains-tsv`, `disorder-tsv` |
| `colabfold` | `fold.engine: colabfold` (MSAs, then AlphaFold2-multimer folds) | `msa`, `fold`, `convert`, `tidy` |
| `plip` | PLIP contacts | `split-chains`, `restore-chains`, `cxc-config`, `aggregate` |
| `plot` | report figures | `domain-bar`, `domain-heatmap`, `plip-heatmap`, `plip-soi`, `bait-cdd-map`, `minimize-energy`, `msa-unpaired`, `msa-paired`, `violins`, `clash-test` |
| `table` | report tables | `results`, `minimize-failures`, `by-bait` |
| `report` | the HTML report | `tables`, `build`, `style` |

Sources: [cli.py](/src/nanopulldown/cli.py#L22-L100), [cli.py](/src/nanopulldown/cli.py#L103-L115)

## Top-Level Commands

These eight commands are the pipeline's per-rule workers; Snakemake rules in the `Snakefile` invoke them, but each is directly usable for one-off work. They are top-level (no group prefix) precisely because they are the hot path of every run.

| Command | Target module | What it does | Key invocation |
|---|---|---|---|
| `fold` | `fold.esmfold2:main` | ESMFold2-Fast (MLX/Metal or CUDA); **ONE model at a time** | `--pair P --out-dir D` **or** `--pairs P... --out-root R` (mutually exclusive) |
| `minimize` | `structure.minimize:main` | OpenMM energy minimization of one sample | `nanopulldown minimize <cif> <pdb>` (two positional paths) |
| `metrics` | `structure.metrics:main` | ipSAE / iLIS / Pinc / pair ipTM of one pair | per-pair, one pair per invocation |
| `minipae` | `structure.minipae:main` | min-iPAE SLiM detection (Omidi 2024 / AF2_MiniPAE) + ELM support | per-pair |
| `clashes` | `structure.clashes:main` | steric clashes, raw vs minimized samples | per-pair |
| `coiled-coil` | `structure.coiled_coil:main` | knobs-into-holes test of predicted coil pairs | per-pair |
| `pydock` | `structure.pydock:main` | pyDock bait-prey energy of one pair's minimized samples | per-pair |
| `calibrate` | `report.calibration:main` | decoy-calibrated conformal p-values + BH per bait | run-wide, after folding |

Two deserve flag-level detail. **`fold`** is the only two-mode command: `--pair P --out-dir D` folds a single pair in one model load straight into `D`, while `--pairs P... --out-root R` folds a Snakemake "chunk" with **one** model load for the whole chunk (avoiding a ~25 GB transient load per pair), writing into `<out-root>/_fold_cache/<pair>/` first and hard-linking completed pairs into `<out-root>/<pair>/raw/` — a crashed chunk's rerun relinks finished pairs instantly and only folds the rest. `--pair` without `--out-dir` is an argparse error.

**`minimize`** takes exactly two positional arguments, the raw CIF and the output PDB path, and reads everything else (forcefield, platform preference, `cg2all_fallback`, trace interval) from the config's `minimize:` block; there is no implicit CPU fallback — no GPU platform means the job fails.

Sources: [cli.py](/src/nanopulldown/cli.py#L52-L61), [esmfold2.py](/src/nanopulldown/fold/esmfold2.py#L18-L30), [esmfold2.py](/src/nanopulldown/fold/esmfold2.py#L41-L49), [esmfold2.py](/src/nanopulldown/fold/esmfold2.py#L314-L331), [minimize.py](/src/nanopulldown/structure/minimize.py#L344-L354), [minimize.py](/src/nanopulldown/structure/minimize.py#L19-L22)

## Group: `inputs` — Pre-Snakemake Pair Building

Everything the pipeline needs *before* `snakemake` starts: resolving the config's `inputs:` block into protein specs, expanding them into the pairs table, and drawing/previewing controls. All need internet (UniProt, PPI databases).

| Command | Target | Function |
|---|---|---|
| `inputs expand` | `inputs.expand:main` | resolve the config's inputs into `configs/pairs.parquet` + per-run pair list |
| `inputs resolve` | `inputs.resolve:main` | preview what the config's `inputs:` selects (without writing pairs) |
| `inputs fragments` | `inputs.fragments:main` | preview the domain fragments of some proteins |
| `inputs decoys` | `inputs.decoys:main` | draw (or preview) the run's matched decoy prey set |
| `inputs positives` | `inputs.controls:main` | preview the baits' known partners by evidence tier (positive controls) |
| `inputs interactors` | `services.interactors:main` | preview the known interactors of protein(s) |
| `inputs uniprot` | `services.uniprot:main` | fetch UniProt sequences / metadata / queries |

**`inputs expand`** is the workhorse and the only input command with a rich flag set:

| Flag | Effect |
|---|---|
| `--baits` / `--preys` | list files overriding the config's `inputs.baits`/`inputs.preys` (AlphaPulldown syntax: `ID`, `ID:N`, `ID:start-stop`, `ID:N:start-stop`) |
| `--configs-dir` | output directory (default `configs`) |
| `--max-tokens N` | skip pairs whose summed chain lengths exceed N (default: `<fold.engine>.max_tokens`; `0` = no limit); skipped pairs land in `configs/skipped_too_long*.tsv` |
| `--refresh-queries` | re-run `uniprot_query` sources and the interactor lookup instead of reusing snapshots |
| `--pairs-out` | where to write this run's pair list (default: config `pairs_file:`, else `configs/pairs_<run>.txt`) |
| `--fragments` | force fragment mode even when `fragments.enabled` is false |
| `--rebuild-decoys` | redraw the decoy set even if its settings are unchanged |
| `--dry-run` | resolve, cut and draw controls, print counts, write nothing (annotation caches excepted) |

Sources: [cli.py](/src/nanopulldown/cli.py#L23-L31), [cli.py](/src/nanopulldown/cli.py#L92-L93), [expand.py](/src/nanopulldown/inputs/expand.py#L45-L51), [expand.py](/src/nanopulldown/inputs/expand.py#L228-L250), [expand.py](/src/nanopulldown/inputs/expand.py#L2-L14), [expand.py](/src/nanopulldown/inputs/expand.py#L38-L43)

## Group: `annotate` — Sequence Annotation

The preprocessing commands behind the annotation stage (see [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing)): caches for domains and disorder, ELM motif matching, coiled-coil inputs, IDR-pair scoring, plus two `*-tsv` debugging dumps for a single pair's raw tracks.

| Command | Target | Function |
|---|---|---|
| `annotate domains` | `annotate.batch:domains_main` | fill the per-sequence domain cache (InterPro/ScanProsite) |
| `annotate disorder` | `annotate.batch:disorder_main` | fill the per-sequence AIUPred disorder cache |
| `annotate merge` | `annotate.merge:main` | one pair's proposed `annotation.yaml`, from the caches |
| `annotate cdd` | `annotate.cdd:main` | CDD domains + conserved-feature sites of a run's chains |
| `annotate elm-fetch` | `annotate.elm:fetch_main` | download the ELM motif tables (elm.eu.org; once) |
| `annotate elm` | `annotate.elm:main` | ELM motifs in disordered regions × partner binding domains |
| `annotate coils-fasta` | `annotate.coils:fasta_main` | unique sequences of the pairs as md5-headed FASTA (DeepCoil input) |
| `annotate coils-weights` | `annotate.coils:weights_main` | download DeepCoil's SeqVec weights (once) |
| `annotate idr-reference` | `annotate.idr_pairs:reference_main` | background proteome sample + control sequences (IDR pairs) |
| `annotate idr-pairs` | `annotate.idr_pairs:main` | SPARROW IDR × IDR complementarity of bait/prey disordered regions |
| `annotate domains-tsv` | `annotate.domains:main` | one pair's raw domain hits as TSV (debugging) |
| `annotate disorder-tsv` | `annotate.disorder:main` | one pair's AIUPred tracks as TSV (debugging) |

Note the naming convention: `*-fetch`/`*-weights`/`-reference` are *one-time download/bootstrap* commands; `merge` and the `-tsv` commands operate on one pair; the rest batch over a run's sequences.

Sources: [cli.py](/src/nanopulldown/cli.py#L32-L45)

## Group: `colabfold` — Alternative Fold Engine

The four-step workflow when `fold.engine: colabfold` (see [ColabFold Alternative Engine](8-colabfold-alternative-engine)): MSAs first, then folds, then conversion into the same `sample_<i>.cif.gz` + `fold.parquet` layout the ESMFold2 engine produces, and finally cache hygiene.

| Command | Target | Function |
|---|---|---|
| `colabfold msa` | `fold.colabfold:msa_main` | ColabFold MSAs of pairs (MMseqs2 server, or local MMseqs2-GPU) |
| `colabfold fold` | `fold.colabfold:fold_main` | fold pairs with ColabFold (AlphaFold2-multimer) |
| `colabfold convert` | `fold.colabfold:convert_main` | one pair's ColabFold outputs → `sample_<i>.cif.gz` + `fold.parquet` |
| `colabfold tidy` | `fold.colabfold:tidy_main` | xz cached MSAs; delete a run's leftover ColabFold outputs |

Because `convert` targets the engine-neutral output schema, every downstream command (`metrics`, `minipae`, `minimize`, reports) works identically over either engine's results.

Sources: [cli.py](/src/nanopulldown/cli.py#L46-L51), [cli.py](/src/nanopulldown/cli.py#L95)

## Group: `plip` — Contact Analysis Utilities

PLIP segfaults on long chain identifiers, so this group wraps the workaround machinery (see [PLIP Contact Analysis](10-plip-contact-analysis)).

| Command | Target | Function |
|---|---|---|
| `plip split-chains` | `plip.chain_split:split_main` | give long chains extra ids (PLIP segfaults on them) |
| `plip restore-chains` | `plip.chain_split:restore_main` | map a PLIP report's split chains back |
| `plip cxc-config` | `plip.cxc_config:main` | the JSON config `pliparser csv2cxc` reads |
| `plip aggregate` | `plip.aggregate:main` | per-sample summaries → `plip_contacts.parquet` |

`split-chains`/`restore-chains` are strict inverses bracketing the PLIP run; `aggregate` is the run-wide reduction all `plot plip-*` commands read from.

Sources: [cli.py](/src/nanopulldown/cli.py#L62-L67)

## Groups: `plot`, `table`, `report` — Figures, Tables, Bundle

The reporting triad (see [Datavzrd Report Bundle](19-datavzrd-report-bundle)). Every `plot` command writes one self-contained figure; `table` commands emit run-wide CSVs; `report` commands assemble the HTML bundle.

| Command | Target | Function |
|---|---|---|
| `plot domain-bar` | `report.plots.domain_bar:main` | domain map + AIUPred tracks of one protein |
| `plot domain-heatmap` | `report.plots.domain_heatmap:main` | bait × prey domain PAE confidence |
| `plot plip-heatmap` | `report.plots.plip_heatmap:main` | bait × prey domain PLIP contacts |
| `plot plip-soi` | `report.plots.plip_cdd:main` | PLIP contacts of one pair on CDD sites, ELM motifs, SPARROW IDR pairs, min-iPAE segments |
| `plot bait-cdd-map` | `report.plots.bait_cdd_map:main` | every prey's contacts on one bait vs its CDD sites |
| `plot minimize-energy` | `report.plots.minimize_energy:main` | minimization energy traces of one pair |
| `plot msa-unpaired` | `report.plots.msa_coverage:unpaired_main` | ColabFold unpaired MSA coverage of one protein |
| `plot msa-paired` | `report.plots.msa_coverage:paired_main` | ColabFold paired MSA coverage of one pair |
| `plot violins` | `report.plots.violins:main` | interactive metric distributions |
| `plot clash-test` | `report.plots.clash_test:main` | raw vs minimized clash test (Wilcoxon) |
| `table results` | `report.tables:results_main` | the run-wide results table |
| `table minimize-failures` | `report.tables:minimize_failures_main` | per-pair minimization failure rates |
| `table by-bait` | `report.tables:by_bait_main` | one bait's rows of run-wide pair tables |
| `report tables` | `report.bundle:tables_main` | datavzrd table bundle (dark skin) |
| `report build` | `report.bundle:build_main` | `snakemake --report` zip + dark-theme fixes (never fails) |
| `report style` | `report.bundle:style_main` | dark-theme fixes inside an existing report zip |

Sources: [cli.py](/src/nanopulldown/cli.py#L68-L90)

## Exit Codes and Error Behavior

The dispatcher's contract is small and predictable. A correct invocation returns the command's own return value coerced to int (commands return `0` on success; e.g. `fold_batch` returns `1` listing failed pairs). Unknown top-level tokens print usage — to `stderr` with exit code `2`, to `stdout` with exit `0` only for empty/`-h`/`--help`. An unknown *subcommand* within a known group exits immediately with the valid alternatives listed, and `--run-config` with no file exits with a pointed error. Per-command argparse still governs: `fold --pair` without `--out-dir` is an argparse `error` (exit 2), and `<command> --help` always prints that command's own options because the dispatcher rewrites `sys.argv[0]` to `"nanopulldown <command>"` before delegating.

| Situation | Behavior | Exit |
|---|---|---|
| `nanopulldown`, `nanopulldown -h`, `nanopulldown --help` | full usage catalog on stdout | 0 |
| unknown top-level token (e.g. `nanopulldown bogus`) | usage on stderr | 2 |
| unknown subcommand in a group | `nanopulldown <group>: unknown command '...' (one of: ...)` | non-zero |
| `--run-config` with no file | `nanopulldown: --run-config needs a file` | non-zero |
| chunk with failed folds (`fold --pairs ...`) | folds others, reports failed list on stderr | 1 |
| individual command `--help` | that command's argparse help with correct `prog` | 0 |

Sources: [cli.py](/src/nanopulldown/cli.py#L118-L149), [esmfold2.py](/src/nanopulldown/fold/esmfold2.py#L304-L311), [esmfold2.py](/src/nanopulldown/fold/esmfold2.py#L326-L327)

## Commands Across the Run Lifecycle

Mapping commands to where they belong in a screen's life helps you pick the right one at the right moment — inputs run once, interactively; top-level workers are automated by Snakemake; report commands run on demand against a finished or running `results/` tree.

```mermaid
flowchart TB
    subgraph pre["Pre-Snakemake (interactive, internet)"]
        I1["inputs resolve / fragments<br/>decoys / positives / interactors"]
        I2["inputs expand --dry-run"]
        I3["inputs expand"]
        I1 --> I2 --> I3
    end
    subgraph run["Per-rule workers (Snakemake or manual)"]
        F["fold (one model at a time,<br/>--resources gpu=1)"]
        M["minimize → metrics / clashes<br/>pydock / coiled-coil"]
        P["plip split-chains → PLIP<br/>→ restore-chains → aggregate"]
        A["annotate domains / disorder / elm<br/>idr-pairs / merge"]
    end
    subgraph post["Post-run (on demand)"]
        C["calibrate"]
        T["table results / by-bait"]
        R["report tables / build"]
        PL["plot violins / heatmaps"]
    end
    pre --> run
    run --> post
```

Typical manual invocations along that lifecycle, verifiable in the README and module docstrings:

```bash
# count before committing (nothing written except caches)
nanopulldown --run-config config_bpm6_curated.yaml inputs expand --dry-run

# commit pairs + controls for a run
nanopulldown --run-config config_bpm6_curated.yaml inputs expand

# fragment mode without flipping the config
nanopulldown --run-config config_drm2_fragments.yaml inputs expand

# one pair, hand-folded (still: never two `fold` processes at once)
nanopulldown fold --pair Q9M548x120-345__O22607x10-160 --out-dir results/<pair>/raw

# calibrated hit calling over a finished run
nanopulldown calibrate \
    --table reports_<run>/folding/results_table.csv \
    --outdir reports_<run>/folding/decoy_calibration
```

Sources: [README.md](/README.md#L76-L80), [expand.py](/src/nanopulldown/inputs/expand.py#L45-L51), [esmfold2.py](/src/nanopulldown/fold/esmfold2.py#L19-L22), [calibration.py](/src/nanopulldown/report/calibration.py#L66-L71)

> [!TIP]
> Two invariants the CLI will not save you from: `nanopulldown fold` enforces "one model at a time" only through Snakemake's `--resources gpu=1` scheduling hint — the dispatcher itself has no lock, so two manual `fold` invocations can still OOM a Mac; and `--run-config` is position-sensitive, consumed only *before* the command token, after which it becomes an ordinary (unknown) positional argument.

## Next Steps

- Recreating these commands in a fresh project: [Cookiecutter Project Template](3-cookiecutter-project-template) and [Quick Start](2-quick-start)
- Detached, resumable operation of the top-level workers: [Launching Long Runs Safely](4-launching-long-runs-safely)
- The `--run-config` overlay keys each command reads: [Configuration Reference](22-configuration-reference) and [Pair Specification Schema](11-pair-specification-schema)
- Why `fold`'s chunk/crash-safety design exists: [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine) and [GPU Resource Guarding](24-gpu-resource-guarding)
- What `calibrate` computes from the controls `inputs expand` planted: [Conformal Decoy Calibration](15-conformal-decoy-calibration)