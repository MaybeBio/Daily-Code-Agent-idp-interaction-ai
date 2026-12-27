

X-EISDv2.2 exposes its five scientific routines through a single `xeisd` executable, but it deliberately refuses to pay the full cost of its scientific stack at startup. This page explains the three-tier lazy-loading architecture that keeps `xeisd --help`, `xeisd score -h`, and `xeisd cov --help` fast and free of heavy imports (numpy, pandas, scipy, idpconfgen, spycipdb, matplotlib, numba), and how the `libcli` module defines the contract every subcommand must satisfy. The design matters because the declared dependencies include just-in-time compiled and domain-heavy packages — a naive top-level import chain would make even a version check load hundreds of megabytes of scientific machinery ([setup.py](setup.py#L78-L88)).

Sources: [setup.py](setup.py#L78-L88)

## Entry Points and Dispatch Architecture

Every invocation of the tool converges on one function: `xeisd.clis.cli.maincli`. The console script registered at install time points there directly (`xeisd = xeisd.clis.cli:maincli`), and the package's `python -m xeisd` path in `__main__.py` imports the same module and delegates to it. This single-dispatch design means there is exactly one place where the "which command is the user actually running?" decision is made, and that decision is made *before* any command module is imported.

```mermaid
flowchart TD
    A["xeisd score -df data/ -pdbs pdbs/ ..."] --> B["console script: xeisd.clis.cli:maincli"]
    B --> C["_RootParser.parse_args inspects argv"]
    C -->|"argv[0] in COMMANDS"| D["_parser('score') builds a fresh root parser"]
    D --> E["importlib.import_module('.score_args')"]
    E --> F["libcli.add_subparser binds func = score_args.main"]
    F --> G["argparse validates the selected command's options"]
    G --> H["cmd.func(**vars(cmd))"]
    H --> I["score_args.main(**kwargs) — a thin trampoline"]
    I -->|"first scientific call"| J["imports xeisd.clis.cli_score<br/>numpy / pandas / idpconfgen load here"]
    J --> K["scoring executes"]

The import flow has a clearly defined import boundary at each stage: package initialization is lightweight, parser construction pulls in exactly one command module, and scientific execution pulls in everything else. To read the diagram: every arrow labeled with a condition is a decision the dispatcher makes from the raw command line; the two deferred-import arrows are the points where startup cost is intentionally delayed.

Sources: [setup.py](setup.py#L98-L103), [\_\_main\_\_.py](src/xeisd/__main__.py#L1-L11)

## Tier 1: Command-Level Lazy Parser Construction

The registry that drives everything is a plain dictionary in [cli.py](src/xeisd/clis/cli.py#L23-L29): `score`, `optimize`, `subset`, `workflow`, and `cov`, each mapped to a one-line help string. The root parser built at module import time (`ap = _parser()`) runs `_parser` with `command=None`, which registers **every** command as a bare stub — `subparsers.add_parser(name, help=help_text)` — without touching any of their modules. Consequently, `from xeisd.clis.cli import maincli` (what the console script does) costs only `argparse`, `sys`, `importlib`, the logging setup, and the constant-only `components` package.

The lazy trick lives in the `_RootParser` subclass ([cli.py](src/xeisd/clis/cli.py#L35-L42)). Its overridden `parse_args` peeks at the first token before argparse sees anything: if `argv[0]` is a registered command, it *discards the stub parser entirely* and calls `_parser(argv[0])`, which builds a fresh parser where the loop in `_parser` ([cli.py](src/xeisd/clis/cli.py#L56-L63)) selects the matching module via `importlib.import_module` and gives it a real subparser through `libcli.add_subparser`. Only the selected command's module is ever imported; the other four remain help-text stubs. If the first token is not a command (for example `xeisd --help` or `xeisd --version`), the call falls back to the stub-only root parser, so even the top-level help screen is rendered without importing a single command module.

Three routing details are worth pinning down. First, `score` and `optimize` map to their light `*_args` modules (`.{name}_args`), while `subset`, `workflow`, and `cov` map to their `cli_{name}` modules directly — the reason for this split is Tier 2. Second, the module-level `ap = _parser()` at import time uses `_RootParser` as the parser class precisely so that the argv-peeking override is active when `maincli` parses. Third, `maincli` prints help and exits cleanly when called with no arguments, so the `required=True` subparser constraint never produces a raw argparse error for the bare `xeisd` invocation.

Sources: [cli.py](src/xeisd/clis/cli.py#L23-L29), [cli.py](src/xeisd/clis/cli.py#L35-L42), [cli.py](src/xeisd/clis/cli.py#L56-L63), [cli.py](src/xeisd/clis/cli.py#L66-L78)

## Tier 2: The Parser/Implementation Split for score and optimize

The `score` and `optimize` commands carry the heaviest option surfaces (dozens of SAXS backend, reweighting, and grid-search flags), so their argument definitions are isolated in dedicated, dependency-free modules. [score_args.py](src/xeisd/clis/score_args.py#L11-L14) imports only `argparse`, the custom `Path` class from the package root, the constants exposed by `components/__init__.py`, and `libcli`. That is sufficient because `components/__init__.py` is genuinely constants-only — its imports are `os` and `math.sqrt` ([components/\_\_init\_\_.py](src/xeisd/components/__init__.py#L3-L5)) — so building the full score parser never pulls numpy or pandas.

The scientific implementation lives separately in `cli_score.py` (2,000+ lines) and `cli_optimize.py` (1,000+ lines), whose module-level imports include numpy, pandas, and `idpconfgen` ([cli_score.py](src/xeisd/clis/cli_score.py#L14-L82)). The bridge between the two halves is a two-line trampoline at the bottom of each `*_args` module: `main(**kwargs)` performs `from xeisd.clis.cli_score import main as run` *inside the function body* and immediately forwards all keyword arguments ([score_args.py](src/xeisd/clis/score_args.py#L231-L235), [optimize_args.py](src/xeisd/clis/optimize_args.py#L317-L321)). Because argparse finishes validating options — and serves `--help` — before `cmd.func` is invoked, the heavy module is imported only after the user has committed to actually running the command.

<CgxTip>The choice of which module Tier 1 imports is what makes Tier 2 work: `score_args` and `optimize_args` are the *only* things imported at parse time for those commands, and they are intentionally import-clean. If you add a new flag that needs a new constant, import it from `xeisd.components` (constants-only) — never from a scorer module — or you will silently break the startup-isolation contract.</CgxTip>

Sources: [score_args.py](src/xeisd/clis/score_args.py#L11-L14), [components/\_\_init\_\_.py](src/xeisd/components/__init__.py#L3-L5), [cli_score.py](src/xeisd/clis/cli_score.py#L14-L82), [score_args.py](src/xeisd/clis/score_args.py#L231-L235), [optimize_args.py](src/xeisd/clis/optimize_args.py#L317-L321)

## Tier 3: Function-Level Imports in Single-Module Commands

`workflow` and `cov` do not use the `*_args`/`cli_*` split; their option surfaces are small enough that one module holds both parser and dispatcher. Their heavy imports are instead deferred into `main()` itself. [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L22-L25) imports `argparse` and `libcli` at the top, but the line that does the real work — `from xeisd.components.study import run_study` — sits inside the function body, so `xeisd workflow --help` never loads the study engine described in [JSON Study Configuration](14-json-study-configuration).

[cli_cov.py](src/xeisd/clis/cli_cov.py#L52-L61) pushes the same idea one level finer: `components.covariance` and `components.covariance_workflow` are imported inside `main()`, and the diagnostics engine `components.covariance_diagnostics` is imported *only inside the `action == 'diagnose'` branch* ([cli_cov.py](src/xeisd/clis/cli_cov.py#L83-L92)). This means running `xeisd cov score` never loads the diagnostic plotting machinery at all — each action pays for exactly the code path it takes.

One asymmetry should be documented honestly: [cli_subset.py](src/xeisd/clis/cli_subset.py#L12-L29) imports numpy and `idpconfgen` helpers at module top level, and because `subset` is dispatched directly to `cli_subset` at parse time, `xeisd subset --help` does pay that import cost. This is the single command where the parser and the (moderately heavy) ranking/selection logic share a module without an internal deferral, and correspondingly the test suite's import-isolation check (below) covers `score`, `optimize`, and `cov` help paths but not `subset`.

Sources: [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L22-L25), [cli_cov.py](src/xeisd/clis/cli_cov.py#L52-L61), [cli_cov.py](src/xeisd/clis/cli_cov.py#L83-L92), [cli_subset.py](src/xeisd/clis/cli_subset.py#L12-L29)

## The Import Boundary, Visualized

```mermaid
flowchart LR
    subgraph light["Tier A — always imported at CLI startup"]
        A1["argparse / sys / importlib"]
        A2["xeisd/__init__.py<br/>logging, Path, __version__"]
        A3["libs.libcli parser contract"]
        A4["components/__init__<br/>constants only (os, math)"]
    end
    subgraph mid["Tier B — imported at parse time, selected command only"]
        B1["score_args / optimize_args"]
        B2["cli_workflow / cli_cov"]
        B3["cli_subset (imports numpy + idpconfgen)"]
    end
    subgraph heavy["Tier C — imported only when main() executes"]
        C1["cli_score / cli_optimize<br/>numpy, pandas, scipy"]
        C2["idpconfgen / spycipdb"]
        C3["components.study / covariance_workflow"]
    end
    light -->|"import_module for one command"| mid
    mid -->|"deferred import inside main()"| heavy

The comparison below summarizes how each command distributes its import cost across the three tiers, and where each tier's code lives.

| Command | Parse-time module (Tier B) | Execution-time module (Tier C) | Help screen imports scientific stack? |
|---|---|---|---|
| `score` | `score_args` | `cli_score` | No |
| `optimize` | `optimize_args` | `cli_optimize` | No |
| `subset` | `cli_subset` | same module | Partially (numpy, idpconfgen at module top) |
| `workflow` | `cli_workflow` | `components.study` (in `main()`) | No |
| `cov` | `cli_cov` | `components.covariance*` (in `main()`) | No |

Sources: [cli.py](src/xeisd/clis/cli.py#L45-L63), [components/\_\_init\_\_.py](src/xeisd/components/__init__.py#L3-L5), [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L22-L25), [cli_cov.py](src/xeisd/clis/cli_cov.py#L52-L61), [cli_subset.py](src/xeisd/clis/cli_subset.py#L12-L29)

## The libcli Subcommand Contract

`libcli.add_subparser` is the seam where a lazy-loaded module becomes part of the parser tree. It documents and enforces a strict attribute contract: a command module must expose `_name`, `_usage`, `_prog`, `_help`, an `ap` `ArgumentParser`, and a `main` function. The helper creates the subparser with `parents=[module.ap]`, suppresses its own `-h` in favor of the module's, formats the description as the module name plus the parser description, and — crucially — binds the entry point with `new_ap.set_defaults(func=module.main)` ([libcli.py](src/xeisd/libs/libcli.py#L110-L151)). Supporting machinery includes `parse_doc_params`, which extracts `prog`/`description`/`usage` from a module docstring by splitting at the literal `USAGE:` line ([libcli.py](src/xeisd/libs/libcli.py#L86-L107)), reusable argument factories like `add_argument_data_files`, custom argparse `Action` classes (`FolderOrTar`, `ArgsToTuple`, `ParamsToDict`), and `CustomParser`, whose `error` override prints the full help text before writing the error and exiting with status 2 ([libcli.py](src/xeisd/libs/libcli.py#L76-L83)).

| Contract attribute | Role | Set by |
|---|---|---|
| `_name` | subcommand string in `xeisd <name>` | module author |
| `_help` | one-line help in the root listing | module author |
| `_prog` / `_usage` / description | help-screen text, extracted from `__doc__` | `parse_doc_params` |
| `ap` | the command's `CustomParser` with all options | module author |
| `main` | execution entry, bound to `func` default | `add_subparser` via `set_defaults` |

Sources: [libcli.py](src/xeisd/libs/libcli.py#L110-L151), [libcli.py](src/xeisd/libs/libcli.py#L86-L107), [libcli.py](src/xeisd/libs/libcli.py#L76-L83)

## The `func` Binding Mechanism

`set_defaults(func=module.main)` plants the entry function inside the argparse namespace, so after parsing, `cmd.func` *is* the command's `main`, and `cmd.func(**vars(cmd))` in `maincli` calls it with every parsed option as a keyword argument ([cli.py](src/xeisd/clis/cli.py#L82-L86)). This creates a subtle but important detail: `vars(cmd)` includes `func` itself, so every `main` must be prepared to receive its own function back as an argument. The codebase handles this in two idiomatic ways — an explicit `func=None` parameter in signatures that need exact names for provenance clarity ([cli_workflow.py](src/xeisd/clis/cli_workflow.py#L22-L25), [cli_subset.py](src/xeisd/clis/cli_subset.py#L154-L163)), or a catch-all `**kwargs` in the trampoline modules ([score_args.py](src/xeisd/clis/score_args.py#L231-L235)). If you write a new command module, forgetting this will raise `TypeError: got an unexpected keyword argument 'func'` on the very first run.

`maincli` also performs two bookkeeping actions around the dispatch. It writes a `xeisd.version` marker file into the current working directory before execution — a provenance trace that pairs with the version stamping discussed in [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees) — and it logs `finished properly` (via the `S` subline formatter from [logger.py](src/xeisd/logger.py#L18-L24)) only if the command returns without raising.

Sources: [cli.py](src/xeisd/clis/cli.py#L82-L86), [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L22-L25), [cli_subset.py](src/xeisd/clis/cli_subset.py#L154-L163), [score_args.py](src/xeisd/clis/score_args.py#L231-L235), [logger.py](src/xeisd/logger.py#L18-L24)

## Test-Enforced Import Isolation

The lazy-loading contract is not folklore; it is asserted in the test suite. [test_cli.py](tests/test_cli.py#L15-L37) launches each help/version invocation in a **subprocess**, runs `maincli()`, and then asserts that the intersection of `sys.modules` with `{numpy, pandas, scipy, spycipdb, idpconfgen, matplotlib, numba, llvmlite}` is empty — for `--help`, `--version`, `cov --help`, `score -h`, and `optimize -h`. The subprocess isolation is what makes the check meaningful: `sys.modules` reflects exactly what the CLI session itself imported. A companion test pins the no-argument behavior (`xeisd` alone prints help and exits with status 0) ([test_cli.py](tests/test_cli.py#L9-L13)), and another verifies that the legacy `--nconfs` alias and the modern `-fc/--final-confs` spellings resolve to the same namespace destination on the `cov` command ([test_cli.py](tests/test_cli.py#L39-L46)) — evidence that argument-level compatibility shims (suppressed legacy options, aliasing `dest`) are also part of the CLI's stability guarantees.

| Test | Behavior verified | Isolation strategy |
|---|---|---|
| `test_main` | bare `xeisd` → help, exit 0 | `monkeypatch` on `sys.argv` |
| `test_help_and_version_skip_scientific_imports` | heavy modules absent from `sys.modules` after help/version | subprocess + `sys.modules` intersection |
| `test_cov_optimize_size_options` | `-fc` / `--final-confs` / `--nconfs` alias to one `dest` | direct `load_args` call |

Sources: [test_cli.py](tests/test_cli.py#L15-L37), [test_cli.py](tests/test_cli.py#L9-L13), [test_cli.py](tests/test_cli.py#L39-L46)

## Invocation Cost Matrix: What Loads, When

Reading the architecture end to end, each user action has a deterministic import cost profile. This is the practical payoff of the three tiers: interactive exploration of the interface is cheap in any environment, even one where optional backends are not installed, and the expensive scientific imports happen once, at the moment of commitment.

| Invocation | Modules imported before output | Scientific imports |
|---|---|---|
| `xeisd` (no args) | Tier A only | none |
| `xeisd --version` | Tier A only | none |
| `xeisd --help` | Tier A only | none |
| `xeisd score -h` | Tier A + `score_args` | none |
| `xeisd optimize -h` | Tier A + `optimize_args` | none |
| `xeisd cov --help` | Tier A + `cli_cov` | none |
| `xeisd workflow <study.json>` | Tier A + `cli_workflow` | `components.study` inside `main()` |
| `xeisd cov score ...` | Tier A + `cli_cov` | `covariance`, `covariance_workflow` inside `main()` |
| `xeisd score -df ... -pdbs ...` | Tier A + `score_args` | `cli_score` (numpy/pandas/idpconfgen) via trampoline |

The runtime side of executed commands inherits the logging and crash-reporting infrastructure from [logger.py](src/xeisd/logger.py#L53-L91): `init_files` attaches `.debug`, `.log`, and `.error` file handlers to the package logger, and `report_on_crash` serializes the function, signature, arguments, and traceback into a hash-named report file before re-raising — details that belong to execution rather than dispatch, and which are covered further in [Testing and Validation Suite](22-testing-and-validation-suite).

Sources: [cli.py](src/xeisd/clis/cli.py#L45-L78), [score_args.py](src/xeisd/clis/score_args.py#L231-L235), [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L22-L25), [cli_cov.py](src/xeisd/clis/cli_cov.py#L52-L61), [logger.py](src/xeisd/logger.py#L53-L91)

## Extending the CLI Without Breaking the Contract

The architecture imposes three rules for contributors adding a command. First, register it in `COMMANDS` with a concise help string — that listing is what all users see on the root screen. Second, decide the Tier B module: either a light `*_args` parser module plus a heavy `cli_*` implementation (the score/optimize pattern, mandatory for anything importing numpy or above), or a single `cli_*` module whose scientific imports live inside `main()` (the workflow/cov pattern). Third, honor the `libcli` attribute contract — `_name`, `_help`, `_prog`, `_usage`, `ap`, `main` — and accept the injected `func` kwarg. Any deviation surfaces immediately either as a slow `--help` or as a failing subprocess assertion in [test_cli.py](tests/test_cli.py#L15-L37), which is precisely the safety net that keeps this documentation's claims true.

Sources: [cli.py](src/xeisd/clis/cli.py#L23-L29), [libcli.py](src/xeisd/libs/libcli.py#L110-L151), [score_args.py](src/xeisd/clis/score_args.py#L231-L235), [tests/test_cli.py](tests/test_cli.py#L15-L37)

## Where to Go Next

To see what the lazily-loaded execution layer actually computes, continue with the scoring theory track starting at [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring), or study the end-to-end orchestration that `xeisd workflow` triggers in [Conformer Generation Pipeline](15-conformer-generation-pipeline). For the argument surfaces summarized on this page, the option-by-option semantics of `score` and `optimize` are detailed in [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting) and [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs), while `cov`'s configuration contract is unpacked in [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods).
