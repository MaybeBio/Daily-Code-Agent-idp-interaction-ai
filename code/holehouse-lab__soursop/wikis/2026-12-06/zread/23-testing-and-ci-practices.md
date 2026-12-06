

Soursop is a scientific package whose core deliverable is *numerical correctness*: gyration tensors, PRE profiles, chemical shifts, and reweighting weights must not silently drift between releases. The testing system is therefore designed around two pillars — a **fast, fixture-driven functional suite** for API behavior, and a **golden-file regression system** that recomputes every public observable against committed reference pickles. This page explains how those layers fit together, how they execute locally and in the 18-job CI matrix, and what the project requires from contributors before code merges.

## Test Suite Architecture: Four Layers Over One Data Bundle

The entire test suite lives in a single directory, `soursop/tests/`, and draws exclusively on trajectories and pickles bundled inside the package itself (`soursop/data/test_data/`) — there is no network fetching in tests. Data paths are resolved through `soursop.get_data()`, which joins a relative path against the installed package root, so tests behave identically whether run from a source checkout or an installed copy. This design makes the suite fully offline-capable, which is a prerequisite for the reproducible matrix CI described later.

Sources: [soursop/\_\_init\_\_.py](soursop/__init__.py#L45-L46), [test_reference_observables.py](soursop/tests/test_reference_observables.py#L63-L72)

The suite separates concerns into four distinct layers, each with a naming convention that signals its role:

| Layer | File pattern | Responsibility | Examples |
|---|---|---|---|
| Fixtures | `conftest.py` | Session-scoped trajectory objects shared across all modules | `CTL9_CO`, `GS6_CP` |
| Functional | `test_<module>.py` | API coverage per source module, including exception paths | `test_sstrajectory.py`, `test_sspre.py`, `test_ssbme.py` |
| Bugfix regression | `test_bugfixes_<version>.py` | Pin the exact fix from a named release so it cannot silently revert | `test_bugfixes_2_0_6.py` and five siblings |
| Reference regression | `test_reference_observables.py` | Recompute every public observable and diff against stored pickles | single parametrized module |
| Cross-cutting | `test_<feature>.py` | Behavior spanning modules: caps, weights, truncated trajectories | `test_caps.py`, `test_weights.py`, `test_incomplete_xtc.py` |

```mermaid
flowchart TB
    subgraph DATA["Bundled package data — soursop/data/test_data"]
        TRJ["Trajectory pairs<br/>(.pdb + .xtc)"]
        REF["Reference pickles<br/>*_reference.pkl"]
    end
    subgraph FIX["Fixture layer — conftest.py"]
        F["Session-scoped<br/>_CO / _CP fixtures"]
    end
    subgraph TESTS["Test modules"]
        T1["Functional<br/>test_&lt;module&gt;.py"]
        T2["Bugfix regression<br/>test_bugfixes_&lt;version&gt;.py"]
        T3["Reference regression<br/>test_reference_observables.py"]
        B["build_references.py<br/>(golden-file builder)"]
    end
    F --> TRJ
    T1 --> F
    T2 --> TRJ
    B --> TRJ
    B --> REF
    T3 --> B
    T3 --> REF
```

The dependency edges matter: functional tests consume fixtures, bugfix tests load trajectories directly, and the reference regression system consumes *both* the raw trajectories and the builder script — the significance of that last edge is covered below. The development documentation explicitly frames the reference suite as the drift detector: it "recomputes every public observable against stored reference pickles, so it will immediately surface any numerical drift introduced by a change."

Sources: [development.rst](docs/usage/development.rst#L94-L117), [conftest.py](soursop/tests/conftest.py#L1-L31)

## Fixtures: Session-Scoped Trajectory Economy

`conftest.py` defines a family of pytest fixtures that load molecular systems once per pytest session and hand them to any test that requests them. The naming convention encodes object type: fixtures suffixed `_CO` yield a container-level `SSTrajectory` object, while `_CP` fixtures yield the single-chain `SSProtein` extracted from `proteinTrajectoryList[0]`. Every fixture is `scope="session"`, so expensive XTC parsing happens exactly once regardless of how many test functions consume the object, and most core fixtures are additionally marked `autouse=True`.

| Fixture family | Fixtures | Systems covered |
|---|---|---|
| All-atom folded proteins | `CTL9_CO/CP`, `GS6_CO/CP`, `NTL9_CO/CP` | Capped and uncapped chains of varying length |
| Coarse-grained | `SIGA_CG_CO`, `SYNTH_1_CG_CO` | One-bead-per-residue trajectories |
| Format edge cases | `GMX_1CHAIN_CO`, `GMX_2CHAINS`, `ALL_RESIDUES_CO` | GROMACS topologies, full residue alphabet |
| SWAN 2-bead CG | `SWAN_HELIX_CO/CP`, `SWAN_ASH1_CO/CP`, `SWAN_ASYN_CO/CP` | CA/CB coarse-grained ensembles |
| Utility | `cta_protein_helper` | `ProteinHelper` static helpers for CSV export validation and trajectory joining |

The system selection is deliberate rather than incidental: by covering all-atom and coarse-grained resolutions, capped and uncapped termini, single- and multi-chain GROMACS exports, and the full residue alphabet, the fixture set forces every code path — including resolution-dependent branches and cap-detection logic — to execute during a normal test run.

> [!TIP]
> Because the `fresh_references` fixture in the regression suite is built once per pytest *module* rather than per test, the expensive SASA and stochastic-fit computations are amortized across the dozens of parametrized leaf comparisons that follow — a key reason a full-suite run stays within CI time limits despite comparing hundreds of observables.

Sources: [conftest.py](soursop/tests/conftest.py#L9-L100), [conftest.py](soursop/tests/conftest.py#L106-L140), [conftest.py](soursop/tests/conftest.py#L143-L174)

## The Reference Observable Regression System

This is the load-bearing component of the testing strategy. It is a two-part system: a builder script that generates ground-truth pickles, and a test module that verifies current code against them. Both parts are anchored to a shared manifest of five canonical trajectories — three all-atom (`ctl9`, `ntl9`, `gs6`) and two coarse-grained (`sigA`, `synth_1`) — each with fixed region parameters `R1`/`R2` used for inter-residue analyses.

Sources: [build_references.py](soursop/tests/build_reference/build_references.py#L87-L97)

```mermaid
flowchart LR
    A["Deliberate numerical<br/>change in an observable"] --> B["Run build_references.py<br/>SEED=42 · stride subsampling"]
    B --> C["Commit regenerated pickles<br/>together with the code change"]
    C --> D["CI re-runs the SAME<br/>builder function on trajectories"]
    D --> E{"Per-leaf compare<br/>rtol=1e-5 · atol=1e-8"}
    E -->|all match| F["Pass"]
    E -->|any drift| G["Fail: behavioural<br/>regression detected"]
```

**The builder** (`build_references.py`) loads each trajectory, computes every public `SSProtein` observable meaningful at that resolution, and pickles the full nested dictionary to `soursop/data/test_data/<name>_<resolution>_reference.pkl`. Three controls make the output reproducible across machines and time:

| Control | Mechanism | Purpose |
|---|---|---|
| Determinism | `np.random.seed(42)` before stochastic methods (`get_scaling_exponent`, `get_local_to_global_correlation`) | Identical output across runs; stochastic keys recorded in `ref['meta']['stochastic_keys']` |
| Size control | Per-frame observables subsampled to ~10 evenly-spaced snapshots (`SAVE_N_SNAPSHOTS`, stride `max(1, n_frames // 10)`) | Pickles stay small; stride stored in `meta` so the comparison applies the same stride |
| Resolution awareness | CG dictionaries omit dihedrals, DSSP/BBSEG, SASA, sidechain-dependent contact modes | Absent keys, not sentinel values — structural comparison catches both missing and extra keys |

Sources: [build_references.py](soursop/tests/build_reference/build_references.py#L1-L44), [build_references.py](soursop/tests/build_reference/build_references.py#L62-L111)

**The test module** implements a three-tier verification strategy, ordered from coarse to fine:

1. **Category matching** — the set of top-level dictionary categories must be identical between stored and freshly computed references.
2. **Leaf-path matching** — every dotted leaf path in the stored pickle must exist in the fresh build, and vice versa; divergence lists the first ten paths missing from each side.
3. **Per-leaf value comparison** — one parametrized test per *(trajectory, observable)* pair, enumerated at module-import time by walking the stored pickle, each comparing floats with `assert_allclose(rtol=1e-5, atol=1e-8)`.

The tolerance choice is documented with unusual care: the absolute tolerance of `1e-8` exists because small-magnitude leaves — contact orders around `1e-4`, DSSP fractions around `1e-3` — were effectively *unchecked* under the previous `atol=1e-4`, which permitted up to 50% relative slack. The tolerances are calibrated to absorb floating-point drift across mdtraj/numpy/BLAS versions while flagging genuine behavioral regressions. Four environment-dependent meta keys (`soursop_version`, `mdtraj_version`, `numpy_version`, `python_version`) are exempt from comparison; every other meta key — including `save_stride` and the `R1`/`R2` parameters — is enforced.

> [!TIP]
> The test module imports and re-executes `build_reference` itself instead of duplicating the ~hundreds of call signatures. This is a single-source-of-truth pattern: the comparison code physically cannot drift from the generation code, so a new observable added to the builder is automatically covered by regression testing with zero additional test code.

Sources: [test_reference_observables.py](soursop/tests/test_reference_observables.py#L36-L53), [test_reference_observables.py](soursop/tests/test_reference_observables.py#L116-L184), [test_reference_observables.py](soursop/tests/test_reference_observables.py#L227-L298)

**Regenerating references** is an explicit, deliberate act — the builder's docstring instructs that it should run "ONLY when an observable's behaviour has changed deliberately," and the regenerated pickles must be committed alongside the motivating code change. The development guide reinforces this contract: an intentional numerical change requires a reference refresh, so the diff between old and new pickles becomes a reviewable record of exactly which observables moved and by how much.

Sources: [build_references.py](soursop/tests/build_reference/build_references.py#L14-L17), [development.rst](docs/usage/development.rst#L112-L117)

## Version-Anchored Bugfix Regression Tests

Alongside the golden-file system, the suite carries a second regression idiom: modules named after the release in which a defect was fixed (`test_bugfixes_2_0_3.py` through `test_bugfixes_2_0_6_misc.py`). Each module's docstring documents the defect precisely — for example, the 2.0.6 module records that the Kirkwood-Riseman hydrodynamic radius branch ignored `R1`/`R2` and silently returned whole-chain values for sub-region requests.

The distinguishing technique here is **independent recomputation**: instead of trusting any Soursop code path to validate Soursop, the test reconstructs the expected quantity from raw ingredients — computing Kirkwood-Riseman R_h directly from mdtraj CA distances with the formula `n² / (2·Σ 1/r_ij)` — and asserts the library output matches this hand-derived value. This pattern protects against a subtle failure mode where a fix and its regression test share the same bug.

| Dimension | Bugfix regression modules | Reference observable suite |
|---|---|---|
| Trigger | A specific reported defect in a named release | Any numerical drift, anywhere |
| Naming anchor | Version (`test_bugfixes_2_0_6.py`) | Trajectory + resolution (`ctl9_AA`, `sigA_CG`) |
| Verification basis | Independent formula recomputation | Diff against committed pickle |
| Scope | Narrow: the fixed method/branch | Total: every public observable |
| Failure meaning | Fix silently reverted | Code changed behavior — intended or not |

Sources: [test_bugfixes_2_0_6.py](soursop/tests/test_bugfixes_2_0_6.py#L1-L55)

## Local Development Workflow and Quality Gates

The documented developer loop starts with an editable install that includes the test extra: `pip install -e ".[test]"` (or the `uv` equivalent). Pytest is the only test dependency declared in `pyproject.toml`'s optional `[test]` extra, while the auxiliary tooling — `pytest-cov`, `pytest-forked`, `pytest-xdist` — is pinned in `requirements.txt` and mirrored in `anaconda_requirements.txt` for CI. Notably, there is no custom pytest configuration section anywhere in the packaging files; suite behavior emerges entirely from `conftest.py` fixtures and plugin defaults, keeping invocation down to a bare `pytest -v`.

Sources: [development.rst](docs/usage/development.rst#L18-L48), [pyproject.toml](pyproject.toml#L58-L61), [requirements.txt](requirements.txt#L15-L21), [anaconda_requirements.txt](anaconda_requirements.txt#L15-L21)

Three additional quality gates operate at the source level:

| Gate | Configuration | Effect |
|---|---|---|
| Coverage scoping | `setup.cfg [coverage:run]` | Omits `*/tests/*` and the generated `_version.py` from coverage — coverage measures library code, not test scaffolding |
| Lint relaxation | `[tool.ruff.lint.per-file-ignores]` in `pyproject.toml` | Suppresses `F841` (unused variable) under `soursop/tests/**`, codifying the intentional smoke-coverage style (`result = obj.method()`, `pytest.raises(...) as exc`) |
| Versioning | `versioningit` | Version derived from git state at build time; the generated `_version.py` is excluded from coverage precisely because it is generated |

The development conventions also bind testing to API design: new observables "should ideally be added to the regression suite so future changes cannot silently perturb them," and behavior-preserving refactors must not change numerical results unless that is the explicit intent. Plugin authors face the same bar — the plugin workflow requires stand-alone PyTest tests before a pull request is opened.

Sources: [setup.cfg](setup.cfg#L1-L7), [pyproject.toml](pyproject.toml#L71-L76), [development.rst](docs/usage/development.rst#L120-L139), [development.rst](docs/usage/development.rst#L141-L153)

## CI Pipeline: The 18-Job Conda Matrix

Continuous integration is defined in a single GitHub Actions workflow, `.github/workflows/soursop-ci.yml`, triggered on every push and pull request. Its defining feature is a full multiplication matrix — three operating systems (`ubuntu-latest`, `macos-latest`, `windows-latest`) by six Python versions (`3.9` through `3.14`, the currently supported set) — yielding **18 parallel jobs per trigger**. This breadth is not decorative: the scientific stack (mdtraj, numpy/BLAS backends) behaves differently across BLAS vendors and OS file handling, and the Windows leg catches platform-specific path and shell issues that Linux-only CI misses.

```mermaid
flowchart TB
    T["Trigger: push / pull_request"] --> M["Matrix: 3 OS × 6 Python<br/>= 18 jobs"]
    M --> C["conda-incubator/setup-miniconda@v3<br/>miniconda-version: latest · auto-update-conda"]
    C --> I["conda install --file anaconda_requirements.txt<br/>channels: default · anaconda · conda-forge"]
    I --> P1["Pass 1: python -m pytest --capture=sys"]
    P1 --> P2["Pass 2: python -m pytest --cov=soursop<br/>--cov-report=xml -n auto"]
    P2 --> CC["codecov-action@v5<br/>fail_ci_if_error: true"]
```

| CI step | Tool | Key configuration |
|---|---|---|
| Checkout | `actions/checkout@v4` | Standard shallow clone |
| Environment | `conda-incubator/setup-miniconda@v3` | `miniconda-version: "latest"`, `auto-update-conda: true` — the comment notes this line is "super-crucial and not well-documented" |
| Dependencies | `conda install --file anaconda_requirements.txt` | Deliberately **unpinned**: the conda solver resolves versions per Python version, avoiding per-version requirement files |
| Test pass 1 | `python -m pytest --capture=sys` | Full functional battery, output captured |
| Test pass 2 + coverage | `python -m pytest --cov=soursop --cov-report=xml -n auto` | Parallelized via pytest-xdist workers; coverage measured only here |
| Reporting | `codecov/codecov-action@v5` | Uploads `coverage.xml` with `fail_ci_if_error: true` — a coverage upload failure fails the job |

Two implementation details are worth internalizing. First, every step after setup runs with `shell: bash -l {0}` — a *login* shell — because `conda init bash` modifies different startup files on Linux (`~/.bashrc`) versus macOS (`~/.bash_profile`); forcing a fresh login shell sidesteps per-OS sourcing logic entirely, including on Windows where bash is now supported. Second, the suite runs twice: the first pass executes serially as the correctness gate, while the second pass re-executes under `pytest-xdist` with `-n auto` to produce coverage — trading duplicate compute for a clean separation of correctness signaling and instrumentation.

Sources: [soursop-ci.yml](.github/workflows/soursop-ci.yml#L1-L23), [soursop-ci.yml](.github/workflows/soursop-ci.yml#L25-L57), [soursop-ci.yml](.github/workflows/soursop-ci.yml#L59-L68)

Note a deliberate asymmetry between environments: CI installs via conda from `anaconda_requirements.txt` (solver-resolved, unpinned), while local pip development uses `requirements.txt`, which mirrors the authoritative `pyproject.toml` runtime constraints plus versioned test tooling floors (`pytest>=6.2.2`, `pytest-cov>=2.11`, `pytest-xdist>=2.2`). Both files carry comments mandating consistency with `pyproject.toml`, which remains the single authoritative dependency source.

Sources: [anaconda_requirements.txt](anaconda_requirements.txt#L1-L4), [requirements.txt](requirements.txt#L1-L5), [pyproject.toml](pyproject.toml#L47-L56)

## The Contribution Gate: What Must Be Green Before Merge

Testing discipline is enforced socially as well as mechanically. `CONTRIBUTING.md` states the invariant plainly: code "will not be merged until this box is checked, the continuous integration returns checkmarks, and multiple core developers give 'Approved' reviews." The pull request template operationalizes this with an explicit `Status → Ready to go` checkbox, alongside structured Description, Todos, and Questions sections.

| Gate | Requirement | Enforced by |
|---|---|---|
| Local validation | Full test suite passes before opening the PR | Contribution guidelines, step 3 of both workflows |
| New-feature tests | Integrated PyTest tests required, "especially cognizant of defensive programming" | New-feature PR checklist |
| Documentation | New features must be documented (numpy-style docstrings in the library) | Guidelines + coding conventions |
| CI | Green checks on every commit pushed to the PR branch | 18-job matrix, auto-triggered per commit |
| Human review | Multiple core developer approvals | Merge policy |
| PR status | "Ready to go" box checked | PR template checkbox |

The guidelines also scale process to change size: small edits (bug fixes, typos) need a PR explaining *what, why, how*; larger features should raise an Issue first to avoid duplicated effort and design drift, then follow the six-step feature workflow culminating in tests, documentation, and a detailed PR. The regression suite conventions plug directly into this gate — a bug fix lands with a `test_bugfixes_<version>.py` module, and an intentional numerical change lands with regenerated reference pickles, so every merge leaves both behavioral and numerical state fully pinned.

Sources: [CONTRIBUTING.md](.github/CONTRIBUTING.md#L14-L35), [CONTRIBUTING.md](.github/CONTRIBUTING.md#L45-L69), [PULL_REQUEST_TEMPLATE.md](.github/PULL_REQUEST_TEMPLATE.md#L1-L12)

## Testing Strategy at a Glance

```mermaid
flowchart LR
    subgraph LOCAL["Local development"]
        E["pip install -e '.[test]'"] --> R["pytest -v<br/>(full battery, several minutes)"]
        R --> I["pytest test_sstrajectory.py -v<br/>(single-module iteration)"]
    end
    subgraph PUSH["Pull request opened"]
        CI["18-job CI matrix<br/>(conda, 3 OS × 6 Python)"] --> COV["Coverage → Codecov<br/>(fail on upload error)"]
    end
    subgraph MERGE["Merge decision"]
        G1["CI green"] --> G3["Core-dev approvals"]
        G2["Ready-to-go"] --> G3
    end
    LOCAL --> PUSH --> MERGE
```

The composite strategy gives Soursop a property rare in scientific Python packages: *numerical behavior is a first-class, diffable artifact*. Functional tests verify that APIs behave as documented; bugfix modules verify that specific past defects stay fixed via independent recomputation; the reference system verifies that the entire numerical surface of `SSProtein` remains bit-comparable within calibrated tolerances; and CI replicates all of this across every supported platform and interpreter before a single line merges.

For the surrounding context, the natural next steps in this documentation are [Plugin System](21-plugin-system) — since plugin authors are bound by the same PyTest requirements described in the contribution workflow — and [Lazy Loading and Performance Design](22-lazy-loading-and-performance-design), which explains the performance characteristics that the session-scoped fixture strategy is built to exploit. For how the trajectories exercising this test infrastructure are loaded and parsed, see [Trajectory I/O and Format Handling](18-trajectory-i-o-and-format-handling); for the sampling-quality statistics guarded by the SWAN fixtures, see [Sampling Convergence Assessment](20-sampling-convergence-assessment).
