

The clustering module (module 2) is the bridge between ensemble *generation* and ensemble *refinement*: it collapses the entire module-1 conformational pool — every AF2 reduced-MSA depth plus the CGMD branch — into a handful of maximally-diverse, MD-practical seed structures. Its output, a set of heavy-atom `cc_*.pdb` files with full provenance, is exactly what module 3 (multi-temperature MD) consumes as starting conformations. This page explains the pooling strategy, feature engineering, clustering algorithms, seed refinement, and the diagnostic tooling that make up `clustering/`.

Sources: [README.md](clustering/README.md#L1-L10), [cluster.py](clustering/cluster.py#L1-L12)

## Position in the Pipeline: the Module Contract

The module is wired into the run-directory contract: it reads `runs/<system>/<run_id>/conformation_pool/` and writes `runs/<system>/<run_id>/clustering/`. The shell entry point `run_clustering.sh` takes the same per-sequence run file as module 1, resolves `system`/`run_id`/`cgmd` via the shared `helper.py`, verifies that module 1 has produced the pool, and only then invokes `cluster.py`. This makes clustering a strictly *downstream* consumer of the pool — it never generates structures itself.

```mermaid
flowchart LR
    subgraph M1["Module 1 output: conformation_pool/"]
        AF2["AF2_rMSA depth dirs<br/>AF2sample.dcd/xtc + AF2sample_top.pdb"]
        CG["CGMD branch<br/>traj_AA.dcd + top_AA.pdb"]
    end
    subgraph M2["Module 2: clustering/"]
        P["load_pool"] --> F["optional filters"] --> X["features"] --> C["cluster centers"] --> W["cc_*.pdb<br/>cluster_sources.json"]
    end
    subgraph M3["Module 3: multitemp_aamd"]
        S["seed structures"]
    end
    AF2 --> P
    CG --> P
    W --> S
```

The shell wrapper also enforces pipeline hygiene: `check-collision` refuses to overwrite an existing `clustering/` directory unless `--force` is passed, `record_config` snapshots both `config/clustering.yaml` (as `clustering.used.yaml`) and the run file into the output directory, and `warn-downstream` notifies later modules that upstream outputs changed — the reproducibility mechanics behind these steps are covered in [Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots).

```mermaid
flowchart TD
    A["run_clustering.sh run.yaml --run-id ID"] --> B["helper.py: run-spec<br/>resolve-run-id"]
    B --> C["resolve paths:<br/>RUNS/name/run_id"]
    C --> D{"conformation_pool/ exists?"}
    D -->|no| E["abort: run module 1 first"]
    D -->|yes| F{"check-collision"}
    F -->|existing output, no --force| G["stop"]
    F -->|ok| H["record_config snapshots"]
    H --> I["cluster.py --cp-dir --out-dir --cgmd --config"]
    I --> J["warn-downstream modules"]
```

Sources: [run_clustering.sh](clustering/run_clustering.sh#L4-L5), [run_clustering.sh](clustering/run_clustering.sh#L33-L44), [run_clustering.sh](clustering/run_clustering.sh#L47-L53), [README.md](clustering/README.md#L39-L44)

## Pooling Across Heterogeneous Generators

The most consequential design decision in `load_pool` is that sources are pooled **at the feature level, not by joining trajectories**. AF2 ensembles are heavy-atom models while CGMD backmapped ensembles are all-atom with hydrogens, so their topologies differ in atom count and cannot be concatenated. They do, however, share the same residue count, which means the CA and CB(–or-glycine-CA) selections are identical in length across sources. `load_pool` therefore keeps each source as its own full-resolution `md.Trajectory`, clears unit-cell vectors (single chain, no PBC downstream), and fails fast with a `ValueError` if any source disagrees on residue count.

> [!TIP]
> Feature-level pooling is what lets a single clustering pass mix AF2 predictions and CGMD backmapped frames: distances and descriptors are computed per-source and only *stacked* afterward, so heterogeneous atom counts never meet in one trajectory.

Source discovery is deliberately defensive. AF2 depth directories are found by globbing `conformation_pool/AF2_rMSA/*` and checking for `AF2sample.{dcd,xtc}` plus `AF2sample_top.pdb`. The CGMD branch is located by trying the engine name as written in the run file *and* its hyphen/underscore variants — so a run file entry `cgmd: hps-ss` still finds the generator's `hps_ss/` directory. If no ensemble is found at all, the module raises immediately rather than clustering an empty set.

Sources: [cluster.py](clustering/cluster.py#L33-L68), [cluster.py](clustering/cluster.py#L72-L83), [README.md](clustering/README.md#L15-L19)

## Optional Structural Filters

Two quality filters — ported from `tiwarylab/af2rave` — can drop frames before feature computation, and both are **disabled by default** (`enabled: false`). The **peptide-bond filter** checks that consecutive backbone C–N distances across each chain have a per-frame mean ≤ 0.14 nm and standard deviation ≤ 0.02 nm (af2rave's 1.4/0.2 Å converted to nm), catching unphysical backbone connectivity. The **steric-clash filter** builds a `scipy.cKDTree` over heavy atoms per frame, flags any non-bonded heavy-atom pair closer than 0.11 nm, and drops the frame if one exists.

Every source gets an entry in a `filter_report` (total / kept / dropped, broken down by reason), which is printed at runtime and later persisted into `cluster_sources.json` — so a clustering run always records exactly which frames were removed and why. Because filters run per-source before features are computed, the kept masks are applied via `t.slice(...)` and the surviving frames flow into feature extraction unchanged.

Sources: [cluster.py](clustering/cluster.py#L113-L154), [cluster.py](clustering/cluster.py#L283-L316), [clustering.default.yaml](clustering/config/clustering.default.yaml#L18-L25), [README.md](clustering/README.md#L20-L22)

## Feature Engineering: Descriptors vs PCA

Features are built from two raw ingredients computed on every kept frame. First, **CB–CB distance features**: all pairwise distances between CB atoms (using CA for glycine, where CB is absent) — a geometry-complete, per-residue-pair fingerprint of the chain. Second, three **global IDP descriptors**: radius of gyration, end-to-end distance, and asphericity. Before either mode consumes the distance matrix, a **coefficient-of-variation (CV) selection** prunes the pair list: distances whose mean is ~0 or whose fluctuation is negligible carry no clustering signal.

The CV selection has two modes. In `cv_mode: target` (the default), the threshold is auto-solved so that roughly `cv_target` (default 500) highest-variance distances survive — and if the chain is short enough that fewer than 500 pairs exist, *all* pairs are kept. In `cv_mode: threshold`, a fixed cutoff (`cv_threshold: 0.38`) keeps every distance whose CV clears it; this is the mode used by the IN example notebook to reproduce the original published analysis.

```mermaid
flowchart TD
    CB["CB-CB distance matrix<br/>GLY uses CA"] --> CV{"cv_mode"}
    CV -->|target| A["auto-solve threshold<br/>keep ~cv_target features<br/>short IDPs: keep all"]
    CV -->|threshold| B["fixed CV >= cv_threshold"]
    A --> M{"feature_mode"}
    B --> M
    M -->|descriptors| D["stack Rg, Re2e, asphericity<br/>hstack with CV distances"]
    M -->|pca| P["PCA on CV distances<br/>pca_components=2"]
    D --> O["feature matrix for clustering"]
    P --> O
```

| Aspect | `feature_mode: descriptors` (default) | `feature_mode: pca` |
|---|---|---|
| Feature matrix | `[Rg, Re2e, asphericity]` ∥ CV-filtered CB distances | PCA (default 2 components) of CV-filtered distances |
| What it emphasizes | Global size/shape *plus* local contact patterns | Largest-variance directions — global size extremes |
| Suited for | **Seeding MD** — compact, practical centers | **Analysis** — PCA selects for extended conformers |
| Cost implication | Centers tend to be compact → cheaper to solvate | Centers can be far more extended → expensive to solvate |
| Config template | `clustering.default.yaml` | `clustering_pca.template.yaml` |

> [!TIP]
> The repository's own guidance is to prefer `descriptors` for seeds: PCA centers sit at the extremes of the size distribution, and those extended structures are correspondingly more expensive to solvate and equilibrate in module 3. Reach for `pca` when the goal is visualization or ensemble characterization, not simulation seeding.

Sources: [cluster.py](clustering/cluster.py#L162-L198), [cluster.py](clustering/cluster.py#L324-L336), [clustering.default.yaml](clustering/config/clustering.default.yaml#L1-L13), [README.md](clustering/README.md#L23-L29), [example/README.md](clustering/example/README.md#L20-L26)

## Clustering Methods: kmeans, regular_space, or both

Three clustering strategies operate on the feature matrix, selected by `cluster_method`. **K-means** (`kmeans_centers`) fits `sklearn.KMeans` with a configurable `random_seed` and `n_init` (10 by default, which is deterministic; `'auto'` matches sklearn ≥ 1.4 and is what the example notebook uses). Crucially, the returned seeds are not the abstract centroid vectors but the **actual frames nearest to each centroid** in feature space — so every seed is a real structure that can be written out as a PDB.

**Regular-space clustering** (`regular_space_centers`, ported from af2rave's `regular_space_clustering`) greedily walks a random permutation of frames and accepts a frame only if it is more than `min_dist` (normalized by √ndim) from every accepted center. The `min_dist` parameter is **auto-tuned by binary search** over up to 40 iterations, bracketed from 1e-4 up to 5× the feature-space standard deviation norm, until the center count lands within ~5% of `num_clusters` — with a runaway guard that halts acceptance beyond 4× the target. **Both** splits `num_clusters` between the two methods (k-means gets ⌊n/2⌋, regular-space the remainder), concatenates the centers, de-duplicates them, and re-labels every frame by nearest-center assignment.

| Method | Strength | Weakness | Typical use |
|---|---|---|---|
| `kmeans` | Deterministic (`random_seed`, `n_init=10`); centers are density-representative | Dense regions dominate; sparse conformers may be missed | Default seeding |
| `regular_space` | Enforces minimum separation — maximal conformational spread | Greedy + permutation-dependent; count only approximately met | Maximizing diversity |
| `both` | Blends representativeness and spread | Fewer centers of each type (split budget) | Broad coverage with limited MD slots |

After clustering, `ids = np.unique(ids)` removes any coincident seeds, and a `resolve()` closure maps each surviving global frame index back to `(source index, local frame index)` using cumulative per-source frame bounds — the bookkeeping that makes provenance tracking possible downstream.

Sources: [cluster.py](clustering/cluster.py#L204-L259), [cluster.py](clustering/cluster.py#L338-L363), [clustering.default.yaml](clustering/config/clustering.default.yaml#L14-L16), [example/README.md](clustering/example/README.md#L23-L26)

## Seed Refinement: the Re2e Cap

A raw cluster center can be a nearly fully extended chain — geometrically valid but expensive and slow to equilibrate in explicit solvent. The optional **Re2e cap** addresses this without sacrificing conformational coverage: if a center's end-to-end distance (CA₁–CA_N) exceeds `max_re2e_nm`, it is **replaced by the nearest frame *within its own cluster*** (ranked by feature-space distance to the original center) whose Re2e satisfies the threshold. The cluster keeps a representative of that region of conformational space; only the concrete starting structure becomes more MD-practical.

The implementation is transparent about what it does: each replacement is logged as `[re2e_cap] cc_k: Re2e=...>max (source fr) -> Re2e=... (source fr)`, and if *no* member of the cluster satisfies the cap, the original center is kept with a printed warning rather than silently dropping the cluster. The shipped default is `max_re2e_nm: 10.0`; setting it to `null` disables the refinement entirely. Note the cap is checked *after* clustering, using Re2e computed for every pooled frame — so replacement is strictly a within-cluster substitution, never a cross-cluster reshuffle.

Sources: [cluster.py](clustering/cluster.py#L106-L110), [cluster.py](clustering/cluster.py#L365-L390), [clustering.default.yaml](clustering/config/clustering.default.yaml#L27-L29), [README.md](clustering/README.md#L30-L32)

## Output Contract: PDBs, Alignment, and Provenance

The final stage writes one file per center: the *actual source frame*, sliced to heavy atoms (`not element H`), saved as `cc_0.pdb`, `cc_1.pdb`, ... from its originating trajectory. All centers are then **CA-superposed onto `cc_0`** so the set overlays directly in visualization tools with no additional alignment work on your side. The safety condition `len(_cca) == len(_ref_ca)` guards against aligning across mismatched residue counts.

Alongside the structures, `cluster_sources.json` records the full audit trail: for each center, its global frame index, source label (e.g. `AF2_low` or `calvados`), and local source frame; plus the feature mode, cluster method, resolved CV threshold, feature count, pooled/kept frame counts, and the per-source `filter_report`. This file is what `cluster_plots.py` reads back to annotate diagnostics, and it is what makes a clustering run reproducible-by-inspection — the consumed configuration snapshot `clustering.used.yaml` sits in the same directory (see [Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots)).

| Output | Contents | Consumer |
|---|---|---|
| `cc_0.pdb` ... `cc_n.pdb` | Heavy-atom cluster centers, CA-aligned to `cc_0` | Module 3 seed structures ([MD Campaign Orchestration](10-md-campaign-orchestration)) |
| `cluster_sources.json` | Per-center provenance, feature/cluster metadata, filter report | `cluster_plots.py`, audit/reproducibility |
| `clustering.used.yaml` | Snapshot of the config actually used | Config-snapshot review |
| `rg_re2e_bygen.png`, `prg_bygen.png` | Diagnostic plots (via `cluster_plots.py`) | Analysis |

Sources: [cluster.py](clustering/cluster.py#L392-L423), [run_clustering.sh](clustering/run_clustering.sh#L48-L49), [README.md](clustering/README.md#L33-L36)

## Diagnostics and Interactive Exploration

`cluster_plots.py` produces two publication-style diagnostics for the whole pool. The **Rg–Re₂ₑ scatter** colors frames by generator — all AF2 depths deliberately share one color so the CGMD branch stands out — with cluster centers starred and annotated by their source label. The **P(Rg) panel** overlays per-generator KDEs of the radius-of-gyration distribution with green stars marking where each selected center falls, giving an immediate visual answer to "do my seeds cover the ensemble's size distribution?" It also prints a source-count summary of the selected centers.

```bash
python cluster_plots.py --run <.../runs/<sys>/<run_id>>
```

Two interactive entry points complement the scripted pipeline. `clustering.ipynb` wraps the same functions as `cluster.py` and adds 2D feature-space visualization for exploring how descriptors, PCA axes, and cluster centers relate. `example/picking_initial_structures_IN.ipynb` is a complete worked example on the IN zinc-finger fragment, importing `cluster` directly against local reference data (`IN_data/` with AF2 + CALVADOS ensembles), with the key knobs (`CV_MODE`, `CV_THRESHOLD`, `N_INIT`, `NUM_CLUSTERS`, filters) exposed at the top of the notebook — its defaults (`threshold`, 0.38, `n_init='auto'`, filters off) reproduce the original published selection.

Sources: [cluster_plots.py](clustering/cluster_plots.py#L26-L44), [cluster_plots.py](clustering/cluster_plots.py#L83-L129), [README.md](clustering/README.md#L73-L85), [example/README.md](clustering/example/README.md#L1-L26)

## Configuration Reference

All behavior is controlled by the run's `config/clustering.yaml` (initialized by `init_run.sh` from the defaults; swap in `clustering_pca.template.yaml` to cluster in PCA space). Every key is user-tunable and validated at parse time — invalid `feature_mode` or `cluster_method` values fail with an explicit error.

| Key | Default | Description |
|---|---|---|
| `feature_mode` | `descriptors` | `descriptors` (Rg/Re2e/asphericity + CV distances) or `pca` (PCA on CV distances) |
| `pca_components` | `2` | PCA dimensionality (only when `feature_mode: pca`) |
| `cv_mode` | `target` | `target` auto-solves the CV threshold; `threshold` uses the fixed value |
| `cv_target` | `500` | Target number of CV-selected CB features (short IDPs keep all pairs) |
| `cv_threshold` | `0.38` | Fixed CV cutoff (used when `cv_mode: threshold`) |
| `cluster_method` | `kmeans` | `kmeans`, `regular_space`, or `both` (splits `num_clusters`) |
| `num_clusters` | `10` | Number of seed structures requested |
| `random_seed` | `42` | Random seed for k-means / regular-space permutation |
| `n_init` | `10` | KMeans `n_init` (deterministic; `'auto'` matches sklearn ≥ 1.4) |
| `max_re2e_nm` | `10.0` | Re2e cap in nm; `null` disables center replacement |
| `filters.steric_clash.enabled` | `false` | Drop frames with non-bonded heavy-atom overlap (`min_dist_nm: 0.11`) |
| `filters.peptide_bond.enabled` | `false` | Drop frames with unrealistic C–N bonds (`mean_cutoff_nm: 0.14`, `std_cutoff_nm: 0.02`) |

The module runs in a dedicated CPU-only environment (no GPU needed): `install.sh` creates it once under `clustering/tools/env` via mamba, pinning Python 3.11 with `mdtraj`, `scikit-learn`, `scipy`, `numpy`, `pandas`, `matplotlib`, `natsort`, and `pyyaml` — mirrored declaratively in `envs/clustering.yml` for reference. Environment strategy across all modules is described in [Installation and Module Environments](3-installation-and-module-environments).

Sources: [clustering.default.yaml](clustering/config/clustering.default.yaml#L1-L29), [clustering_pca.template.yaml](clustering/config/clustering_pca.template.yaml#L1-L27), [install.sh](clustering/install.sh#L1-L20), [envs/clustering.yml](clustering/envs/clustering.yml#L1-L14), [run_clustering.sh](clustering/run_clustering.sh#L40-L41)

## Recommended Reading Progression

- **Upstream**: how the pools being clustered are produced — [Conformational Pool Generators](7-conformational-pool-generators) and [Coarse-Grained MD and Backmapping](8-coarse-grained-md-and-backmapping).
- **Downstream**: what happens to `cc_*.pdb` seeds next — [MD Campaign Orchestration](10-md-campaign-orchestration) and [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping).
- **Contract and reproducibility**: the directory layout this module obeys — [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow), and how `clustering.used.yaml` snapshots feed [Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots).
- **Tuning all keys at once**: [Configuration Reference](18-configuration-reference).