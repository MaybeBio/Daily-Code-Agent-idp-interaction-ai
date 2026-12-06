

SOURSOP's sampling convergence tooling is concentrated in `soursop/sssampling.py`, which implements **PENGUIN** (**P**ipeline for **E**valuating co**N**formational hetero**G**eneity in **U**nstructured prote**IN**s) — an algorithmic framework for quantifying *per-residue local conformational sampling quality* in MD or MC simulations (Lotthammer & Holehouse, *J. Chem. Inf. Model.*, 2025, doi:10.1021/acs.jcim.4c02005). The module exposes a single analysis orchestrator (`SamplingQuality`), a reference-distribution provider (`PrecomputedDihedralInterface`), and four standalone statistical primitives. This page explains the architecture, the information-theoretic metrics, and the engineering decisions that make residue-level convergence assessment tractable.

Sources: [sssampling.rst](docs/modules/sssampling.rst#L1-L20), [sssampling.py](soursop/sssampling.py#L1-L33)

## Why Convergence Assessment Is Hard for Intrinsically Disordered Regions

Folded proteins are naturally assessed by convergence of structural metrics around a known reference structure. IDRs have no such reference: they occupy a vast, nearly flat energy landscape populated by many distinct low-energy configurations, and they exhibit two fundamentally different failure modes that global metrics cannot separate. **Energetic trapping** occurs when a subregion becomes stuck in one or several incompatible local minima, producing simulation-to-simulation variation unrelated to sequence-encoded preference. **Local or global folding** occurs when a subregion reproducibly collapses to the same conformation across all replicas — a genuine structural preference, not an artefact.

Global observables such as *R<sub>g</sub>* or autocorrelation-based convergence are blind to these local failures: a single poorly-sampled subregion is easily masked by a well-sampled majority. PENGUIN therefore operates at **residue-level granularity** and pairs two comparisons — distance from a maximally heterogeneous reference and cross-replica consistency — specifically to disambiguate the two failure modes.

Sources: [sssampling.rst](docs/modules/sssampling.rst#L21-L44)

## Architectural Overview

`SamplingQuality` follows a construct-then-query pattern: all trajectory loading, validation, dihedral alignment, and reference generation happen once in `__init__`, after which every public method consumes pre-aligned `(n_trajectories, n_residues, n_frames)` angle stacks. Reference data enters through one of two interchangeable paths — user-supplied EV-limit trajectories, or inverse-CDF resampling of the tabulated EV distributions shipped in `ssdata` — and is normalized into the identical array shape so downstream metrics are reference-agnostic.

```mermaid
flowchart TD
    subgraph Input["Constructor inputs"]
        T[traj_list<br/>replicate trajectories]
        R[reference_list<br/>optional EV trajectories]
        P[top_file / ref_top]
    end

    T --> L["__load_trajectories<br/>(parallel via parallel_load_trjs<br/>or force_sequential)"]
    R --> L
    P --> L

    L --> V["Validation chain<br/>__validate_arguments<br/>__check_protein_id<br/>__check_frame_counts"]
    V --> TR{"truncate?"}
    TR -- True --> TT["__truncate_trajectories<br/>slice all to min length"]
    TR -- False --> DH
    TT --> DH

    DH["__compute_dihedrals<br/>+ __aligned_dihedrals<br/>phi/psi for residues with BOTH<br/>→ (n_trj, n_res, n_frames)"]

    DH --> Q1{"reference_list<br/>supplied?"}
    Q1 -- "Yes (paired 1:1)" --> REF["ref_phi/ref_psi_angles<br/>from EV trajectories"]
    Q1 -- "No" --> PC["PrecomputedDihedralInterface<br/>inverse-CDF resample of<br/>PHI/PSI_EV_ANGLES_DICT<br/>(4000 angles/context)"]
    PC --> REF2["ref_phi/ref_psi_angles<br/>same shape as trajectory angles"]

    REF --> M
    REF2 --> M

    subgraph Metrics["Metric layer"]
        M[trj_pdfs / ref_pdfs<br/>memoized 1D + joint PDFs]
        M --> H["compute_dihedral_hellingers<br/>FH vs reference"]
        M --> A2["get_all_to_all_2d_trj_comparison<br/>replica vs replica (joint)"]
        M --> A1["get_all_to_all_trj_comparisons<br/>replica vs replica (phi/psi, + KL)"]
        M --> KL["compute_dihedral_rel_entropy"]
    end

    H --> QP["quality_plot<br/>4-panel PENGUIN summary"]
    A2 --> QP
    A1 --> QP
    HH["compute_frac_helicity<br/>(DSSP helix column)"] --> QP
```

The class leans on two sibling modules: `sstrajectory.SSTrajectory` handles I/O and protein chain decomposition (see [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj) and [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein)), while `ssdata` supplies the EV reference tables (`PHI_EV_ANGLES_DICT`, `PSI_EV_ANGLES_DICT`, `EV_RESIDUE_MAPPER`).

Sources: [sssampling.py](soursop/sssampling.py#L209-L241), [sssampling.py](soursop/sssampling.py#L545-L612), [sssampling.py](soursop/sssampling.py#L750-L830), [sssampling.py](soursop/sssampling.py#L1921-L1931), [sssampling.py](soursop/sssampling.py#L24-L32)

## Construction Pipeline: Validation Before Computation

The constructor performs a strict, fail-fast validation sequence *before* any expensive work. This ordering is deliberate: `__validate_arguments` runs first because `get_degree_bins` depends on a sane `bwidth` — a tiny bin width would otherwise attempt an enormous allocation before any user error was reported. Validation covers the `method` keyword, list normalization (a bare string path is promoted to a one-element list rather than being iterated character-by-character), `seed` type-checking, reference/topology length pairing, bin-width divisibility (360° must decompose into an integer number of bins ≥ 2), and frame-count homogeneity across all trajectories and references.

```mermaid
flowchart LR
    A["__validate_arguments<br/>method · seed · bwidth ·<br/>list lengths · top pairing"] -->
    B["get_degree_bins<br/>linspace(-180, 180, n+1)"] -->
    C["__load_trajectories<br/>SSTrajectory × N<br/>(parallel default)"] -->
    D["__check_protein_id<br/>proteinID range per chain"] -->
    E["__check_frame_counts<br/>identical n_frames<br/>(or truncate=True)"] -->
    F["__truncate_trajectories<br/>if requested"] -->
    G["__compute_dihedrals<br/>+ residue/cap alignment"]
```

Three alignment constraints deserve attention. First, dihedrals are restricted to residues carrying **both** a phi and a psi — `SSProtein.get_angles('phi')` is undefined for the first residue of an uncapped chain and `psi` for the last, so the two raw arrays are offset by one residue; `__aligned_dihedrals` intersects the residue lists so column *k* of every array is the same residue. Second, **cap state must match** across all loaded trajectories (an ACE-capped/C-uncapped chain and an N-capped chain can both yield indices `[1..n-2]` while being shifted by one residue), whereas residue *names* are deliberately not compared to permit wild-type-reference-vs-mutant analyses. Third, if frame counts differ and `truncate=True`, trajectories are rebuilt from the first `min_length` frames *of the whole system* with their original protein-definition kwargs preserved (`protein_grouping`, `extra_valid_residue_names`, etc.), so `proteinID` continues to refer to the same chain after truncation.

Sources: [sssampling.py](soursop/sssampling.py#L226-L327), [sssampling.py](soursop/sssampling.py#L343-L359), [sssampling.py](soursop/sssampling.py#L438-L543), [sssampling.py](soursop/sssampling.py#L626-L705), [sssampling.py](soursop/sssampling.py#L707-L748), [sssampling.py](soursop/sssampling.py#L776-L830)

## The Excluded-Volume Reference Model

PENGUIN's yardstick is the **excluded-volume (EV) limiting polymer model**: a theoretical upper bound on local conformational heterogeneity in which all inter-residue attractive force-field terms are removed and only steric repulsion, bond geometry, and short-range repulsive potentials remain. Comparing a residue's dihedral distribution from a full-Hamiltonian (FH) simulation against this limit yields a bounded score: near-identity means the residue is sampling its broadly available dihedral space; large divergence signals restriction — which may be either artefact (trapping) or physics (folding).

SOURSOP provides two routes to the reference, selected by whether `reference_list` is passed to the constructor:

| Route | Mechanism | Trade-off |
|---|---|---|
| **User-supplied EV trajectories** (`reference_list` + `ref_top`) | Loaded via `SSTrajectory`, paired **one-to-one** with `traj_list` entries; length mismatch raises `SSException` | Captures genuine phi/psi *joint* structure; requires running your own EV simulations (e.g., CAMPARI in the EV limit) |
| **Precomputed distributions** (default) | `PrecomputedDihedralInterface` resamples tabulated EV distributions via inverse-CDF sampling (4000 angles per context), drawing `n_frames` synthetic angles per residue per replica | Zero simulation cost and reproducible via `seed`; phi and psi **marginals** are resampled independently, so the synthetic reference has no phi/psi correlation — any correlation in your ensemble adds to the 2D distance |

The precomputed tables are conditioned on **coarse-grained neighbour context** via `EV_RESIDUE_MAPPER`, which collapses the 20 amino acids into ALA-, LEU-, and PRO-like classes: phi of residue *i* is keyed by the class of residue *i−1* (the bond phi rotates), while psi of residue *i* is keyed by the class of residue *i+1*. Terminal positions fall back to an alanine context. The resampler builds a histogram on the shared bin grid, converts it to a CDF, then picks a bin in proportion to its mass and a uniform position within it — reproducing the reference histogram, including edge bins at ±180°, up to sampling noise. Non-standard residues raise a descriptive `SSException` pointing you to the `reference_list` route instead.

> [!TIP]
> Because the default EV reference is a product of independent phi/psi marginals, the 2D joint Hellinger distance conflates "missing local heterogeneity" with "present phi/psi correlation." For residues where correlated dihedral sampling matters (e.g., near folded motifs), supplying real EV-limit trajectories via `reference_list` is the more rigorous choice.

Sources: [sssampling.rst](docs/modules/sssampling.rst#L45-L79), [sssampling.py](soursop/sssampling.py#L1921-L1976), [sssampling.py](soursop/sssampling.py#L2008-L2076), [sssampling.py](soursop/sssampling.py#L2103-L2198), [sssampling.py](soursop/sssampling.py#L363-L421)

## The Statistical Primitives

Four standalone functions form the module's mathematical substrate, each vectorized along the last axis so higher-rank arrays broadcast into per-residue or per-pair results:

| Function | Definition | Range / Units | Notes |
|---|---|---|---|
| `hellinger_distance(p, q)` | `H = (1/√2)·‖√p − √q‖₂`, reduced along the last axis | `[0, 1]` | Symmetric; empty bins are harmless; shape of output = `p.shape[:-1]` |
| `compute_joint_hellinger_distance(p, q)` | `H = √(1 − BC)` with Bhattacharyya coefficient `BC = Σᵢ√(pᵢqᵢ)` over a 2D grid | `[0, 1]` | Algebraically identical to the 1D form with both axes summed; `max(1−BC, 0)` guards float overshoot |
| `rel_entropy(p, q)` | `D_KL(P‖Q)` via `scipy.special.rel_entr`, summed over the last axis | nats | **Asymmetric**; returns raw `inf` on disjoint support — no internal smoothing |
| `smooth_pdf(pdf, pseudocount)` | Adds `pseudocount` to every bin, renormalizes along the last axis | — | Default `1e-6`; makes empty-bin KL finite; `0` returns input unchanged |

The Hellinger distance is PENGUIN's primary metric because it is bounded, symmetric, tolerant of empty bins (inevitable with 15° bins on finite ensembles), and cheap enough for the many pairwise replicate comparisons. KL divergence is offered as a complementary, sharper measure but *requires* smoothing: with histogrammed dihedrals, an empty reference bin beneath a populated trajectory bin is the norm, and the raw divergence is infinite.

Sources: [sssampling.py](soursop/sssampling.py#L35-L120), [sssampling.py](soursop/sssampling.py#L123-L206), [sssampling.rst](docs/modules/sssampling.rst#L80-L99)

## The Two Complementary Comparisons

Every residue is scored along two independent axes. **FH vs. reference** (`compute_dihedral_hellingers`) measures how far the simulated joint (φ,ψ) distribution sits from the EV limit — near 0 is a necessary *and* sufficient condition for good local sampling. **FH vs. FH all-to-all** (`get_all_to_all_2d_trj_comparison` for the joint case; `get_all_to_all_trj_comparisons` for separate φ and ψ) enumerates every replica pair with `itertools.combinations` and reports per-residue divergence, where near-zero values indicate reproducible behaviour and large scatter indicates replicas occupying distinct trapped states.

| FH vs. EV | FH vs. FH (all-to-all) | Interpretation |
|---|---|---|
| Near 0 | Near 0 | Well-sampled, disordered |
| Elevated, consistent | Near 0 | Locally folded / transient structure |
| Elevated, variable | Large | Energetically trapped (poor sampling) |

Both histogram layers convert `density=True` output into probability **mass** by multiplying by per-bin widths (2D histograms use the outer product of the per-axis edge differences), guaranteeing each PDF sums to 1 regardless of bin geometry. The 1D all-to-all method additionally returns pandas `DataFrame`s and supports `metric='relative entropy'`, where row `(i, j)` is directionally `D_KL(Pᵢ‖Pⱼ)` for `i < j` — the only place in the pipeline where metric asymmetry is observable. A single-trajectory input degenerates to a zero-valued self-comparison, useful only as a sanity check.

Sources: [sssampling.py](soursop/sssampling.py#L901-L963), [sssampling.py](soursop/sssampling.py#L1016-L1065), [sssampling.py](soursop/sssampling.py#L1067-L1199), [sssampling.py](soursop/sssampling.py#L1201-L1414), [sssampling.rst](docs/modules/sssampling.rst#L100-L131)

## Caching Architecture and Performance Design

Repeated plotting and comparison calls would otherwise recompute identical histogram stacks, so `SamplingQuality` memoizes every derived quantity in a private `__precomputed` dictionary with collision-proof, semantics-aware keys. This is a subtle but important design: the public selector `'joint'` is shared by `trj_pdfs()` and `ref_pdfs()`, so the reference cache stores under the alias key `'ref_joint'` — without this, asking for trajectory and reference joint PDFs would silently overwrite one another. Similarly, `hellingers_distances()` keys on `(method, self.method)` so mutating `self.method` after construction cannot hand back an array shaped for the other method, and `compute_frac_helicity` keys on `("helicity", proteinID)` so multi-chain queries never cross-contaminate. All cached accessors accept `recompute=True` to invalidate.

| Cache entry | Producer | Key | Shape |
|---|---|---|---|
| Trajectory PDFs | `trj_pdfs()` | `'trj_phi_pdfs'`, `'trj_psi_pdfs'`, `'joint'` | `(n_trj, n_res, n_bins)` or `(n_trj, n_res, n_bins, n_bins)` |
| Reference PDFs | `ref_pdfs()` | `'ref_phi_pdfs'`, `'ref_psi_pdfs'`, `'ref_joint'` | same as above |
| Hellinger distances | `hellingers_distances()` | `('hellingers', method)` | `(n_trj, n_res)` (2D) or `(2, n_trj, n_res)` (1D) |
| Helicity | `compute_frac_helicity()` | `('helicity', proteinID)` | `(n_trj, n_res)` × 2 |

Parallelism enters at I/O only: multi-trajectory loading uses `parallel_load_trjs` with `n_cpus` workers (default `os.cpu_count()`), while `force_sequential=True` sidesteps multiprocessing entirely — required when constructing from scripts on macOS/Windows without a `__main__` guard. Frame-level computation is deliberately serial, and there is **no stride or frame-weighting support**: every frame of every trajectory participates (weighting lives in the reweighting modules — see [Frame Weights System](14-frame-weights-system)).

Sources: [sssampling.py](soursop/sssampling.py#L1719-L1888), [sssampling.py](soursop/sssampling.py#L866-L899), [sssampling.py](soursop/sssampling.py#L253-L290), [sssampling.py](soursop/sssampling.py#L598-L612)

## The PENGUIN Summary Figure

`quality_plot()` renders the canonical four-panel assessment on a shared residue axis (1-based position among CA-bearing residues, caps excluded), laid out as the matplotlib mosaic `"AABB;CCDD"`:

| Panel | Content | Data source |
|---|---|---|
| **A** | Per-residue Hellinger distance vs. reference (points per trajectory, mean overlaid); titled for the EV limit or a supplied reference ensemble | `hellingers_distances()` |
| **B** | Per-residue all-to-all replica Hellinger distances | `get_all_to_all_2d_trj_comparison()` or `get_all_to_all_trj_comparisons()` |
| **C** | Per-residue spread (max − min) of panel-A distances across replicas | `np.ptp(metric, axis=0)` |
| **D** | Per-residue fractional helicity per trajectory with mean; dashed reference line only when real reference trajectories exist (EV tables carry no DSSP) | `compute_frac_helicity()` → `SSProtein.get_secondary_structure_DSSP()` helix column |

The `dihedral` selector (`'2D'`, `'phi'`, `'psi'`) must match the constructor's `method`; mismatched combinations are rejected *before* computation with a closed figure and a clear `SSException` rather than failing downstream with a shape error. The plot returns `(fig, axd)` for further styling and optionally writes `<save_dir>/<dihedral>_<figname>` at the requested DPI. Note the axis-alignment subtlety: on uncapped chains the dihedral panels span positions 2..n−1 while helicity spans 1..n, and the plotting code resolves each residue's CA-position explicitly rather than assuming contiguous coverage.

Sources: [sssampling.py](soursop/sssampling.py#L1439-L1717), [sssampling.py](soursop/sssampling.py#L832-L864), [sssampling.rst](docs/modules/sssampling.rst#L132-L152)

## API Reference Summary

**Constructor parameters** (key options):

| Parameter | Default | Constraint / effect |
|---|---|---|
| `traj_list` | required | Non-empty; str paths auto-normalized; trajectories stacked, so equal frame counts required |
| `reference_list` / `ref_top` | `None` | Must be same length as `traj_list` (paired 1:1); `ref_top` mandatory with `reference_list` |
| `method` | `'2D angle distributions'` | Or `'1D angle distributions'`; controls histogram strategy and output shapes |
| `bwidth` | `deg2rad(15)` | In radians; `(0, π]`; must divide 360° into an integer bin count (15°, 10°, 7.5°, 5° ✓; 7° ✗) |
| `proteinID` | `0` | Chain index; must be in range for every loaded trajectory (and reference) |
| `truncate` | `False` | Slice everything to shortest trajectory for mid-run analysis |
| `seed` | `None` | Non-negative int seeds the EV-resampling RNG, making default-reference distances reproducible |
| `n_cpus` / `force_sequential` | `os.cpu_count()` / `False` | Parallel I/O controls |
| `**kwargs` | — | Forwarded verbatim to `SSTrajectory` (e.g., `extra_valid_residue_names`, `protein_grouping`) |

**Public method surface** (post-construction): `compute_dihedral_hellingers()`, `compute_dihedral_rel_entropy(pseudocount=1e-6)`, `get_all_to_all_2d_trj_comparison(metric='hellingers')`, `get_all_to_all_trj_comparisons(metric='hellingers'\|'relative entropy')`, `compute_frac_helicity()`, `trj_pdfs()` / `ref_pdfs()`, `compute_series_of_histograms_along_axis()`, `compute_pdf()`, `get_degree_bins()`, cached wrappers `hellingers_distances()` / `fractional_helicity()`, and `quality_plot()`. The attribute `residue_indices` maps every column of every returned array back to 0-based chain residue indices.

Sources: [sssampling.py](soursop/sssampling.py#L210-L327), [sssampling.py](soursop/sssampling.py#L479-L496), [sssampling.py](soursop/sssampling.py#L1416-L1437), [sssampling.rst](docs/modules/sssampling.rst#L154-L164)

## Worked Workflow

A minimal four-replica assessment against the default EV reference requires three calls: construct, compute, plot. Trajectories are stacked internally, so every file must contain identical frame counts (or pass `truncate=True` for mid-run analysis):

```python
from soursop.sssampling import SamplingQuality

# 4 independent replicates, precomputed EV reference, reproducible resampling
sq = SamplingQuality(
    traj_list=['rep0.xtc', 'rep1.xtc', 'rep2.xtc', 'rep3.xtc'],
    top_file='topology.pdb',
    seed=42,
)

fh_vs_ev = sq.compute_dihedral_hellingers()          # (4, n_residues)
fh_vs_fh = sq.get_all_to_all_2d_trj_comparison()     # (C(4,2)=6, n_residues)
rel_e    = sq.compute_dihedral_rel_entropy()         # (2, 4, n_residues), nats

fig, axd = sq.quality_plot(save_dir='./figs')        # 4-panel PENGUIN figure
```

For user-supplied EV references (e.g., CAMPARI excluded-volume runs), pair the lists one-to-one: `SamplingQuality(traj_list=[...], reference_list=[...], top_file='top.pdb', ref_top='ev_top.pdb')`. Reading panel A together with panel B through the interpretation table above is the analytical core: *consistently elevated* A with *flat* B indicates local structure worth investigating with secondary-structure tools ([Secondary Structure: DSSP and BBSEG](9-secondary-structure-dssp-and-bbseg)), while *variable* A with *large* B identifies trapped subregions that need extended sampling. The test suite exercising this pipeline lives in `soursop/tests/test_sssampling.py` and `test_bugfixes_2_0_6_sampling.py`, which double as executable usage documentation (see [Testing and CI Practices](23-testing-and-ci-practices)).

Sources: [sssampling.py](soursop/sssampling.py#L316-L327), [sssampling.py](soursop/sssampling.py#L901-L930), [sssampling.rst](docs/modules/sssampling.rst#L100-L152)

## Relation to the Broader SOURSOP Workflow

Sampling convergence assessment is complementary to — not a substitute for — ensemble *reweighting*. PENGUIN tells you whether your raw ensemble is trustworthy per residue; if it is, downstream reweighting against experimental observables (BME, COPER, SAXS — see [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting), [COPER Ensemble Reweighting](16-coper-ensemble-reweighting), [SAXS Reweighting Workflow](17-saxs-reweighting-workflow)) operates on solid ground; if it is not, reweighting an under-sampled ensemble will manufacture precision that does not exist. The module's dependence on `SSTrajectory` for loading and on DSSP for helicity ties it directly into the core abstractions documented in [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj).
