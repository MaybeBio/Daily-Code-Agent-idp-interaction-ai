

This page documents how the `topo` repository calibrates intrinsically-disordered-region (IDR) energetics against small-angle X-ray scattering (SAXS) observables. The core problem: IDRs have no native structure, so a Gō-like framework cannot derive their attraction parameters from a PDB the way it does for folded domains. SAXS supplies the missing ground truth — an ensemble-averaged chain size (Rg) and, at higher resolution, a full I(q) profile — which the repository's scan infrastructure maps onto IDR well-depth parameters. We cover the measurement instruments (Rg and Debye-form-factor SAXS pipelines), the parameter space they calibrate (`idr_scale`, `eps_gen_kj`, `eps_ev_kj`), the results of the calibration campaign on 24 fully-disordered proteins, and the documented equilibration constraints that bound the conclusions.

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L7-L10), [spec.md](/openspec/specs/intrinsically-disordered-regions/spec.md#L1-L15)

## Why SAXS Is the Calibration Target

The IDR energy model replaces structure-derived energetics with sequence-based ones, so its free parameters have no *a priori* values — they must be fitted to experiment. The calibration objective is stated explicitly in the working log: "Find IDR energy parameters so simulated Rg matches SAXS Rg for 24 IDPs," where every disordered pair receives a 12-10-6/Ashbaugh-Hatch well at the sum-rule collision distance. Two complementary observables serve this purpose. **Rg** (radius of gyration) is a single scalar per trajectory capturing global compaction — cheap to compute, ideal for parameter scans over dozens of proteins. The **full I(q) profile** from 0 to 0.5 Å⁻¹ captures shape information beyond the second moment (elongation, multi-lobe structure), used to validate a chosen parameter point rather than to drive the scan. This split — scalar objective for optimization, full profile for validation — is the standard pattern in IDR force-field calibration (SOP-IDP, HPS) and is mirrored directly in the repository's script layout.

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L7-L10), [cal_rg.py](/scripts/analysis/cal_rg.py#L29-L31), [saxs.py](/scripts/saxs/saxs.py#L75-L94)

The end-to-end calibration loop connects simulation parameters to experimental observables through two parallel measurement tracks:

```mermaid
flowchart LR
    A["domain.yaml<br/>idr_scale / eps_gen_kj"] --> B["apply_disorder()<br/>topo/utils/nonbonded.py"]
    B --> C["MD trajectory<br/>(.psf + .dcd)"]
    C --> D["Rg track<br/>cal_rg.py (mdtraj)"]
    C --> E["SAXS track<br/>saxs.py (Debye + form factors)"]
    D --> F["Rg_sim vs Rg_exp<br/>24 IDPs"]
    E --> G["I(q)_sim vs I(q)_exp<br/>I(q)/I(0) overlay"]
    F --> H["Parameter adjustment<br/>(scan / interpolate)"]
    G --> H
    H --> A
```

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L11-L30), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L137-L170)

## Measurement Instrument 1: Trajectory Rg

The Rg instrument lives in `scripts/analysis/cal_rg.py`. It loads a CG trajectory with `mdtraj` and computes the radius of gyration using **explicit per-residue masses** rather than uniform weighting — a dict maps each of the 20 three-letter codes to its residue mass in Dalons (ALA 71.08, ARG 156.20, … TRP 186.20), and masses are assigned per residue in sequence order before calling `md.compute_rg(traj, masses)`. Mass weighting matters here: CG Cα beads otherwise bias Rg toward heavy-aromatic-rich segments. The same script computes **Ree** (end-to-end distance) directly from the first and last residue coordinates, producing an Rg×Ree joint 2D histogram — this joint distribution is a conformational fingerprint that distinguishes a random-coil ensemble (diagonal correlation) from compact-globule or artificially-extended ensembles that share the same mean Rg.

Sources: [cal_rg.py](/scripts/analysis/cal_rg.py#L7-L21), [cal_rg.py](/scripts/analysis/cal_rg.py#L29-L48)

## Measurement Instrument 2: Debye-Form-Factor SAXS Profiles

The full-profile instrument, `scripts/saxs/saxs.py` (and its sibling `scripts/analysis/saxs profile.py`), computes I(q) from trajectory frames using the **Debye formula with CG residue form factors** taken from Tong, Yang & Lu, *J. Appl. Crystallogr.* 49, 1148–1161 (2016) — the header cites this optimization of amino-acid form factors for single-bead protein structures. Per-residue, q-dependent form factors are loaded from `scripts/saxs/table_edm_COE_1bead.dat`: a table of **51 q-points** (q = 0, 0.01, 0.02, … 0.50 Å⁻¹) × 20 amino-acid columns plus a `q` column, converted into a `(51, n_atoms)` NumPy array indexed by residue name. The q-grid resolution of 0.01 Å⁻¹ therefore bounds the smallest resolvable structural feature to ~2π/q_max ≈ 12.6 Å.

Sources: [saxs.py](/scripts/saxs/saxs.py#L1-L15), [saxs.py](/scripts/saxs/saxs.py#L31-L43), [table_edm_COE_1bead.dat](/scripts/saxs/table_edm_COE_1bead.dat#L1-L51)

The intensity kernel is a numba-`njit` pair sum implementing the orientationally-averaged Debye equation:

$$I(q) = \sum_{i}\sum_{j \neq i} f_i(q)\, f_j(q)\, \frac{\sin(q r_{ij})}{q r_{ij}}$$

where fᵢ(q) is the per-residue form factor at that q and rᵢⱼ the Cα–Cα distance. At q = 0 the sinc term is exactly 1 (branch handled separately in `get_I`), giving I(0) = (Σfᵢ)². Every frame's profile is normalized as **I(q)/I(0)** before averaging — this eliminates absolute-scale ambiguity between the CG form factors and experimental intensity calibration, and is also the normalization the comparison scripts apply to experiment. Pair distances are built as a full N×N distance matrix via an `itertools.product` outer product, then reduced by `np.linalg.norm` along the pair axis; the whole per-frame cost is O(N²) with a numba fast-math inner loop.

Sources: [saxs.py](/scripts/saxs/saxs.py#L45-L73)

The trajectory driver skips the first 1000 frames (equilibration guard), accumulates one normalized profile per frame, reports wall-clock time via a `#REPORT:` line, and writes a two-column `saxs_sim.dat` (q, ⟨I(q)/I(0)⟩). Two comparison paths exist: `scripts/plot_saxs.sh` overlays `saxs_sim.dat` against an experimental CSV in gnuplot (rescaling experimental q by ÷10 for unit compatibility — the experimental file is in nm⁻¹ while the simulation profile is in Å⁻¹), and `scripts/analysis/saxs profile.py` embeds the same pipeline with a matplotlib overlay against Lindorff-style experimental data normalized by its own I(0). Note the sibling script loads `table_edm_CA_1bead.dat` as the primary form-factor table with `table_edm_COE_1bead.dat` commented as an alternative — two published CG form-factor sets are available for cross-checking.

Sources: [saxs.py](/scripts/saxs/saxs.py#L75-L94), [plot_saxs.sh](/scripts/plot_saxs.sh#L1-L5), [saxs profile.py](/scripts/analysis/saxs profile.py#L80-L98)

> [!TIP]
> The experimental-data unit mismatch is a silent calibration trap: `plot_saxs.sh` multiplies experimental q by 0.1 (`u ($1)/10`), meaning the experiment file is nm⁻¹ and the simulation grid Å⁻¹. When writing your own comparison scripts, normalize q units *before* interpolating profiles, or the fitted ε will absorb the factor-of-ten as a systematic profile shift.

## The Parameter Space Being Calibrated

The parameters under calibration live in `apply_disorder()` (`topo/utils/nonbonded.py`), which runs at the end of the folded non-bonded build and overwrites — in place — only pairs touching a disordered residue. Three pair classes result: **folded–folded** (untouched Karanicolas-Brooks Go wells), **IDR–IDR**, and **IDR–folded**. The current energy line for every IDR-involving pair is:

```python
eps_ij[involves_dis] = np.maximum(
    NON_NATIVE_KJ, idr_scale * ss_interaction_energy[involves_dis])
```

where `ss_interaction_energy` is the raw per-pair Blokker-Thirumalai-style (BT) sequence energy with the 0.6 shift and kcal→kJ conversion already applied. Geometry is decoupled from energy: IDR residue radii are replaced by **transferable per-amino-acid values** from `IDR_RMIN_2_NM` (structure-derived K-B radii are meaningless for a disordered chain), wells are positioned at the plain sum rule `Rmin/2_i + Rmin/2_j`, and the `max(NON_NATIVE_KJ, …)` floor guarantees self-avoidance even at zero attraction. Which force evaluates each pair is decided by the caller: folded–folded pairs go to the 12-10-6 kernel, every IDR-involving pair to the **Ashbaugh-Hatch 12-6** (`system.addIDRNonBondedForce`), where `sigma = 2^(-1/6)·R_ij` recovers the van der Waals sum inside the force expression itself.

Sources: [nonbonded.py](/topo/utils/nonbonded.py#L968-L996), [nonbonded.py](/topo/utils/nonbonded.py#L1028-L1067)

The YAML-facing knobs are parsed from the optional `disordered:` section of `domain.yaml` by `read_yaml_config()`: `residues` (required), `idr_scale` (the sequence-specific well-depth scale, default `DEFAULT_IDR_SCALE = 0.10`), and `eps_ev_kj` (the Ashbaugh-Hatch repulsive-core strength, default `DEFAULT_EPS_EV_KJ = 0.8368` kJ/mol, independent of well depth). Disordered residues silently win over domain membership (logged as `[info]`), and IDR pairs always use `nscale = 1.0` — they are deliberately excluded from the folding-stability ladder, which is why this page and the nscale-optimizer calibration ([nscale Ladder Optimizer](17-nscale-ladder-optimizer)) are separate campaigns.

Sources: [nonbonded.py](/topo/utils/nonbonded.py#L706-L713), [nonbonded.py](/topo/utils/nonbonded.py#L830-L848), [spec.md](/openspec/specs/intrinsically-disordered-regions/spec.md#L20-L28)

| Parameter | Role | Default (code) | Default (spec target) | Physical meaning |
|---|---|---|---|---|
| `idr_scale` | Scales sequence-specific BT term \|w−0.6\|·KCAL_TO_KJ | 0.10 | 1.0 | Amino-acid-pair attraction specificity |
| `eps_gen_kj` | Additive sequence-independent cohesion | — (planned) | 2.25 kJ/mol | Generic hydrophobic baseline / solvent-quality dial |
| `eps_ev_kj` | Ashbaugh-Hatch repulsive core | 0.8368 kJ/mol | 0.8368 kJ/mol | Excluded-volume stiffness, independent of attraction |
| `NON_NATIVE_KJ` | Well-depth floor | constant | constant | Self-avoidance guarantee |

Sources: [nonbonded.py](/topo/utils/nonbonded.py#L835-L840), [spec.md](/openspec/specs/intrinsically-disordered-regions/spec.md#L148-L200), [nonbonded.py](/topo/utils/nonbonded.py#L1066-L1067)

## The Calibration Campaign: Scan Architecture and Findings

The campaign ran in a gitignored sandbox (`sandbox/Tune_idr_scale/`) as a series of parameter scans over 24 fully-disordered proteins, with experimental ground truth in `exp_data.csv` and a reference comparison against HPS-Urry in `hps_urry.csv`. The **α-scan** (first axis) varied `idr_scale` ∈ {0, 0.03, 0.06, 0.15, 0.30, 0.50, 1, 2, 3} from folded starts over 90 ns and exposed a decisive failure mode of the single-knob model: Rg(α) *increases* up to α ≈ 0.3–0.5 (strengthening shallow BT wells stiffens excluded volume faster than it attracts) before a collapse branch sets in near ~1 kBT per well — and critically, the per-protein turnover points **cross**: at α = 2 hCyp is still +32% over-expanded while IN is already −22% over-collapsed. No single global α fits compact and expanded chains simultaneously; the best full-set point was α = 0 (pure self-avoidance) at **RMS 33%** fractional error.

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L11-L16), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L31-L44)

This motivated the two-parameter design, benchmarked against three references. The **SOP-IDP model** (Baul, Chakraborty, Mugnai, Straub & Thirumalai, *JPCB* 2019) reproduces SAXS Rg for the same 24 IDPs with a three-channel energy — BB 0.20, BS 0.41, SS 0.30 kBT with an SS shift of 0.7 — and since `topo` collapses all interactions onto a single Cα bead sharing one radial form, SOP-IDP's generic BB+BS channels can be *lumped into one additive constant* on that bead: `eps_gen_kj`, added flat to every IDR-IDR well (`max(NON_NATIVE_KJ, eps_gen_kj + idr_scale·ss)`) while keeping the O'Brien convention's 0.6 shift. The **eps_gen scan** then fixed `idr_scale = 1.0` and varied `eps_gen_kj` ∈ {0, 2.51, 3.77, 5.02} kJ/mol from extended starts over 40 ns — and returned RMS 43–48% at every value, apparently showing no compaction.

Sources: [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L45-L87), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L1-L13)

| Model | Channels | SS strength | Generic cohesion | SS shift | Verdict vs topo |
|---|---|---|---|---|---|
| O'Brien Cα-SCM (generic-bt) | SS only on Cα | 0.03·\|w−0.6\| | none | 0.6 | Faithful port; topo's SS term origin |
| SOP-IDP (Thirumalai) | BB + BS + SS on 2 beads | 0.30 kBT | 0.61 kBT (BB+BS) | 0.7 | Architectural template for `eps_gen_kj` |
| HPS-Urry | separate channels | — | — | — | RMS 29%, slope 0.54 (range-compressing) |
| topo (α-scan best) | SS only | α·\|w−0.6\| | none | 0.6 | RMS 33% at α=0; turnovers cross |

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L17-L23), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L45-L62)

> [!TIP]
> The eps_gen scan's flat result is *not* a model verdict — it is a sampling verdict. The implementation was verified correct (every IDR-IDR well deepened by exactly +eps_gen_kj, ~1→3 kBT), but canonical MD does not equilibrate Rg for chains with N ≳ 100: trajectories hop between compact and expanded basins (hCyp escaped a 2.7 nm compact basin into ~4 nm at ~18 ns), and even the 90 ns α=0 baseline swings 4↔7 nm for K19/osteopontin. Only small chains (Histatin, N=24) converge. This equilibration limit is an *accepted constraint* (enhanced sampling was ruled out of scope), so large-chain Rg is used qualitatively and conclusions lean on small chains and the fast folded→coil regime.

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L24-L30), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L5-L13)

The scans also surfaced an infrastructure bug that corrupted the deep-well regime: the minimizer in `topo/core/system.py` (`checkLargeForces`) decremented its force-tolerance loop by float subtraction (10 → … → 0.1) and then compared with `== 0.1`, which floating-point arithmetic never satisfies — so any stiff CG IDP with deep wells spun the minimization forever. The fix breaks at the tolerance floor (residual force above threshold with converged energy is benign; the thermostat relaxes it) and prints `[EM]` progress each iteration. This, not the folded-start overlap, was the true cause of the α = 2–3 scan "hangs." The current prioritized refinement is a **combining-rule experiment**: `topo` places wells at `Rmin_2_i + Rmin_2_j` while O'Brien's generic-bt uses `(Rmin_2_i + Rmin_2_j)/2^(1/6)` — an ~11% tighter contact (mean 0.639 → 0.569 nm for hCyp) that systematically compacts chains and could remove the ~+1.2 nm over-expansion offset, testable as a one-line change isolated in a fresh `scan2d_rvdw/` directory and judged primarily on the small, cleanly-equilibrating chains.

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L31-L58), [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L39-L44)

## Calibration Status and Recorded Defaults

The formal specification records the campaign's target outcome as a contract: the two-parameter model with **`idr_scale = 1.0` and `eps_gen_kj = 2.25`** as defaults, with an explicit calibration note — "Default values were determined by comparing simulated Rg to SAXS measurements on 24 fully-disordered proteins. At these defaults, the RMS fractional Rg error is ~33% with a slope of 0.71 (Pearson r ≈ 0.79)." Note the code-archaeology caveat when reading these sources together: the working log (`review/IDR_TUNING_STATUS.md`) documents the eps_gen scan as *inconclusive under the equilibration constraint*, while the spec's calibration note records the fitted defaults and their achieved statistics — and the `apply_disorder` energy line currently in `topo/utils/nonbonded.py` still carries the single-knob `idr_scale`-only form. The spec is the design contract (including `test_idr.py::test_eps_gen_additive` coverage); verify against the actual source line before quoting defaults in derived work.

Sources: [spec.md](/openspec/specs/intrinsically-disordered-regions/spec.md#L148-L200), [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L31-L38), [nonbonded.py](/topo/utils/nonbonded.py#L1066-L1067)

The spec also pins the interpretation of the knobs in a way that matters for calibration intuition: the name `idr_scale` is historical and its compaction effect is **counterintuitive** — raising it stiffens excluded-volume rather than softening it, because the BT well is shallow (~0.2 kJ/mol at default) and strengthening it increases repulsion relative to attraction until the deep-well collapse branch takes over. `eps_gen_kj`, by contrast, is designed as a *monotone-decreasing solvent-quality dial*: from the α-scan baseline the chains are over-expanded at `eps_gen_kj = 0`, so Rg should fall monotonically as the generic cohesion rises — the well-behaved axis the α-scan lacked, with polyampholytes flagged as the over-collapse watch-list. The 12-10-6 deep wells additionally carry a repulsive shoulder at ~1.4·R scaling with ε (~0.4 kBT/pair at eps_gen = 5), which creates a cooperative-contact barrier explaining the start-dependent hysteresis (folded-start runs collapse; extended-start runs escape to the entropic expanded basin).

Sources: [spec.md](/openspec/specs/intrinsically-disordered-regions/spec.md#L160-L175), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L137-L170), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L172-L200)

## Running a Calibration Point Yourself

A single calibration point executes as a five-stage loop; the scan infrastructure is a trivial fan-out of it. Steps follow the documented sandbox conventions — one directory per parameter point, `domain.yaml` carrying the point's knobs, and analysis against the experimental CSVs:

```mermaid
flowchart TD
    S1["1. Parameterize<br/>domain.yaml disordered: section<br/>idr_scale / eps_gen_kj / eps_ev_kj"] --> S2["2. Build & minimize<br/>extended start for deep wells<br/>(avoids 12-10-6 shoulder trap)"]
    S2 --> S3["3. Run canonical MD<br/>~40-90 ns; check Rg(t) stationarity"]
    S3 --> S4{"Equilibrated?<br/>small chains: yes<br/>N>=100: caveat"}
    S4 -- yes --> S5a["4a. Rg via cal_rg.py<br/>mass-weighted, + Ree joint hist"]
    S4 -- no --> S5b["Treat qualitatively;<br/>lean on small-chain subset"]
    S5a --> S6["5. Compare vs exp_data.csv<br/>RMS frac dev, slope, Pearson r"]
    S5b --> S6
    S6 -- optional --> S7["SAXS profile via saxs.py<br/>I(q)/I(0) overlay vs experiment"]
    S7 --> S8["Adjust point; re-enter loop"]
    S6 --> S8
```

Sources: [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L11-L30), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L137-L170)

Three operational rules from the campaign logs transfer directly. First, **start extended for deep wells**: folded PDBs have beads closer than the collision distance, and at deep wells (~2–5 kBT) the initial (R/r)¹² forces choke the minimizer even post-fix — extended starts plus throttled concurrency are the documented mitigation. Second, **isolate geometry from sampling**: when testing combining-rule changes, read the effect primarily on Histatin, IN, ACTR, and Protein-L, the chains that equilibrate cleanly, so the geometric effect is not confounded by the non-equilibrium caveat. Third, **reuse baselines structurally**: `(idr_scale = 1.0, eps_gen_kj = 0)` is exactly the existing `a1.00` run set, so new scans symlink to it rather than recompute — keeping every axis's baseline reproducible and byte-identical.

Sources: [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L172-L200), [IDR_TUNING_STATUS.md](/review/IDR_TUNING_STATUS.md#L46-L58), [IDR_EPS_GEN_PLAN.md](/review/IDR_EPS_GEN_PLAN.md#L155-L170)

## Where This Fits in the Documentation

For the force-model details behind `apply_disorder` (pair classes, radii transferability, the Ashbaugh-Hatch form), see [Intrinsically Disordered Regions](15-intrinsically-disordered-regions); for how the folded-domain counterpart of parameter fitting works (the nscale ladder, deliberately orthogonal to IDR fitting), see [nscale Ladder Optimizer](17-nscale-ladder-optimizer) and [Q-Based Stability Scoring](18-q-based-stability-scoring); for the broader trajectory-analysis toolkit that includes the scripts on this page, see [Analysis Script Library](27-analysis-script-library); and for the mixed folded/IDR tutorial that exercises a `disordered:` section end-to-end, see [Tutorial Roadmap](4-tutorial-roadmap)'s A7 entry.
