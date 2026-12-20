

The `scripts/` directory is topo's **standalone trajectory-analysis library**: a collection of self-contained, notebook-derived scripts that compute the classic polymer and scattering observables — radius of gyration, end-to-end distance, mean-squared displacement, SAXS profiles, intermediate scattering functions, and entanglement lifetimes — directly from simulation output. Unlike the packaged `topo.analysis` module (covered by [Native Contact Q Analysis](25-native-contact-q-analysis) and [Mirror & Chirality Detection](26-mirror-and-chirality-detection)), these scripts are meant to be **edited and run in place** against your own trajectories, making them a practical starting point for custom post-processing.

Sources: [README.md](scripts/README.md#L1-L4), [\_\_init\_\_.py](topo/analysis/__init__.py#L1-L6)

## What This Library Is — and What It Is Not

The library's provenance is visible in its code style: cell markers such as `# In[9]` in `Rg_Ree.py` show these files originated as Jupyter notebooks exported to scripts. As a result, most of them hardcode their input trajectory filenames (e.g., `asyn.psf`, `asyn_equil.dcd`, `hcyp_prod.dcd`) and run their full analysis on import. Only two families — the PULCHRA backmapper and the entanglement-lifetime scripts — expose a command-line interface via `argparse` or `sys.argv`. The library is deliberately not installed with the package; it lives beside the source as a recipe book you fork per project.

Sources: [Rg_Ree.py](scripts/Rg_Ree.py#L1-L27), [Rg.py](scripts/Rg.py#L7), [get_lifetime_entanglement.py](scripts/entangled_lifetime/get_lifetime_entanglement.py#L19-L24), [pulchra_backmap_no_optimize.py](scripts/pulchra_backmap_no_optimize.py#L8-L15)

## Library Map at a Glance

Every analysis family consumes the same two artifacts topo produces — a PSF topology and a DCD trajectory — but routes them through different scientific-Python engines depending on the observable. The map below shows the five analysis families plus the adjacent structure-preparation utilities.

```mermaid
flowchart TB
    subgraph sim["topo simulation outputs"]
        PSF["*.psf topology"]
        DCD["*.dcd trajectory"]
    end
    subgraph lib["scripts/ analysis library"]
        RG["Compactness: Rg.py, Rg_Ree.py, analysis/*"]
        MSD["Dynamics: msd/cal_msd.py"]
        SAXS["Scattering: saxs/saxs.py, analysis/saxs profile.py"]
        ISF["Relaxation: Intermediate_scattering_function/*"]
        ENT["Persistence: entangled_lifetime/*"]
        PREP["Prep: center_protein.py, pulchra backmap, FASTA builders"]
    end
    subgraph stack["Scientific Python stack"]
        MDA["MDAnalysis"]
        MDT["mdtraj"]
        NUM["numba + scipy"]
    end
    PSF --> lib
    DCD --> lib
    RG --> MDT
    MSD --> MDA
    SAXS --> MDA
    SAXS --> NUM
    ISF --> MDA
    ENT --> MDA
    ENT --> NUM
    PREP --> MDA
    PREP --> MDT
```

The inventory table summarizes each family, its engine, interface style, and outputs:

| Script family | Observable | Engine | Interface | Key outputs |
|---|---|---|---|---|
| `Rg.py`, `Rg_Ree.py`, `analysis/cal_rg.py`, `analysis/compute_rg.py` | Rg, Ree distributions | mdtraj | edit-and-run | histogram plots, mean/std |
| `msd/cal_msd.py` | Mean-squared displacement | MDAnalysis + vendored `EinsteinMSD` | edit-and-run | log-log + linear plots |
| `saxs/saxs.py`, `analysis/saxs profile.py`, `plot_saxs.sh` | SAXS profile I(q)/I(0) | MDAnalysis + numba | edit-and-run + gnuplot | `saxs_sim.dat` |
| `Intermediate_scattering_function/*` | F<sub>k</sub>(t), stretched-exponential fit | MDAnalysis / MDToolbox (Julia) | edit-and-run | `result_New_sinc.dat`, fit plots |
| `entangled_lifetime/*` | Entanglement lifetime τ | MDAnalysis correlations + scipy | CLI (`sys.argv`) | `.log`, PNG plots |
| `center_protein.py`, `pulchra_backmap_no_optimize.py`, FASTA builders | trajectory centering, CG→all-atom backmap, structure building | MDAnalysis / mdtraj / PyRosetta / PeptideBuilder | edit-and-run / argparse | centered/rebuilt DCD, PDB |

Sources: [Rg_Ree.py](scripts/Rg_Ree.py#L16-L68), [cal_msd.py](scripts/msd/cal_msd.py#L13-L44), [saxs.py](scripts/saxs/saxs.py#L76-L93), [isf_standalone_using_sinc.py](scripts/Intermediate_scattering_function/isf_standalone_using_sinc.py#L28-L52), [get_lifetime_entanglement.py](scripts/entangled_lifetime/get_lifetime_entanglement.py#L81-L155), [pulchra_backmap_no_optimize.py](scripts/pulchra_backmap_no_optimize.py#L17-L46)

## Shared Conventions: The Edit-Then-Run Pattern

Before any script will run, you must edit its configuration block. Three conventions repeat across every family. **First**, inputs are hardcoded `md.load(...)` or `mda.Universe(...)` calls at the top of the file expecting CHARMM PSF + DCD pairs — topo's native output format. **Second**, equilibration is trimmed by frame slicing rather than configuration: `traj[1000:]` in `Rg_Ree.py`, `u.trajectory[1000:]` in `saxs.py`, and `MSD.run(start=10000)` in `cal_msd.py` all discard the initial transient. **Third**, physical constants live in the body of the script, not in config files — the table below collects the knobs you will most often need to touch.

| Script | Constant | Default | Meaning |
|---|---|---|---|
| `Rg.py` | `aa_masses` dict | 20 residue masses (Da) | residue masses for mass-weighted Rg |
| `Rg_Ree.py` | `traj[1000:]` | frame 1000 | equilibration trim |
| `msd/cal_msd.py` | `timestep` | `10` | ps between frames (must match your run) |
| `saxs/saxs.py` | `qs = np.arange(0, 0.501, 0.01)` | 51 q-points | q-range in Å⁻¹ |
| `saxs/saxs.py` | `u.trajectory[1000:]` | frame 1000 | equilibration trim |
| `isf_standalone_using_sinc.py` | `k_vec` | `1/7.2` | wave-vector magnitude (Å⁻¹) |
| `get_lifetime_entanglement.py` | `threshold` | `0.6` | entangled-state cutoff |
| `get_lifetime_entanglement.py` | `timestep` / `tau_max` | `10` ps / `500` frames | lag-time axis resolution |

> [!TIP]
> Watch the unit duality: mdtraj-based scripts (`Rg.py`, `Rg_Ree.py`) work in **nanometers** — the code comments `# unit in nm` — while the SAXS and ISF families work in **ångströms** (form-factor tables and `q` are in Å⁻¹). Mixing the two scales silently corrupts scattering intensities.

Sources: [Rg.py](scripts/Rg.py#L9-L26), [Rg_Ree.py](scripts/Rg_Ree.py#L52), [saxs.py](scripts/saxs/saxs.py#L64-L79), [cal_msd.py](scripts/msd/cal_msd.py#L15-L26), [isf_standalone_using_sinc.py](scripts/Intermediate_scattering_function/isf_standalone_using_sinc.py#L14), [get_lifetime_entanglement.py](scripts/entangled_lifetime/get_lifetime_entanglement.py#L29-L32)

## Radius of Gyration and End-to-End Distance

The compactness family exists in four variants that share one core idiom: build a per-residue mass array from a hardcoded 20-amino-acid table, then delegate to `md.compute_rg(traj, masses)`. The minimal variant `compute_rg.py` loads a trajectory, computes Rg, and draws its histogram. The richest variant, `Rg_Ree.py`, adds a hand-rolled `compute_Ree()` that measures the first-to-last-residue distance per frame via `np.linalg.norm(coord2 - coord1)`, then renders a joint density plot of Rg versus Ree — the standard compaction diagnostic for disordered and folded chains alike. `analysis/cal_rg.py` merges both views (Rg histogram plus the 2D Rg–Ree map) into a single figure, making it the best template to copy for a new system.

Sources: [Rg.py](scripts/Rg.py#L17-L26), [compute_rg.py](scripts/analysis/compute_rg.py#L5-L23), [Rg_Ree.py](scripts/Rg_Ree.py#L16-L68), [cal_rg.py](scripts/analysis/cal_rg.py#L26-L47)

## Mean Squared Displacement

The MSD workflow pairs a runnable driver with a reference implementation. The driver, `msd/cal_msd.py`, instantiates MDAnalysis's `EinsteinMSD` analyzer with `select='all'`, `msd_type='xyz'`, and FFT acceleration, runs it from frame 10000, and renders the resulting timeseries twice — log–log (for extracting the diffusion scaling exponent) and linear — at 600 dpi. The lag-time axis is constructed as `np.arange(nframes) * timestep`, so the hardcoded `timestep = 10` (ps) must match your trajectory's actual frame interval.

> [!TIP]
> `scripts/msd.py` is a **vendored copy of MDAnalysis's `EinsteinMSD` source**, kept for reference — its internal imports (`from .base import AnalysisBase`, `from ..core import groups`) only resolve inside MDAnalysis's own package tree, so it cannot be run or imported in place. The driver correctly bypasses it by importing `MDAnalysis.analysis.msd` directly.

Sources: [cal_msd.py](scripts/msd/cal_msd.py#L2-L44), [msd.py](scripts/msd.py#L1-L65), [msd.py](scripts/msd.py#L124-L157)

## SAXS Profile from CG Trajectories

The SAXS family computes a one-bead small-angle scattering profile via a Debye-style double sum, with residue-specific form factors taken from Tong, Yang & Lu (*J. Appl. Crystallogr.* **49**, 1148–1161, 2016) as cited in the module docstring. The pipeline is identical in both `saxs/saxs.py` (which writes a machine-readable `saxs_sim.dat`) and `analysis/saxs profile.py` (which additionally overlays experimental data such as the bundled `async.dat` Lindorff reference):

```mermaid
flowchart TD
    A["Load PSF + DCD via MDAnalysis Universe"] --> B["Select protein atoms"]
    B --> C["Expand form-factor table into 51 x N matrix"]
    C --> D{"More frames?"}
    D -- "yes" --> E["Pairwise distance matrix (numba @njit)"]
    E --> F["Debye sum: form-factor product x sinc(qd)"]
    F --> G["Normalize I(q) by I(0)"]
    G --> H["Accumulate per-frame profile"]
    H --> D
    D -- "no" --> I["Average over frames"]
    I --> J["Write saxs_sim.dat"]
    J --> K["plot_saxs.sh: gnuplot overlay of experiment"]
```

The performance-critical inner kernel `get_I` is JIT-compiled with `numba.njit(fastmath=True)`; at q = 0 it evaluates the pure form-factor product, and at q > 0 it applies the sinc interpolation factor `sin(qd)/(qd)` over all atom pairs. Form-factor data is read from a 51-row table — `table_edm_COE_1bead.dat` ships in `scripts/saxs/`, while the CA-variant `table_edm_CA_1bead.dat` is referenced by the notebook variant. The final comparison step is a five-line gnuplot script, `plot_saxs.sh`, plotting experimental points against the simulated curve.

Sources: [saxs.py](scripts/saxs/saxs.py#L1-L41), [saxs.py](scripts/saxs/saxs.py#L44-L73), [saxs profile.py](scripts/analysis/saxs profile.py#L27-L97), [plot_saxs.sh](scripts/plot_saxs.sh#L1-L5)

## Intermediate Scattering Function and Stretched-Exponential Fitting

The ISF family measures self intermediate scattering function F<sub>k</sub>(t) — the quantity whose decay time characterizes structural relaxation. `isf_standalone_using_sinc.py` loads all frame positions into one array, then for each lag computes displacement vectors, scales them by `k_vec = 1/7.2` Å⁻¹, and averages `np.sinc(dr·k/π)` (which implements sin(x)/x with safe zero handling). Results are written to `result_New_sinc.dat` and plotted on a log-x axis. A Julia twin, `isf.jl`, implements the same algorithm with MDToolbox and threaded loops — but its header comment records the verdict that the Python version is faster.

Fitting is split across two scripts targeting different upstream files: `stretch_fit.py` fits `result.dat` with the partially fixed law `exp(-(t/7)^B)` (one free parameter, β), while `stretch_fit2.py` fits the Python ISF output `result_New_sinc.dat` with the full two-parameter stretched exponential `exp(-(t/τ_α)^β)`, reporting R², β, and τ<sub>α</sub> in the plot legend. Both use `scipy.optimize.curve_fit` with the shared STIX/Arial matplotlib style block.

Sources: [isf_standalone_using_sinc.py](scripts/Intermediate_scattering_function/isf_standalone_using_sinc.py#L10-L52), [isf.jl](scripts/Intermediate_scattering_function/isf.jl#L2-L43), [stretch_fit.py](scripts/Intermediate_scattering_function/stretch_fit.py#L33-L68), [stretch_fit2.py](scripts/Intermediate_scattering_function/stretch_fit2.py#L33-L73)

## Entanglement Lifetime Analysis

The entanglement family converts a per-frame entanglement metric into a persistence time via autocorrelation — the only family with a genuine CLI (`python get_lifetime_entanglement.py <input>`). The workflow in `get_lifetime_entanglement.py` proceeds in three stages: binarize column 5 of the input file at `threshold = 0.6` into entangled/not states; compute the autocorrelation out to `tau_max = 500` frames and fit a **biexponential** `C(τ) = A·exp(-t/τ₁) + B·exp(-t/τ₂)` with positivity bounds, integrating the fit (`A·τ₁ + B·τ₂`) into a lifetime in ps; then re-run the correlation after `correct_intermittency` filtering — which forgives brief disentanglement episodes shorter than the fitted lag — and refit to obtain a corrected lifetime. Both raw and corrected plots plus a parameter log are saved. The companion `get_lifetime_entanglement_multi_intermittencies.py` sweeps a fixed ladder of intermittency values `[0, 1, 5, 10, 30, 50, 100]` onto a single figure, letting you judge how sensitive the lifetime is to noise in the entanglement calling.

Sources: [get_lifetime_entanglement.py](scripts/entangled_lifetime/get_lifetime_entanglement.py#L19-L96), [get_lifetime_entanglement.py](scripts/entangled_lifetime/get_lifetime_entanglement.py#L119-L156), [get_lifetime_entanglement_multi_intermittencies.py](scripts/entangled_lifetime/get_lifetime_entanglement_multi_intermittencies.py#L86-L120)

## Structure Preparation Utilities

Three utility groups support analysis by preparing trajectories and inputs. `analysis/center_protein.py` applies MDAnalysis's `center_in_box` transformation to an entire trajectory and rewrites it as `centered.dcd` — the standard pre-step before scattering or distance-based analyses. `pulchra_backmap_no_optimize.py` is the argparse-driven bridge from topo's Cα model back to all-atom: for each selected frame it writes a temporary PDB, shells out to the PULCHRA binary, loads the `frame.rebuilt.pdb` result, and reassembles a full all-atom DCD. That binary is not assumed present — `scripts/install_deps.sh` builds STRIDE and PULCHRA in a fallback cascade (upstream tarball → GitHub mirror → binary vendored under `assets/`), and the header documents the same resolution order topo uses at runtime (`$TOPO_PULCHRA` → `$PATH` → `topo/bin`). Finally, the FASTA builders create starting structures: `build_pdb_from_fasta.py` uses PyRosetta to emit an extended chain (the docstring notes AMBER tools fail beyond ~200 residues), while `generate_structure_from_fasta/generate_structure.py` uses PeptideBuilder plus an MDAnalysis `tile_universe()` helper to generate the multi-chain systems needed for LLPS studies.

Sources: [center_protein.py](scripts/analysis/center_protein.py#L1-L18), [pulchra_backmap_no_optimize.py](scripts/pulchra_backmap_no_optimize.py#L17-L46), [install_deps.sh](scripts/install_deps.sh#L1-L25), [install_deps.sh](scripts/install_deps.sh#L127-L143), [build_pdb_from_fasta.py](scripts/build_pdb_from_fasta.py#L1-L13), [generate_structure.py](scripts/generate_structure_from_fasta/generate_structure.py#L1-L52), [generate_structure.py](scripts/generate_structure_from_fasta/generate_structure.py#L106-L131)

## Scripts vs. Packaged Analysis: Choosing the Right Tool

The repository deliberately maintains two analysis layers. The `topo.analysis` package is a versioned, importable API with a narrow scope — its docstring states it "currently provides native-contact order parameters (Q), per domain and per interface," with mirror/chirality tools alongside; future order parameters are slated to migrate there. The `scripts/` library is the opposite: broad in observables, informal in engineering. Use the decision table below to route a task.

| Dimension | `scripts/` library | `topo.analysis` package |
|---|---|---|
| Scope | Rg/Ree, MSD, SAXS, ISF, entanglement, prep | Q, mirror RMSD, chirality |
| Interface | edit-and-run scripts; two CLIs | importable Python functions |
| Input wiring | hardcoded PSF/DCD paths | topo-native inputs (domains, STRIDE data) |
| Dependencies | MDAnalysis, mdtraj, numba, scipy, PyRosetta | topo package internals |
| Best for | one-off project analyses, method prototyping | reproducible pipelines inside workflows |

If you need Q-fraction or chirality checks, go packaged; if you need a SAXS curve or an entanglement lifetime, copy a script, edit its header block, and run. When you find yourself reusing a script across projects, that is the signal to promote it into `topo.analysis` — exactly the evolution path its docstring anticipates.

Sources: [\_\_init\_\_.py](topo/analysis/__init__.py#L1-L36), [Rg.py](scripts/Rg.py#L1-L27), [saxs.py](scripts/saxs/saxs.py#L1-L94)

## Next Steps

To see the packaged counterparts of this library in action, continue with [Native Contact Q Analysis](25-native-contact-q-analysis) and [Mirror & Chirality Detection](26-mirror-and-chirality-detection), which document the `topo.analysis` API proper. If your trajectories come from replica-exchange runs, [Replica Exchange Examples](28-replica-exchange-examples) shows how notebooks like `examples/parallel_tempering_openmmtools/analyze.ipynb` chain into these analysis patterns. To wrap script-based post-processing into your own driver code, see [Python API Usage](30-python-api-usage), and for the raw file layout these scripts consume, consult [Outputs & Log Files](5-outputs-and-log-files).
