

The fraction of native contacts — **Q** — is the standard folding observable for a structure-based (Gō-like) model: a dimensionless number between 0 (fully unfolded) and 1 (fully folded) that tells you, frame by frame, how native-like each conformation is. TOPO ships this scorer as `topo.analysis.native_contacts`, a single module that reports Q for the whole protein, for every domain, and for every domain–domain interface declared in your `domain.yaml`. It exists in two forms: a ready-made command-line tool for post-simulation analysis, and a small Python API that is consumed verbatim by the nscale optimizer — meaning the number you see in your Q.csv is exactly the number the optimizer uses to decide stability. This page explains what Q measures, how the module computes it, how to drive it from the CLI and from Python, and how it differs from the force field's own contact set.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L1-L32), [native_contacts.rst](docs/usage/native_contacts.rst#L1-L14)

## What Q Measures

A **native contact** is a pair of residues (i, j) that are close together in the folded reference structure; Q is the fraction of those pairs that are still close in a given simulation frame:

Q(frame) = (1 / N_native) · Σ Θ(τ · d_native(i,j) − d(i,j))

where Θ is the step function (1 if the contact is *formed*, else 0), d_native is the reference Cα–Cα distance of the contact, d is the instantaneous Cα–Cα distance, and τ is a tolerance factor (default 1.2) that permits a modest amount of stretch. Computation proceeds in two stages. **Stage 1** defines the native-contact set once from the all-atom reference: residues i and j are native partners when they are more than `local_separation` residues apart in sequence (|i−j| > 3 by default) *and* at least one heavy-atom pair — one atom per residue — lies within `cutoff` (4.5 Å by default); the reference Cα–Cα distance of each surviving pair is stored. **Stage 2** scores each coarse-grained frame: a contact counts as formed when d(i,j) ≤ τ · d_native, i.e. the Cα–Cα distance is within 20% of its native value, and Q is simply the formed count divided by the group's contact total. A group with no native contacts at all (e.g. two domains that never touch in the reference) yields Q = NaN rather than 0, a distinction that matters downstream.

Sources: [native_contacts.rst](docs/usage/native_contacts.rst#L17-L60), [native_contacts.py](topo/analysis/native_contacts.py#L241-L251)

## Architecture: Two Stages, Two Consumers

The module is deliberately split so that the expensive reference-side work happens once and the per-frame work is a cheap vectorized comparison. The CLI driver and the optimizer's `Scorer` class both call the same four library functions, which guarantees identical scoring semantics between interactive analysis and automated optimization:

```mermaid
flowchart LR
    subgraph Stage1 ["Stage 1 - Reference geometry (run once)"]
        A["All-atom reference PDB"] --> B["Heavy-atom pairs within cutoff 4.5 A"]
        C["domain.yaml"] --> D["Residue sets per domain / interface"]
        B --> E["Native-contact pairs (i,j) + native CA-CA distances"]
        D --> E
    end
    subgraph Stage2 ["Stage 2 - Per-frame scoring (cheap)"]
        F["CG trajectory PSF + DCD"] --> G["CA positions per frame"]
        E --> H["formed: d_CG <= tolerance x d_native"]
        G --> H
        H --> I["Q per group = formed / N_native"]
        I --> J["Q.csv - one row per frame"]
    end
    Stage1 --> Stage2
```

The same functions serve two entry points — the standalone command and the optimizer's library usage — with MDAnalysis providing all I/O and distance machinery underneath:

```mermaid
flowchart TD
    CLI["CLI: python -m topo.analysis.native_contacts"] --> MAIN["main() driver: validation + unit setup + frame loop"]
    OPT["nscale optimizer: Scorer class"] --> API
    MAIN --> API["Library API: load_domains / reference_residue_geometry / build_native_contacts / fraction_native_contacts"]
    API --> MDA["MDAnalysis: Universe, self_capped_distance"]
    MAIN --> OUT1["Q.csv + console summary"]
    OPT --> OUT2["round_N/traj/Q_k.csv per trajectory"]
```

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L254-L296), [__init__.py](topo/analysis/__init__.py#L8-L36), [optimize.py](topo/optimize/optimize.py#L252-L255)

## Stage 1 — Building the Native-Contact List

`build_native_contacts` turns the all-atom reference into a `(pairs, native_dist)` pair for one scoring group. It first runs MDAnalysis' `self_capped_distance` over all reference heavy (non-hydrogen) atoms to collect every atom pair within the cutoff in a single neighbor-search pass, then applies three filters in sequence. The **sequence-separation filter** keeps only pairs with |i−j| > `local_separation`, which simultaneously removes intra-residue atom pairs. The **group-membership filter** interprets the `(group1, group2)` argument convention: `(None, None)` keeps everything (whole protein), `(set, None)` keeps pairs where *both* residues belong to one domain (intra-domain), and `(set, set)` keeps pairs with one residue in each of two domains (interface) — note the symmetric `(i∈g1 ∧ j∈g2) ∨ (i∈g2 ∧ j∈g1)` test. Finally, atom-level hits are **collapsed to unique residue-level contacts** via `np.unique` on the ordered (min, max) residue pair, and any pair touching a disordered (IDR) residue is dropped so IDR beads never sit in the Q denominator — mirroring the energy path where IDR pairs carry no native contact. The stored `native_dist` array is the reference Cα–Cα distance of each contact, computed from the reference Cα coordinates.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L156-L235)

Residue geometry for Stage 1 comes from `reference_residue_geometry`, which selects all protein Cα atoms, enforces exactly one Cα per residue (raising a descriptive `ValueError` otherwise), and returns Cα positions in 0-based protein-residue order together with an explicit `resindex → position` map. Building this explicit map, rather than assuming sequential numbering, keeps the indexing robust to hetero residues and non-sequential PDB numbering — heavy atoms are mapped to protein-residue indices through the same dictionary. Input loading goes through `load_universe`, a thin `mda.Universe` wrapper that suppresses only the harmless `CRYST1 1 1 1` placeholder-cell warning common to these non-periodic CG inputs while letting all other warnings through.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L136-L153), [native_contacts.py](topo/analysis/native_contacts.py#L49-L60)

## Stage 2 — Scoring a Frame

`fraction_native_contacts` is the entire per-frame kernel: given the frame's Cα positions, the contact pairs, and their native distances, it computes all pair distances in one vectorized `norm`, forms the boolean mask `d_CG ≤ tolerance · d_native`, and returns `count_nonzero(mask) / n_contacts` as a Python float. An empty contact set short-circuits to NaN, which encodes "no native contacts to be folded" rather than "everything is broken" — the semantically correct answer for a contact-less interface. Because the function touches no MDAnalysis objects, it accepts plain NumPy coordinate arrays, which is precisely what makes it reusable by the optimizer without re-opening trajectories.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L241-L251)

## Grouping by Protein, Domain, and Interface

`load_domains` translates `domain.yaml` into 0-based residue-index sets that define the Q groups. Residue numbers in the YAML are **1-based and run 1..n_residues in CG bead order**; internally each is decremented to a 0-based index that matches both the reference Cα order and the CG bead order. Each `intra_domains` entry must list at least one residue and stay within `1..n_residues`, or a `ValueError` names the offending domain. An optional `disordered:` section marks IDR residues, which are **subtracted from every domain** (effective membership = domain − disordered), mirroring the energy path's "disorder wins" rule; the returned `disorder` set lets the caller also drop IDR-involving contacts from Q. A fully intrinsically-disordered protein may declare only `disordered:` + `n_residues`, yielding an empty domains dict, and a fully disordered domain collapses to an empty set (its Q is NaN, treated as folded). Residues that are neither in a domain nor disordered still contribute to `Q_protein` but to no per-domain Q, and the parser prints a warning to stderr telling you how many such unassigned residues exist. Interfaces themselves are enumerated by the driver as every 2-combination of domain names, giving one `Q_<a>-<b>` column per pair.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L63-L130), [native_contacts.py](topo/analysis/native_contacts.py#L332-L371)

## Command-Line Usage

The CLI scores a full CG trajectory against an all-atom reference in one invocation:

```bash
python -m topo.analysis.native_contacts \
    -d domain.yaml \
    -r reference.pdb \
    -p traj/traj.psf \
    -f traj/traj.dcd \
    -o Q.csv
```

All five positional flags are required; the reference must be the **all-atom** structure (it needs sidechain heavy atoms to define contacts), while `--psf`/`--dcd` are the **CG** topology and trajectory with exactly one Cα bead per reference residue — a mismatch aborts with an explicit error. Missing input files are checked upfront with a per-label message.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L257-L293), [native_contacts.rst](docs/usage/native_contacts.rst#L83-L140)

| Flag | Type (default) | Meaning |
| --- | --- | --- |
| `-d`, `--domain` | str (*required*) | `domain.yaml` whose domains/interfaces define the Q groups |
| `-r`, `--reference` | str (*required*) | All-atom reference structure defining the native contacts |
| `-p`, `--psf` | str (*required*) | CG (Cα) topology, e.g. `traj/traj.psf` |
| `-f`, `--dcd` | str (*required*) | CG trajectory to score, e.g. `traj/traj.dcd` |
| `-o`, `--output` | str (*required*) | Output CSV path (parent directories created as needed) |
| `--cutoff` | float Å (4.5) | Heavy-atom distance defining a native contact |
| `--local-separation` | int (3) | Minimum sequence separation (|i−j| > this) |
| `--tolerance` | float (1.2) | Stretch factor τ; formed when d ≤ τ · d_native |
| `--start-frame` | int (0) | First frame scored (inclusive) |
| `--end-frame` | int (all) | Last frame scored (exclusive) |

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L279-L292), [native_contacts.rst](docs/usage/native_contacts.rst#L97-L133)

The output CSV has one row per scored frame and one column per Q group, with columns ordered `Frame`, `Q_protein`, then each `Q_<domain>`, then each `Q_<a>-<b>`:

```
Frame,Q_protein,Q_A,Q_B,Q_A-B
0,0.981,0.992,0.965,0.900
1,0.978,0.990,0.961,0.880
```

`Frame` is the 0-based index (respecting `--start-frame`); `Q_<a>-<b>` is NaN when the two domains share no native contacts. Alongside the CSV, the driver prints each group's native-contact count as it builds the lists and a `nanmean` Q summary per group at the end, so a quick console read tells you both the size of each denominator and the trajectory's average foldedness.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L341-L371), [native_contacts.py](topo/analysis/native_contacts.py#L401-L421), [native_contacts.rst](docs/usage/native_contacts.rst#L143-L162)

## Python API

The four functions are re-exported at package level from `topo.analysis`, so custom analysis scripts import them exactly as the optimizer does:

| Function | Returns | Role |
| --- | --- | --- |
| `load_domains(domain_yaml, n_res)` | `domains` dict, `n_residues`, `disorder` set | YAML → 0-based residue sets, IDR masking |
| `reference_residue_geometry(ref_universe)` | `ca_positions`, `resindex_to_pos` | Reference Cα order + heavy-atom index map |
| `build_native_contacts(group1, group2, …)` | `(pairs, native_dist)` | Contact list for one group |
| `fraction_native_contacts(ca_positions, pairs, native_dist, tolerance)` | `float` (NaN if empty) | Q for one frame |

The minimal scoring loop mirrors the driver's structure: extract reference geometry and heavy atoms, build the whole-protein contact list with `(None, None)`, then sweep the CG trajectory calling the scorer per frame:

```python
import MDAnalysis as mda
from topo.analysis import (
    load_domains, reference_residue_geometry,
    build_native_contacts, fraction_native_contacts,
)
import numpy as np

# 1. Reference geometry + heavy atoms
u_ref = mda.Universe("reference.pdb")
ca_positions, resindex_to_pos = reference_residue_geometry(u_ref)
n_res = ca_positions.shape[0]
heavy = u_ref.select_atoms("protein and not name H*")
heavy_res = np.fromiter((resindex_to_pos[ri] for ri in heavy.resindices),
                        dtype=int, count=heavy.n_atoms)

# 2. Native contacts for the whole protein (group1=group2=None)
pairs, dnat = build_native_contacts(
    None, None, heavy.positions, heavy_res, ca_positions,
    cutoff=4.5, local_separation=3)

# 3. Score a CG trajectory frame by frame
u_cg = mda.Universe("traj/traj.psf", "traj/traj.dcd")
for ts in u_cg.trajectory:
    q = fraction_native_contacts(u_cg.atoms.positions, pairs, dnat, tolerance=1.2)
    print(ts.frame, q)
```

Sources: [native_contacts.rst](docs/usage/native_contacts.rst#L165-L203), [__init__.py](topo/analysis/__init__.py#L8-L36)

## Integration with the nscale Optimizer

The optimizer wraps the same functions in a `Scorer` class whose key design decision is stated in its own section header: **native-contact lists are built ONCE and reused every round**. The constructor performs Stage 1 a single time per optimization run — reference geometry, domain parsing, then one `build_native_contacts` call per domain and per interface, each with the `disorder` mask applied so Q measures only the foldable core. Scoring then offers `q_per_frame(psf, dcd)`, which returns a `{unit_key: np.array of Q per frame}` dictionary for one trajectory, plus `folded_fraction(series, q_threshold)`, which reduces each series to the fraction of frames above threshold. Unit keys are `("domain", name)` / `("interface", (a, b))` tuples with a static `label()` producing the same `Q_<name>` / `Q_<a>-<b>` column names as the CLI, and `n_contacts(key)` exposes each group's denominator for filtering weakly structured units.

Sources: [optimize.py](topo/optimize/optimize.py#L252-L380)

The stability decision built on top of Q is deliberately conservative: after each optimization round, a unit is *stable* only when **all** `ntraj` independent trajectories keep its Q above `q_threshold` (default 0.6688) for at least `frame_fraction` (default 98%) of frames; any unstable unit climbs one level of its per-class nscale ladder while stable units freeze. Per-round inspection is supported by one Q time series CSV per trajectory (`round_N/traj/Q_<k>.csv`, columns `frame, Q_<domain>…, Q_<d1>-<d2>…`) written next to each trajectory DCD. The deeper rationale — why per-unit nscale matters and what the ladder contains — is covered in [Q-Based Stability Scoring](18-q-based-stability-scoring) and [nscale Ladder Optimizer](17-nscale-ladder-optimizer).

> [!TIP]
> In `Scorer.folded_fraction`, NaN is treated as *folded* (`np.mean(np.isnan(v) | (v > q_threshold))`). A domain pair with zero native contacts — for instance two domains that never touch in the reference — can therefore never fail the stability test; if such an interface should genuinely bind, fix the `domain.yaml` or reference instead of expecting the optimizer to flag it.

Sources: [optimize.py](topo/optimize/optimize.py#L15-L24), [optimize.py](topo/optimize/optimize.py#L35-L38), [optimize.py](topo/optimize/optimize.py#L374-L379), [stability_optimization.rst](docs/usage/stability_optimization.rst#L151-L163)

## Q Contacts vs. Force-Field Contacts

By design, the Q scorer's contact set is *not* the force field's contact set, and confusing the two is the most common interpretive error. The model's energy contacts ([Contact Matrix Construction](9-contact-matrix-construction)) combine STRIDE hydrogen-bond, backbone–sidechain, and sidechain–sidechain terms with sequence separation |i−j| > 2 (`LOCAL_SEPARATION = 2` in the nonbonded builder), while Q uses the simpler "any heavy-atom pair within 4.5 Å" rule with a stricter default |i−j| > 3. The two sets overlap heavily but are not identical, and they answer different questions: Q is a geometric folding metric, not a readout of the pairs that carry energy.

| Aspect | Q scorer (this module) | Force-field contacts |
| --- | --- | --- |
| Contact definition | any heavy-atom pair within 4.5 Å | H-bond (0.75 kcal/mol) + BS (0.37) + SS (BT potential) terms |
| Sequence separation | \|i−j\| > 3 by default | \|i−j\| > 2 (`LOCAL_SEPARATION = 2`) |
| IDR pairs | dropped from the denominator | no native contact (IDR path) |
| Role | geometric folding observable | energy-carrying interaction terms |
| Alignment switch | `--local-separation 2` matches the model | — |

> [!TIP]
> Because Q's default separation (≥ 4) is stricter than the model's parameterization (≥ 3), the default scorer never counts the |i−j| = 3 pairs the model *does* carry energetically — and consequently the Q contact count will not equal the `native contacts:` number printed when the model is built. Pass `--local-separation 2` (or `local_separation=2` in the API) if you want Q's denominator to match the model's; both are reasonable definitions of "native".

Sources: [native_contacts.rst](docs/usage/native_contacts.rst#L62-L80), [native_contacts.py](topo/analysis/native_contacts.py#L281-L286), [nonbonded.py](topo/utils/nonbonded.py#L53-L57)

## Typical Workflow

The end-to-end pattern fits any simulation you can produce a PSF/DCD from. Run a simulation (for example the quickstart in tutorial A1) to produce `traj/traj.psf` and `traj/traj.dcd`; score it against the structure you built from with the CLI command above; then interpret — a stable folded run sits near Q ≈ 1, while raising `ref_t` toward the melting temperature drives Q down as native contacts break. Annealing protocols (tutorial A6) get a two-sided check: score the `_quench` trajectory to confirm Q → 0 (the protein really unfolded) and the production trajectory to watch Q climb back as it refolds. For multi-copy runs, split the combined trajectory first with `topo.split_chains` and score each per-copy DCD independently — exactly what the optimizer does to gather statistics over many trajectories.

Sources: [native_contacts.rst](docs/usage/native_contacts.rst#L206-L224)

## Where to Go Next

Q is one half of the trajectory-analysis toolkit. Its natural companions in this catalog: [Contact Matrix Construction](9-contact-matrix-construction) explains the *energy* contact set Q deliberately differs from; [Q-Based Stability Scoring](18-q-based-stability-scoring) and [nscale Ladder Optimizer](17-nscale-ladder-optimizer) cover the consumer side of this API; [Mirror & Chirality Detection](26-mirror-and-chirality-detection) covers the other `topo.analysis` export (under-stabilized chains are prone to the mirror-image artifacts it detects); [Analysis Script Library](27-analysis-script-library) surveys the standalone post-processing scripts; and [Python API Usage](30-python-api-usage) generalizes the scripted-analysis patterns shown here.
