

Global observables like R g collapse an entire chain into a single number. Inter-residue **distance maps** and **contact maps** answer the complementary question: *where* in the sequence do two ensembles actually differ? SOURSOP implements this family of analyses as three methods on the `SSProtein` object — `get_distance_map()`, `get_polymer_scaled_distance_map()`, and `get_contact_map()` — each of which returns an N×N residue-residue matrix (plus companions) that can be plotted directly with matplotlib. This page documents the contracts, the shared computational engine behind them, and a complete worked example comparing two alpha-synuclein ensembles from the Protein Ensemble Database.

Sources: [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L1-L35), [ssprotein.py](soursop/ssprotein.py#L1782-L1808)

## Architectural Position: Three Maps, One Distance Engine

All three methods are `SSProtein`-level operations, meaning you call them on individual members of `proteinTrajectoryList` (or a standalone `SSProtein`). Internally they share a common pipeline: residue→atom index resolution (with memoisation), pairwise distance computation delegated to mdtraj, and upper-triangular matrix assembly. The polymer-scaled map is a *derived* view — it computes a distance map internally and then compares it against a homopolymer reference model, optionally auto-fitting that model via `get_scaling_exponent()`.

```mermaid
graph TD
    A[SSTrajectory] -->|proteinTrajectoryList| B[SSProtein]
    B --> C["get_distance_map()"]
    B --> D["get_polymer_scaled_distance_map()"]
    B --> E["get_contact_map()"]
    C --> F["calculate_all_CA_distances()<br/>per-residue row engine"]
    F --> G["md.compute_distances<br/>CA mode: 10× conversion → Å"]
    F --> H["get_inter_residue_COM_distance<br/>COM mode"]
    D -->|"internally: mode=COM, RMS=True"| C
    D --> I["get_scaling_exponent()<br/>auto-fits ν, A0, redchi"]
    I --> J["sstools.powermodel<br/>p_ij = A0·|i−j|^ν"]
    E --> K["contact fraction map<br/>+ per-residue contact order"]
```

| Method | Returns | Distance basis | Extra outputs |
|---|---|---|---|
| `get_distance_map()` | `(N,N)` mean/RMS map, `(N,N)` std map | Cα–Cα or residue COM | optional `(n_frames, N, N)` instantaneous stack |
| `get_polymer_scaled_distance_map()` | `(N,N)` deviation map, `ν`, `A0`, `redchi` | COM distances, RMS | homopolymer fit diagnostics |
| `get_contact_map()` | `(N,N)` contact-fraction map | any two heavy atoms within threshold | per-residue contact order |

Sources: [ssprotein.py](soursop/ssprotein.py#L1782-L1850), [ssprotein.py](soursop/ssprotein.py#L1951-L2044), [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L231-L245)

## The Distance Map: `get_distance_map()`

`get_distance_map()` builds the full N×N matrix of inter-residue distances, where N counts only residues bearing a Cα atom — ACE/NME caps are therefore excluded by construction. The matrix is returned **upper triangular** (entries at or below the diagonal remain zero), alongside a companion standard-deviation map of the same shape. All distances are in Angstroms. The `mode` parameter selects between Cα-atom distances (`"CA"`, default) and residue centre-of-mass distances (`"COM"`), while `RMS=True` switches the reported average from the arithmetic mean ⟨rᵢⱼ⟩ to the polymer-physics order parameter √⟨rᵢⱼ²⟩.

Sources: [ssprotein.py](soursop/ssprotein.py#L1792-L1850)

| Parameter | Default | Effect |
|---|---|---|
| `mode` | `"CA"` | `"CA"` → alpha-carbon distances; `"COM"` → centre-of-mass distances |
| `RMS` | `False` | `True` reports √⟨r²⟩ instead of ⟨r⟩; averaging happens on squared distances, square root applied afterwards |
| `stride` | `1` | use every stride-th frame |
| `return_instantaneous_maps` | `False` | first return element becomes a `(n_frames, N, N)` per-frame stack (always plain Angstroms, regardless of `RMS`) |
| `weights` | `False` | per-frame weights for reweighted averaging (e.g. T-WHAM output); std map becomes the weighted population standard deviation |
| `verbose` | `True` | one status line per matrix row |
| `etol` | `1e-7` | tolerance on \|Σweights − 1\| |

Sources: [ssprotein.py](soursop/ssprotein.py#L1799-L1828)

Two contract details deserve attention. First, the std map is **always** the spread of the distance itself in Angstroms — before version 2.0.6, `RMS=True` produced a std map of *squared* distances in Å², which has been fixed so both maps share consistent units. Second, with `return_instantaneous_maps=True` the averaging machinery is bypassed for the primary return value and per-frame maps are transposed to `(n_frames, N, N)` on return, while the std map is still computed and returned in the second tuple slot.

Sources: [ssprotein.py](soursop/ssprotein.py#L1836-L1842), [ssprotein.py](soursop/ssprotein.py#L1862-L1875), [ssprotein.py](soursop/ssprotein.py#L1929-L1947)

## Under the Hood: Row-Wise Upper-Triangular Assembly

The engine behind the distance map is `calculate_all_CA_distances(residueIndex, mode, only_C_terminal_residues, stride)`. For a reference residue it resolves the Cα index (via the memoised `get_CA_index` lookup) and, in `"CA"` mode, builds an explicit list of atom-index pairs against every Cα-bearing residue *after* it in the sequence — exactly the non-redundant upper triangle. Those pairs are handed to `md.compute_distances(local_traj, pairs, periodic=False)`, and the result is multiplied by 10 because mdtraj returns nanometres while SOURSOP's polymer convention is Angstroms. In `"COM"` mode the same row is assembled from per-pair `get_inter_residue_COM_distance()` calls instead.

Sources: [ssprotein.py](soursop/ssprotein.py#L1654-L1702), [ssprotein.py](soursop/ssprotein.py#L1704-L1752), [ssprotein.py](soursop/ssprotein.py#L1754-L1778)

`get_distance_map()` then loops over Cα-bearing residues (skipping the last, which has no C-terminal partners), calling the row engine once per residue and writing `mean_data` / `std_data` into row *i*, columns *i+1 … N−1*. Weighted runs route through `np.average(..., weights=weights)` and `ssutils.weighted_std(...)`, guaranteeing that reweighted maps and their spreads use the same estimator as the trajectory-level `SSTrajectory.get_interchain_distance_map` for multi-chain analyses.

```mermaid
flowchart TD
    S["get_distance_map()"] --> V{"mode validated<br/>'CA' or 'COM'"}
    V --> W["allocate N×N<br/>distance + std maps"]
    W --> L{"remaining Cα residues<br/>before the last?"}
    L -->|yes| R["calculate_all_CA_distances(resIndex)"]
    R --> Q{"RMS?"}
    Q -->|yes| SQ["square distances<br/>before averaging"]
    Q -->|no| AVG
    SQ --> AVG["mean or weighted mean<br/>(+ √ after RMS averaging)"]
    AVG --> ST["std of plain distances<br/>(weighted: population std)"]
    ST --> F["write row i, cols i+1 … N−1"]
    F --> L
    L -->|no| RET["return (distance_map, std_distance_map)"]
```

Sources: [ssprotein.py](soursop/ssprotein.py#L1856-L1947), [ssprotein.py](soursop/ssprotein.py#L1903-L1926), [ssprotein.py](soursop/ssprotein.py#L1817-L1822)

> [!TIP]
> Because the returned matrix is upper triangular, plotting code must mirror it first: `full = upper + upper.T` reproduces the symmetric matrix (the zero diagonal is visually harmless). This is exactly what the official PED notebook does before `imshow`.

## Deviating from Homopolymer Scaling: `get_polymer_scaled_distance_map()`

A raw distance map for an intrinsically disordered protein is dominated by the trivial increase of distance with sequence separation. `get_polymer_scaled_distance_map()` removes that baseline by comparing each observed RMS inter-residue distance rᵢⱼ against the homopolymer prediction pᵢⱼ = A₀·\|i−j\|^ν. The internal distance map is always computed with `mode="COM", RMS=True` — so any ν/A0 you supply by hand should come from an RMS fit such as `get_scaling_exponent()`, not from mean distances. If you omit both `nu` and `A0`, the method fits the homopolymer model automatically (and reports its reduced chi-squared); supplying exactly one of the two, or a ν outside (0, 1], raises an `SSException`. Note that this `A0` is the *inter-residue distance* prefactor and is numerically different from the R₀ in R_g = R₀N^ν.

Sources: [ssprotein.py](soursop/ssprotein.py#L1962-L1998), [ssprotein.py](soursop/ssprotein.py#L2046-L2100), [ssprotein.py](soursop/ssprotein.py#L2138-L2145)

The deviation itself is quantified through four pluggable modes, implemented as small closures selected once before the matrix loop:

| `mode` | Formula | Near-diagonal fill | Reads as |
|---|---|---|---|
| `"fractional-change"` | \|r − p\| / p | 0 | unsigned magnitude of deviation |
| `"signed-fractional-change"` | (r − p) / p | 0 | positive → expanded, negative → compact vs homopolymer |
| `"signed-absolute-change"` | r − p (Å) | 0 | absolute deviation in Angstroms |
| `"scaled"` | r / p | 1 | ratio of observed to expected |

Sources: [ssprotein.py](soursop/ssprotein.py#L2102-L2132)

Assembly proceeds by evaluating `sstools.powermodel(range(N), nu, A0)` once to get expected distances per separation, then filling the upper triangle: pairs with sequence separation below `min_separation` (default 10) receive the mode's default fill value instead of a deviation, because near-diagonal distances are dominated by local geometry rather than global scaling. The return tuple is `(map, nu, A0, redchi)`, where `redchi` is `−1` if you supplied the scaling parameters yourself rather than fitting. For completeness, a chain with fewer Cα-bearing residues than `min_separation` is rejected up front.

Sources: [ssprotein.py](soursop/ssprotein.py#L2147-L2171), [ssprotein.py](soursop/ssprotein.py#L2058-L2060)

```mermaid
flowchart TD
    A["get_polymer_scaled_distance_map()"] --> B{"ν and A0 supplied?"}
    B -->|neither| C["get_scaling_exponent()<br/>fit ν, A0; redchi = SE[7]"]
    B -->|both| D["validate 0 < ν ≤ 1, A0 > 0<br/>redchi = −1"]
    B -->|one only| X["SSException"]
    C --> E["internal distance map<br/>mode=COM, RMS=True"]
    D --> E
    E --> F["p_ij = A0·|i−j|^ν<br/>via sstools.powermodel"]
    F --> G{"select mode closure<br/>d_funct + default_val"}
    G --> H["fill upper triangle;<br/>|i−j| < min_separation → default_val"]
    H --> I["return (map, ν, A0, redchi)"]
```

Sources: [ssprotein.py](soursop/ssprotein.py#L2064-L2100), [ssprotein.py](soursop/ssprotein.py#L2157-L2171)

> [!TIP]
> The homopolymer fit that feeds this map comes from `get_scaling_exponent()` — the same ν estimation machinery documented in [Polymer Scaling and Exponent Estimation](7-polymer-scaling-and-exponent-estimation). Understanding that page's fitting conventions (and its weights support) transfers directly here.

## Contact Maps: `get_contact_map()`

Where distance maps average a continuous observable, `get_contact_map()` binarises geometry into an ensemble statistic: for every residue pair it reports the **fraction of conformers in which the pair is in contact**, with contact defined by a heavy-atom distance threshold (`distance_thresh`, e.g. 5.0 Å) and an atom-selection `mode` — the documented example uses `"closest-heavy"`, i.e. any two heavy atoms within the cutoff. The method returns a second companion: a **per-residue contact order** vector quantifying how often each residue contacts residues at least three positions away in sequence, which serves as a compact per-residue summary of long-range interaction propensity.

Sources: [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L231-L245), [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L246-L285)

The canonical call from the PED example suite is a one-liner that unpacks both return values:

```python
contact_map, contact_order = protein.get_contact_map(distance_thresh=5.0, mode="closest-heavy")
```

Sources: [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L246-L285)

## Worked Example: Comparing Two alpha-Synuclein Ensembles

The official notebook `05_distance_and_contact_maps.ipynb` demonstrates the complete workflow against two 140-residue, 100-conformer alpha-synuclein ensembles from the Protein Ensemble Database (`PED17052e001` from IDPForge and `PED20241e001` from AF-CALVADOS), loaded through `ped.load_ensemble()` with a shared local cache. Ensembles with identical composition but different generation methods are the ideal test case: any map difference is methodological, not sequence-driven.

Sources: [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L36-L78)

The workflow proceeds in four analysis stages, each producing a matrix that is plotted with matplotlib:

1. **Mean distance maps** — `get_distance_map(mode="CA", verbose=False)[0]` yields each ensemble's mean Cα–Cα map; the upper triangles are mirrored to full symmetric matrices and plotted side-by-side on a shared colour scale (`vmax` taken as the max across both maps).
2. **Difference map** — subtracting the two matrices (`IDPForge − AF-CALVADOS`) localises the disagreement; diverging `RdBu_r` colouring with symmetric `±max` limits makes red = further apart, blue = closer. The notebook reports differences spanning roughly −23 to +15 Å.
3. **Polymer-scaled map** — `get_polymer_scaled_distance_map(mode="signed-fractional-change")` internally fits the homopolymer reference (ν ≈ 0.521, A₀ ≈ 6.58 Å in the notebook run) and highlights which sequence regions are unusually compact or expanded relative to that reference; zero entries (the `min_separation` band) are masked as `NaN` before plotting.
4. **Contact maps and contact order** — contact-fraction matrices are plotted with the colour scale **capped at 0.1**, because disordered-ensemble contacts are dominated by sequence-neighbour pairs that would otherwise saturate the scale; the contact-order vectors are then overlaid as line plots for a per-residue comparison.

```mermaid
flowchart LR
    A["ped.load_ensemble<br/>PED17052e001 / PED20241e001"] --> B["SSProtein objects<br/>140 res × 100 frames"]
    B --> C["get_distance_map(mode='CA')<br/>mirror + shared colour scale"]
    C --> D["difference map<br/>IDPForge − AF-CALVADOS"]
    B --> E["get_polymer_scaled_distance_map<br/>mode='signed-fractional-change'<br/>auto-fit ν = 0.521, A0 = 6.58 Å"]
    B --> F["get_contact_map<br/>thresh = 5 Å, closest-heavy"]
    F --> G["contact order line plots"]
    D --> H["interpret: where do<br/>methods disagree?"]
    E --> H
    G --> H
```

Sources: [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L79-L175), [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L176-L230), [05_distance_and_contact_maps.ipynb](demo_examples/ped_examples/05_distance_and_contact_maps.ipynb#L286-L313)

## Reweighting Compatibility and Performance Controls

All averaging-based map methods accept the standard SOURSOP weights interface: pass a per-frame weight vector (e.g. from BME reweighting or T-WHAM) and the mean map is computed as a weighted average while the std map becomes the weighted population standard deviation, validated against `etol` via the shared `__check_weights` guard. Frame subsampling through `stride` reduces cost quadratically for row-wise distance maps, and `verbose=False` suppresses the per-row progress output (recommended inside notebooks and loops). The multi-chain counterpart `SSTrajectory.get_interchain_distance_map()` follows the same weighted-std convention, so per-chain and inter-chain analyses remain numerically comparable after reweighting.

Sources: [ssprotein.py](soursop/ssprotein.py#L1854-L1854), [ssprotein.py](soursop/ssprotein.py#L1903-L1926), [ssprotein.py](soursop/ssprotein.py#L1817-L1822)

## Where to Go Next

Distance and contact maps sit between the global and local views of the polymer physics chapter. To understand where the `ν` / `A0` homopolymer reference comes from, continue to [Polymer Scaling and Exponent Estimation](7-polymer-scaling-and-exponent-estimation); for the single-number global observables these maps decompose, see [Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor). Local secondary-structure propensities (DSSP and BBSEG) offer a complementary categorical view of the same regions in [Secondary Structure: DSSP and BBSEG](9-secondary-structure-dssp-and-bbseg). If your maps will feed ensemble reweighting, review how weight vectors are produced in [Frame Weights System](14-frame-weights-system), and note that map calculations converge faster with [Lazy Loading and Performance Design](22-lazy-loading-and-performance-design) in mind. The runnable version of this page's example lives among the [Worked Examples and Notebooks](4-worked-examples-and-notebooks).