

TOPO is fundamentally a structure-based (Gō-like) Cα model: folded stability is encoded by native contacts extracted from a reference structure. An intrinsically disordered region (IDR) — or an entire intrinsically disordered protein (IDP) — has no such contact network, so applying the folded machinery to it verbatim would freeze a meaningless conformation. TOPO therefore declares IDRs **declaratively in the same domain YAML** and applies a post-build transform that removes native contacts from disordered residues and re-equips every pair touching them with an Ashbaugh–Hatch 12–6 potential whose repulsive core and attractive well are controlled by independent parameters. This page covers the configuration interface, the build-pipeline mechanics, the potential mathematics, the radii policy, the SAXS-driven calibration, and the contracts IDR imposes on analysis, optimization, and synthesis. It applies only to the Cα model and is implemented by `topo.utils.nonbonded.apply_disorder`.

Sources: [disordered_regions.rst](docs/usage/disordered_regions.rst#L4-L23), [nonbonded.py](topo/utils/nonbonded.py#L968-L977)

## Physical Rationale: Two Properties That Must Decouple

An IDR model must represent two distinct physical properties: **excluded volume** (every residue has a finite size, so two beads cannot overlap) and **residue-dependent attraction** (different amino-acid pairs have different weak tendencies to associate). Think of a solid ball with an adjustable sticky surface: hardness and size govern overlap; surface stickiness governs attraction after contact. These must be tunable *independently* — strengthening hydrophobic attraction should not silently inflate the repulsive core, and softening a polar pair's stickiness must not shrink its beads.

This matters because an IDP has no single native structure stabilized by a fixed contact network. Its dimensions emerge from a delicate balance among excluded volume, weak residue–residue attraction, electrostatics, backbone conformational entropy, and solvent-mediated effects — and small shifts in that balance can move the ensemble from expanded to compact. A potential that couples attraction strength to core hardness makes it impossible to attribute an observed change in chain dimensions to solvent quality rather than to altered bead size. The entire IDR design in TOPO exists to break that coupling.

Sources: [disordered_regions.rst](docs/usage/disordered_regions.rst#L46-L105)

## Declarative Interface: the `disordered:` YAML Section

An IDR is declared in the optional top-level `disordered:` section of the same domain-definition YAML supplied through `domain_def`. No separate file, argument, or INI key is required:

```yaml
n_residues: 283

intra_domains:
  A: {residues: [25-149], nscale: 1.0}
  B: {residues: [150-283], nscale: 1.0}
inter_domains:
  A-B: 0.5

disordered:
  residues: [1-24, 150-165]
  idr_scale: 0.10
  eps_ev_kj: 0.8368
```

| Key | Default | Semantics |
|---|---|---|
| `residues` | *(required)* | 1-indexed residue list/ranges marked disordered; their native contacts are removed |
| `idr_scale` | `0.10` | Scales the sequence-specific BT well depth: ε<sub>ij</sub> = `idr_scale` × ε<sub>BT</sub>(i,j) |
| `eps_ev_kj` | `0.8368` kJ/mol | Repulsive-core strength of the Ashbaugh–Hatch force (bead hardness) |

Parsing semantics (`read_yaml_config`): omitting the section entirely leaves the energy model untouched — `apply_disorder()` is never called and a folded run is **byte-identical** to a no-disorder build. If a residue appears in both a domain and `disordered:`, **disorder wins** (the model prints an `[info] IDR overlap` line rather than erroring, since accidental double-listing should not silently alter physics without a trace). Residue IDs carry no chain qualifier — the current scope is single-chain; multi-chain disorder is not yet implemented, and IDR↔folded cross-attraction knobs (`cross_scale` / O'Brien `interact_scale`) are deliberately omitted extension points.

Sources: [disordered_regions.rst](docs/usage/disordered_regions.rst#L4-L44), [nonbonded.py](topo/utils/nonbonded.py#L830-L850), [nonbonded.py](topo/utils/nonbonded.py#L1233-L1237), [spec.md](openspec/specs/intrinsically-disordered-regions/spec.md#L10-L17)

## Pipeline Architecture: Where Disorder Enters the Build

IDR handling is a **post-transform**, not a parallel build path. `build_nonbonded_interaction()` first completes the fully folded construction — hydrogen-bond, backbone–sidechain, and nscale-scaled sidechain–sidechain terms assembled into `eps_ij`, well positions from native Cα distances and the Karanicolas–Brooks (K-B) sum rule — and only then overwrites every entry touching a disordered residue in place. This ordering is deliberate: it guarantees the folded submatrix is never perturbed and keeps the code path auditable.

```mermaid
flowchart TD
    A["PDB + STRIDE + domain.yaml"] --> B["Folded build:<br/>eps_ij = HB + BS + nscale·SS<br/>rmin = native Cα dist / K-B sum rule"]
    B --> C{"disordered: section present?"}
    C -- "no" --> D["Single 12-10-6 force<br/>(folded-only run, byte-identical)"]
    C -- "yes" --> E["apply_disorder() — in-place transform"]
    E --> F["Radii: IDR beads → transferable<br/>per-AA Rmin/2 (IDR_RMIN_2_NM)"]
    E --> G["Wells: all IDR-involving pairs →<br/>sum-rule position,<br/>depth = max(NON_NATIVE_KJ, idr_scale·ε_BT)"]
    F --> H["return_idr = {idx, eps_ev_kj}"]
    G --> H
    H --> I["system.py force partition:<br/>{folded}×{folded} → 12-10-6 force<br/>IDR-involving → Ashbaugh–Hatch force"]
```

The transform sets **matrices only**; force routing is decided by the caller via the `return_idr=True` contract, which appends `{'idx': np.ndarray, 'eps_ev_kj': float}` as the last return value (preserving existing 2- and 3-value unpacks). The contract is load-bearing: a caller that passes a `domain_def` with a `disordered:` section but consumes only the 12-10-6 force evaluates every IDR pair with the **wrong functional form** — OpenMM will not warn.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L1172-L1249), [nonbonded.py](topo/utils/nonbonded.py#L1116-L1126), [system.py](topo/core/system.py#L94-L99), [system.py](topo/core/system.py#L148-L153)

## The Three Pair Classes

After the transform, every nonlocal residue pair belongs to exactly one of three classes:

| Pair class | Potential | Native contacts | Well depth | Well position |
|---|---|---|---|---|
| Folded–folded | Gō 12–10–6 | Retained | Existing native-contact energy (HB+BS+nscale·SS) or non-native floor | Native Cα distance, or K–B sum rule |
| IDR–IDR | Ashbaugh–Hatch 12–6 | Removed | `max(ε<sub>NN</sub>, idr_scale·ε<sub>BT</sub>(i,j))` | Sum of the two residues' radii |
| Folded–IDR | Ashbaugh–Hatch 12–6 | Removed | Same rule as IDR–IDR | Sum of folded + IDR radii |

Two properties of this table deserve emphasis. First, the well-depth rule is **identical for IDR–IDR and folded–IDR pairs**: the chemistry is the residue's, not the region's — a hydrophobic IDR bead near a folded hydrophobic surface attracts for the same reason it would inside the IDR. This mirrors dedicated IDP force fields (HPS/Dignon), which draw no folded/disordered distinction at all. Second, the BT energy fed to IDR wells is the **raw** per-pair matrix, not the domain-scaled version — IDR pairs are always governed by `idr_scale` and never inherit `nscale`, so they are structurally excluded from the folding-stability ladder (see [nscale Ladder Optimizer](17-nscale-ladder-optimizer)).

The two potentials act on disjoint OpenMM interaction groups: the 12–10–6 force evaluates `{folded} × {folded}`; the Ashbaugh–Hatch force evaluates `{idr} × {idr}` and `{idr} × {folded}`. Each pair is therefore evaluated exactly once.

> [!TIP]
> OpenMM takes the **union** of a force's interaction groups. If the same pair were admitted to both the 12–10–6 and the Ashbaugh–Hatch force, OpenMM would silently add both potentials without raising an error — energies would be wrong with no diagnostic. When writing custom integrations, derive pair partitioning from the `return_idr` index set, never from residue ranges re-derived independently.

```mermaid
graph LR
    FF["Folded–Folded pair"] -->|"Gō 12–10–6<br/>native Cα well"| F1["custom_non_bonded_force<br/>{folded} × {folded}"]
    II["IDR–IDR pair"] -->|"AH 12–6<br/>max(εNN, idr_scale·εBT)"| F2["idr_non_bonded_force<br/>every pair touching IDR"]
    FI["Folded–IDR pair"] -->|"AH 12–6<br/>same depth rule"| F2
```

Sources: [disordered_regions.rst](docs/usage/disordered_regions.rst#L110-L146), [nonbonded.py](topo/utils/nonbonded.py#L1028-L1068), [nonbonded.py](topo/utils/nonbonded.py#L1018-L1021)

## The Ashbaugh–Hatch 12–6 Form

Define the dimensionless Lennard-Jones shape

```
L(r) = 4[ (σ/r)^12 − (σ/r)^6 ],   σ = 2^(−1/6) · R_ij
```

so `L(R_ij) = −1`. Every IDR–IDR and folded–IDR pair is evaluated as

```
U_ij(r) = ε_EV · L(r) + (ε_EV − ε_ij),   r ≤ R_ij   (repulsive branch)
U_ij(r) = ε_ij · L(r),                   r >  R_ij  (attractive branch)
```

The additive term `(ε_EV − ε_ij)` makes the potential continuous at `R_ij`: since `L(R_ij) = −1`, both branches meet at exactly `−ε_ij`. The force is continuous too, because `R_ij` is the minimum of `L(r)` (so dL/dr = 0 there) and the additive constant has zero derivative. In conventional Ashbaugh–Hatch notation the pair stickiness is λ<sub>ij</sub> = ε<sub>ij</sub>/ε<sub>EV</sub>.

| Quantity | Config surface | Physical role |
|---|---|---|
| R<sub>ij</sub> | per-residue radii table (sum rule) | Geometric length scale; location of the minimum |
| ε<sub>EV</sub> | `eps_ev_kj` | Energetic hardness of the repulsive core (overlap penalty) |
| ε<sub>ij</sub> | `idr_scale` × BT table | Residue-pair-specific attractive well depth ("stickiness") |

Two limits characterize the form: `ε_ij = 0` yields a WCA-like repulsive core with zero attraction beyond R<sub>ij</sub>; `ε_ij = ε_EV` recovers ordinary LJ 12–6. Quantitatively, varying ε<sub>ij</sub> from 0 to 2 kJ/mol moves the U = k<sub>B</sub>T core only from ≈0.846 R to ≈0.819 R — attraction changes strongly while effective bead size moves ~3.2%. That is the practical decoupling the design pursues. In the actual TOPO parameterization the non-native energy floor means `idr_scale: 0` leaves a very small residual well rather than the exact ε<sub>ij</sub> = 0 limit, so the `idr_scale = 0` reference is best described as *approximately* self-avoiding, not strictly pure WCA.

Sources: [disordered_regions.rst](docs/usage/disordered_regions.rst#L148-L218), [disordered_regions.rst](docs/usage/disordered_regions.rst#L220-L251)

## Potential Selection: Why Not Gō 12–10–6, Why Not Plain LJ

TOPO's folded-contact potential is U<sub>12-10-6</sub>(r) = ε[13(R/r)<sup>12</sup> − 18(R/r)<sup>10</sup> + 4(R/r)<sup>6</sup>], with minimum −ε at r = R. It is appropriate for native contacts but has two disqualifying properties when applied to every nonlocal IDR pair. First, one parameter ε multiplies the entire potential, coupling the attractive well to the repulsive wall — there is no way to request "stronger attraction at the same excluded volume," which is precisely the solvent-quality control IDR modeling needs. Second, the specific coefficients (13, −18, +4) produce an **outer repulsive barrier**: the potential crosses zero near 1.25 R and peaks near 1.45 R at ≈ +0.143 ε, so every pair must climb this bump before entering the contact well. Such a barrier can be a useful effective description for *native-contact* events it was parameterized against, but it is not justified as a generic barrier for IDR association — and because the barrier occupies a larger spatial shell than the contact well, it strongly skews the net attraction/repulsion balance.

Replacing 12–10–6 with ordinary LJ 12–6 removes the barrier but not the coupling: the same ε scales both 4ε(σ/r)<sup>12</sup> and −4ε(σ/r)<sup>6</sup>, so increasing stickiness simultaneously raises the cost of close overlap and shifts the distance where repulsion reaches k<sub>B</sub>T. AH-LJ supplies the missing control with two energy scales. (Note the interpretive subtlety: well depth alone does not determine whether a potential is net-attractive — the second virial coefficient B<sub>2</sub> summarizes the integrated pairwise effect including region widths.)

| Potential | Core ↔ well coupling | Outer barrier | Independent stickiness knob |
|---|---|---|---|
| Gō 12–10–6 (13, −18, +4) | Yes | Yes (+0.143ε at 1.45R) | No |
| Standard LJ 12–6 | Yes | No | No |
| Ashbaugh–Hatch 12–6 | **No** (ε_EV vs ε_ij) | No | **Yes** (λ<sub>ij</sub>) |

```mermaid
graph TD
    A["Gō 12–10–6<br/>couples core to well depth<br/>outer repulsive barrier"] -->|"remove the barrier"| B["Standard LJ 12–6<br/>still couples core to well depth"]
    B -->|"separate the two energy scales"| C["Ashbaugh–Hatch 12–6<br/>ε_EV: core hardness<br/>ε_ij: stickiness"]
```

Sources: [disordered_regions.rst](docs/usage/disordered_regions.rst#L253-L317), [disordered_regions.rst](docs/usage/disordered_regions.rst#L319-L399)

## Radii Policy: Structural vs. Transferable

Folded residues carry **structure-derived** Karanicolas–Brooks radii — `Rmin/2[i] = 0.5 · 2^(1/6) · min(non-contact Cα–Cα distance)` — which are physically meaningful precisely because the residue lives in that structure. Disordered residues have no fixed structure, so structure-derived radii are meaningless; `apply_disorder()` instead switches each IDR bead's `rmin_2_nm[i]` to the **transferable per-amino-acid** radius from `IDR_RMIN_2_NM` (O'Brien's per-AA values = r<sub>vdw</sub>·2^(1/6), read from the existing `topo` model-parameter table — no new parameter file is shipped).

The override is done **in place on the `rmin_2_nm` array**, not merely on the pair matrix, and this is a hard requirement: the same array feeds the nascent-chain↔ribosome excluded-volume layer in CSP (`precompute_contacts()` → `setParticlesRadii()`), so both excluded-volume channels see identical IDR radii and the models stay internally consistent. Both bead classes then carry the *same quantity* (an Rmin/2), making the plain sum rule R<sub>ij</sub> = Rmin/2<sub>i</sub> + Rmin/2<sub>j</sub> coherent across every pair class, cross pairs included. The 2^(1/6) σ-conversion deliberately lives inside the IDR force's own expression (`addIDRNonBondedForce`, where σ = 2^(−1/6) R<sub>ij</sub> recovers the van der Waals sum), not in the matrix transform. Compatibility is by construction: this σ definition reproduces the published HPS per-residue σ to a mean of −0.1% (max 1.5%, glycine exact).

Sources: [nonbonded.py](topo/utils/nonbonded.py#L77-L107), [nonbonded.py](topo/utils/nonbonded.py#L1028-L1049), [nonbonded.py](topo/utils/nonbonded.py#L998-L1000), [spec.md](openspec/specs/intrinsically-disordered-regions/spec.md#L118-L158)

## Parameterization, Calibration, and History

The current defaults were not chosen analytically but fitted to experiment. `idr_scale` was calibrated on the **18 genuinely disordered proteins** of a 24-protein SAXS set (the other 6 are foldable globular proteins whose published Rg is a folded-state value) by fitting Rg = R<sub>0</sub>N<sup>ν</sup>:

| Model | ν | R<sub>0</sub> (nm) | RMS error | Pearson r |
|---|---|---|---|---|
| TOPO IDR @ `idr_scale = 0.10` | 0.566 | 0.223 | 12.0% | 0.89 |
| Experiment | 0.551 | 0.244 | — | — |
| HPS-Urry | 0.490 | 0.301 | 19.7% | 0.70 |

A 3-seed confirmation at `idr_scale = 0.12` gives ν = 0.559 ± 0.009. Two operational guardrails follow: the **theta point** (B<sub>2</sub> = 0) sits at `idr_scale ≈ 0.32`, above which the chain collapses — so values much beyond ~0.3 should be treated as suspect; and `idr_scale = 0` selects a pure self-avoiding chain *of physical bead size*, since `eps_ev_kj` independently sets the core. `eps_ev_kj = 0.8368` kJ/mol equals 0.2 kcal/mol, the HPS/Dignon value, and is a deliberately weak handle on bead size (the core scales as ε<sub>EV</sub>^(1/12), so even a 100× change moves it only ~46%) — use the radius table if bead size must change. A documented caveat: `idr_scale` was calibrated on fully-IDP chains where every pair is IDR–IDR, so the benchmark says nothing about folded–IDR cross-pair depth; treat a strongly adsorbing tail as a modeling question, not a settled result.

> [!TIP]
> The parameterization has an evolutionary split you will meet in the repo: the spec in `openspec/specs/` describes an earlier coupled design with `eps_gen_kj` (flat 2.25 kJ/mol baseline, `DEFAULT_IDR_SCALE = 1.0`, RMS Rg error ~33%), while the shipped code implements the Ashbaugh–Hatch split (`eps_ev_kj = 0.8368`, `DEFAULT_IDR_SCALE = 0.10`) per the `openspec/changes/idr-ashbaugh-hatch/` change — the code comments note that under the previous coupled 12-10-6 "no value of it could reproduce the experimental Rg scaling." The invariant requirements (three pair classes, radii override, nscale exclusion, disorder-wins overlap rule) persist across both. Treat `spec.md` defaults as historical.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L84-L107), [spec.md](openspec/specs/intrinsically-disordered-regions/spec.md#L190-L200), [disordered_regions.rst](docs/usage/disordered_regions.rst#L243-L251)

## Downstream Integration and Cross-Cutting Contracts

The same `disordered:` declaration propagates automatically through every subsystem that consumes the nonbonded build — there is no per-subsystem IDR configuration to keep in sync:

| Consumer | Effect of the IDR declaration | Deep dive |
|---|---|---|
| Isolated-protein MD | IDR pairs routed to the AH force; folded submatrix untouched | [Simulation Engine Internals](7-simulation-engine-internals) |
| Native-contact (Q) analysis | Contacts involving disordered residues masked from Q | [Native Contact Q Analysis](25-native-contact-q-analysis) |
| `nscale` optimizer | IDR pairs pinned at nscale = 1.0; never enter the folding ladder | [nscale Ladder Optimizer](17-nscale-ladder-optimizer) |
| CSP synthesis | Ribosome↔nascent excluded volume uses the overridden per-AA radii | [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner) |

For mixed folded+IDR proteins, the canonical worked example is Tutorial A7 (P28566, 365 residues): one folded core domain `A` spanning `[18-164, 177-219, 279-363]` at `nscale: 2.5044`, with the N-terminal tail `[1-18]` and long intracellular loop `[218-281]` declared disordered at defaults — the regions relax to a disordered ensemble instead of holding the AlphaFold conformation. Note the boundary semantics: where a domain range and a disordered range touch (e.g., residue 18), the disordered residue wins and the overlap info line is printed. For the experimental calibration of `idr_scale` against SAXS data, continue to [SAXS Calibration of IDR Energetics](16-saxs-calibration-of-idr-energetics); for how the remaining native-contact scaffold is built, see [Contact Matrix Construction](9-contact-matrix-construction) and [Per-Residue Parameters](10-per-residue-parameters).

Sources: [disordered_regions.rst](docs/usage/disordered_regions.rst#L18-L23), [spec.md](openspec/specs/intrinsically-disordered-regions/spec.md#L10-L17), [domain.yaml](tutorials/A7_idr_mixed_protein/domain.yaml#L1-L36), [nonbonded.py](topo/utils/nonbonded.py#L1063-L1065)

## Implementation Map and Reading Progression

For code archaeology, the IDR subsystem lives in exactly three files: configuration parsing and the energy-model transform in `topo.utils.nonbonded` (`read_yaml_config` #L830–L850, `apply_disorder` #L968–L1068, constants #L77–L107), native-contact analysis masking in `topo.analysis.native_contacts`, and optimizer scoring in `topo.optimize.optimize` — with the force expression itself in `topo.core.system.system.addIDRNonBondedForce`. Suggested progression from here: work through Tutorial A7 hands-on (`docs/tutorials/A7_idr_mixed_protein` or `tutorials/A7_idr_mixed_protein/README.md`), then [SAXS Calibration of IDR Energetics](16-saxs-calibration-of-idr-energetics) for the `idr_scale` fitting methodology, then [nscale Ladder Optimizer](17-nscale-ladder-optimizer) and [Q-Based Stability Scoring](18-q-based-stability-scoring) to see how IDR exclusion keeps the folded-stability machinery clean. If you modify the IDR transform, run `tests/test_idr.py`, `tests/test_idr_baseline.py`, and `tests/test_idr_force.py` — they encode the byte-identical folded-submatrix and pair-class invariants documented above.
