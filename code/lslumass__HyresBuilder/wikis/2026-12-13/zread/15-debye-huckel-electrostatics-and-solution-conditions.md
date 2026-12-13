

Electrostatic interactions in HyresBuilder are never solved with a Poisson solver or particle-mesh Ewald. Instead, every charge–charge interaction is expressed as a **Debye-Hückel screened Coulomb potential** whose screening length, dielectric constant, and Mg²⁺ charge-scaling factor are *derived from experimental solution conditions* — temperature, monovalent salt concentration, and Mg²⁺ concentration — before the system is ever built. This page documents, at the code level, (1) the exact energy expressions compiled into OpenMM's `CustomNonbondedForce` and `CustomBondForce`, (2) the per-particle `lb`/`kpmg` mechanism that selectively scales phosphate–Mg²⁺ pairs, and (3) the mathematical pipeline that maps a user-facing `params` namespace onto the final `DH_params` dictionary consumed by every force-field builder. All electrostatics ultimately flow through one dictionary with three keys — `dh`, `er`, and `lmd` — validated and interpolated as f-string constants into OpenMM expressions.

Sources: [FFs.py](HyresBuilder/FFs.py#L30-L34), [utils.py](HyresBuilder/utils.py#L27-L46), [FFs.py](HyresBuilder/FFs.py#L115-L142)

## The Screened Coulomb Energy Expression

The long-range electrostatic term is registered as a `CustomNonbondedForce` named `DH_ElecForce` with the energy expression:

```
138.935456/er*charge1*charge2/r*exp(-r/dh)*kpmg;
dh={dh.value_in_unit(nanometer)}; kpmg=select(lb1+lb2, 1, {lmd});
```

Three facts about this expression matter to developers. First, `138.935456` is the Coulomb constant `ONE_4PI_EPS0` in kJ·nm·mol⁻¹·e⁻², hardcoded into the expression string (it is also carried explicitly as `'ke': 138.935456` in the legacy `setup2` parameter dictionary). Second, `dh` and `er` are **not OpenMM global parameters** — they are interpolated into the compiled expression via f-string at build time, so the system is frozen at the solution conditions chosen during `setup()`. Third, the per-pair factor `kpmg = select(lb1+lb2, 1, lmd)` applies the lambda scaling selectively, a mechanism detailed in the next section.

Range handling follows a deliberate asymmetric design: the DH force inherits its `NonbondedMethod` (periodic vs. non-periodic) from the original `NonbondedForce` created by `psf.createSystem()`, but overrides the spatial ranges — a **1.8 nm cutoff** with a switching function activated at **1.6 nm**. This is intentionally larger than the 1.2 nm cutoff / 1.1 nm switch used for the Lennard-Jones terms, because at typical ionic strengths (e.g., dh ≈ 0.96 nm at 100 mM) the screened potential still contributes meaningful force well beyond the LJ range. Exclusions are generated with `createExclusionsFromBonds(bondlist, 3)`, which removes all 1-2, 1-3, and 1-4 pairs from the DH force; the 1-4 pairs are then restored by a separate correction term (see below).

Sources: [FFs.py](HyresBuilder/FFs.py#L211-L240), [FFs.py](HyresBuilder/FFs.py#L216-L218), [FFs.py](HyresBuilder/FFs.py#L221-L239), [utils.py](HyresBuilder/utils.py#L449-L450)

## Pair-Selective Charge Scaling: the `lb`/`kpmg` Mechanism

Each particle receives two per-particle parameters when the DH force is populated: `charge` (copied verbatim from the CHARMM `NonbondedForce` particle) and a discrete label `lb` assigned by atom name:

| Atom name | `lb` value | Physical identity |
|---|---|---|
| `P` | `1` | RNA/DNA backbone phosphate |
| `MG` | `-1` | Mg²⁺ ion bead |
| anything else | `2` | protein and nucleobase beads |

OpenMM's expression function `select(x, y, z)` returns `y` when `x` is nonzero and `z` when `x` is zero. Since `lb` values are drawn from {1, −1, 2}, the sum `lb1 + lb2` equals zero **only** for phosphate–Mg²⁺ pairs (1 + (−1)). Every other combination sums to ±2, ±3, or ±4 and therefore evaluates to the unscaled factor 1. The consequence is precise: `lmd` scales *exactly* the P–MG interaction and nothing else — consistent with the `DH_params` comment "Charge scaling factor of P-Mg interaction". This is the mechanism by which Mg²⁺-mediated charge renormalization of RNA is injected into an otherwise uniform screened-Coulomb field.

The rG4s G-quadruplex builder (`rG4sFF.py`) replicates this machinery nearly verbatim, with one structural difference: `er` and `lmd` are both interpolated as explicit constants in its expression string (`kpmg=select(lb1+lb2,1,lmd); lmd={lmd}`), whereas `FFs.buildSystem` leaves `lmd` inside the `select()` argument. Behaviorally the two are equivalent — both bake conditions in at construction time.

Sources: [FFs.py](HyresBuilder/FFs.py#L225-L239), [utils.py](HyresBuilder/utils.py#L317-L321), [rG4sFF.py](HyresBuilder/rG4sFF.py#L127-L150)

## 1-4 Electrostatic Corrections

Because `createExclusionsFromBonds(bondlist, 3)` strips 1-4 pairs from the DH force, they are re-introduced through a `CustomBondForce` named `1-4 interaction`, whose expression combines a 12-6 Lennard-Jones term with a screened Coulomb term using the *same* `dh` and `er`:

```
(4.0*epsilon*six*(six-1.0) + (138.935456/er*charge)/r*exp(-r/dh));
six=(sigma/r)^6; er={er}; dh={dh.value_in_unit(nanometer)}
```

The per-bond parameters (`charge`, `sigma`, `epsilon`) are harvested directly from the original `NonbondedForce` exception list, and only exceptions with a **nonzero** epsilon are registered — zero-epsilon exceptions (fully excluded pairs) are silently skipped. Note that this force has no cutoff of its own; as a `CustomBondForce` it is evaluated for all registered pairs regardless of distance, with the switching handled implicitly by the exponential screening. This is also the only place where the DH screening enters a bonded interaction; the hydrogen-bond, stacking, and pairing potentials described on [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials) carry no electrostatic term.

Sources: [FFs.py](HyresBuilder/FFs.py#L242-L255), [FFs.py](HyresBuilder/FFs.py#L239)

## From Solution Conditions to `DH_params`: the Derivation Pipeline

The `utils` module provides two physics helpers and one statistical-mechanics bridge that translate a user-facing `params` namespace into the three-key dictionary. The complete data flow looks like this:

```mermaid
flowchart TD
    subgraph IN["User inputs: params namespace"]
        T["temp (K)"]
        SALT["salt (mM, monovalent)"]
        LMDIN["lmd (Mg2+ scaling)"]
        EREF["er_ref (reference dielectric)"]
    end
    subgraph CONV["Unit + condition conversion in setup()"]
        CI["c_ion = salt / 1000 (M)"]
    end
    subgraph HELP["utils condition helpers"]
        CALER["cal_er(T): cubic polynomial for water dielectric"]
        CALDH["cal_dh(c_ion, T): Bjerrum length to Debye length"]
    end
    subgraph OUT["DH_params dictionary"]
        ER["er = cal_er(T) * er_ref / 77.6"]
        DH["dh"]
        LMDF["lmd"]
    end
    BUILD["FFs.buildSystem / rG4sSystem"]
    EXPR["DH_ElecForce expression (dh, er baked in)"]

    T --> CALER
    T --> CALDH
    SALT --> CI --> CALDH
    CALER --> ER
    CALDH --> DH
    EREF --> ER
    LMDIN --> LMDF
    ER --> BUILD
    DH --> BUILD
    LMDF --> BUILD
    BUILD --> EXPR
```

**Dielectric constant.** `cal_er(T)` evaluates a cubic polynomial in Celsius temperature, `T_d = T − 273`:

```
er_t = 87.74 − 0.4008·T_d + 9.398e−4·T_d² − 1.41e−6·T_d³
```

This gives the temperature-dependent dielectric of water (≈77.6 at 300 K, hence the `77.6` in the rescaling denominator). The setup code then rescales it against a user-supplied reference: `er = cal_er(T) · er_ref / 77.6`. This lets a model built at er = 20 (HyRes protein convention) or er = 60 (iConRNA convention) retain the correct *temperature trend* while keeping the calibrated room-temperature magnitude.

**Debye screening length.** `cal_dh(c_ion, T)` computes the Bjerrum length and the 1:1-electrolyte Debye length:

```
lB = 16710 / (er_t · T)                      # nm; 16710 = e²/(4πε₀k_B) in nm·K
dh = sqrt(1 / (8π · lB · N_A · 1e−24 · c_ion))  # nm, c_ion in M
```

Note that `cal_dh` internally calls `cal_er` — the screening length is itself temperature-dependent through both `lB` and `T`. Worked values at T = 300 K (er ≈ 77.6, lB ≈ 0.718 nm), verified against the formula above:

| Monovalent salt (mM) | dh (nm) |
|---|---|
| 10 | 3.03 |
| 50 | 1.36 |
| 100 | 0.96 |
| 150 | 0.78 |
| 500 | 0.43 |
| 1000 | 0.30 |

The commented-out legacy implementation (`dh = 0.304/sqrt(c_ion)`) confirms the room-temperature convention the current code reproduces exactly. A commented alternative retained in the file (`dh = 0.304/np.sqrt(c_ion)`) documents the room-temperature shortcut this replaces.

Sources: [utils.py](HyresBuilder/utils.py#L183-L199), [utils.py](HyresBuilder/utils.py#L306-L315), [utils.py](HyresBuilder/utils.py#L269-L275)

> [!TIP]
> Because `dh` and `er` are f-string-interpolated into the force expression rather than stored as OpenMM global parameters, changing temperature or salt mid-run (e.g., for a melting curve) requires rebuilding the `System` — there is no supported in-place mutation of solution conditions.

## Mg²⁺-Mediated Charge Renormalization: the Lambda Parameter

Two functions in `utils.py` compute `lmd`, the scaling factor applied to P–MG pairs. Both share the same final Hill-type saturation formula but differ in how they estimate the fraction of condensed Mg²⁺ ions (`nMg`):

**Direct route — `nMg2lmd(cMg, T, F, M, n, RNA)`.** Maps an Mg²⁺ concentration (mM) through a Hill function with sequence-context-specific fitted parameters:

| RNA context | `F` | `M` (mM, Hill K½) | `n` (Hill exponent) |
|---|---|---|---|
| `rA` | 0.54 | 0.94 | 0.59 |
| `rU` | 0.48 | 1.31 | 0.85 |
| `CAG` | 0.53 | 0.68 | 0.28 |

```
nMg   = F · (cMg/M)ⁿ / (1 + (cMg/M)ⁿ)
nMg_T = nMg + 0.0012 · (T − 303)          # linear temperature correction above 30 °C
lmd   = 1.265 · (nMg_T/0.172)^0.625 / (1 + (nMg_T/0.172)^0.625)    # calibrated for er = 20
```

A `cMg = 0` input short-circuits to `lmd = 0`, and custom RNA contexts require the user to supply `F`, `M`, `n` explicitly or the function exits.

**Chain-aware route — `estimate_lmd(cNa, cMg, length, Rg, T)`.** Estimates counterion condensation from polymer physics, using the empirical nMg model of *Biophys. J.* 2010 (doi: 10.1016/j.bpj.2010.06.029) converted to `lmd` per the PNAS 2025 iConRNA parameterization (doi: 10.1073/pnas.2504583122). It requires the chain length `N` and a measured or expected radius of gyration `Rg`:

```
Rg0   = 0.406·N + 130/(N + 11)             # reference Rg for the length
A     = 0.65 + (4.2/N)·(Rg/Rg0)²
B     = 1.8 − (9.8/N)·(Rg/Rg0)²
Na_Mg = 10^B · cMg^A
nMg   = 0.47 · Na_Mg / (Na_Mg + cNa)
```

The output feeds the same Hill conversion as `nMg2lmd`. Note the dielectric coupling visible in the source: the leading coefficient `1.265` is calibrated for `er = 20`, with a commented alternative `1.480` for `er = 60` in both functions. The `lmd` value reaches `DH_params` either directly from `params.lmd` (in `setup` and `rG4s_setup`, defaulting to 0 via `getattr(params, "lmd", 0)`) or as a required attribute (in `iConRNA_setup`).

Sources: [utils.py](HyresBuilder/utils.py#L145-L181), [utils.py](HyresBuilder/utils.py#L155-L157), [utils.py](HyresBuilder/utils.py#L695-L696), [utils.py](HyresBuilder/utils.py#L275)

> [!TIP]
> The lambda calibration is dielectric-dependent: coefficient 1.265 pairs with er = 20 and the commented 1.480 with er = 60. When you change `er_ref`, swap the corresponding coefficient in `nMg2lmd`/`estimate_lmd`, or your Mg²⁺ scaling will be inconsistent with the electrostatics it modifies.

## Setup Entry Points Compared

All four setup functions share the same seven-stage pipeline, but they assemble `DH_params` differently. The module-interaction structure is:

```mermaid
flowchart LR
    subgraph U["HyresBuilder.utils"]
        S1["setup()"]
        S2["setup2() legacy CLI"]
        S3["rG4s_setup()"]
        S4["iConRNA_setup()"]
        H["cal_er / cal_dh"]
    end
    F1["FFs.buildSystem"]
    F2["rG4sFF.rG4sSystem"]
    S1 -- "DH_params {dh, er, lmd}" --> F1
    S2 -- "DH_params {temp, dh, ke, er, lmd}" --> F1
    S3 -- "DH_params {dh, er, lmd, GG}" --> F2
    S4 -- "DH_params (lmd required)" --> F1
    S1 --> H
    S2 --> H
    S3 --> H
    S4 --> H
```

| Entry point | `er` rescaling | `lmd` source | Extra `DH_params` keys | Target builder |
|---|---|---|---|---|
| `setup` | `cal_er(T)·er_ref/77.6` | `params.lmd` (default 0) | — | `FFs.buildSystem` |
| `setup2` | `cal_er(T)·60.0/77.6` (hardcoded) | `args.Mg` passed through *as the raw value* | `temp`, `ke` | `FFs.buildSystem` |
| `rG4s_setup` | `cal_er(T)·er_ref/77.6` | `params.lmd` (default 0) | `GG` (G–G pair strength, kcal/mol) | `rG4sFF.rG4sSystem` |
| `iConRNA_setup` | `cal_er(T)·er_ref/77.6` | `params.lmd` (**required**) | — | `FFs.buildSystem` |

Two guard rails apply across the pipeline. Any setup invoked with Mg²⁺ scaling (`lmd ≠ 0`) under the `'non'` (non-periodic) ensemble terminates with an error, because explicit Mg²⁺ beads require periodic boundary conditions. And in `FFs.buildSystem`, missing `dh`, `lmd`, or `er` keys raise a `ValueError` listing the absent parameters before any force is constructed. For direct programmatic use (bypassing `setup`), the docstring example shows the canonical hand-built dictionary: `{'dh': 1.2*unit.nanometer, 'lmd': 0.0, 'er': 80.0}`.

Sources: [utils.py](HyresBuilder/utils.py#L285-L287), [utils.py](HyresBuilder/utils.py#L435-L451), [utils.py](HyresBuilder/utils.py#L547-L563), [FFs.py](HyresBuilder/FFs.py#L162-L166), [FFs.py](HyresBuilder/FFs.py#L150-L151)

## Operational Notes for Tuning Electrostatics

For per-force energy decomposition, every registered force — including `DH_ElecForce` — is assigned a unique `ForceGroup` index after construction, so you can isolate electrostatic energies with `Context.getState(getEnergy=True, groups={i})` and monitor, for instance, how the P–MG scaled contribution evolves during condensate formation. The practical checklist when configuring solution conditions:

1. **Supply `salt` in mM and `temp` in K**; the conversion to molar and to Celsius happens internally (`c_ion = salt/1000`, `T_d = T − 273`).
2. **Choose `er_ref` deliberately**: it fixes the magnitude of `er` around which the temperature polynomial pivots; the Debye length responds through `cal_er`.
3. **Never mix `lmd ≠ 0` with `ensemble = 'non'`** — explicit Mg²⁺ beads are periodic-only.
4. **Rebuild, don't patch**: `dh`, `er`, and `lmd` are constants in the compiled expression, so condition sweeps require reconstructing the system (relevant to workflows on [Umbrella Sampling Workflow](25-umbrella-sampling-workflow)).
5. **Keep the `lmd` calibration and `er_ref` consistent**, per the coefficient coupling documented above.

For the architectural context of how `DH_ElecForce` sits among the other five custom forces in the registration order — and how the `modification` hook lets you append forces after electrostatics but before the original `NonbondedForce` is dropped — see [Custom OpenMM Force Construction](14-custom-openmm-force-construction). The top-level workflow that feeds `params` into `setup()` is covered in [System Setup Pipeline](19-system-setup-pipeline), and the downstream production run on [Running Production MD](20-running-production-md). The rG4s-specific extension of the DH machinery (including the `GG` parameter riding in the same dictionary) is detailed in [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension), and the physical role of charge assignment in the underlying models is described in [HyRes Protein Model](7-hyres-protein-model) and [iConRNA & DNA Model](8-iconrna-and-dna-model).
