

This page documents the **end-to-end operational pipeline** for reweighting a simulated conformational ensemble against small-angle X-ray scattering (SAXS) data in SOURSOP. Where [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) and [COPER Ensemble Reweighting](16-coper-ensemble-reweighting) cover the reweighting *algorithms*, this page covers the *workflow*: assembling per-conformer scattering profiles, resolving the SAXS scale ambiguity, selecting regularisation, validating the fit, and propagating the resulting weights into every downstream SOURSOP observable. The reference implementation of this workflow lives in `demo_examples/pnt_saxs_reweighting/`, which reweights a 600-conformer STARLING ensemble of the N-terminal region of PNt against a single experimental SAXS curve using four different reweighters.

Sources: [README.md](demo_examples/pnt_saxs_reweighting/README.md#L1-L15), [ssbme.py](soursop/ssbme.py#L13-L47), [coper.py](soursop/sscoper.py#L13-L35)

## Workflow at a Glance

The pipeline has six stages. Stages 1–3 prepare data; stages 4–6 fit, validate, and apply. The central architectural decision is made in Stage 3 — **how the arbitrary SAXS intensity scale is handled** — because this determines which reweighter class you use.

```mermaid
flowchart TD
    A["Stage 1<br/>Experimental profile<br/>(q, I_exp, sigma)"] --> C["Stage 2<br/>Per-frame computed profiles<br/>stacked into (n_frames, m) matrix"]
    B["SSTrajectory<br/>(XTC + PDB ensemble)"] -.->|frames align 1:1| C
    A --> D
    C --> D["Stage 3<br/>Common q-grid + scale handling"]
    D -->|"marginalise scale"| E["BMECustom<br/>+ custom cost function"]
    D -->|"pre-scale (fixed)"| F["BME / COPER<br/>ExperimentalObservable per q-point"]
    D -->|"fit scale iteratively"| G["iBME / iCOPER"]
    E --> H["Stage 4<br/>Regularisation selection<br/>theta_scan (L-curve) / chi2_limit_scan"]
    F --> H
    G --> H
    H --> I["Stage 5<br/>Validate: phi, N_eff, chi2, diagnostics"]
    I -->|pass| J["Stage 6<br/>Apply weights downstream<br/>weights=result.weights"]
    I -->|phi collapses / chi2 > 2| K["Increase theta or loosen errors<br/>re-enter Stage 4"]
    K --> H
```

Sources: [README.md](demo_examples/pnt_saxs_reweighting/README.md#L17-L24), [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L8-L37)

## Stage 0 — Data Ingredients

The workflow requires four inputs. The demo directory ships all of them for PNt, and the file layout is the contract the notebooks rely on:

| Ingredient | File(s) | Role |
|---|---|---|
| Experimental profile | `pnt.dat` | Three columns: `q` (Å⁻¹), `I(q)`, `σ(I)` — 1268 q-points |
| Computed per-frame profiles | `saxs_frames/frame_NNNNN.dat` | One two-column (`q`, `I(q)`) curve per conformer; 600 files; `frame_00000.dat` ↔ trajectory frame 0 |
| Conformational ensemble | `pnt_STARLING.xtc` (+ `.pdb`) | The STARLING ensemble loaded via `SSTrajectory` |
| Optional derived observables | `guiner_analysis/pnt_guinier.txt`, `mff_analysis/pnt_MFF_fit.txt` | Guinier Rg = 49.85 ± 0.37 Å; MFF Rg = 51.11 ± 0.13 Å, for scalar-observable fits |

The computed curves may be produced by any external SAXS forward model (FoXS, CRYSOL, Pepsi-SAXS, or STARLING's built-in calculator); SOURSOP consumes their *output files*, it does not compute scattering profiles itself. The only hard requirement is that all per-frame profiles share one computed q-grid and that their frame ordering matches the trajectory.

Sources: [README.md](demo_examples/pnt_saxs_reweighting/README.md#L55-L68)

## Stage 1 — Assemble the Observable Matrix

Load the experimental profile, stack the per-frame curves column-wise, and place both on a **common q-grid**. The experimental and computed grids never match in practice (1268 experimental points vs 100 computed points for PNt), and extrapolation beyond the overlap is meaningless, so the notebooks restrict to the overlapping range and linearly interpolate the experimental intensity and error onto the computed grid:

```python
exp = np.loadtxt("pnt.dat")
q_exp, I_exp_raw, sigma_exp_raw = exp[:, 0], exp[:, 1], exp[:, 2]

frame_files = sorted(glob.glob("saxs_frames/frame_*.dat"))
q_calc = np.loadtxt(frame_files[0])[:, 0]                       # shared computed q-grid
calc = np.array([np.loadtxt(f)[:, 1] for f in frame_files])     # (n_frames, m_calc)

mask = (q_calc >= q_exp.min()) & (q_calc <= q_exp.max())
q = q_calc[mask]
I_exp = np.interp(q, q_exp, I_exp_raw)
sigma_exp = np.interp(q, q_exp, sigma_exp_raw)
C = calc[:, mask]                          # (n_frames, m) on the common grid
```

For PNt this yields a `(600, 76)` matrix `C` — one row per conformer, one column per common q-point. This matrix is the `calculated_values` argument for every reweighter in `ssbme` and `sscoper`; the reweighters never see q-values, only this matrix and the experimental vector, so grid alignment is entirely your responsibility.

Sources: [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L96-L143), [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L181-L191)

> [!TIP]
> The frame ordering invariant is the single most fragile point of the workflow: `result.weights[i]` corresponds to row `i` of `calculated_values` *and* to trajectory frame `i`. Sort the frame files deterministically (`sorted(glob.glob(...))`) and assert `protein.n_frames == n_frames` before applying weights — the reference notebooks do exactly this. See the caveat block in the notebook at lines 696–697.

## Stage 2 — The SAXS Scale Problem

Computed and experimental SAXS intensities differ by an arbitrary multiplicative factor (instrument units, concentration normalisation) — roughly **781×** for the PNt dataset. Every strategy in this workflow is ultimately a different answer to one question: *what do you do with that scale?* The four reweighters embody three strategies:

| Strategy | Reweighter(s) | Mechanism | When to use |
|---|---|---|---|
| **Fixed** | `BME`, `COPER` | Pre-scale computed curves once (e.g. from the prior average), then compare values directly | Scale is known, or you accept a one-shot estimate |
| **Fitted** | `iBME`, `iCOPER` | Weighted linear regression refits a global scale α and offset β before each maxent step, iterating to convergence | Unknown global scale/offset; the EROS-motivated SAXS case |
| **Marginalised** | `BMECustom` | A user-supplied cost function eliminates the scale analytically *inside* the goodness-of-fit | Unknown scale, or any bespoke cost (robust losses, per-region weighting) |

```mermaid
flowchart LR
    subgraph fixed ["Fixed (BME / COPER)"]
        C1["C_raw"] -->|"alpha0 from prior avg"| C2["C = alpha0 * C_raw"] --> C3["compare directly"]
    end
    subgraph fitted ["Fitted (iBME / iCOPER)"]
        D1["raw values"] --> D2["regression: fit alpha, beta"] --> D3["maxent step"] --> D2
    end
    subgraph marg ["Marginalised (BMECustom)"]
        E1["raw values"] --> E2["cost(w) computes<br/>alpha*(w) analytically"] --> E3["scale-invariant reduced chi2"]
    end
```

Sources: [ssbme.py](soursop/ssbme.py#L21-L46), [coper.py](soursop/sscoper.py#L46-L60), [coper_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/coper_saxs_reweighting.ipynb#L113-L125)

## Stage 3 — Fit, Per Reweighter

### BMECustom: marginalised-scale fit against the full curve

`BMECustom` minimises the penalty objective `L(w) = cost(w) + θ·D_KL(w‖w⁰)` directly over the N frame weights on the simplex, with a pluggable cost of contract `cost_function(experiment, calculated_values, weights) -> float`. The reference implementation marginalises the SAXS scale in closed form — for any candidate ensemble average, the least-squares optimal scale is `α* = Σₖ avgₖ·Iₖ/σₖ² / Σₖ avgₖ²/σₖ²`, giving a scale-invariant reduced χ²:

```python
def optimal_scale(avg, experiment, sigma):
    """Least-squares multiplicative scale bringing `avg` onto `experiment`."""
    return np.sum(avg * experiment / sigma**2) / np.sum(avg**2 / sigma**2)

def saxs_chi2(experiment, calculated_values, weights):
    """Reduced chi^2 with the overall SAXS scale marginalised analytically."""
    avg = weights @ calculated_values
    alpha = optimal_scale(avg, experiment, sigma_exp)
    return float(np.mean(((alpha * avg - experiment) / sigma_exp) ** 2))

bme = BMECustom(I_exp, C, cost_function=saxs_chi2)
result = bme.fit(theta=10.0)
```

One non-obvious calibration detail: because `BME` internally minimises `(m/2)·χ²_red + θ·D_KL` while `BMECustom` minimises `χ²_red + θ·D_KL`, `BMECustom(...).fit(theta = 2·theta_bme/m)` reproduces `BME(...).fit(theta=theta_bme)`. The reduced form is deliberate — it keeps penalty strength independent of profile length, so a 500-point curve and a 50-point curve use comparable `theta`.

Sources: [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L241-L272), [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L330-L334), [ssbme.py](soursop/ssbme.py#L1719-L1759)

### COPER: hard χ²-constraint fit at a fixed scale

`COPER` inverts the problem: instead of dialling a penalty, you *specify the target fit* and it returns the highest-entropy ensemble reaching it, via the two-step procedure of Leung et al. — (1) minimise χ² over the simplex to test **feasibility**, then (2) maximise entropy subject to `χ² ≤ chi2_limit`. Because COPER compares values directly, pre-scale the computed matrix first (here from the prior average) and wrap each q-point in an `ExperimentalObservable`:

```python
alpha0 = optimal_scale(C_raw.mean(axis=0), I_exp, sigma_exp)
C = alpha0 * C_raw

observables = [ExperimentalObservable(value=I_exp[k], uncertainty=sigma_exp[k])
               for k in range(q.size)]

coper = COPER(observables, C)
result = coper.fit(chi2_limit=1.5)
```

For PNt at `chi2_limit=1.5`: step-1 minimum χ² = 0.731 (feasible), step-2 final χ² = 1.500, φ = 0.605, entropy reduction ΔS = −0.502 ≡ ⟨ΔG⟩/kT = 0.502. COPER's signature diagnostic is **infeasibility**: request a χ² below the step-1 minimum and it reports `feasible=False` and returns the closest achievable fit rather than silently over-fitting — a hard signal that ensemble and data are genuinely inconsistent. Use `iCOPER` instead when the scale must be fitted iteratively; both expose `chi2_limit_scan` as the analogue of the BME theta scan.

Sources: [coper_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/coper_saxs_reweighting.ipynb#L96-L126), [coper_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/coper_saxs_reweighting.ipynb#L179-L197), [coper.py](soursop/sscoper.py#L17-L44)

### BME / iBME: scalar and scale-fitting variants

`BME` fits a list of scalar `ExperimentalObservable`s — in the SAXS workflow this means derived quantities such as a single Guinier- or MFF-extracted Rg (49.85 ± 0.37 Å / 51.11 ± 0.13 Å for PNt). `iBME` additionally fits the global scale/offset via weighted linear regression at every iteration, making it the drop-in choice for raw SAXS intensities with unknown normalisation; convergence is tracked via `result.ibme_iterations` (per-iteration scale, offset, χ², diff) and `result.scale` / `result.offset` report the net transform.

Sources: [README.md](demo_examples/pnt_saxs_reweighting/README.md#L19-L24), [README.md](demo_examples/pnt_saxs_reweighting/README.md#L63-L64), [ssbme.py](soursop/ssbme.py#L27-L33), [ssbme.py](soursop/ssbme.py#L304-L314)

## Stage 4 — Selecting the Regularisation

For the BME family, `theta` trades fit quality against deviation from the prior; select it by scanning and taking the **L-curve knee** rather than guessing:

```python
scan = bme.scan_theta(theta_range=(0.1, 1000.0), n_points=12, verbose=False)
result = bme.fit(theta=scan.optimal_theta, verbose=False)
```

| Parameter | Default | Meaning |
|---|---|---|
| `theta_range` | `(0.01, 10.0)` | `(min, max)` tuple for a generated grid, or an explicit array of values |
| `n_points` | 15 | Grid size (12 in the reference scan) |
| `log_scale` | `True` | Log-spaced grid |
| `method` | `"perpendicular"` | Knee-selection algorithm |
| `fit_kwargs` | `None` | Forwarded to each `fit` call (e.g. `ftol`, `max_ibme_iterations` for iBME) |

The scan returns a `ThetaScanResult` with `theta_values`, `chi_squared_values`, `phi_values`, `kl_divergence_values`, per-theta `results`, and the chosen `optimal_theta`. For PNt the knee sits at θ ≈ 2.85, refitting there drops the cost from 4.40 to 1.13 while retaining φ = 0.775 (~465 of 600 frames). `BME.scan_theta` and `iBME.scan_theta` reuse the same machinery with `reweighter="bme"` / `"ibme"` respectively; the COPER counterpart is `chi2_limit_scan` / `COPER.scan_chi2_limit`.

Sources: [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L371-L373), [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L441-L446), [ssbme.py](soursop/ssbme.py#L542-L604), [ssbme.py](soursop/ssbme.py#L1400-L1436), [coper.py](soursop/sscoper.py#L66-L69)

## Stage 5 — Validate Before You Trust

A lower χ² is only meaningful if the ensemble retains diversity. Every result object exposes the same validation surface: `phi` (effective frame fraction, `exp(−D_KL(w‖w⁰))`), two effective-sample-size estimates (entropy-based `N·φ` and Renyi-2 `1/Σwᵢ²`), and `print_diagnostics()` which raises warnings for four failure modes:

| Symptom | Threshold | Interpretation & remedy |
|---|---|---|
| `Low Phi` | φ < 0.5 | Over-fitting — a few conformers carry everything; increase θ or loosen σ |
| `Low effective sample size` | `1/Σwᵢ² < 0.1·N` | Same pathology, different estimator |
| `Large weight range` | max/min > 3 orders | Weight concentration; increase θ |
| `High final reduced chi-squared` | χ² > 2 | Under-fitting — observables may be incompatible with the ensemble |
| Fit failure (NaN φ/χ²) | `success=False` | Optimizer did not converge; weights are not a reweighting |

For PNt's accepted BMECustom fit: φ = 0.775, N_eff = 464.7 (entropy) / 323.2 (Renyi-2), cost 4.40 → 1.13, status OK. The comparison notebook adds a cross-check at matched operating point: at φ ≈ 0.6, `BME` and `COPER` (both pre-scaled) produce weight correlations ≈ 1.0 — the penalty and hard-constraint forms trace one maximum-entropy curve, and the visible differences between methods come from scale handling, not algorithm choice. Note that a flat L-curve (cost barely changing across the whole scan) means the prior already agrees with the data and reweighting is unnecessary.

Sources: [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L524-L585), [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L682-L699), [ssbme.py](soursop/ssbme.py#L438-L482), [README.md](demo_examples/pnt_saxs_reweighting/README.md#L41-L53)

## Stage 6 — Apply Weights Across SOURSOP

Posterior weights are an ordinary per-frame probability vector and plug into the package-wide `weights=` argument, making the reweighting affect *every* observable, not just SAXS:

```python
traj = SSTrajectory("pnt_STARLING.xtc", "pnt_STARLING.pdb")
protein = traj.proteinTrajectoryList[0]
assert protein.n_frames == n_frames   # frame alignment guard

rg = protein.get_radius_of_gyration()                        # per-frame Rg
rg_prior = float(np.mean(rg))
rg_reweighted = protein.get_radius_of_gyration(weights=result.weights)
```

| Quantity | Prior (uniform) | SAXS-reweighted |
|---|---|---|
| ⟨Rg⟩ via `weights=` | 57.10 Å | 52.91 Å |
| Rg histogram | `weights=np.full(n, 1/n)` | `weights=result.weights` |
| Full-curve χ² | 4.40 | 1.13 |

Two additional post-fit tools matter for advanced use: `result.predict(other_matrix)` applies the fitted weights to any independent per-frame observable (useful for cross-validation against data not included in the fit), and `result.reweighting_factors` reports per-frame factors `rᵢ = wᵢ/w⁰ᵢ`. For the general weight plumbing underlying this stage — priors, weight propagation, and trajectory integration — see [Frame Weights System](14-frame-weights-system).

Sources: [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L593-L634), [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L661-L674), [ssbme.py](soursop/ssbme.py#L1587-L1619), [README.md](demo_examples/pnt_saxs_reweighting/README.md#L28-L39)

## Which Reweighter for Which Job

| Decision factor | `BME` | `iBME` | `BMECustom` | `COPER` / `iCOPER` |
|---|---|---|---|---|
| Observable form | Scalars | Scalars | Full vector/matrix profile | Scalars (per-q-point) |
| Scale handling | fixed | fitted (α, β) | marginalised in cost | fixed / fitted |
| Control knob | `theta` | `theta` | `theta` (rescaled: θ_bme = m·θ/2) | `chi2_limit` (default 1.0) |
| Reports infeasibility | no | no | no | **yes** (`feasible=False`) |
| Custom cost | no | no | **yes** | no |
| PNt result (matched φ≈0.6) | χ² 1.39 | χ² 1.57 | **χ² 0.76** | χ² 1.39 |

The headline lesson from the head-to-head comparison: fitting the full raw curve strictly dominates fitting a single derived Rg (χ² 1.13 vs 2.94–3.05), and at a matched effective sample size the algorithm choice matters less than the scale treatment — marginalising it (`BMECustom`) reached χ² 0.76 where fixed-scale fits plateaued at 1.39.

Sources: [README.md](demo_examples/pnt_saxs_reweighting/README.md#L28-L53), [ssbme.py](soursop/ssbme.py#L1745-L1759), [coper.py](soursop/sscoper.py#L155-L158)

> [!TIP]
> When porting a `theta` tuned with plain `BME` to `BMECustom`, don't reuse the number: `BMECustom` minimises the *reduced* χ² while `BME` minimises `(m/2)·χ²_red`, so the equivalent conversion is `theta_bmeCustom = 2·theta_bme / m` (and θ_bme = m·θ/2 in reverse). This is documented in the `BMECustom` class docstring at ssbme.py lines 1745–1759.

## Troubleshooting Reference

| Problem | Likely cause | Fix |
|---|---|---|
| φ collapses toward 0 after fit | θ too small for the data's demands | Increase θ, or loosen experimental σ; re-run `scan_theta` and inspect the L-curve shape |
| χ² barely moves across the whole scan | Prior already agrees with experiment | No reweighting needed — the data contains no new information |
| COPER reports `feasible=False` | No reweighting of this ensemble can reach the requested χ² | Lower the target toward the step-1 minimum, or accept ensemble/data incompatibility |
| Weights seem shuffled downstream | Frame file ordering not matched to trajectory | Re-sort frame files deterministically; assert `protein.n_frames == n_frames` |
| χ² computed on mismatched grids | Interpolation skipped or wrong direction | Interpolate experiment onto the computed grid within the overlap only |
| iBME flagged `success=False` | Outer loop hit `max_ibme_iterations` before `ftol` convergence | Raise `max_ibme_iterations` or loosen `ftol` via `fit_kwargs` |
| One-sided restraints silently ignored | Unbounded optimizer paired with `upper`/`lower` constraints | Use `L-BFGS-B` (default), `TNC`, `SLSQP`, or `trust-constr` |

Sources: [ssbme.py](soursop/ssbme.py#L438-L482), [ssbme.py](soursop/ssbme.py#L196-L224), [ssbme.py](soursop/ssbme.py#L1350-L1361), [coper_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/coper_saxs_reweighting.ipynb#L191-L197), [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb#L682-L699)

## Next Steps

All four reference notebooks are self-contained and executable top-to-bottom: start with [bmecustom_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/bmecustom_saxs_reweighting.ipynb) for the recommended marginalised-scale workflow, then [coper_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/coper_saxs_reweighting.ipynb) for the hard-constraint alternative and feasibility testing, and finish with [reweighting_method_comparison.ipynb](demo_examples/pnt_saxs_reweighting/reweighting_method_comparison.ipynb) to see all four reweighters at matched effective sample size. For the mathematical foundations of the maxent objective and the L-curve, continue to [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) and [COPER Ensemble Reweighting](16-coper-ensemble-reweighting); for how weights propagate through trajectory observables, see [Frame Weights System](14-frame-weights-system) and the end-to-end notebooks catalogued in [Worked Examples and Notebooks](4-worked-examples-and-notebooks).
