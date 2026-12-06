

The `idprg` package exposes a deliberately small Python surface: one function, `idprg.predict()`, turns amino-acid sequences into the statistics of the radius-of-gyration (R_g) distribution, and one companion module, `idprg.distribution`, lets you evaluate the full probability density P(R_g) itself. This page documents the installed Python API end-to-end — installation, the `predict` call and its output table, density and quantile evaluation, input validation, and how to choose between the two predictor backends. It stays at the API level; the underlying mathematics is covered by the Deep Dive pages linked at the end.

Sources: [idprg/__init__.py](idprg/__init__.py#L1-L10), [README.md](README.md#L1-L6)

## Installation

The package installs from the repository root with `pip install -e .`, which pulls six runtime dependencies: numpy, scipy, pandas, jax, equinox and optax. Python 3.10 or newer is required. Two optional extras exist — `.[paper]` adds matplotlib for the figure scripts and `.[test]` adds pytest — but neither is needed for prediction. Installing the package also registers the `idprg` command-line script, which is a thin wrapper over the same API (see [CLI Command Reference](21-cli-command-reference)).

```bash
pip install -e .            # numpy, scipy, pandas, jax, equinox, optax
```

Sources: [pyproject.toml](pyproject.toml#L10-L18), [README.md](README.md#L23-L26)

## The `predict` Function

`idprg.predict(sequences, closed_form=False)` is the only name exported in `__all__` and is the entry point for all predictions. Pass a single sequence as a plain string or a batch as a list of strings; a string input is automatically wrapped into a one-element list. The function computes sequence descriptors, asks one of the two backends for the distribution parameters (ln A, ln S_m, u), converts the shape parameter u to the scaling exponent ν, evaluates the distribution's moments by quadrature, and returns a **pandas DataFrame** with one row per sequence.

```python
import idprg

df = idprg.predict(["MDVFMKGLSK...", "GSHMSSG..."])   # network backend (default)
df_cf = idprg.predict(["MDVFMKGLSK..."], closed_form=True)  # 21-parameter closed form
```

Both backend models are **loaded lazily and cached** in a module-level dictionary on first use, so repeated `predict` calls pay the model-loading cost only once.

Sources: [idprg/__init__.py](idprg/__init__.py#L15-L34), [README.md](README.md#L45-L53)

The complete request lifecycle inside a single `predict` call is:

```mermaid
flowchart TD
    A["idprg.predict(sequences)"] --> E["descriptors.table(sequences)\none descriptor row per sequence"]
    E --> B{"closed_form?"}
    B -- "False (default)" --> C["network.load()\ncached after first call"]
    B -- "True" --> D["closed_form.load()\ncached after first call"]
    C --> F["network.parameters(net, spec, X)\nreturns ln A, ln S_m, u"]
    D --> G["closed_form.parameters(coef, X)\nreturns ln A, ln S_m, u"]
    F --> H["distribution.nu_of(u)"]
    G --> H
    H --> I["distribution.moments(lnA, lnSm, nu)\nmean, std, skewness, excess kurtosis"]
    I --> J["DataFrame:\nN, mean_rg, std_rg, skew, exkurt, nu, S_m, lnA"]
```

Sources: [idprg/__init__.py](idprg/__init__.py#L21-L34)

## Output DataFrame Reference

Each row of the returned DataFrame characterizes the predicted two-exponent distribution P(R_g) for one sequence. `mean_rg`, `std_rg` and `S_m` are in **nanometers**; `S_m` is the most probable R_g (the mode of the distribution), `nu` is the effective scaling exponent that sets the asymmetry, and `lnA` is the log-width parameter.

| Column | Type | Unit | Meaning |
|---|---|---|---|
| `N` | int | residues | Sequence length |
| `mean_rg` | float | nm | ⟨R_g⟩, the mean radius of gyration |
| `std_rg` | float | nm | σ(R_g), the width of the distribution |
| `skew` | float | — | Skewness of the R_g distribution |
| `exkurt` | float | — | Excess kurtosis of the R_g distribution |
| `nu` | float | — | Effective scaling exponent ν ∈ (1/3, 1), sets asymmetry |
| `S_m` | float | nm | Most probable R_g (mode of the distribution) |
| `lnA` | float | — | Log of A, the parameter controlling the width |

Sources: [idprg/__init__.py](idprg/__init__.py#L22-L34), [README.md](README.md#L36-L43)

> [!TIP]
> `predict` returns `S_m` already exponentiated, but `distribution.pdf` expects `ln S_m`. When chaining the two, remember the log: `distribution.pdf(rg, df.lnA[0], np.log(df.S_m[0]), df.nu[0])` — exactly the form used in the README and the reproduction tests.

## Computing the Full Density

The predicted distribution is the two-exponent form of Victor and Lhuillier; with s = R_g / S_m, p(s) ∝ exp(−A[s^δ/δ + s^−g/g]), where ν fixes the exponents δ = 1/(1−ν) and g = 3/(3ν−1). The `idprg.distribution` module turns the parameters in the DataFrame back into the density itself. The core idiom is three lines:

```python
import idprg
from idprg import distribution
import numpy as np

df = idprg.predict(["MDVFMKGLSK..."])
rg = np.linspace(1.0, 8.0, 400)                       # Rg values in nm
p = distribution.pdf(rg, df.lnA[0], np.log(df.S_m[0]), df.nu[0])   # density in nm^-1
```

The numpy-level functions all take `(lnA, lnSm, nu)` and **broadcast over proteins**, so you can pass parameter arrays of shape `(n_proteins,)` and get back grids of shape `(n_proteins, len(rg))`. `cdf` and `quantiles` are the exceptions: they work with scalar parameters only.

Sources: [idprg/distribution.py](idprg/distribution.py#L1-L11), [idprg/distribution.py](idprg/distribution.py#L49-L92), [README.md](README.md#L45-L53)

The full public surface of the numpy API in `distribution`:

| Function | Signature | Returns |
|---|---|---|
| `logpdf(rg, lnA, lnSm, nu)` | density in R_g, nm⁻¹ | ln p(R_g), broadcasts `rg` against parameter shape |
| `pdf(rg, lnA, lnSm, nu)` | density in R_g, nm⁻¹ | p(R_g) = exp(logpdf) |
| `grid(lnA, lnSm, nu)` | quadrature nodes | (R_g grid in nm, normalized density per unit ln R_g) |
| `moments(lnA, lnSm, nu)` | summary statistics | (⟨R_g⟩, σ, skewness, excess kurtosis) |
| `cdf(rg, lnA, lnSm, nu)` | cumulative probability | P(R_g′ ≤ rg), scalar parameters, interpolated |
| `quantiles(q, lnA, lnSm, nu)` | inverse CDF | R_g in nm at probabilities q, scalar parameters |
| `nu_of(u)` / `u_of(nu)` | parameter conversion | ν = 1/3 + (2/3)·expit(u) and its inverse |
| `exponents(nu)` | exponents | (g, δ): small-R_g wall and large-R_g tail exponents |

Sources: [idprg/distribution.py](idprg/distribution.py#L25-L68), [idprg/distribution.py](idprg/distribution.py#L71-L92)

The module also contains a parallel **JAX** API (`jax_terms`, `jax_logpdf`, `jax_logpdf_flat`) that takes u instead of ν and operates on fixed batches — it is what training, closed-form fitting and scoring use internally rather than what application code calls. Its study belongs to the training pages, but it shares the same quadrature grid as the numpy API, which is why the two stay numerically consistent.

Sources: [idprg/distribution.py](idprg/distribution.py#L9-L10), [idprg/distribution.py](idprg/distribution.py#L95-L118)

> [!TIP]
> Importing `idprg` has a global side effect: the package imports `distribution` first specifically to enable **float64 in JAX** (`jax.config.update("jax_enable_x64", True)`). If your own code uses JAX elsewhere in the same process, expect double precision after this import.

## Input Validation and Descriptors

Before prediction, every sequence is converted to nine model inputs (plus `N` and `mean_hydro`) by `descriptors.table(sequences)` — you rarely call this directly, but its error behavior shapes the API. Validation rules:

- Only the **20 standard amino acids** are accepted. Any other character (X, B, Z, lowercase after uppercasing, whitespace-stripped) raises `ValueError` listing the offending residues.
- Sequences shorter than **2 residues** raise `ValueError`.
- When batching, `table` prefixes the error with the 1-based sequence index (`sequence 3: non-standard residue(s) 'X'`), so you can locate the offending input in a large FASTA-derived list.
- Returned descriptors are rounded to **float32** to match exactly what the released models were trained on — a precondition for reproducing the stored predictions bit-for-bit.

Sources: [idprg/descriptors.py](idprg/descriptors.py#L1-L5), [idprg/descriptors.py](idprg/descriptors.py#L49-L59), [idprg/descriptors.py](idprg/descriptors.py#L106-L125), [README.md](README.md#L43-L43)

If you want raw access to the descriptor layer — for example to feed your own model — the module offers `descriptors(sequence)` (a dict for one sequence), `table(sequences)` (a DataFrame for many), and `encode(sequence)` (per-residue charge/hydropathy arrays). What the nine descriptors mean physically is documented in [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations) and [Contact Energy Window Descriptor](10-contact-energy-window-descriptor).

Sources: [idprg/descriptors.py](idprg/descriptors.py#L31-L32), [idprg/descriptors.py](idprg/descriptors.py#L106-L125)

## Choosing a Backend: Network vs Closed Form

The `closed_form` flag selects between two predictors that share one output distribution. The **network** (default) is an Equinox MLP mapping the nine standardized descriptors to distribution parameters; the **closed form** replaces the network with explicit linear regressions on four descriptors plus ln N, written out in full in `paper/closed_form.tex`. Both were trained by maximum likelihood against the same HPS1 simulation frames, and both return the same `(lnA, lnSm, u)` triple, so downstream code is identical — only accuracy and interpretability differ.

| Property | Network (default) | Closed form |
|---|---|---|
| Parameterization | MLP (width 512, depth 2, GELU), 268,808 parameters | 21 explicit linear coefficients |
| Selected by | `closed_form=False` (default) | `closed_form=True` |
| ⟨R_g⟩ error, validation | 1.84% | 2.53% |
| σ error, validation | 4.73% | 5.81% |
| W₁ distance, validation | 1.47% | 1.79% |
| NLL per frame, validation | 1.1525 | 1.1620 |
| Released artifact | `model/network.eqx` + `model/network.json` | `model/closed_form.json` |

Sources: [README.md](README.md#L7-L12), [README.md](README.md#L62-L67), [model/network.json](model/network.json#L53-L60), [idprg/network.py](idprg/network.py#L1-L11), [idprg/closed_form.py](idprg/closed_form.py#L1-L7)

For advanced use you can bypass `predict` and drive a backend directly — this is how the library's own evaluation and tests consume the models:

```python
from idprg import network, closed_form, descriptors, distribution

X = descriptors.table(["MDVFMKGLSK..."])
net, spec = network.load()                      # released model from model/
lnA, lnSm, u = network.parameters(net, spec, X)

coef = closed_form.load()                       # released coefficients
lnA2, lnSm2, u2 = closed_form.parameters(coef, X)

nu = distribution.nu_of(u)                      # same conversion predict() applies
```

Both `parameters` functions accept any descriptor table, including rows of `data/proteins.csv`, and return numpy arrays of `(ln A, ln S_m, u)`. The network path additionally standardizes inputs using the means and standard deviations stored in `network.json`, so never feed raw descriptor values to `net.params`.

Sources: [idprg/network.py](idprg/network.py#L55-L74), [idprg/closed_form.py](idprg/closed_form.py#L36-L68), [tests/test_reproduce.py](tests/test_reproduce.py#L47-L62)

## Architecture Overview

The API is organized in three layers with a clean dependency direction: your code touches only `predict` and `distribution`; the backend modules are interchangeable parameter sources; and the released model artifacts live outside the code as data files under `model/`.

```mermaid
graph LR
    subgraph user["Your code"]
        U["idprg.predict(sequences)"]
    end
    subgraph pkg["idprg package"]
        DESC["descriptors\nsequence → 9 inputs"]
        NET["network\nparameters()"]
        CF["closed_form\nparameters()"]
        DIST["distribution\npdf · moments · cdf · quantiles"]
    end
    subgraph art["model/ artifacts"]
        EQX["network.eqx + network.json"]
        CFJ["closed_form.json"]
    end
    U --> DESC
    U --> NET
    U --> CF
    DESC --> NET
    DESC --> CF
    NET --> EQX
    CF --> CFJ
    NET --> DIST
    CF --> DIST
    DIST --> U
```

Sources: [idprg/__init__.py](idprg/__init__.py#L11-L21), [README.md](README.md#L101-L110)

The following paper figure shows the kind of sequence-level shape information this API yields — predicted size scaling as a function of sequence composition:

![Shape from sequence](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig23_shape_from_sequence.png?raw=true)

Sources: [paper/figures](paper/figures#L0-L0)

## Behavior Notes and Gotchas

A few verifiable behaviors worth knowing before production use. First, predictions reproduce **HPS1 coarse-grained simulations at 298 K and 150 mM salt** — the model predicts what that force field gives, not experiment; against SAXS data its error is essentially that of the force field. Second, all accuracy numbers quoted above were measured on proteins sharing no 30%-identity sequence cluster with a training protein, so they represent genuinely out-of-sample error. Third, the released artifacts are integrity-checked: the SHA-256 of `network.eqx` is pinned inside `network.json` and verified by the test suite, so a corrupted model file cannot silently change predictions.

Sources: [README.md](README.md#L76-L76), [README.md](README.md#L55-L59), [tests/test_reproduce.py](tests/test_reproduce.py#L19-L21)

Two further details matter for reproducibility. The quadrature underlying `moments`, `cdf` and `quantiles` runs on a fixed 4001-point grid over t = ln s ∈ [−3, 2], and the reproduction tests confirm its self-consistency to 1e-6 (density integrates to 1; moments match numeric integration; the mode lands exactly at S_m). And the distribution functions handle numerical safety internally — exponentials are clipped at 700 to avoid overflow — so you can evaluate extreme parameter values without special handling.

Sources: [idprg/distribution.py](idprg/distribution.py#L20-L22), [idprg/distribution.py](idprg/distribution.py#L38-L39), [tests/test_reproduce.py](tests/test_reproduce.py#L64-L73)

## Where to Go Next

If you have not yet run the CLI examples, start with [Quick Start](2-quick-start), then map files to responsibilities in [Repository Layout](4-repository-layout). To go deeper from this page, the natural progression is: the distribution you just learned to evaluate is derived in [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) with its numerics in [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation); the descriptor inputs are unpacked in [HPS1 Residue Parameters](8-hps1-residue-parameters) and [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations); the two backends are dissected in [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) and [21-Parameter Closed Form](13-21-parameter-closed-form); and the same API invoked through the shell is documented in [CLI Command Reference](21-cli-command-reference). For how the accuracy numbers in the backend table were computed, see [Evaluation Metrics Reference](17-evaluation-metrics-reference).