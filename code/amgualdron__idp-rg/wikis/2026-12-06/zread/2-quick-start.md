
This page takes you from a fresh clone to your first predicted radius-of-gyration distribution in under five minutes. You will install the package, verify it against the released models, and run one prediction from both the command line and Python — no simulation data, GPU, or prior knowledge of the codebase required. Everything here covers only the *prediction* path; training, evaluation, and reproduction workflows are pointered to their dedicated pages at the end.

## What One Prediction Gives You
`idprg` predicts the **full equilibrium distribution P(R_g)** of the radius of gyration of an intrinsically disordered protein from its amino-acid sequence — mean, width, skewness and tails included. The predictions reproduce HPS1 coarse-grained molecular dynamics at 298 K and 150 mM salt, and the output is the two-exponent distribution of Victor and Lhuillier, parameterized by `(ln A, S_m, ν)` where `S_m` is the most probable R_g and `ν ∈ (1/3, 1)` sets the asymmetry.

Two interchangeable predictors share this one output distribution: **the network** (default), an MLP on nine sequence descriptors trained by maximum likelihood on the MD frames of 3,223 proteins, and **the closed form**, a 21-parameter formula linear in four descriptors. For a beginner, the practical difference is a single flag; accuracy differences are small (validation errors of 1.84% vs 2.53% on ⟨R_g⟩).

![Example P(Rg) prediction](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig0_intro_example.png?raw=true)

Sources: [README.md](README.md#L1-L19), [idprg/__init__.py](idprg/__init__.py#L1-L6)

## Prerequisites and Installation
The package needs **Python ≥ 3.10** and six scientific dependencies: numpy, scipy, pandas, jax, equinox, and optax — all installed automatically. The `idprg` console command is registered by the packaging configuration, so installation is a single editable install from the repository root:

| Command | What it installs | When you need it |
|---|---|---|
| `pip install -e .` | numpy, scipy, pandas, jax, equinox, optax | All predictions, the CLI, and the tests |
| `pip install -e ".[paper]"` | Above + matplotlib | Only for regenerating paper figures (`paper/make_figures.py`) |
| `pip install -e ".[test]"` | Above + pytest | Optional — the tests also run as a plain script |

The whole setup journey for a beginner looks like this:

```mermaid
flowchart TD
    A["1. Clone the repository"] --> B["2. pip install -e ."]
    B --> C["3. python -m pytest tests/  (verifies the released models; no frame store needed)"]
    C --> D["4. idprg predict SEQUENCE"]
    D --> E{"Where next?"}
    E -->|"Full P(Rg) curve"| F["--density densities.csv"]
    E -->|"A batch of proteins"| G["--fasta proteins.fasta --out predictions.csv"]
    E -->|"Analytic alternative"| H["--closed-form"]
```

Sources: [pyproject.toml](pyproject.toml#L1-L22), [README.md](README.md#L21-L26)

## Step 1: Verify Your Installation
Before predicting anything, run the reproduction checks. They need **no MD frame store** and take moments: they hash-check that `model/network.eqx` is the released network, recompute descriptors and benchmark predictions, and compare both models against the stored per-protein results to 1e-10 precision:

```bash
python -m pytest tests/          # if you installed pytest
python tests/test_reproduce.py   # works without any extras
```

Each `test_*` name in the output corresponds to one verifiable claim — for example, `test_benchmark_from_sequences` re-runs `idprg.predict` on all 122 benchmark proteins and matches the released `results/network_benchmark.csv`. If all pass, your environment and the shipped `model/` files are exactly as released.

Sources: [tests/test_reproduce.py](tests/test_reproduce.py#L1-L4), [tests/test_reproduce.py](tests/test_reproduce.py#L47-L64), [README.md](README.md#L76-L98)

## Step 2: Your First Prediction on the Command Line
Predict a single sequence by pasting it as an argument — this 140-residue example from the README prints a CSV row directly to the terminal:

```bash
idprg predict MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA
```
```
name,N,mean_rg,std_rg,skew,exkurt,nu,S_m,lnA
seq1,140,3.3515,0.72294,0.73944,0.63618,0.57867,3.0401,1.1484
```

Every column of that output is documented below. `mean_rg`, `std_rg` and `S_m` are in **nanometers**; `S_m` is the mode (most probable R_g), not the mean; and only the **20 standard amino acids** are accepted:

| Column | Unit | Meaning |
|---|---|---|
| `name` / `N` | — / residues | Sequence label (`seq1`, `seq2`, …) and length |
| `mean_rg` | nm | ⟨R_g⟩, the mean of P(R_g) |
| `std_rg` | nm | Width σ(R_g) of the distribution |
| `skew` / `exkurt` | — | Skewness and excess kurtosis of P(R_g) |
| `nu` | — | Scaling exponent ν ∈ (1/3, 1); sets the asymmetry |
| `S_m` | nm | Most probable R_g (mode of the distribution) |
| `lnA` | — | Log of the width parameter A |

The `predict` subcommand takes exactly five kinds of input flags:

| Option | Effect |
|---|---|
| positional `sequence…` | One or more raw sequences |
| `--fasta FILE` | Read named sequences from a FASTA file (header becomes the name) |
| `--closed-form` | Use the 21-parameter closed form instead of the network |
| `--density FILE` | Also write P(R_g) (nm⁻¹) on a 200-point grid per sequence |
| `--out FILE` | Write the CSV to a file (default: stdout) |

Sources: [README.md](README.md#L28-L43), [idprg/cli.py](idprg/cli.py#L163-L169), [idprg/__init__.py](idprg/__init__.py#L17-L27)

## Step 3: Prediction from Python
From Python, the entire workflow is two lines: `idprg.predict()` returns one pandas DataFrame row per sequence, and `idprg.distribution.pdf()` evaluates the density at any R_g grid you choose:

```python
import idprg
from idprg import distribution

df = idprg.predict(["MDVFMKGLSK...", "GSHMSSG..."])   # closed_form=True for the formula
p = distribution.pdf(rg_nm, df.lnA[0], np.log(df.S_m[0]), df.nu[0])
```

Both models load **automatically from the shipped `model/` directory** on first call (`model/network.eqx` for the network, `model/closed_form.json` for the formula) and are cached, so repeated calls cost nothing extra. Note the argument order convention: the density takes `(rg, lnA, ln S_m, nu)` — `S_m` must be log-transformed, exactly as the DataFrame provides it. This is the 90% use case; the full API is covered in [Python Prediction API](3-python-prediction-api).

Sources: [README.md](README.md#L45-L53), [idprg/__init__.py](idprg/__init__.py#L15-L27), [idprg/network.py](idprg/network.py#L24-L25)

## How a Prediction Flows Through the Package
The diagram below shows the complete path of your sequence inside one `predict` call — useful mental scaffolding before you explore the internals. The sequence is first condensed into **nine sequence descriptors plus length N**; a predictor (network or closed form) maps them to the distribution parameters `(ln A, ln S_m, u)`; and `u` is squashed through a sigmoid into `ν = 1/3 + (2/3)·expit(u)`, from which moments and the density are computed by quadrature:

```mermaid
flowchart LR
    S["sequence string<br/>or FASTA record"] --> D["idprg.descriptors<br/>9 descriptors + N"]
    D --> C{"predictor choice"}
    C -->|"default"| NET["idprg.network<br/>model/network.eqx"]
    C -->|"closed_form=True"| CF["idprg.closed_form<br/>model/closed_form.json"]
    NET --> P["parameters:<br/>ln A, ln S_m, u"]
    CF --> P
    P --> NU["distribution.nu_of:<br/>nu in (1/3, 1)"]
    NU --> MOM["distribution.moments:<br/>mean, std, skew, exkurt"]
    P --> PDF["distribution.pdf:<br/>full P(Rg) density"]
```

You never need to touch any of these internals to predict — but when you are ready, [Architecture Overview](5-architecture-overview) walks this pipeline end to end.

Sources: [idprg/__init__.py](idprg/__init__.py#L17-L27), [idprg/distribution.py](idprg/distribution.py#L1-L11), [idprg/distribution.py](idprg/distribution.py#L49-L60)

## What You Do *Not* Need Yet
Prediction is deliberately friction-free: the `predict` command has no `--frames` option because it requires nothing but the shipped `model/` files. The **MD frame store** (30,000 R_g values per protein, several GB) is only required by the reproduction commands — `evaluate`, `train`, `fit-closed-form`, `fit-md`, and `ablations` — where it is passed via `--frames PATH` or the `IDPRG_FRAMES` environment variable. A realistic budget check before you go further: on a CPU, retraining the network takes about **1 minute**, a closed-form refit about **10 minutes**, and the full ablation grid about **1.5 hours** — but none of that is needed for predictions.

Sources: [idprg/cli.py](idprg/cli.py#L161-L169), [README.md](README.md#L76-L98), [data/README.md](data/README.md#L11-L13)

## Common First-Run Problems
Most beginner failures fall into one of four categories:

| Symptom | Cause | Fix |
|---|---|---|
| `ValueError` on a sequence | A non-standard residue (e.g. `X`) — only the 20 standard amino acids are accepted | Remove or replace the non-standard residue |
| `idprg: command not found` | Package not installed, or console script not on the active PATH | Re-run `pip install -e .` in the environment you are using |
| `test_paper_numbers_are_current` fails | A generated file in `results/` was edited without regenerating the write-ups | Run `python paper/make_numbers.py`, then re-test |
| `evaluate`/`train` fails wanting frames | Those commands need the MD frame store, not present by default | Set `IDPRG_FRAMES` or pass `--frames`; see [MD Frame Store and Tables](15-md-frame-store-and-tables) |

Sources: [tests/test_reproduce.py](tests/test_reproduce.py#L21-L38), [tests/test_reproduce.py](tests/test_reproduce.py#L85-L93), [idprg/cli.py](idprg/cli.py#L161-L178)

## Where to Go Next
You can stop here and productively use the tool. When you want to go deeper, this is the natural progression through the documentation:

| Order | Page | Why read it now |
|---|---|---|
| 1 | [Overview](1-overview) | If you skipped it: what the model is and why it exists |
| 2 | [Python Prediction API](3-python-prediction-api) | Full signatures of `predict()`, `pdf()`, `moments()`, batching patterns |
| 3 | [Repository Layout](4-repository-layout) | A guided map of `idprg/`, `data/`, `results/`, `paper/` |
| 4 | [CLI Command Reference](21-cli-command-reference) | The `evaluate`, `train`, `fit-closed-form`, `fit-md`, `ablations` commands you saw in `idprg -h` |
| 5 | [Architecture Overview](5-architecture-overview) | How descriptors, models, and the distribution module compose |
| 6 | [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics) | Why the tests compare to frozen `results/` files, and what "scored once" means |
