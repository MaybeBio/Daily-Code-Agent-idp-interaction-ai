

Every predictor compared on this page answers one question: *given the same 122 disordered proteins, how close is each method's ⟨R_g⟩ to SAXS experiment — and to the simulations other methods were trained on?* The repository's own models are surrogates for HPS1 molecular dynamics, so the landscape documents who else predicts ⟨R_g⟩ from sequence or from another force field, how their outputs are stored row-for-row next to the benchmark, and how the repository turns those numbers into statistically honest comparisons. It covers the data contract of `data/benchmark_methods.csv`, the two released models' joining logic, and the `agree.*` and `signtest.*` statistics computed by `paper/make_numbers.py` — not the benchmark set itself ([SAXS Experimental Benchmark](22-saxs-experimental-benchmark)) nor the full-distribution STARLING study ([STARLING Comparison Study](23-starling-comparison-study)).

Sources: [data/README.md](data/README.md#L84-L103), [data/README.md](data/README.md#L105-L119)

## Where This Page Sits in the Benchmark Suite

The repository separates three comparison concerns. The **SAXS benchmark** (page 22) is the substrate: 122 unique sequences with an experimental R_g and an HPS1 trajectory, in `data/benchmark.csv`. The **alternative predictor landscape** (this page) is a *mean-size-only* comparison: six external methods contributed one ⟨R_g⟩ value per protein, held in `data/benchmark_methods.csv`. The **STARLING study** (page 23) goes further and samples whole conformational ensembles, which is the only external method compared at distribution level. STARLING's mean R_g against Mpipi-GG simulations is *already* the `mpipi_gg_rg_nm` column of the landscape table — the two pages deliberately do not duplicate each other.

```mermaid
flowchart LR
    B["data/benchmark.csv<br/>122 proteins: SAXS + HPS1 ⟨R_g⟩"] --> MC
    O["data/benchmark_methods.csv<br/>6 external methods, ⟨R_g⟩ only"] --> MC
    R["results/network_benchmark.csv<br/>results/closed_form_benchmark.csv<br/>model ⟨R_g⟩ + distribution"] --> MC
    MC["methods_comparison()<br/>in paper/make_numbers.py"] --> N["paper/numbers.tex<br/>agree.* and signtest.* macros"]
    N --> P["paper tables and MODEL.md"]
```

Read the flowchart as a one-way pipeline: nothing flows back from the comparison into `model/` or training. The three inputs are merged by protein name, reduced to pairwise differences in nanometres, and emitted as LaTeX macros. The comparison is a terminal consumer of results, which is what keeps it out of every fitting and selection decision.

Sources: [data/README.md](data/README.md#L84-L103), [experiments/starling/README.md](experiments/starling/README.md#L3-L5)

## The Six Alternative Methods

`benchmark_methods.csv` has six prediction columns beyond the protein name, each documented in `data/README.md`. The methods fall into four families by *lineage*, and the lineage matters because the statistics below treat "trained on X" and "compared against X" as different questions:

| Column | Method | Lineage category | What it is |
|---|---|---|---|
| `albatross_rg_nm` | ALBATROSS | Learned surrogate of another force field | A network trained on Mpipi-GG simulations |
| `idpgan_rg_nm` | idpGAN | Learned generative model | A generative model of conformational ensembles |
| `zheng_rg_nm` | Zheng et al. (2020) | Analytic sequence predictor | Sequence-based ⟨R_g⟩ formula |
| `afrc_rg_nm` | AFRC | Length-only baseline | Analytical Flory random coil — chain length only |
| `mpipi_gg_rg_nm` | Mpipi-GG | Coarse-grained simulation | ⟨R_g⟩ of Mpipi-GG trajectories |
| `calvados2_rg_nm` | CALVADOS 2 | Coarse-grained simulation | ⟨R_g⟩ of CALVADOS 2 trajectories |

Two structural patterns are directly visible in the file and are worth internalizing before reading any score. First, **AFRC is invariant within a family**: every p27 variant gets 2.585 nm, every Swap construct 4.552 nm, the Tau_ht23 constructs 4.68 nm — because those variants share a chain length and AFRC reads nothing else ([data/benchmark_methods.csv](data/benchmark_methods.csv#L60-L65), [#L77-L83](data/benchmark_methods.csv#L77-L83)). It is the null model against which "sequence matters" is measured. Second, **ALBATROSS tracks Mpipi-GG almost feature for feature** — alpha_syn 3.757 vs 3.862 nm, Pertactin_NTD 5.924 vs 5.926 nm, CortactinCR 5.222 vs 5.438 nm — exactly what you expect from a network trained on that simulation ([data/benchmark_methods.csv](data/benchmark_methods.csv#L28-L31), [#L68-L69](data/benchmark_methods.csv#L68-L69), [data/README.md](data/README.md#L105-L119)). Zheng, by contrast, produces the largest outliers in the table (ProTa 10.488 nm, H1_CTD 8.485 nm, Fez1 7.954 nm) where every other method clusters far lower ([data/benchmark_methods.csv](data/benchmark_methods.csv#L36-L39)).

Sources: [data/README.md](data/README.md#L105-L119), [data/benchmark_methods.csv](data/benchmark_methods.csv#L1)

## The Data Contract of `benchmark_methods.csv`

The table's integrity rests on three explicit rules recorded in `data/README.md`. The rows are **those of `benchmark.csv` in the same order** — no re-sorting, no subsetting. All values are **in nanometres, converted from the Ångström units of the compiled literature table**. And the table is **used only in the paper's methods comparison** — never for fitting, never for model selection. This is a read-only input to the release, which is why it can live in `data/` beside training material without contaminating the split discipline described in [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).

> [!TIP]
> The same-row, same-order contract is enforced at runtime, not by convention: `methods_comparison()` asserts that both `benchmark_methods.csv` and the per-protein score files match `benchmark.csv`'s name list exactly, and aborts with a named error otherwise. Any future edit that reorders or filters the benchmark silently fails the regeneration step rather than producing misaligned statistics.

Sources: [data/README.md](data/README.md#L105-L119), [paper/make_numbers.py](paper/make_numbers.py#L151-L162)

## How the Released Models Join the Table

The two `idprg` predictors enter the landscape through their own per-protein score files, `results/network_benchmark.csv` and `results/closed_form_benchmark.csv`. Each row carries the full predicted distribution — `lnA`, `lnSm`, `nu`, `std`, `skew` — plus the model's mean, `mean`, alongside the protein's `saxs_rg_nm` and `hps1_rg_nm` ([results/network_benchmark.csv](results/network_benchmark.csv#L1-L2)). The comparison extracts only the `mean` column (`rg[kind] = d["mean"]`), because the six external methods supply ⟨R_g⟩ alone. This asymmetry is the page's central limitation, stated plainly: **the landscape is a ⟨R_g⟩-only comparison**. No alternative method here can be scored on width, skewness, NLL or Wasserstein distance; those belong to the internal evaluation ([Evaluation Metrics Reference](17-evaluation-metrics-reference)) and to STARLING (page 23).

Sources: [results/network_benchmark.csv](results/network_benchmark.csv#L1-L2), [paper/make_numbers.py](paper/make_numbers.py#L157-L160)

## `agree.*`: Pairwise Agreement Against Every Reference

The `agree.*` macro family computes, for each of the nine "methods" (the six external ones plus HPS1, the network and the closed form), the **mean absolute difference in ⟨R_g⟩ in nanometres against every reference it does not share identity with**. The references are the tuple `REFERENCES = ("saxs", "hps1", "mpipi_gg", "calvados2")` — experiment plus three simulations ([paper/make_numbers.py](paper/make_numbers.py#L51-L55)). Each difference is reported twice: plain, over all benchmark proteins, and **family-weighted**, where each protein contributes `1 / (its family's size)` so that the 26 A1_LCD variants do not outvote 122 proteins' worth of independent evidence ([paper/make_numbers.py](paper/make_numbers.py#L166-L173)). This produces a full matrix — e.g. `agree.ALBATROSS.mae_vs_saxs_nm`, `agree.network_this_work.family_weighted_mae_vs_hps1_nm` — from which any method-to-method distance is readable.

Sources: [paper/make_numbers.py](paper/make_numbers.py#L151-L173), [paper/make_numbers.py](paper/make_numbers.py#L18-L19)

## `signtest.*`: Is the Surrogate Better than Its Teacher?

The sign tests ask the sharper question the agreement matrix cannot: **does a sequence-to-R_g surrogate add error beyond the force field it was trained on?** Two student–teacher pairs are hardcoded — `(network, hps1)` and `(albatross, mpipi_gg)` ([paper/make_numbers.py](paper/make_numbers.py#L51-L55)). For each pair, absolute errors against SAXS are averaged within each family, and a two-sided binomial sign test asks whether the student is closer to SAXS than its teacher in more families than chance. A protein-level version of the same test accompanies it, plus the **deviation correlation**: the correlation of `(predictor − simulation)` with `(simulation − SAXS)`, over proteins and over family means.

```mermaid
flowchart TB
    subgraph students["Surrogates (students)"]
        NET["idprg network"]
        ALB["ALBATROSS"]
    end
    subgraph teachers["Training simulations (teachers)"]
        HPS["HPS1"]
        MPG["Mpipi-GG"]
    end
    SAX["SAXS experiment"]
    NET -->|"trained on"| HPS
    ALB -->|"trained on"| MPG
    NET -->|"|pred − SAXS| vs |teacher − SAXS|, sign test"| SAX
    ALB -->|"|pred − SAXS| vs |teacher − SAXS|, sign test"| SAX
    HPS -->|"force-field offset"| SAX
    MPG -->|"force-field offset"| SAX
```

The deviation correlation deserves careful reading because it distinguishes two failure modes. If a surrogate faithfully reproduces its teacher, then `predictor − teacher ≈ 0` *regardless of where the teacher errs*, and the correlation stays near zero. If the surrogate instead **inherits the force field's error**, its deviation from the teacher grows exactly where the teacher deviates from experiment, and the correlation approaches +1. In other words, the statistic separates "the surrogate copies the physics error" from "the surrogate invents its own error".

> [!TIP]
> The student–teacher framing is why ALBATROSS and the network are the only two external-adjacent methods tested this way: both are *learned from a simulation available in this comparison*, so their teacher's own SAXS error is measurable. Zheng, idpGAN and AFRC have no identifiable teacher in the table and can only be scored by raw agreement.

Sources: [paper/make_numbers.py](paper/make_numbers.py#L174-L189), [paper/make_numbers.py](paper/make_numbers.py#L20-L21)

## Why Family Weighting Is Not Cosmetic

The benchmark's 122 rows are not 122 independent observations. The `family` column groups proteins linked by sequence similarity ≥ 0.6 or shared composition, and the file visibly contains large sibling sets: 26 A1_LCD low-complexity variants, six p27 constructs, six Swap variants, and over a dozen Tau constructs ([data/README.md](data/README.md#L84-L98), [data/benchmark_methods.csv](data/benchmark_methods.csv#L2-L27)). `methods_comparison()` therefore aggregates absolute errors to **family means before running the binomial sign test** (`fam = g.groupby("family").mean()`), and reports both the family-level and protein-level p-values side by side ([paper/make_numbers.py](paper/make_numbers.py#L176-L186)). The protein-level count exists for transparency, not for headline claims — with dozens of near-duplicate variants, a protein-level sign test would overstate significance, which is the same dependency concern that motivates the cluster-based split in [Cluster-Based Split Discipline](16-cluster-based-split-discipline).

Sources: [data/README.md](data/README.md#L84-L98), [paper/make_numbers.py](paper/make_numbers.py#L176-L186)

## Regenerating the Numbers

The whole landscape is reproducible from committed files with no MD frames needed:

```bash
python paper/make_numbers.py            # rewrites paper/numbers.tex and all <!-- numbers --> tables
python paper/make_numbers.py --check    # exit 1 if anything is out of date (run by the test suite)
```

Every `agree.*` and `signtest.*` value lands in `paper/numbers.tex` as a named macro, formatted to three decimals for nanometre comparisons per the script's formatting rules ([paper/make_numbers.py](paper/make_numbers.py#L1-L7)). The tests fail while any generated file is stale, so a stale methods table cannot quietly survive a re-run of the benchmark score files ([README.md](README.md#L96-L111)). If you extend the landscape with a new method, the workflow is: add a `<method>_rg_nm` column to `benchmark_methods.csv`, register it in the `METHODS` mapping (and in `REFERENCES`/`STUDENTS` only if it is a simulation or has a teacher in the table), and re-run the script — the assertions will confirm row alignment for you.

Sources: [paper/make_numbers.py](paper/make_numbers.py#L1-L7), [paper/make_numbers.py](paper/make_numbers.py#L51-L55)

## Reading the Landscape Honestly

The repository is explicit about what these numbers can and cannot establish. HPS1 itself, the network's ground truth, sits about **12.5–12.6% away from SAXS** on the benchmark with a +0.19 nm bias, while Mpipi-GG — ALBATROSS's teacher — is closer at roughly 9.9% ([MODEL.md](MODEL.md#L185-L199), [experiments/starling/README.md](experiments/starling/README.md#L14-L19)). The released network's SAXS error (13.6%, +7.60% bias, MAE 0.416 nm) is essentially its teacher's ([MODEL.md](MODEL.md#L185-L199)) — which is the *point* of the student–teacher test: a faithful surrogate should carry the force field's error, not exceed it. Consequently, no method in this table "beats" another in an absolute sense; the interpretable statements are about agreement patterns and about whether each surrogate preserves or distorts its teacher's relationship to experiment. The model predicts what HPS1 gives, not what nature gives.

Sources: [MODEL.md](MODEL.md#L185-L199), [experiments/starling/README.md](experiments/starling/README.md#L14-L19)

## What This Page Is Not

Two neighbouring code locations are easy to confuse with this landscape. `experiments/u_terms/` tests *alternative closed-form functional forms* (extra u-terms, saturation variants) against the published 21-parameter formula — that is internal model development, covered under [21-Parameter Closed Form](13-21-parameter-closed-form), and its README is explicit that it never touches `model/` or `results/`. And `experiments/starling/` compares a generative external model at *distribution* level — shapes, Wasserstein distances, per-protein misses — which is the subject of [STARLING Comparison Study](23-starling-comparison-study); only its Mpipi-GG mean-R_g column belongs to this page.

For a logical reading progression from here: [SAXS Experimental Benchmark](22-saxs-experimental-benchmark) explains how the 122-protein substrate was assembled and why it was excluded from fitting; [Evaluation Metrics Reference](17-evaluation-metrics-reference) defines the full-distribution metrics that this ⟨R_g⟩-only landscape deliberately cannot use; and [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics) documents the governance model that keeps benchmark tables like this one outside every fitting decision.
