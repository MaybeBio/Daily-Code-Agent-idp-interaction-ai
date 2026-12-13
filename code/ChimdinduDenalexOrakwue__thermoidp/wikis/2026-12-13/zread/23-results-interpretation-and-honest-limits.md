

Every number ThermoIDP produces — a per-variant `dF` in kcal/mol, a Spearman `ρ`, a grouped-bootstrap confidence interval — has a precise meaning and a bounded validity domain. This page is the field guide for both: how to read the outputs correctly, and where the method's claims stop. It complements the evaluation protocol described in [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology) by answering the harder question: *what do these results actually license you to conclude?*

## What a ThermoIDP Score Actually Means

A `MutationScore` is not a probability or a fitness prediction — it is a **relative free-energy shift (ΔF) in kcal/mol** for the protein's self-assembly reaction. The sign convention is deliberate and inverted from what many users expect: **negative ΔF favors assembly** (burial, secondary-structure stabilization), while **positive `d_phi_*` channels favor assembly** — the raw channel values sum into the final score through the additive identity below. Interpreting the sign backwards is the single most common reading error.

| Field | Units | Reading |
|---|---|---|
| `score` | kcal/mol | Headline ΔF; in `zs_additive` mode it must equal `d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec` exactly |
| `d_phi_mix_beta` | kcal/mol | Cross-β core stacking channel; positive shifts favor clumping |
| `d_phi_amph_alpha` | kcal/mol | Amphipathic membrane-helix binding channel |
| `d_neg_core_elec` | kcal/mol | Debye-screened electrostatic barrier contribution |
| `breakdown.*` | kcal/mol | Per-scale residue sums (Kyte–Doolittle, Wimley–White, Chou–Fasman, Pace–Scholtz) for auditability |
| `mode`, `n_mutations` | — | Which statistical-mechanical model produced it and variant depth |

Because the engine is a **zero-parameter statistical-mechanical predictor** (no weights fit to any mutation assay), the score is a *ranking statistic*: it tells you which variants shift assembly thermodynamics most, not absolute aggregation rates, kinetics, or cellular toxicity. Two variants with ΔF = −0.4 and −0.8 are ordered, not "twice as sticky." The channel-level breakdown exists precisely so you can audit *why* a variant ranks where it does — every field traces back to a published 1978–1999 chemistry table rather than a learned parameter.

> [!TIP]
> Sanity-check any result with the additive identity: in `zs_additive` mode, `score == d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec` must hold exactly. If you switch modes (e.g., to `zs_3macro`), the score becomes a Boltzmann-weighted macrostate ΔF and that identity no longer applies — always read `mode` before interpreting.

Sources: [core.py](src/thermoidp/core.py#L112-L160), [core.py](src/thermoidp/core.py#L162-L200), [core.py](src/thermoidp/core.py#L434-L448)

```mermaid
flowchart TD
    A["MutationScore.score<br/>(kcal/mol)"] --> B{"Which mode?"}
    B -- "zs_additive" --> C["score = d_phi_mix_beta<br/>+ d_phi_amph_alpha<br/>+ d_neg_core_elec"]
    B -- "zs_2macro / zs_3macro / CG" --> D["Boltzmann-weighted<br/>macrostate ΔF"]
    C --> E{"Sign of ΔF"}
    D --> E
    E -- "ΔF < 0" --> F["Assembly favored:<br/>mutation may promote clumping"]
    E -- "ΔF > 0" --> G["Assembly disfavored:<br/>mutation may suppress clumping"]
    F --> H["Rank variants; never read<br/>magnitude as rate or toxicity"]
    G --> H
```

## Reading the Benchmark Numbers: A Metric Dictionary

The README reports results in several different currencies, and each has a narrow valid scope. Confusing them — especially `|ρ|` versus signed `ρ` — leads to overclaiming. The table below is the decoder ring for every number in [Key Results](README.md).

| Metric | Where it applies | Valid interpretation | Caution |
|---|---|---|---|
| Mean `\|ρ\|` on 3 amyloid studies | Aβ42, TDP-43, α-Synuclein (18,504 variants) | Ranking skill *in magnitude* on disordered amyloids only | `#1 of 97` applies **strictly** to these 3 datasets, not all of ProteinGym |
| Signed `ρ` across all 217 studies | Full ProteinGym v1.3 | Honest global positioning: `+0.1254` vs AI models at `0.41–0.52` | Deliberately shown to scope the tool — do not quote the amyloid number here |
| Mean `ρ` on 6 membrane studies | Membrane-helix subset | Complementary domain where chemistry helps: `+0.340` vs `+0.345–0.500` for AI | Small subset (`n = 6`); not a headline claim |
| `Δρ` and σ from blends | `+0.2·ThermoIDP` or pLDDT-gated fusion | Effect size of *augmenting* an AI model | σ assumes the bootstrap SE; see next section |
| AUROC `0.7193` | Familial Alzheimer's Aβ42 singles (`n = 796`) | Pathogenic-vs-benign separation without training | One protein, familial variant classes only; percentile ranks (`E22G` top 4.9%), not a clinical classifier |

The asymmetric structure of this table is intentional: the project leads with its best-scoped number (3 amyloid studies) and immediately brackets it with the honest all-217 average. When citing ThermoIDP, the safest formulation is "rank #1 of 97 on the 3 disordered amyloid benchmarks, `+0.1254` average elsewhere" — dropping the second clause is exactly the overreach this page exists to prevent.

Sources: [README.md](README.md#L77-L110), [fusion.py](src/thermoidp/fusion.py#L74-L96)

## How Much to Trust a Fusion Gain: Interpreting the CI Records

Every fusion delta in the evaluation artifacts comes from a **deterministic grouped bootstrap**, reproducible bit-for-bit: `n_boot=5000` draws with `numpy.random.default_rng(seed=42)`, resampling `(UniProt_ID, Selection Type)` groups within each of the 5 selection types and averaging them equally — the exact hierarchical ProteinGym v1.3 aggregation. Each record reports `diff` (point estimate), `se` (SD across draws, `ddof=1`), `ci95` (2.5/97.5 percentiles), `prob_gt_0` (fraction of draws above zero), `wins_217`, `ties_217`, and `wins_dis75` (wins among studies with mutated-site mean pLDDT < 75). No DMS labels enter anywhere — the protocol is label-free by construction.

The six pLDDT-gated baselines split cleanly into two tiers, and the distinction matters:

| Baseline | Δρ (all-217, gated) | Grouped 95% CI | `P(>0)` | Tier |
|---|---:|---|---:|---|
| ESMC-600M | `+0.00085` | `[+0.000275, +0.001623]` | `1.0000` | Strictly positive (3/6) |
| GEMME | `+0.00069` | `[+0.000055, +0.001527]` | `0.9852` | Strictly positive (3/6) |
| ESM2-650M | `+0.00066` | `[+0.000002, +0.001413]` | `0.9758` | Strictly positive (3/6) |
| VenusREM | `+0.0007` | `[−0.000211, +0.001847]` | — | Crosses zero (3/6) |
| ProSST-2048 | `+0.0006` | `[−0.000313, +0.001687]` | — | Crosses zero (3/6) |
| VespaG | `+0.0007` | `[−0.000534, +0.002270]` | — | Crosses zero (3/6) |

Two interpretive rules fall out of this. First, **all 6 point estimates are positive, but only 3 of 6 CIs exclude zero** — the correct claim is "positive point shifts for 6/6 baselines, statistically robust for 3/6," never blanket "significant improvement everywhere." Second, small all-217 gated deltas are a *coverage* artifact, not a mechanism failure: only 15 of 217 studies have mutated-site mean pLDDT < 75, so the gate is mostly inactive across the corpus. The ungated `+0.2·ThermoIDP` blends are where the large, unambiguous gains live (`ESMC-600M +0.0107 ± 0.0019` at 5.5σ; `ESM2-650M +0.0101 ± 0.0020` at 5.2σ; `GEMME +0.0052 ± 0.0034`) because they apply chemistry everywhere.

> [!TIP]
> Before attributing any fused-vs-base difference to physics, check `FusionResult.mean_gate` and `n_gated_variants` (via `return_details=True`). If your variants all sit at pLDDT ≥ 75, the gate weights are identically 0, the fused scores equal `z(plm)` bit-for-bit, and any apparent Δρ is a bug — not a result.

Sources: [compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L1-L20), [compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L56-L135), [fusion.py](src/thermoidp/fusion.py#L186-L213), [fusion.py](src/thermoidp/fusion.py#L264-L311), [README.md](README.md#L99-L110)

```mermaid
flowchart LR
    A["CI record:<br/>diff, ci95, prob_gt_0,<br/>wins_dis75"] --> B{"ci_excludes_zero?"}
    B -- "Yes" --> C["Robust gain:<br/>report diff ± SE"]
    B -- "No" --> D{"Point estimate > 0?"}
    D -- "Yes" --> E["Directionally consistent,<br/>not conclusive —<br/>inspect wins_dis75 +<br/>selection_deltas"]
    D -- "No" --> F["No evidence of gain"]
    E --> G{"Any variant actually gated?<br/>mean_gate > 0?"}
    G -- "No (all pLDDT ≥ 75)" --> H["Fusion was a no-op:<br/>fused == z(plm) exactly"]
```

## The Sign Problem: When a Negative Correlation Is the Correct Answer

ThermoIDP's clumping score measures thermodynamic assembly propensity, but biology sometimes rewards the opposite polarity. The clearest case is **TDP-43 in the Bolognesi (2019) yeast study**: there, solid clumps *protect* cells from toxic soluble oligomers, so raw clumping scores correlate **negatively** with the fitness readout (`ρ = −0.715` to `−0.724`). This is why the amyloid benchmark reports mean `|ρ|` — a negative correlation on a protective-aggregation assay is real signal, not a failure — and it is why the fusion layer ships explicit polarity controls.

The library handles this with three `sign_mode` options that use **only unlabeled model outputs**, never DMS labels: `"fixed_pos"` (+1.0, the ungated default), `"unsupervised_sign"` (±1 from the rank-correlation sign), and `"unsupervised_corr"` (scales the physics term by `r_bt = Spearman(plm, thermo)`, the gated default). In the TDP-43 case, "AI blending aligns the sign automatically" means exactly that `r_bt < 0` drives `sign_factor` negative, so the physics term pushes fused scores in the assay's own reward direction. When you evaluate on a custom dataset, decide deliberately which mode matches your readout's semantics — `fixed_pos` assumes higher ThermoIDP score ⇒ higher assay score, which is false for protective-aggregation phenotypes.

Sources: [README.md](README.md#L112-L118), [fusion.py](src/thermoidp/fusion.py#L107-L147), [fusion.py](src/thermoidp/fusion.py#L1-L16)

## The Honest Limits, Stated Precisely

The repository documents four primary limits, and each has a specific root cause and a specific mitigation rather than a vague disclaimer.

| Limit | Root cause | Evidence | What to do instead |
|---|---|---|---|
| Not a solo tool for rigid enzymes | Sliding-window sequence chemistry cannot locate buried active sites in folded cores | `+0.1254` all-217 average vs `0.41–0.52` for AI models | Pair with an AI model via `fuse_af2_gated` (see [pLM Score Blending Rules](11-plm-score-blending-rules)) |
| Small all-217 gated CIs | Only 15/217 studies have mutated-site mean pLDDT < 75, so the gate rarely activates | 3/6 gated 95% CIs cross zero despite 6/6 positive point estimates | Use ungated `+0.2` blending for all-217 gains; report the CI tier honestly |
| Macrostate scorer fragility | The 3D state switch can shift on strongly positive proteins or mixed-order domains | `0.5706` on the 3 amyloid benchmarks vs `0.5382` default — but unstable outside that regime | Stick with the default `zs_additive` scorer for general runs |
| TDP-43 sign flip | Yeast protective-aggregation assay inverts the reward polarity | Raw `ρ = −0.715` to `−0.724` on Bolognesi (2019) | Use `unsupervised_sign`/`unsupervised_corr`, or compare `|ρ|` |

Three secondary caveats sharpen the picture further. **pLDDT is an AlphaFold2 confidence proxy, not a physical folding measurement** — the gate clips `(75 − pLDDT)/25` to `[0, 1]` (full physics weight only at pLDDT ≤ 50), and the safety margin is quantified: across the 161 studies with mean pLDDT ≥ 85, gated fusion changes `|ρ|` by only `−0.0003`, attributable to occasional `< 75` loops or chain ends. **The Aβ42 AUROC result is single-protein scope**: `0.7193` on 796 familial variants with named mutations ranked in top percentiles (`E22G` top 4.9%, `D23N` top 10.3%, `E22Q` top 10.4%) demonstrates zero-training rank recovery, not a deployable clinical classifier. And **CALVADOS-2 `R_g` predictions carry coarse-grained error bars**: validation against the Tesei 67-IDP SAXS subset shows errors from `−0.078` to `+0.312` nm — appropriate for relative conformational trends, not atomic-resolution claims (see [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics)).

Sources: [README.md](README.md#L112-L118), [README.md](README.md#L99-L110), [rust/README.md](rust/README.md#L55-L64)

## Verify, Don't Trust: Reproducing Every Number Yourself

The evaluation stack is built so that no claim requires faith in the authors. The CI generator offers a `--verify` mode that recomputes all bootstrap records and checks them **bit-for-bit** against the values stored in the release JSON, exiting nonzero on any drift; `wins_217` counts strict wins, `ties_217` uses a `1e-9` tolerance, and the full protocol (group keys, RNG, quantile method, per-selection-type group counts) is serialized alongside the results. The underlying 217-study scores, summaries, baselines, and a `SHA256SUMS.txt` checksum manifest ship in the public `v0.1.0-eval-artifacts` release.

Numerical integrity extends across all three implementations: the Rust engine reproduces pure-Python scoring to a max error of `1.42e-14` across all 18,504 amyloid variants (and is a bitwise no-op on folded sites with pLDDT ≥ 75), while the TypeScript web engine matches Python within `3.55e-15` — so whichever runtime you verify in, you are checking the same physics. This cross-language guarantee is covered in depth in [Cross-Language Parity Testing](20-cross-language-parity-testing) and [TypeScript Engine Parity](18-typescript-engine-parity).

Sources: [compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L223-L291), [rust/README.md](rust/README.md#L3-L10), [web/README.md](web/README.md#L1-L21)

## Where to Go Next

Use this page as the interpretive layer over the evaluation chain: the statistical protocol lives in [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology), the blend algebra in [pLM Score Blending Rules](11-plm-score-blending-rules), and the gate derivation in [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating). To push the 3D channel further despite its stated fragility, read [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation); to fold these outputs into your own pipeline end-to-end, start from [CLI Reference](3-cli-reference). The discipline this page asks for is simple to state: quote each number with its scope, check whether the gate actually activated, and let the sign of `r_bt` — not hope — decide your polarity.