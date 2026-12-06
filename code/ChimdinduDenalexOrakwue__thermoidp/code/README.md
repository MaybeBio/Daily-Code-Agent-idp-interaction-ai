# ThermoIDP

[![Web App](https://img.shields.io/badge/web-thermoidp.com-C84B31)](https://thermoidp.com)
[![PyPI](https://img.shields.io/pypi/v/thermoidp?color=2457C5)](https://pypi.org/project/thermoidp/)
[![Rust Accelerator](https://img.shields.io/pypi/v/thermoidp-rs?label=thermoidp-rs&color=C84B31)](https://pypi.org/project/thermoidp-rs/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24708774.svg)](https://doi.org/10.5281/zenodo.24708774)
[![CI](https://github.com/ChimdinduDenalexOrakwue/thermoidp/actions/workflows/ci.yml/badge.svg)](https://github.com/ChimdinduDenalexOrakwue/thermoidp/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-47505E)](LICENSE)

> **Try it live in your browser (no install needed):** **[thermoidp.com](https://thermoidp.com)**

## What ThermoIDP Does

Most proteins fold into one solid 3D shape, like a key built for one lock. About a third of human proteins do the opposite. These **disordered proteins** stay loose and flexible in water, drifting like strands of wet yarn.

That loose shape helps cells send signals, but it has a risk. In Alzheimer's (**Amyloid-β42**), ALS (**TDP-43**), and Parkinson's (**α-Synuclein**), a single letter swap can remove a protective charge or add a sticky patch. When that happens, loose strands zip together like Velcro into solid **amyloid clumps**.

**ThermoIDP** predicts whether a mutation pushes a flexible protein to clump or keeps it safely dissolved. It computes every score straight from basic amino-acid chemistry, with zero neural training and zero required libraries.

![ThermoIDP Disordered-Protein Clumping Physics & Zero-Shot AI Fusion](https://github.com/ChimdinduDenalexOrakwue/thermoidp/raw/HEAD/docs/figures/thermoidp_hero.svg)

---

## Why AI Protein Models Struggle on Loose Proteins

Protein AI models—like **ESM-2**, **ESMC**, **GEMME**, **ProSST-2048**, and **VenusREM**—learn by reading millions of sequences from nature and 3D structures from AlphaFold2. When a protein has a solid 3D fold, nature protects that shape tightly. Break a key hinge in an enzyme, and evolution flags the mutation right away.

Flexible proteins break that pattern. Because they have no single fixed fold to protect, their sequences change fast across species, and AlphaFold2 gives them low confidence scores (`pLDDT < 70`). Whether a swap makes Amyloid-β42 or TDP-43 clump is a **chemistry problem**—driven by water-hating patches, flat sheet stacking, membrane pull, and electric charge push-back. Pure sequence AI models drop sharply on these amyloid clumping tests (`ESM2-650M`: `0.2293`; `ESMC-600M` and `GEMME`: `0.2470`).

---

## How It Works

Instead of training a neural network on mutation lab data, **ThermoIDP** uses four classic amino-acid chemistry tables published from 1978 to 1999.

1. **Instant Sequence Chemistry (Default Scorer):** Sliding windows check whether each short stretch prefers water, stacks into flat clumps, or sticks to cell membranes, balanced against electric charges that push strands apart. It runs in `O(L) + O(mk + m²)` time and scores all **2,465,767** mutations in ProteinGym v1.3 in **88.6 seconds on one CPU**.
2. **Optional 3D Simulation (`thermoidp-rs` in Rust):** Our memory-safe Rust engine speeds up sequence scoring by **78.8×–94.2×** and adds a 3D polymer simulation (`CALVADOS-2`) for single-chain packing.
3. **Confidence-Gated AI Blending (`fuse_af2_gated`):** ThermoIDP does not replace AI on solid proteins. It adds chemistry only where AlphaFold2 confidence is low (`pLDDT < 75`). At high confidence (`pLDDT ≥ 75`), each variant keeps its own standardized AI score untouched (`0%` chemistry weight added). Chemistry only shifts low-confidence sites, which can still change relative order in a mixed table.

<details>
<summary><strong>Technical details: physics scales, equations &amp; runtime guarantees</strong></summary>

- **Fixed pre-benchmark chemistry scales (zero parameters fit to mutation assays):** Wimley–White (1996/1999) water-to-interface and water-to-octanol transfer energies, Kyte–Doolittle (1982) hydropathy, Chou–Fasman (1978) β-sheet propensities, and Pace–Scholtz (1998) helix and proline penalties.
- **Additive energy channels:** Sliding windows sum cross-β core stacking ($\Phi_{\text{mix-}\beta}$) and amphipathic membrane-helix binding ($\Phi_{\text{amph-}\alpha}$), minus a Debye-screened electrostatic barrier ($G_{\text{core-elec}}$). Because windows sum without global macrostate switching, the default scorer stays steady when flanking tails are trimmed (`0.5382` full-length vs. `0.5333` trimmed domains; `0.522–0.536` across all 14 robustness checks).
- **AlphaFold2 gating rule:** Per-site weight is $w = \mathrm{clip}((75 - \text{pLDDT})/25, 0, 1)$. At `pLDDT ≥ 75`, each variant gets `0%` chemistry weight and keeps its own standardized AI score untouched (`s_fused(v) = z(s_base)(v)`). Chemistry only adjusts `< 75` sites, which can still change relative order in a mixed table. Sign direction aligns automatically from the unlabeled correlation $r_{\text{bt}}$ between AI scores and ThermoIDP scores.
- **Rust accelerator (`rust/`):** Built with `#![forbid(unsafe_code)]`, achieving `1.44M–1.75M` variants/s (`1.42e-14` max parity error vs. Python across 18,504 amyloid variants), plus CALVADOS-2 Langevin dynamics and Zwanzig free-energy perturbation.

</details>

---

## Key Results (ProteinGym v1.3)

We tested ThermoIDP across **all 217 ProteinGym v1.3 datasets (2,465,767 mutations)** with zero training on lab mutation labels. Full data and checksums live in Release **[`v0.1.0-eval-artifacts`](https://github.com/ChimdinduDenalexOrakwue/thermoidp/releases/tag/v0.1.0-eval-artifacts)**.

- **#1 of 97 on the 3 Disordered Amyloid Benchmarks:** Strictly on the 3 disordered amyloid benchmarks (**Amyloid-β42**, **TDP-43**, and **α-Synuclein**; 18,504 mutations), ThermoIDP ranks **#1 of 97** models in mean `|ρ|`. It scores **`0.5382`** from sequence chemistry alone and **`0.5706`** with 3D simulation, ahead of `ProSST-2048` (`0.5247`), `VenusREM` (`0.5093`), `ESMC-600M` (`0.2470`), and `ESM2-650M` (`0.2293`). (Across all 217 studies, standalone ThermoIDP averages `+0.1254`.)
- **Consistent Boost to AI Models:** Blending sequence chemistry (`+0.2·ThermoIDP`) gives strong all-217 gains on `ESMC-600M` (`+0.0107`, `5.5σ`, won `161/217`), `ESM2-650M` (`+0.0101`, `5.2σ`, won `154/217`), and `GEMME` (`+0.0052`, won `139/217`).
- **Gated Blending Across 6 AI Baselines:** Across all 217 tests, AlphaFold2 pLDDT gating gives positive point shifts for all **6 of 6** baselines. It also adds strong gains on the 3 amyloid benchmarks (`VenusREM`: `0.509 → 0.551`; `ProSST-2048`: `0.525 → 0.563`). Grouped 95% confidence intervals stay strictly above zero for **3 of 6** (`ESMC-600M`, `GEMME`, `ESM2-650M`) and cross zero for the other **3 of 6** (`VenusREM`, `ProSST-2048`, `VespaG`). That happens because only 15 of 217 studies have an average mutated-site pLDDT below 75 (even though at least 164 of 217 contain at least one individual mutated site below 70).

| Benchmark Subset (ProteinGym v1.3) | Metric | ThermoIDP (Sequence) | ESM2-650M | ESMC-600M | GEMME | ProSST-2048 (#3) | VenusREM (#2*) |
|---|---|---:|---:|---:|---:|---:|---:|
| 3 Amyloid Studies (`A4`, `TADBP`, `SYUA`) | Mean `\|ρ\|` | **0.5382** *(0.5706 w/ 3D)* | 0.2293 | 0.2470 | 0.2470 | 0.5247 | 0.5093 |
| Membrane Helices (`n = 6`) | Mean `ρ` | **+0.340** | +0.345 | +0.390 | +0.354 | +0.492 | +0.500 |
| All 217 Studies (Official Avg) | Signed `ρ` | +0.1254 | +0.4137 | +0.4052 | +0.4547 | +0.5069 | +0.5182 |
| **+ ThermoIDP Blend** (`+0.2` / `pLDDT-gated`) | All-217 `Δρ` | — | **+0.0101** (`5.2σ`) | **+0.0107** (`5.5σ`) | **+0.0052** *(gated `+0.0007`)* | **+0.0006** *(CI crosses 0; Amy `0.525→0.563`)* | **+0.0007** *(CI crosses 0; Amy `0.509→0.551`)* |

<details>
<summary><strong>Technical details: exact 95% bootstrap CIs, familial Alzheimer's AUROC &amp; scope notes</strong></summary>

- **Exact 5,000-bootstrap grouped 95% CIs (`seed=42`, sorted `(UniProt_ID, Selection Type)` groups; `scripts/compute_gated_fusion_cis.py`):**
  - Strictly positive (`3/6`): `ESMC-600M` `+0.00085` (`[+0.000275, +0.001623]`, `P=1.0000`), `GEMME` `+0.00069` (`[+0.000055, +0.001527]`, `P=0.9852`), `ESM2-650M` `+0.00066` (`[+0.000002, +0.001413]`, `P=0.9758`).
  - Crossing zero (`3/6`): `VenusREM` `0.5182 → 0.5189` (`[−0.000211, +0.001847]`), `ProSST-2048` `0.5069 → 0.5075` (`[−0.000313, +0.001687]`), `VespaG` `0.4579 → 0.4586` (`[−0.000534, +0.002270]`).
- **High-pLDDT safety:** Across the `161` studies with mean `pLDDT ≥ 85`, gated fusion changes `|ρ|` by only `−0.0003` (from minor `<75` loops or chain ends).
- **Ungated uncertainties:** `ESMC-600M` `+0.0107 ± 0.0019` (`5.5σ`), `ESM2-650M` `+0.0101 ± 0.0020` (`5.2σ`), `GEMME` `+0.0052 ± 0.0034`.
- **Familial Alzheimer's (Aβ42, `n = 796`):** The 3D coarse-grained scorer achieves **AUROC `0.7193`** with zero mutation training, placing Arctic `E22G` in the top `4.9%`, Iowa `D23N` top `10.3%`, and Dutch `E22Q` top `10.4%`.
- **\*VenusREM rank note:** `VenusREM` ranks `#2` overall on ProteinGym v1.3 (`0.5182`, tied at displayed 3-decimal `0.518` with `#1` `AIDO Protein-RAG 16B`).

</details>

---

## Honest Limits

- **Not a solo tool for rigid enzymes:** Basic sequence chemistry cannot locate buried enzyme active sites (`+0.1254` all-217 average; `#1 of 97` applies strictly to the 3 disordered amyloid benchmarks). For solid proteins, pair ThermoIDP with an AI model via `fuse_af2_gated`.
- **Small all-217 gated CIs:** Only 15 of 217 ProteinGym studies have mutated-site mean `pLDDT < 75`, so 3 of 6 all-217 gated 95% CIs cross zero even though all 6 point estimates are positive. Note that pLDDT tracks AlphaFold2 confidence, not direct physical folding.
- **TDP-43 sign flip:** In the Bolognesi (2019) yeast study, solid clumps protect cells from toxic oligomers. That makes raw clumping scores correlate negatively with yeast toxicity (`ρ = −0.715` to `−0.724`; 3-study amyloid mean `|ρ| = 0.538–0.571`). AI blending aligns the sign automatically.
- **Stick with the default scorer:** The 3D macrostate scorer hits `0.5706` on the 3 amyloid benchmarks, but its state switch can shift on strongly positive proteins or mixed domains. Use the default sequence scorer (`0.5382`) for general runs.

---

## Quickstart

### Install (Zero Required Libraries)

```bash
# Recommended: install with uv (Python 3.9+, pure stdlib)
uv add thermoidp

# Optional: 78x-94x Rust + CALVADOS-2 speed boost
uv add "thermoidp[fast]"

# Or with pip
pip install thermoidp
```

### 6-Line Python Example

```python
from thermoidp import PRESETS, score_mutations, fuse_af2_gated

abeta42 = PRESETS["A4_HUMAN"].sequence
for r in score_mutations(abeta42, ["E22G", "D23N", "F19P", "I31D"]):
    print(f"{r.mutant:6s}  dF={r.score:+.3f} kcal/mol  (beta={r.d_phi_mix_beta:+.3f}, elec={r.d_neg_core_elec:+.3f})")

# Combine with any AI model using AlphaFold2 confidence gating:
# fused = fuse_af2_gated(ai_scores, thermo_scores, af2_plddt)
```

### Command Line & Rust (`thermoidp-rs`)

```bash
# Score mutations right from your terminal (no install needed)
uvx thermoidp score --preset A4_HUMAN E22G D23N F19P I31D

# Run the native Rust CLI and CALVADOS-2 3D simulation (see rust/README.md)
cd rust && cargo run --release -- calvados2 --preset A4_HUMAN --temp 298 --ph 7.4 --ionic 0.15
```

---

## Repo Map, Paper & Sister Projects

| Folder / Link | What It Holds |
|---|---|
| [`src/thermoidp/`](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/HEAD/src/thermoidp) | Pure-Python scorer (`O(L) + O(mk + m²)`), CLI, and AI fusion helpers (`fuse_plm_scores`, `fuse_af2_gated`). |
| [`rust/`](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/HEAD/rust) | Safe Rust engine (`78.8×–94.2×` faster, `1.42e-14` max parity error) plus **CALVADOS-2** 3D simulation ([`rust/README.md`](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/HEAD/rust/README.md)). |
| [`web/`](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/HEAD/web) | Browser app behind **[thermoidp.com](https://thermoidp.com)** (`3.55e-15` max TS-vs-Python parity error). |
| **Eval Data** | [Release `v0.1.0-eval-artifacts`](https://github.com/ChimdinduDenalexOrakwue/thermoidp/releases/tag/v0.1.0-eval-artifacts) — full 217-study scores, summaries, baselines, and `SHA256SUMS.txt`. |
| **Paper (Zenodo)** | [DOI: 10.5281/zenodo.24708774](https://doi.org/10.5281/zenodo.24708774) — *Zero-Shot Biophysical Free-Energy Scoring and Disorder-Gated Complementary Physics–pLM Fusion Across ProteinGym v1.3*. |

### Sister Projects
- **[ThermoAb](https://github.com/ChimdinduDenalexOrakwue/thermoab)** ([thermoab.dev](https://thermoab.dev) · [DOI: 10.5281/zenodo.24727880](https://doi.org/10.5281/zenodo.24727880)) — Physics-guided antibody screening from 3D surface charge.
- **[ThermoRNA](https://github.com/ChimdinduDenalexOrakwue/thermorna)** ([thermorna.com](https://thermorna.com)) — Pure-Rust RNA folding and codon design for mRNA stability.
- **[OpenADMET-PhysNet](https://github.com/ChimdinduDenalexOrakwue/openadmet-physics)** — Physics-grounded small-molecule drug safety and metabolism models.

### Citation & License

> Chimdindu Denalex Orakwue (2026). *Zero-Shot Biophysical Free-Energy Scoring and Disorder-Gated Complementary Physics–pLM Fusion Across ProteinGym v1.3*. Zenodo. https://doi.org/10.5281/zenodo.24708774

**Author:** Chimdindu Denalex Orakwue ([ORCID: 0009-0003-9851-042X](https://orcid.org/0009-0003-9851-042X)) · **License:** [MIT](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/HEAD/LICENSE)
