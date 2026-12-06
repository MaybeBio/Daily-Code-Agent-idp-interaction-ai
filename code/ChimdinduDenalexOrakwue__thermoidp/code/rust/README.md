# `thermoidp-rs`

Native Rust statistical-mechanical free-energy accelerator and **CALVADOS-2** coarse-grained Langevin MD / Zwanzig FEP engine for **[ThermoIDP](https://doi.org/10.5281/zenodo.24708774)**.

- **Zero `unsafe` core:** All biophysical scoring, pLM fusion, CALVADOS-2 Langevin MD, and standalone CLI modules enforce `#![forbid(unsafe_code)]`.
- **Exact `< 1e-12` numerical parity:** Exact port of the audited White Lab Wimley–White (1996) + Kyte–Doolittle (1982) + Chou–Fasman (1978) + Pace–Scholtz (1998) scales and the $O(L) + O(mk + m^2)$ incremental scorer (`ZS_Additive`, `ZS_2Macro`, `ZS_3Macro`).
- **Native CALVADOS-2 coarse-grained MD + Zwanzig FEP:** Ashbaugh–Hatch short-range Lennard-Jones + Debye–Hückel Yukawa electrostatics + harmonic bonds + BAOAB Langevin integrator + exact pairwise-additive Zwanzig free-energy perturbation (`ΔΔG_CG`, `ΔR_g`), verified against Tesei 67-IDP SAXS benchmarks.
- **Zero-copy Python extension (`thermoidp_rs`):** `PyO3` (`abi3-py39`) extension module releasing the GIL during `rayon`-parallel batch scoring and MD runs; automatically detected by `thermoidp` when installed (`pip install "thermoidp[fast]"` or `uv add thermoidp-rs`).
- **Standalone zero-Python Rust CLI (`thermoidp-rs`):** Score mutations, run exhaustive scans, or run CALVADOS-2 Langevin trajectories with zero Python runtime required.

## Installation

### Python (via `uv` or `pip`)

```bash
uv add thermoidp-rs
# or install alongside the Python SDK:
uv add "thermoidp[fast]"
```

Building locally from source:

```bash
uvx maturin build --release
uv pip install target/wheels/thermoidp_rs-*.whl
```

### Standalone Rust CLI (zero Python)

```bash
cargo run --release -- score --preset A4_HUMAN E22G A21G D23N I31D I32P E22G:D23N
cargo run --release -- scan --preset TADBP_HUMAN --top 10
cargo run --release -- calvados2 --preset A4_HUMAN --temp 298 --ph 7.4 --ionic 0.15
```

## Python API

```python
import thermoidp_rs

# 1. Zero-parameter biophysical free-energy scoring (< 1e-12 parity with pure Python)
abeta42 = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
one = thermoidp_rs.score_mutation(abeta42, "E22G", mode="zs_additive")
batch = thermoidp_rs.score_mutations(abeta42, ["E22G", "I31D", "E22G:D23N"], mode="zs_3macro")
all_singles = thermoidp_rs.score_all_singles(abeta42, mode="zs_additive")

# 2. Zero-shot orthogonal pLM fusion & AF2 pLDDT-gated fusion (AF2Mut_corr)
fused = thermoidp_rs.fuse_plm_scores(plm_scores, thermo_scores, weight=0.20)
gated = thermoidp_rs.fuse_af2_gated(plm_scores, thermo_scores, plddt_scores, alpha=0.70)

# 3. Native Rust CALVADOS-2 coarse-grained Langevin MD & Zwanzig FEP
rg = thermoidp_rs.simulate_calvados2_rg(abeta42, temp_k=298.0, ionic_m=0.15, ph=7.4)
fep = thermoidp_rs.simulate_calvados2_fep(abeta42, ["E22G", "I31D", "E22G:D23N"])
```

## Verified Parity & Throughput Benchmarks

Measured on Apple Silicon (`arm64`), verified across all **18,504** experimental DMS variants (`A4_HUMAN` 14,811 singles+doubles, `TADBP_HUMAN` 1,196 singles, `SYUA_HUMAN` 2,497 singles) plus high-order multi-mutants (depths 1–8):

- **Biophysical scoring max error vs audited reference:** `2.27e-14` (`< 1e-12`)
- **Biophysical scoring max error vs pure-Python `thermoidp`:** `1.42e-14` (`< 1e-12`)
- **Orthogonal fusion (`fuse_plm_scores` & `fuse_af2_gated`) max error:** `1.11e-16` (exact bitwise no-op on folded sites with `pLDDT >= 75`)

| Workload | Pure Python | NumPy backend | `thermoidp-rs` (1 thread) | `thermoidp-rs` (`rayon`) | Speedup vs Pure / NumPy |
|---|---:|---:|---:|---:|---:|
| **Aβ42 real DMS** (14,811 variants: 796 singles + 14,015 doubles, `L=42`) | 18,290 var/s (810 ms) | 107,863 var/s (137 ms) | 440,642 var/s (33.6 ms) | **1,441,746 var/s (10.3 ms)** | **78.8× / 13.4×** |
| **α-Synuclein library** (100,000 variants: 50k singles + 50k doubles, `L=140`) | 18,549 var/s (5,391 ms) | 82,202 var/s (1,217 ms) | 237,323 var/s (421 ms) | **1,747,749 var/s (57.2 ms)** | **94.2× / 21.3×** |

### CALVADOS-2 Monomer $R_g$ Validation (Tesei 67-IDP SAXS Subset)

| Protein | Length | Conditions | Simulated $R_g^{\text{rms}}$ (nm) | Experimental SAXS $R_g$ (nm) | Error (nm) |
|---|---:|---|---:|---:|---:|
| `Hst5` | 24 | 293 K, pH 7.5, 0.15 M | `1.302 ± 0.012` | `1.380 ± 0.05` | `-0.078` |
| `Hst52` | 48 | 298 K, pH 7.0, 0.15 M | `2.038 ± 0.004` | `1.870 ± 0.05` | `+0.168` |
| `p532070` | 62 | 277 K, pH 7.0, 0.10 M | `2.451 ± 0.025` | `2.390 ± 0.05` | `+0.061` |
| `DSS1` | 71 | 288 K, pH 7.4, 0.17 M | `2.766 ± 0.059` | `2.500 ± 0.10` | `+0.266` |
| `aSyn140` | 140 | 293 K, pH 7.4, 0.20 M | `3.862 ± 0.300` | `3.550 ± 0.10` | `+0.312` |

## Verification & Testing

```bash
# Run Rust unit, numerical parity, and CALVADOS-2 physics tests (zero Python required)
cargo test --release
```

## Author & Citation

**Chimdindu Denalex Orakwue**

- Technical Note (Zenodo): https://doi.org/10.5281/zenodo.24708774
- Repository: https://github.com/ChimdinduDenalexOrakwue/thermoidp
- License: MIT
