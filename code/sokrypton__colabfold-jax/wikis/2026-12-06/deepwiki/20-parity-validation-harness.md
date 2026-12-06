# Parity Validation Harness

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [PARITY.md](PARITY.md)
- [README.md](README.md)
- [dev/oracles/HOLES.md](dev/oracles/HOLES.md)
- [dev/oracles/README.md](dev/oracles/README.md)
- [dev/oracles/af3_upstream_runner.py](dev/oracles/af3_upstream_runner.py)
- [dev/oracles/parity_audit.py](dev/oracles/parity_audit.py)
- [dev/oracles/run_all_parity.sh](dev/oracles/run_all_parity.sh)
- [dev/oracles/shipped_path_check.py](dev/oracles/shipped_path_check.py)
- [dev/oracles/template_parity.py](dev/oracles/template_parity.py)

</details>



The Parity Validation Harness is a robust verification framework designed to ensure that every ported model in `colabfold-jax` computes identical intermediate activations and final outputs compared to its stock vendor implementation [PARITY.md:1-5](). Rather than merely checking for plausible output structures, the harness executes comprehensive numerical audits across module boundaries, featurisation layers, and full sampling trajectories [PARITY.md:21-35](). 

As a parent page, this document provides a high-level overview of the parity philosophy, performance grades, and module-level gates (L0–L7). For deeper technical details, implementation specifics, and execution scripts, refer to the following child pages:
- Vendor Upstream Runners: See [Vendor Upstream Runners](#5.1)
- Module-Level Parity Gates: See [Module-Level Parity Gates](#5.2)
- Featurisation Diffs and Native Dumps: See [Featurisation Diffs and Native Dumps](#5.3)
- End-to-End Fold Checks: See [End-to-End Fold Checks](#5.4)

Sources: [PARITY.md:1-35](), [dev/oracles/README.md:1-10]()

---

## Parity Philosophy and Grading System

The core parity philosophy dictates that our port must match stock vendor outputs on identical inputs, using random-draw reference conformers and noised states injected by the harness [PARITY.md:28-34](). To evaluate agreement objectively, the audit tools combine **Pearson correlation** with **maximum absolute difference relative to root-mean-square (`max|d|/rms`)** thresholds [PARITY.md:44-53]() (as implemented in `dev/oracles/parity_audit.py` [dev/oracles/parity_audit.py:87-97]()).

| Grade | Correlation (`corr`) | Relative Error (`max\|d\|/rms`) | Description |
| :--- | :--- | :--- | :--- |
| **PARITY** | $\ge 0.99999$ | $\le 1\times 10^{-3}$ | Bitwise or near-bitwise numerical match. |
| **CLOSE** | $\ge 0.9999$ | $\le 1\times 10^{-2}$ | High fidelity; acceptable for downstream stability. |
| **LOOSE** | $\ge 0.999$ | $\le 1\times 10^{-1}$ | Acceptable only for half-precision (`float16`) sweeps. |
| **BAD** | otherwise | — | Divergent behavior requiring investigation. |
| **FLOOR** | — | — | Below the cell's own internal resolution noise floor [dev/oracles/parity_audit.py:22-37](). |

Sources: [PARITY.md:21-53](), [dev/oracles/parity_audit.py:87-97]()

---

## 5.1 Vendor Upstream Runners

To validate models against closed or third-party implementations, the harness uses isolated per-vendor subprocess runners and virtual environments. The runner contract standardizes three phases: featurisation, forward pass, and trajectory generation [dev/oracles/README.md:40-49](). Because upstream repositories often collide on package namespaces (e.g., DeepMind's `alphafold3` package), execution occurs in strict virtualenv isolation with dynamic module tapping (`haiku.intercept_methods`) to capture intermediate layer outputs [dev/oracles/af3_upstream_runner.py:1-63]().

For detailed information on subprocess runners, environment isolation, and Haiku interceptors, see [Vendor Upstream Runners](#5.1).

```mermaid
graph TD
    A["dev/oracles/vendor_native_parity.py"] -->|"Subprocess Runner"| B["Virtual Environment venv_*"]
    B --> C["Stock Vendor Module code"]
    A -->|"Injected Random Draws"| C
    C --> D["Tapped Activations / Trajectory"]
    
    style A fill:#none,stroke:#333,stroke-width:2px
    style B fill:#none,stroke:#333,stroke-width:2px
    style C fill:#none,stroke:#333,stroke-width:2px
    style D fill:#none,stroke:#333,stroke-width:2px
```
*Figure 1: Relationship between the harness orchestrator `vendor_native_parity.py` and isolated vendor runtimes.*

Sources: [dev/oracles/README.md:40-49](), [dev/oracles/af3_upstream_runner.py:1-63]()

---

## 5.2 Module-Level Parity Gates (L0–L7)

Module-level gates verify discrete sub-networks independently before end-to-end execution. Managed primarily by the resumable driver script `dev/oracles/run_all_parity.sh`, these gates span levels L0 through L7—covering input embeddings, the Evoformer/Pairformer trunk (`trunk_parity.py`), conditioning (`conditioning_parity.py`), atom attention (`atom_parity.py`), diffusion steps (`diffusion_parity.py`), denoiser modules (`denoise_parity.py`), confidence heads (`confidence_parity.py`), MSA features, and template modules (`template_parity.py`) [dev/oracles/run_all_parity.sh:1-66](), [dev/oracles/README.md:78-93]().

For a complete breakdown of individual gate scripts, execution commands, and adapter configurations, see [Module-Level Parity Gates](#5.2).

```mermaid
graph TD
    subgraph "Driver Layer"
        A["dev/oracles/run_all_parity.sh"]
    end
    subgraph "Module Gates"
        A -->|"L1"| B["trunk_parity.py"]
        A -->|"L2"| C["conditioning_parity.py"]
        A -->|"L2"| D["atom_parity.py"]
        A -->|"L2"| E["diffusion_parity.py"]
        A -->|"L3"| F["denoise_parity.py"]
        A -->|"L4"| G["confidence_parity.py"]
        A -->|"L1x"| H["template_parity.py"]
    end
    subgraph "Audit & Grading"
        B --> I["dev/oracles/parity_audit.py"]
        C --> I
        D --> I
        E --> I
        F --> I
        G --> I
        H --> I
    end

    style A fill:#none,stroke:#333,stroke-width:2px
    style I fill:#none,stroke:#333,stroke-width:2px
```
*Figure 2: Execution flow of module-level gates governed by `run_all_parity.sh` and graded via `parity_audit.py`.*

Sources: [dev/oracles/run_all_parity.sh:1-66](), [dev/oracles/README.md:78-93](), [dev/oracles/parity_audit.py:1-44]()

---

## 5.3 Featurisation Diffs and Native Dumps

Featurisation parity ensures that raw JSON inputs, mmCIF files, and sequence data are translated into identical numerical feature tensors across libraries. Tools such as `featurisation_diff.py` and native feature dump fixtures (`dumps/`) capture intermediate parsing states to audit discrepancies stemming from RDKit dependencies, chemical component dictionary (CCD) lookups, and token layout padding [PARITY.md:30-35](), [dev/oracles/README.md:93]().

For details on feature tensor comparisons, fixture management, and verification scripts, see [Featurisation Diffs and Native Dumps](#5.3).

Sources: [PARITY.md:28-35](), [dev/oracles/README.md:78-93]()

---

## 5.4 End-to-End Fold Checks

End-to-end validation moves beyond isolated components to evaluate complete prediction validity. The script `fold_check.py` executes full protein folding runs, checking CA-RMSD accuracy against reference structures, modality constraints (RNA, DNA, ligands, covalent modifications), and gate applicability [dev/oracles/README.md:28-30, 82](). Historical tracking of regression fixes and unresolved items is maintained in `dev/oracles/HOLES.md` and `docs/parity_log.md` [PARITY.md:1-5](), [dev/oracles/HOLES.md:1-10]().

For information on CA-RMSD gates, modality checks, diagnostic tools (`diagnose_bad_cells`), and parity logging, see [End-to-End Fold Checks](#5.4).

Sources: [PARITY.md:1-10](), [dev/oracles/HOLES.md:1-10](), [dev/oracles/README.md:28-30, 82]()

---