

This page documents the concrete mechanisms that make the six-phase HSV-1 CNS interactome analysis reproducible: a uniform fixed-seed policy for every stochastic procedure, a pinned environment specification, a canonical phase-by-phase execution order, machine-readable checkpoint artifacts that chain phases together, explicit input/parameter provenance, and — unusually for a small computational study — transparent post-hoc power reporting embedded directly in the statistical results. It also records the known reproducibility gaps (hardcoded absolute paths, no containerization) so you can plan remediation before rerunning the pipeline.

## Reproducibility Architecture at a Glance

The repository layers four independent mechanisms on top of the analytical pipeline: **deterministic seeding** neutralizes randomness, **checkpoint summaries** make inter-phase data flow inspectable, **provenance metadata** pins inputs and parameters inside outputs, and **honest statistical reporting** (power analysis) makes non-significant results interpretable. Each phase consumes only files emitted by earlier phases, so any single phase can be re-executed in isolation as long as its upstream checkpoints are intact.

```mermaid
flowchart TD
    subgraph Determinism["Determinism Layer"]
        S1["RandomState(42)<br/>heat diffusion permutations"]
        S2["RandomState(42)<br/>robustness removal"]
        S3["RandomState(42)<br/>H1 permutation test"]
        S4["RandomState(42)<br/>power simulation + layout"]
    end
    subgraph Chain["Checkpoint Artifact Chain"]
        P1["phase1_complete_summary.json"] --> P2["phase2_complete_summary.json"]
        P2 --> P3["phase3_structural_summary.json"]
        P3 --> P4["phase4_complete_summary.json"]
        P4 --> P5["phase5_summary.json"]
        P5 --> P6["final_project_summary.json"]
    end
    subgraph Provenance["Provenance Layer"]
        V1["UniProt accessions<br/>in PROTEINS table"]
        V2["data_source field<br/>in phase summaries"]
        V3["Environment table<br/>+ seed policy in README"]
    end
    Determinism -.-> Chain
    Provenance -.-> Chain
```

Sources: [phase4_complete.py](phase4/phase4_complete.py#L256-L361), [phase6_integration.py](phase6/phase6_integration.py#L35-L90), [README.md](README.md#L110-L127), [final_project_summary.json](phase6/results/final_project_summary.json#L1-L10)

## The Fixed-Seed Policy: `seed = 42` Everywhere

Every stochastic operation in the repository draws randomness from a `numpy.random.RandomState(42)` instance rather than the global RNG state. The heat diffusion perturbation test instantiates a fresh seeded generator before drawing permutation samples ([phase4_complete.py](phase4/phase4_complete.py#L255-L262)), the network robustness analysis re-seeds before each batch of 20 random node-removal trials ([phase4_complete.py](phase4/phase4_complete.py#L360-L367)), the H1 hypothesis test's 10,000-iteration label-permutation loop uses the same policy ([phase4_complete.py](phase4/phase4_complete.py#L439-L447)), and even the figure-generating `spring_layout` call passes `seed=42` so network visualizations do not jitter between runs ([phase4_complete.py](phase4/phase4_complete.py#L557)). The shared power-analysis utility exposes `seed=42` as a default parameter in every simulation function ([power_analysis.py](utils/power_analysis.py#L20-L35)). This policy is stated as a project-level contract in the README's computational environment section: *"Reproducibility: All stochastic procedures use `seed = 42`"* ([README.md](README.md#L110-L127)).

| Stochastic procedure | Seeding mechanism | Location |
|---|---|---|
| Heat diffusion permutation (CNS heat z-score) | `np.random.RandomState(42)` per viral protein | [phase4_complete.py](phase4/phase4_complete.py#L255-L262) |
| Robustness random node removal (20 trials × 11 fractions) | `np.random.RandomState(42)` per fraction | [phase4_complete.py](phase4/phase4_complete.py#L360-L367) |
| H1 label-permutation test (10,000 perms) | `np.random.RandomState(42)` | [phase4_complete.py](phase4/phase4_complete.py#L439-L447) |
| Network figure layout | `spring_layout(..., seed=42)` | [phase4_complete.py](phase4/phase4_complete.py#L557) |
| MWU power simulation, Fisher power, MDE search | `seed=42` function default | [power_analysis.py](utils/power_analysis.py#L20-L84) |

> [!TIP]
> The robustness analysis re-instantiates `RandomState(42)` inside the fraction loop, meaning every fraction level gets the *identical* random removal sequence rather than a continuation. This is deliberate: it decouples per-fraction estimates from loop-order effects, but be aware each of the 20 trials at fraction 0.05 and fraction 0.10 share the same RNG stream — swapping to a single generator seeded once outside the loop changes the numbers slightly.

## Environment Pinning and Hardware Disclosure

The README documents exact library versions — Python 3.11.8, NumPy 2.4.6, SciPy 1.17.1, NetworkX 3.6.1, localCIDER 0.1.21, plus matplotlib for figure generation — together with the hardware baseline (AMD Ryzen 7 7840HS, 16 GB RAM) ([README.md](README.md#L110-L127)). This is disclosure rather than enforcement: there is no `requirements.txt`, `environment.yml`, or container image in the repository, so faithful reproduction requires installing the documented versions manually. The methods protocol supplements this with concrete command-level instructions for external tools (MAFFT `--localpair --maxiterate 1000`, PAML codeml control files with `NSsites = 0 1 2 7 8`) ([methods-protocol.md](methods-protocol.md#L193-L210)) and resource estimates per task ([methods-protocol.md](methods-protocol.md#L392-L399)).

## The Canonical Execution Order

Reproduction is defined as six sequential script invocations, one per phase, in strict order ([README.md](README.md#L137-L147)). The ordering is not a convention but a data dependency: phase 6's `load_all_data()` function opens every upstream checkpoint by explicit path — `phase1_complete_summary.json`, `disorder_summary_v3.json`, `phase2_complete_summary.json`, `slim_hits_expanded.csv`, `phase3_structural_summary.json`, `phase4_complete_summary.json`, `phase5_summary.json`, and the H1/H2/H3 hypothesis results ([phase6_integration.py](phase6/phase6_integration.py#L35-L90)). The `execution-checklist.md` provides the human-facing tracking layer, decomposing the same order into weekly milestones with per-phase verification steps (e.g., "Verify ICP34.5 IDRs match UniProt annotations") ([execution-checklist.md](execution-checklist.md#L1-L40)).

```mermaid
flowchart LR
    A["phase1/<br/>phase1_complete.py"] -->|summary JSON| B["phase2/<br/>phase2_complete.py"]
    B -->|slim_hits_*.csv| C["phase3/<br/>phase3_structural.py"]
    C -->|exposure + summary| D["phase4/<br/>phase4_complete.py"]
    D -->|network JSONs| E["phase5/<br/>phase5_switches.py"]
    E -->|switch candidates| F["phase6/<br/>phase6_integration.py"]
    F --> G["final_project_summary.json<br/>+ manuscript figures"]
    U["utils/power_analysis.py"] -.imported by.-> D
```

Sources: [README.md](README.md#L137-L147), [phase6_integration.py](phase6/phase6_integration.py#L35-L90), [execution-checklist.md](execution-checklist.md#L1-L40)

## Checkpoint Artifacts: The Summary-JSON Lineage

Each phase terminal script ends by serializing a compact summary that acts as both a result record and the downstream input contract. Phase 4 is the exemplar: after saving seven domain result files (edge list, metrics, hypothesis test, heat diffusion, communities, hubs, robustness) plus a GraphML export of the full network ([phase4_complete.py](phase4/phase4_complete.py#L832-L882)), it writes `phase4_complete_summary.json` containing a **`data_source` field that names its own input artifact** — `"slim_hits_high_confidence.csv (627 hits, expanded ELM + ML scoring)"` — alongside network size and hypothesis-test headline numbers ([phase4_complete.py](phase4/phase4_complete.py#L884-L902)). This creates an auditable lineage chain: any consumer (human or script) can trace a phase's outputs back to the exact input file. The terminal `final_project_summary.json` closes the chain with a project-level snapshot: methods digest, all three hypothesis p-values, significant per-protein enrichments, and an explicit limitations array ([final_project_summary.json](phase6/results/final_project_summary.json#L1-L54)).

| Checkpoint artifact | Producer | Key lineage content |
|---|---|---|
| `phase{1..5}_complete_summary.json` / `phase5_summary.json` | Each phase script | Aggregate statistics per phase |
| `interactome_edges_expanded.csv`, `interactome_expanded.graphml` | Phase 4 | Edge-level CNS weights, motif classes, pathways |
| `hypothesis_test_h1_expanded.json` | Phase 4 | Full statistics **including embedded power report** |
| `phase4_complete_summary.json` | Phase 4 | `data_source` pointer to Phase 2 high-confidence hits |
| `final_project_summary.json` | Phase 6 | Methods digest, H1–H3 results, limitations |

Sources: [phase4_complete.py](phase4/phase4_complete.py#L832-L902), [final_project_summary.json](phase6/results/final_project_summary.json#L31-L54), [phase6_integration.py](phase6/phase6_integration.py#L35-L90)

## Input and Parameter Provenance

Input identity is pinned at the source: phase 1's `PROTEINS` table hardcodes the exact UniProt accession for every analyzed protein (targets P36313/ICP34.5, P04413/US3, pUL37; eight controls spanning P04296 through P04485), so there is no ambiguity about which sequences were analyzed ([phase1_complete.py](phase1/phase1_complete.py#L19-L32)). Amino-acid property scales (Kyte-Doolittle, charge at pH 7.0, Chou-Fasman, Janin, Emini) are embedded as literal dictionaries in the same file rather than loaded from external databases, eliminating scale-version drift ([phase1_complete.py](phase1/phase1_complete.py#L34-L90)). Analytical thresholds are specified in prose and code: IUPred3 threshold 0.5, pLDDT < 50 for disorder, ≥ 2/3 method consensus, IDR minimum 20 residues ([methods-protocol.md](methods-protocol.md#L96-L133)), one-sided Mann-Whitney with rank-biserial effect size ([methods-protocol.md](methods-protocol.md#L338-L357)), and the five-term weighted SLiM scoring formula with its exact weights reproduced in both the README and the manuscript methods section ([README.md](README.md#L77-L100), [manuscript_draft.md](manuscript/manuscript_draft.md#L59-L69)).

## Transparent Statistics: Power Analysis as a First-Class Output

The repository's most distinctive reproducibility practice is treating statistical *honesty* as an artifact. `utils/power_analysis.py` simulates achieved power for the one-sided Mann-Whitney test (and Fisher's exact test) by Monte Carlo, computes the minimum detectable effect at 80% power, and emits a plain-language interpretation string that explicitly instructs: *"Non-significant results should be interpreted as inconclusive, not as evidence of no difference"* ([power_analysis.py](utils/power_analysis.py#L1-L112)). Phase 4 imports and invokes `full_power_report` directly inside the hypothesis-test routine and embeds the entire report — achieved power, power curve, MDE, interpretation — into the saved `hypothesis_test_h1_expanded.json` under the `power_analysis` key ([phase4_complete.py](phase4/phase4_complete.py#L449-L472)). The final project summary and README then surface the conclusion consistently: with n = 3 targets vs. n = 8 controls, all three hypotheses were non-significant and the design was *severely underpowered* (MDE ≈ d = 2.25) ([final_project_summary.json](phase6/results/final_project_summary.json#L24-L54), [README.md](README.md#L102-L108)). This traces back to the research plan itself, which pre-registered the decision rule "If enrichment test p > 0.05 → report honestly" ([execution-checklist.md](execution-checklist.md#L242-L251)).

## Data Management and Archival Plan

The project commits to public archiving of all reproducibility-critical assets at submission: sequences, disorder predictions, SLiM catalogs, network files (Cytoscape sessions), ML models with training data, and analysis scripts under an MIT license, with the execution checklist specifying a Zenodo DOI deposit in its final phase ([execution-checklist.md](execution-checklist.md#L236-L266)). Large binary assets (MD trajectories) are explicitly exempted and marked "available on request" ([execution-checklist.md](execution-checklist.md#L255-L266)). The README's license and citation stubs provide the landing point for this plan ([README.md](README.md#L149-L159)).

| Data type | Storage | Sharing commitment |
|---|---|---|
| Sequences, alignments, predictions | GitHub repository | Public at submission |
| SLiM catalogs | GitHub + supplementary tables | Public at submission |
| Network files | GitHub (Cytoscape sessions) | Public at submission |
| ML models | GitHub (model + training data) | Public at submission |
| MD trajectories | Local + institutional HPC | On request (size) |
| Analysis scripts | GitHub repository | MIT license |

Sources: [execution-checklist.md](execution-checklist.md#L236-L266)

## Known Reproducibility Caveats

Two gaps deserve attention before rerunning. First, **path resolution is inconsistent across phases**: phase 1 derives all directories from the script's own location (`BASE = os.path.dirname(os.path.abspath(__file__))`) ([phase1_complete.py](phase1/phase1_complete.py#L12-L17)), whereas phase 4 and phase 6 hardcode a developer-machine absolute path — `BASE_DIR = r"C:\Users\shiva\OneDrive\Desktop\HSV-CNS-Interactome"` ([phase4_complete.py](phase4/phase4_complete.py#L25-L33), [phase6_integration.py](phase6/phase6_integration.py#L22-L32)). On any other machine these scripts will fail at import/IO time until the constant is edited. Second, the environment table documents versions but nothing *enforces* them; combined with the manuscript's disclosure that AlphaFold queries returned HTTP 404 for HSV-1 proteins — motivating the sequence-based exposure fallback — external-data availability is itself a reproducibility variable ([manuscript_draft.md](manuscript/manuscript_draft.md#L75-L77), [final_project_summary.json](phase6/results/final_project_summary.json#L38-L54)).

> [!TIP]
> The minimal fix for the path issue is to replace the hardcoded `BASE_DIR` constants with the phase 1 pattern (`os.path.dirname(os.path.dirname(os.path.abspath(__file__)))`). Because phase 6 consumes artifacts only through `os.path.join(PHASE{N}_DIR, "results", ...)` paths built from `BASE_DIR`, correcting the single constant per file restores full portability without touching any analysis logic.

## Where to Go Next

This page closes the *Outputs and Reproducibility* section. For the artifacts being archived, see how phase 6 assembles them in [Cross-Phase Integration and Reporting](22-cross-phase-integration-and-reporting) and how the manuscript figures are produced in [Publication Figures and Manuscript](23-publication-figures-and-manuscript). To understand the embedded power report you will find inside `hypothesis_test_h1_expanded.json`, read [Post-Hoc Power Simulation](21-post-hoc-power-simulation), and for the permutation and Mann-Whitney machinery the seeds protect, see [Statistical Hypothesis Testing](20-statistical-hypothesis-testing).