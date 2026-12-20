

This page documents the structural accessibility layer implemented in `phase3/phase3_structural.py` — the module that converts AlphaFold's per-residue pLDDT confidence scores, IUPred3 disorder predictions, and sequence-derived physicochemical scales into a composite **SLiM exposure probability**. It sits at the junction of the SLiM Discovery Engine and the Interactome pipeline: Phase 2 supplies candidate motif coordinates, this layer filters them by structural plausibility, and the surviving "exposed" motifs feed the bipartite interactome and molecular switch analyses. The module also implements a **competitive accessibility analysis** that flags spatially proximal SLiM pairs whose mutual occlusion may produce regulatory switching behavior.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L1-L20), [phase3_structural_summary.json](phase3/results/phase3_structural_summary.json#L1-L25)

## Architectural Position and Data Flow

The module operates as a pure consumer of upstream artifacts plus one external data source (the AlphaFold EBI file server). It holds no protein sequence data of its own — sequences, IUPred3 profiles, IDR boundaries, and SLiM hit coordinates are all loaded from Phase 1 and Phase 2 result directories at runtime. The hard-coded protein manifest redeclares the 11-protein cohort (3 neurotropic targets: ICP34.5/US3/pUL37; 8 controls) with their UniProt accessions, which are the keys used to construct AlphaFold download URLs.

```mermaid
flowchart LR
    subgraph Phase1["Phase 1 Inputs"]
        FASTA["sequences/*.fasta"]
        IUPRED["iupred3_data/*.txt<br/>per-residue scores"]
        IDR["disorder_summary_v3.json<br/>IDR boundaries"]
    end
    subgraph Phase2["Phase 2 Inputs"]
        HITS["slim_hits_expanded.csv<br/>motif coordinates"]
    end
    subgraph External["External Source"]
        AFDB["AlphaFold EBI<br/>AF-{acc}-F1-model_v4.pdb"]
    end
    subgraph P3["phase3_structural.py"]
        FETCH["fetch_alphafold_plddt<br/>B-factor of CA atoms"]
        CTX["compute_structural_context<br/>motif + flanking ±10"]
        EXP["estimate_slim_exposure<br/>composite P(exposed)"]
        COMP["analyze_competitive_accessibility"]
    end
    subgraph Out["results/"]
        E1["slim_exposure_estimates.csv"]
        E2["competitive_accessibility.csv"]
        E3["alphafold_plddt_summary.json"]
        E4["phase3_structural_summary.json"]
        E5["*_structural_context.png ×11"]
    end
    FASTA --> CTX
    IUPRED --> CTX
    IDR --> P3
    HITS --> EXP
    AFDB --> FETCH --> CTX
    CTX --> EXP --> E1
    EXP --> COMP --> E2
    FETCH --> E3
    P3 --> E4
    EXP --> E5
```

**Input/output inventory:**

| Direction | Artifact | Role in pLDDT workflow |
|---|---|---|
| Input | `phase1/sequences/{targets,controls}/*.fasta` | Sequence for motif slicing and property scales |
| Input | `phase1/iupred3_data/*.txt` | Per-residue disorder scores (weight 0.3) |
| Input | `phase1/results/disorder_summary_v3.json` | IDR boundaries for plot shading |
| Input | `phase2/results/slim_hits_expanded.csv` | Motif `start`/`end` coordinates to score |
| Input | `https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v4.pdb` | pLDDT source |
| Output | `slim_exposure_estimates.csv` | 3,376 scored motifs with full structural context |
| Output | `competitive_accessibility.csv` | 9,420 proximal SLiM pair competition scores |
| Output | `alphafold_plddt_summary.json` | Per-protein pLDDT statistics (empty in current run) |
| Output | `phase3_structural_summary.json` | Method metadata + aggregate distributions |
| Output | `<protein>_structural_context.png` (×11) | 4-panel per-protein visualization |

Sources: [phase3_structural.py](phase3/phase3_structural.py#L49-L107), [phase3_structural.py](phase3/phase3_structural.py#L526-L555), [phase3_structural.py](phase3/phase3_structural.py#L638-L695), [phase3_structural_summary.json](phase3/results/phase3_structural_summary.json#L1-L25)

## AlphaFold pLDDT Extraction Mechanics

The `fetch_alphafold_plddt` function implements a **cache-first download strategy**: it checks `phase3/alphafold_data/AF-{accession}-F1-model_v4.pdb` before contacting the EBI file server, so repeated executions are idempotent. Download failures (network errors, 404s for proteins absent from AlphaFold DB) are caught and converted to a `None` return rather than crashing the 11-protein loop — a deliberate resilience choice given that viral proteins are poorly represented in AlphaFold DB.

Parsing exploits the PDB format convention that AlphaFold encodes pLDDT in the **B-factor column (characters 60–66)**. Only Cα atom records (`line[12:16].strip() == "CA"`) are read, guaranteeing exactly one score per residue and immunizing the parser against the multi-line ATOM records of side chains. Each residue's B-factor is a float in [0, 100].

```python
# pLDDT extraction core (from fetch_alphafold_plddt)
url = f"https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v4.pdb"
# ... cache check, then urllib.request.urlretrieve(url, pdb_path)
for line in open(pdb_path):
    if line.startswith("ATOM") and line[12:16].strip() == "CA":
        bfactor = float(line[60:66].strip())
        plddt.append(bfactor)
```

For proteins where extraction succeeds, the main loop computes three summary statistics per protein — `mean_plddt`, `n_disordered_plddt` (count of residues with pLDDT < 50), and `plddt_disorder_frac` — and persists them to `alphafold_plddt_summary.json`. The **pLDDT < 50 threshold** follows AlphaFold's own interpretation guidance: residues below 50 are expected to be unstructured in isolation, making them candidates for IDR-like behavior despite appearing in the predicted model.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L112-L166), [phase3_structural.py](phase3/phase3_structural.py#L585-L592), [phase3_structural.py](phase3/phase3_structural.py#L659-L663)

## The Composite Exposure Scoring Model

`compute_structural_context` slices a ±10-residue flanking window around each motif and evaluates four orthogonal signals, combined in a weighted sum defined at line 202:

**exposure_score = 0.3·Emini + 0.3·IUPred3 + 0.2·pLDDT_exposure + 0.2·disorder_propensity**

| Component | Weight | Scale / Source | Interpretation direction |
|---|---|---|---|
| `motif_surface_accessibility` | 0.3 | Emini surface probability scale (per-AA lookup) | Higher = more surface-exposed |
| `motif_iupred3` | 0.3 | Phase 1 IUPred3 mean over motif span | Higher = more disordered |
| `plddt_exposure` | 0.2 | `(100 − mean_pLDDT)/100` | Higher pLDDT exposure = lower confidence = flexible/disordered |
| `motif_disorder_propensity` | 0.2 | Per-AA disorder propensity lookup | Higher = composition favors disorder |

The pLDDT term is an **inversion**: high pLDDT (well-resolved, likely folded) maps to low exposure credit, while low pLDDT maps toward 1.0. Motif and flanking values are reported separately (`motif_plddt` vs `flanking_plddt`, `motif_iupred3` vs `flanking_iupred3`), because SLiM binding interfaces are often defined as much by the flanking disordered context as by the core motif — a motif in a locally ordered globular domain is less accessible even if its own residues are flexible. The returned context dictionary carries 13 fields (hydrophobicity, charge, helix propensity, both pLDDT means, both IUPred3 means, and both composite scores) which propagate verbatim into the CSV output columns.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L152-L218), [slim_exposure_estimates.csv](phase3/results/slim_exposure_estimates.csv#L1-L5)

### Classification Thresholds

The continuous `exposure_score` (reported as `p_exposed`) is binned into four structural classes via fixed cut-offs:

| `p_exposed` range | Class | Count in current run | Share |
|---|---|---|---|
| > 0.65 | `likely_exposed` | 548 | 16.2% |
| 0.45 – 0.65 | `moderately_exposed` | 1,496 | 44.3% |
| 0.30 – 0.45 | `partially_buried` | 1,208 | 35.8% |
| ≤ 0.30 | `likely_buried` | 124 | 3.7% |

The distribution is dominated by the middle two bins, which is the expected signature of a screening filter: `likely_buried` motifs are effectively pruned from consideration, while `likely_exposed` + `moderately_exposed` (60.6% of 3,376 motifs) constitute the structurally plausible interaction surface handed to downstream phases.

```mermaid
flowchart TD
    A["p_exposed = exposure_score"] --> B{"> 0.65?"}
    B -- yes --> C["likely_exposed"]
    B -- no --> D{"> 0.45?"}
    D -- yes --> E["moderately_exposed"]
    D -- no --> F{"> 0.30?"}
    F -- yes --> G["partially_buried"]
    F -- no --> H["likely_buried"]
    C --> I["Passes to interactome"]
    E --> I
    G --> J["Down-weighted"]
    H --> K["Pruned"]
```

Sources: [phase3_structural.py](phase3/phase3_structural.py#L221-L265), [phase3_structural_summary.json](phase3/results/phase3_structural_summary.json#L16-L23)

## Graceful Degradation: The Zero-pLDDT Path

Empirical inspection of the committed outputs reveals a critical runtime fact: **`alphafold_plddt_summary.json` is an empty object `{}`**, and every one of the 3,376 rows in `slim_exposure_estimates.csv` carries `motif_plddt = 0.0` and `plddt_exposure = 0.5`. This is not a bug but the designed fallback executing at scale: none of the 11 HSV-1 proteins were retrievable from the AlphaFold EBI file server (AlphaFold DB covers reference proteomes; many viral accessions are absent), so `fetch_alphafold_plddt` returned `None` for all proteins, `plddt_data` stayed empty, and the code path `plddt_exposure = ... else 0.5` substituted a **neutral prior** for every motif.

The choice of 0.5 is mathematically deliberate. With pLDDT fixed at 0.5, the formula's effective signal collapses to the two sequence-intrinsic components: `score ≈ 0.3·Emini + 0.3·IUPred3 + 0.2·(0.5) + 0.2·disorder_prop`. The 0.2·0.5 = 0.1 constant shifts all scores uniformly without changing their relative ranking, so exposure **classification** is driven entirely by Emini accessibility and IUPred3 disorder. The architecture therefore degrades to a sequence-only estimator that preserves ordering — and the pLDDT channel re-activates automatically if the cache directory is populated with AlphaFold models (e.g., experimentally resolved or AlphaFold-Multimer structures) and the script is re-run.

> [!TIP]
> When extending this module to new proteins, verify pLDDT availability *before* interpreting `exposure_class` labels: check whether `alphafold_plddt_summary.json` is non-empty. If it is `{}`, all exposure classifications are pLDDT-independent (IUPred3 + Emini only), and `flanking_plddt`/`motif_plddt` columns of 0.0 in the CSV are sentinel values, not measurements.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L199-L202), [phase3_structural.py](phase3/phase3_structural.py#L585-L592), [alphafold_plddt_summary.json](phase3/results/alphafold_plddt_summary.json#L1-L1), [slim_exposure_estimates.csv](phase3/results/slim_exposure_estimates.csv#L1-L5)

## Competitive Accessibility: From Exposure to Interaction Competition

The same structural context vectors feed a second analysis, `analyze_competitive_accessibility`, which examines all SLiM pairs **within the same protein that are IDR-resident** and are either overlapping or within 30 residues. The competition score is a weighted composite of geometric and physicochemical indicators:

| Indicator | Weight | Condition |
|---|---|---|
| Overlap fraction | 0.4 | Motifs overlap (`overlap > 0`), scaled by overlap/longer-motif length |
| Proximity credit | 0.2 | Non-overlapping but close: `max(0, 1 − dist/30)` |
| Helix propensity difference | 0.2 | Opposed secondary-structure tendencies (mutually exclusive folding) |
| Negative charge product | 0.2 | Opposite charges (`charge₁·charge₂ < 0`) competing for the same basic partner region |
| Exposure similarity | 0.2 | `1 − \|p_exposed₁ − p_exposed₂\|` (similar exposure → simultaneous accessibility → steric rivalry) |

Pairs are classified as `strong_competition` (> 0.5), `moderate_competition` (> 0.3), `weak_competition` (> 0.15), or `independent`. A pair is flagged **`is_switch_candidate`** when four conditions co-occur: competition score > 0.35, distinct motif classes, divergent targets/pathways, and true spatial conflict (overlap or distance ≤ 10). In the current run this produced 9,420 competitive pairs — 42 strong, 6,555 moderate — and 3,695 switch candidates, which the dedicated switch pipeline ([Competitive Switch Decision Tree](18-competitive-switch-decision-tree)) subsequently refines. The target-protein subset is visualized in `competitive_accessibility_summary.png` as a three-panel figure (score distributions, competition-class counts, top pathway-vs-pathway pairs).

Sources: [phase3_structural.py](phase3/phase3_structural.py#L268-L370), [phase3_structural.py](phase3/phase3_structural.py#L610-L636), [phase3_structural_summary.json](phase3/results/phase3_structural_summary.json#L20-L24)

## Visualization: The Four-Panel Structural Context Figure

For each of the 11 proteins, `plot_structural_profiles` renders a per-residue figure that overlays every signal contributing to the exposure model, providing visual auditability of the scoring decisions:

1. **Disorder + AlphaFold Confidence** — IUPred3 profile (left axis, 0–1) plotted against pLDDT (right axis, 0–100) on a twin axis, with IDR boundaries shaded orange. This is the panel where pLDDT inversion becomes visible: low-confidence valleys in the blue trace correspond to red disorder peaks.
2. **Kyte-Doolittle Hydropathy** — 9-residue sliding-window smoothed hydrophobicity, flagging transmembrane-like or globular-core regions that contextually bury motifs.
3. **SLiM Exposure Probability** — one bar per IDR-resident SLiM, positioned at its sequence coordinates, width equal to motif length, colored by exposure class (green → amber → orange → red as exposure decreases).
4. **Per-Residue Charge** — red/blue/grey bars for positive/negative/neutral residues, exposing electrostatic patterning that the competition score exploits.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L373-L455)

![ICP34.5 structural context four-panel plot](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase3/results/ICP34.5_structural_context.png?raw=true)

## Interpreting the Output Schema

Each row of `slim_exposure_estimates.csv` (3,376 rows) couples identity columns from Phase 2 (`protein`, `motif_class`, `start`, `end`, `in_idr`, `pathway`) with the 13 structural context fields and the two derived scores (`p_exposed`, `exposure_class`). A worked example from the first row — ICP34.5 `LIG_ATG8_1` at residues 126–129 (`FRLP`, autophagy pathway) — illustrates the semantics: `motif_iupred3 = 0.707` (strongly disordered), `motif_surface_accessibility = 0.979` (high Emini), yielding `p_exposed = 0.58` → `moderately_exposed`, with the pLDDT channel contributing only its neutral 0.5 prior. Contrast this with US3 `TRG_NES_CRM1_1` at 251–259 (`VSGVTCLVL`): hydrophobic, low Emini (0.695), low IUPred3 (0.041) → `p_exposed = 0.274`, the sole `likely_buried` call in the US3 NES region — demonstrating the filter discriminating within a single protein's motif set.

Sources: [slim_exposure_estimates.csv](phase3/results/slim_exposure_estimates.csv#L1-L5), [phase3_structural.py](phase3/phase3_structural.py#L204-L263)

## Summary of Method Limitations

The module's own summary metadata is explicit about scope: pLDDT-based exposure is a **static estimate** — "true exposure requires MD trajectories" — and the planned full-scale approaches (CALVADOS 2 coarse-grained MD, FlexPepDock/HADDOCK peptide docking) require compute clusters and remain documented as future work. Two consequences follow for consumers of these outputs: exposure classes describe *propensity*, not solvent-accessible surface area; and because the current run lacks pLDDT entirely, the 0.2-weighted channel is inert, meaning structural-confidence evidence for any candidate SLiM must come from re-execution with cached AlphaFold structures or from the orthogonal conservation filter described in [Ortholog Conservation Filtering](11-ortholog-conservation-filtering). The composite design is nonetheless extendable by construction — adding a fifth signal requires only a new scale dictionary, a new field in the context dictionary, and a weight rebalance at the single formula line.

> [!TIP]
> The scoring weights (0.3/0.3/0.2/0.2) live on exactly one line (L202). To incorporate real pLDDT data retroactively, populate `phase3/alphafold_data/` with `AF-{accession}-F1-model_v4.pdb` files and re-run `python phase3/phase3_structural.py` — the cache check makes this a no-network operation, and `p_exposed` values will shift downward for well-folded regions without touching any other code.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L221-L232), [phase3_structural_summary.json](phase3/results/phase3_structural_summary.json#L4-L10)

## Where This Fits in the Pipeline

This page covered the per-motif structural scoring core. To continue through the Interactome and Structural Context section: the exposure estimates flow into motif-to-host-domain assignment in [Domain-Motif Interaction Mapping](13-domain-motif-interaction-mapping), and the target/control-weighted edge construction they enable is detailed in [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome). For the upstream scoring inputs, see [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework) and [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus); for how competitive pairs become ranked molecular switches, see [Competitive Switch Decision Tree](18-competitive-switch-decision-tree).
