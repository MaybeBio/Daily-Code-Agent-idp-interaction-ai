

This page documents how the pipeline quantifies the electrostatic character of the 11 HSV-1 proteins — the third analytical layer of **Protein Dataset Construction**, executed by `phase1/phase1_complete.py`. While the preceding [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus) step identifies *where* disorder exists, charge patterning analysis characterizes *what kind* of intrinsically disordered region (IDR) each protein carries: its net charge balance, charge segregation, and conformational ensemble class. These metrics are computed both globally (per protein) and locally (per IDR segment), and are persisted alongside per-residue charge values in the Phase 1 annotation matrix.

## Role in the Pipeline Architecture

The charge analysis module operates on the same FASTA sequences consumed by the disorder predictors, but produces three distinct output artifacts: a global CIDER metrics JSON, IDR-scoped charge profiles embedded in the Phase 1 summary, and per-residue charge values flowing into the annotation matrix. The implementation follows a **dual-path strategy** — attempting the `localCIDER` library first and falling back to a built-in manual computation if the dependency is unavailable.

```mermaid
flowchart TD
    A["FASTA sequences<br/>(phase1/sequences/)"] --> B["charge_patterning()<br/>manual CIDER-like metrics"]
    A --> M["per-residue charge<br/>(pH 7.0 scale)"]
    B --> C{"localCIDER<br/>importable?"}
    C -- "yes" --> D["cider_analysis()<br/>localCIDER path"]
    C -- "no" --> E["cider_analysis()<br/>manual fallback"]
    D --> F["cider_charge_patterning.json<br/>kappa, FCR, NCPR, delta"]
    E --> F
    I["disorder_summary_v3.json<br/>IDR boundaries"] --> J["charge_patterning()<br/>per-IDR, >= 10 aa"]
    J --> K["idr_cider entries in<br/>phase1_complete_summary.json"]
    F --> L["plot_cider_summary()<br/>3-panel comparison PNG"]
    M --> N["annotation matrix CSV<br/>+ Panel 4 of protein plot"]
```

Each function in this module is pure — it takes a sequence string and returns a dictionary — making the charge metrics independently testable and re-runnable without network access.
Sources: [phase1_complete.py](/phase1/phase1_complete.py#L307-L405), [phase1_complete.py](/phase1/phase1_complete.py#L637-L710)

## Amino Acid Charge Model

All charge computations derive from a single physicochemical scale defined at the top of `phase1_complete.py`. At pH 7.0, arginine and lysine carry +1, histidine is partially protonated at +0.1, and aspartate/glutamate carry −1; all other residues are neutral. This simplified Henderson–Hasselbalch-free model keeps the math transparent for intermediate developers — there is no pKa iteration, just a lookup table.

| Residue | Charge | Rationale |
|---|---|---|
| R, K | +1.0 | Fully protonated basic side chains at pH 7 |
| H | +0.1 | Partial protonation (pKa ≈ 6.0) |
| D, E | −1.0 | Fully deprotonated acidic side chains |
| All others | 0.0 | Neutral at physiological pH |

The same `CHARGE` dictionary feeds three consumers: the global CIDER metrics, the per-residue charge column in the annotation matrix, and the complexity-based disorder scorer — where the fraction of charged residues (`RKDEH`, including histidine) contributes 30% of the local disorder signal.
Sources: [phase1_complete.py](/phase1/phase1_complete.py#L54-L60), [phase1_complete.py](/phase1/phase1_complete.py#L196-L210), [phase1_complete.py](/phase1/phase1_complete.py#L704-L706)

## Core Composition Metrics: FCR and NCPR

Two global ratios anchor the analysis. **FCR** (fraction of charged residues) counts all R+K+D+E residues divided by sequence length and measures the total electrostatic content. **NCPR** (net charge per residue) subtracts negatives from positives and indicates overall charge balance — values near zero signal a *polyampholyte* character where attractive and repulsive electrostatics roughly cancel.

```python
fcr = (n_pos + n_neg) / n   # fraction of charged residues
ncpr = (n_pos - n_neg) / n  # net charge per residue
```

Both metrics are rounded to 4 decimal places in the output JSON, and the raw `n_positive` / `n_negative` counts are preserved for reproducibility auditing.
Sources: [phase1_complete.py](/phase1/phase1_complete.py#L316-L321), [phase1_complete.py](/phase1/phase1_complete.py#L374-L385)

## Kappa: Quantifying Charge Segregation

**Kappa** (κ) is the pipeline's measure of *charge patterning* — whether oppositely charged residues are well-mixed (κ → 0, favorable for compact polyampholyte collapsed states) or segregated into blocks (κ → 1, favoring extended polyelectrolyte-like ensembles). The manual implementation uses a deliberately simplified sliding-window approximation rather than the full Das & Pappu 2013 algorithm: it computes σ = (f⁺ − f⁻)² over every 5-residue window, then ratios the mean σ against the theoretical maximum derived from global composition, capped at 1.0.

> [!TIP]
> If fewer than 4 charged residues exist in the sequence, kappa is hard-set to 0.0 to avoid division-by-pathology — a guard worth knowing when analyzing short peptides or heavily truncated constructs. Also note the `+0.01` damping in the denominator prevents division by zero when a protein's global charge imbalance is exactly zero.

For the persisted dataset, kappa values actually came from `localCIDER`'s rigorous implementation (`sp.get_kappa()`), so the simplified approximation serves as the offline fallback rather than the production path. The comparison between the two paths is summarized below:

| Aspect | `localCIDER` path (primary) | Manual fallback |
|---|---|---|
| Kappa algorithm | Full Das & Pappu sequence analysis | 5-residue sliding window σ-ratio |
| Extra metrics | `delta`, `deltaMax` (charge patterning asymmetry) | `uversky_distance`, `das_pappu_class` |
| Provenance flag | `"source": "localCIDER"` | `"source": "manual"` |
| In persisted output? | Yes — all 11 proteins | Only for IDR-scoped calls |

Sources: [phase1_complete.py](/phase1/phase1_complete.py#L323-L346), [phase1_complete.py](/phase1/phase1_complete.py#L388-L405), [cider_charge_patterning.json](/phase1/results/cider_charge_patterning.json#L1-L112)

## Phase Classification: Das-Pappu and Uversky Frameworks

The manual path classifies each sequence against two established IDP conformational frameworks. The **Das-Pappu phase diagram** maps (FCR, |NCPR|) space into five ensemble classes, implemented as a nested threshold decision:

| Condition | Sub-condition | Class |
|---|---|---|
| FCR < 0.25 | normalized hydropathy < 0.4 | `weak_polyampholyte` |
| FCR < 0.25 | otherwise | `globule` |
| 0.25 ≤ FCR < 0.5 | \|NCPR\| < 0.1 | `strong_polyampholyte` |
| 0.25 ≤ FCR < 0.5 | otherwise | `polyelectrolyte` |
| FCR ≥ 0.5 | — | `strong_polyelectrolyte` |

The **Uversky plot** positions each protein on the hydropathy-versus-net-charge plane using the empirical boundary ⟨H⟩ = 2.785·|⟨R⟩| − 1.151; a negative `uversky_distance` places the protein on the disordered side. Hydropathy is computed as the mean Kyte–Doolittle value and normalized from [−4.5, 4.5] into [0, 1] so both frameworks share a common scale. One architectural consequence worth noting: because the `localCIDER` branch returns a narrower field set, `das_pappu_class` and `uversky_distance` exist only in the manual fallback output and in the IDR-scoped entries — not in the global JSON.
Sources: [phase1_complete.py](/phase1/phase1_complete.py#L348-L372), [phase1_complete.py](/phase1/phase1_complete.py#L602-L623)

## IDR-Scoped Charge Profiling

Beyond whole-protein averages, the main pipeline recomputes charge metrics for each consensus IDR independently (segments ≥ 10 residues), using the manual `charge_patterning` function directly. Each IDR entry records its boundaries, length, FCR, NCPR, mean hydropathy, and Das-Pappu class — producing an `idr_cider` array per protein in the summary. This matters biologically because a protein like ICP34.5 (62% consensus-disordered) can mix chemically distinct segments: an acidic activation domain and a neutral low-complexity linker will occupy different phase-diagram regions even within one polypeptide.
Sources: [phase1_complete.py](/phase1/phase1_complete.py#L727-L742), [phase1_complete_summary.json](/phase1/results/phase1_complete_summary.json#L1-L30)

## Visualization Outputs

Charge data surfaces in two plot generators. The per-protein annotation figure dedicates **Panel 4** to per-residue charge as a bar track (red = positive, blue = negative, gray = neutral) overlaid with orange IDR shading, giving residue-level electrostatic context next to disorder, secondary structure, and accessibility panels. The dataset-level summary (`plot_cider_summary`) renders three comparative panels: the FCR-vs-NCPR **Das-Pappu diagram** with targets in red and controls in blue, a horizontal **κ comparison** bar chart, and the **Uversky plot** with the disorder boundary line and shaded disordered region.

![CIDER charge patterning summary across the 11-protein dataset](<https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase1/results/cider_charge_patterning.png?raw=true>)

The summary plot normalizes hydropathy defensively — if the `localCIDER` path omitted `norm_hydropathy`, it is recomputed from `mean_hydropathy` before plotting, ensuring the Uversky panel renders regardless of which analysis path produced the JSON.
Sources: [phase1_complete.py](/phase1/phase1_complete.py#L526-L534), [phase1_complete.py](/phase1/phase1_complete.py#L558-L630)

## Results Across the 11-Protein Dataset

The persisted output shows all 11 proteins resolved through the `localCIDER` path. Three patterns stand out: every protein has near-zero |NCPR| (charge-balanced), all fall in the FCR 0.16–0.30 band (below the strong-polyelectrolyte threshold), and target ICP34.5 carries the highest κ (0.3504) — the most charge-segregated sequence in the dataset, consistent with its functionally distinct charged blocks.

| Protein | Category | κ | FCR | NCPR | Mean hydropathy | Δ / Δmax |
|---|---|---|---|---|---|---|
| ICP34.5 | target | 0.3504 | 0.2419 | +0.0726 | 3.761 | 0.0776 / 0.2216 |
| US3 | target | 0.2517 | 0.2308 | −0.0270 | 4.099 | 0.0564 / 0.2240 |
| pUL37 | target | 0.1582 | 0.1834 | −0.0196 | 4.542 | 0.0285 / 0.1802 |
| ICP8_UL29 | control | 0.1774 | 0.1957 | −0.0117 | 4.447 | 0.0343 / 0.1931 |
| UL42 | control | 0.1903 | 0.2096 | +0.0299 | 4.090 | 0.0380 / 0.1999 |
| gD_US6 | control | 0.2534 | 0.1777 | +0.0051 | 4.343 | 0.0432 / 0.1706 |
| VP11_12_UL46 | control | 0.2160 | 0.1624 | +0.0020 | 4.174 | 0.0339 / 0.1569 |
| VP16_UL48 | control | 0.2020 | 0.2327 | −0.0531 | 4.236 | 0.0448 / 0.2220 |
| VP22_UL49 | control | 0.2186 | 0.2047 | −0.0067 | 4.451 | 0.0438 / 0.2002 |
| ICP27_UL54 | control | 0.2444 | 0.2520 | −0.0059 | 3.910 | 0.0604 / 0.2471 |
| ICP22_US1 | control | 0.2895 | 0.2976 | −0.0071 | 3.722 | 0.0846 / 0.2922 |

The κ distribution overlaps substantially between targets (0.158–0.350) and controls (0.177–0.290), meaning charge segregation alone does not separate neurovirulence factors from generic disordered HSV-1 proteins — a framing that matters when interpreting the hypothesis tests documented in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing).
Sources: [cider_charge_patterning.json](/phase1/results/cider_charge_patterning.json#L1-L112), [phase1_complete_summary.json](/phase1/results/phase1_complete_summary.json#L46-L80)

## Downstream Consumption

Charge patterning outputs feed three downstream surfaces. First, per-residue charge becomes a column in `per_residue_annotation_matrix.csv`, aligning electrostatics with every other per-residue feature for cross-phase joins. Second, the Phase 1 summary embeds `cider_metrics` per protein alongside `idr_cider` region profiles, which the cross-phase integration stage (Phase 6) can consume for protein-level table generation. Third — and most directly — the methods protocol specifies `flanking_charge_asymmetry` (kappa over a motif's ±5-residue flanks) as an ML feature in the SLiM scoring model, linking this analysis to motif prioritization in [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework).

> [!TIP]
> When extending the analysis, note that `cider_analysis`'s two return schemas differ: the localCIDER branch lacks `per_residue_charge` only implicitly — it is absent, not empty — so downstream code filtering on that key must use `.get()` defaults rather than direct indexing.

Sources: [phase1_complete.py](/phase1/phase1_complete.py#L442-L467), [methods-protocol.md](/methods-protocol.md#L220-L244), [phase1_complete.py](/phase1/phase1_complete.py#L744-L796)

## Where to Go Next

With sequence composition fully characterized, the dataset construction trilogy is complete: proteins were selected ([Target and Control Protein Selection](6-target-and-control-protein-selection)), their disorder validated ([Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus)), and their electrostatic ensembles profiled here. The natural next step is the SLiM Discovery Engine: [ELM Motif Regex Database](9-elm-motif-regex-database), where regex-scanned motifs are filtered against the very IDR boundaries this phase established.