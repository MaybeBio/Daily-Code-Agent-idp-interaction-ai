

This page distills what the TNTome-disorder-LLPS pipeline actually discovered. The repository contains no narrative prose of its own — its "findings" live in generated report files, result tables, and figures. Here we extract those numbers, organize them by analysis area, and point you to the exact files where each result is stored, so you can trace any claim in this summary back to the script that computed it.

## The Study in One Paragraph

The archive supports the paper *"Connecting the Drops: Computational Dissection of Intrinsic Disorder and Phase-Separation Propensity in the U2OS Tunneling Nanotube Proteome"* by Khalaf, van der Vaart, and Uversky. It analyzes the 1,177 proteins of the tunneling nanotube proteome (TNTome) of U2OS cells — membrane tubes that cells use to exchange material — using intrinsic disorder predictors (RIDAO with CH-CDF analysis, D2P2), the FuzDrop phase-separation predictor, short linear motif (ELM) searches, STRING v12.0 interaction networks, AlphaFold structural models, and comparisons against the rest of the U2OS proteome and a membrane reference set. One framing rule from the authors matters for everything below: *all statements about phase separation are predictions*, not measured condensation events.

Sources: [README.md](README.md#L1-L15)

## Headline Numbers at a Glance

The paper's core counts are stated in the README and confirmed by the pipeline's own statistical report. Of 1,176 proteins with disorder data, 255 (21.7%) are highly disordered; of 1,174 proteins scored by FuzDrop, 330 (28.1%) are predicted phase-separation drivers (pLLPS ≥ 0.60); and within the highly disordered subset, 219 of 253 scored proteins (86.6%) are predicted drivers.

| Metric | Value | Where it comes from |
|---|---|---|
| Total TNTome proteins | 1,177 | eLife supplementary file 1 |
| Proteins with RIDAO disorder data | 1,176 | RIDAO server, MDP mode |
| Highly disordered (≥50% disordered residues) | 255 (21.7%) | `statistical_report.txt` |
| FuzDrop-scored proteins (whole TNTome) | 1,174 | three FuzDrop runs |
| Predicted drivers, whole TNTome (pLLPS ≥ 0.60) | 330 (28.1%) | `fuzdrop_drivers.csv` + revision runs |
| Drivers among highly disordered proteins | 219 of 253 (86.6%) | `fuzdrop_drivers.csv` |
| STRING-mapped driver-network proteins | 209 | STRING v12.0 |
| Hub proteins in the driver network | 21 | `string_hub_proteins.tsv` |

Sources: [README.md](README.md#L12-L15), [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L5-L13)

The findings architecture looks like this — one protein set feeding five analysis branches, each producing its headline result:

```mermaid
flowchart TB
    A["TNTome<br/>1,177 proteins<br/>(U2OS tunneling nanotubes)"] --> B["Disorder analysis<br/>RIDAO · CH-CDF · D2P2"]
    A --> C["Phase separation<br/>FuzDrop pLLPS"]
    A --> D["Network<br/>STRING v12.0"]
    A --> E["Motifs & location<br/>ELM · curated location"]
    A --> F["Controls<br/>U2OS · membrane · abundance"]
    B --> B1["21.7% highly disordered<br/>255 / 1,176"]
    C --> C1["86.6% of highly disordered<br/>are predicted drivers<br/>219 / 253"]
    D --> D1["21 hubs among 209 mapped<br/>RNA processing dominates"]
    E --> E1["Nucleus → mitochondrion<br/>disorder gradient"]
    F --> F1["Excess disorder survives<br/>abundance matching<br/>OR 1.51, p = 2.0e-04"]
```

Two visual anchors of these findings are the disorder-class overview (Figure 1 of the paper) and the pLLPS distribution (Figure 11):

![Disorder classes across the TNTome](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/01_protein_table/figures/disorder_overview.png?raw=true)

![Distribution of pLLPS scores](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/01_protein_table/figures/pLLPS_distribution.png?raw=true)

Sources: [README.md](README.md#L243-L256), [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L5-L13)

## Finding 1 — Intrinsic Disorder Is Widespread but Strongly Structured

Disorder is not a binary yes/no. The pipeline sorts every protein into four classes by percentage of disordered residues (PPIDR), and the distribution is bimodal-leaning: 443 proteins (37.6%) are Mostly Ordered while 255 (21.7%) are Highly Disordered, with 304 Partially Disordered and 174 Moderately Disordered in between. Across the whole set, the mean PPIDR is 27.6% ± 27.2% with a median of 17.6%.

| Disorder class | Proteins | Share |
|---|---|---|
| Mostly Ordered | 443 | 37.6% |
| Partially Disordered | 304 | 25.8% |
| Moderately Disordered | 174 | 14.8% |
| Highly Disordered | 255 | 21.7% |

Sources: [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L15-L24)

Two cross-checks make this classification trustworthy. First, an independent predictor agrees: across the 246 proteins with both RIDAO and D2P2 scores, the Pearson correlation is r = 0.8293 (p = 1.4e-63) with a mean absolute difference of only 6.8 percentage points. Second, the disorder classes align almost perfectly with the CH-CDF quadrant method, a distinct analytical framework: 67.8% of Highly Disordered proteins fall in the "disordered by both" quadrant, and 93.0% of Mostly Ordered proteins fall in the "ordered by both" quadrant — only 1–3 proteins per class land on the "wrong" side.

Sources: [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L26-L31), [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L83-L88), [concordance_class_by_quadrant_table.tsv](02_analyses/results/concordance_class_by_quadrant_table.tsv#L2-L6)

One important *negative* result: disorder is not an artifact of protein abundance. Correlating PPIDR with iBAQ abundance across abundance quartiles yields Pearson r = −0.0221 (p = 0.449) and a Kruskal-Wallis p = 0.616 — essentially flat. This null result is what motivates the abundance-matched control analyses described below.

Sources: [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L33-L43)

> [!TIP]
> PPIDR and pLLPS are the two axes of this entire study: PPIDR is the *percentage of residues* predicted disordered (0–100%), while pLLPS is FuzDrop's *probability* (0–1) that a protein acts as a phase-separation "driver" — one that can nucleate droplets — with the 0.60 threshold defining a driver call. Keeping these two units distinct makes every table in the repository readable.

## Finding 2 — Phase-Separation Predictions Concentrate in the Disordered Fraction

Within the 253 highly disordered proteins that FuzDrop scored, 219 (86.6%) cross the pLLPS ≥ 0.60 driver threshold, with a median predicted driver pLLPS of 0.9945 versus 0.3565 for the 34 non-drivers — a near-complete separation. Across the scored proteins, pLLPS correlates with disorder percentage (Spearman ρ = 0.3957, p = 6.5e-11) and with sequence length (r = 0.2820, p = 5.2e-06). The striking 86.6% figure means that once a TNTome protein is predicted highly disordered, phase-separation propensity is almost the default state.

Sources: [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L45-L56), [README.md](README.md#L12-L15)

A subtle counting point beginners often trip over: 219 and 330 are different denominators of the same analysis. The 219 counts drivers *within* the highly disordered subset that was submitted to FuzDrop first; the 330 counts drivers across *all* 1,174 scored TNTome proteins, which includes moderately disordered and even partially disordered proteins that were scored in later FuzDrop runs. The `pLLPS_source` column in `results/S1_protein_table.tsv` records which of the three FuzDrop runs each score came from.

Sources: [README.md](README.md#L165-L187)

## Finding 3 — Controls Convert Raw Numbers into Evidence

The pipeline's most methodologically important findings come from its control comparisons. Against the rest of the U2OS proteome (6,182 proteins from Beck et al. 2011), the TNTome looks *less* disordered if you ignore abundance — because TNTome proteins are far more abundant (median 138,071 vs 1,714 copies per cell), and abundant proteome members are generally more ordered. But after matching proteins on whole-cell abundance, the picture inverts: 20.9% of TNTome proteins are highly disordered versus 14.2% of matched controls (odds ratio 1.51, CMH p = 2.0e-04), and a stratified rank test confirms TNTome proteins are systematically more disordered at equal abundance (van Elteren z = 1.99, p = 0.047).

| Comparison | Highly disordered, TNTome | Highly disordered, control | Odds ratio | p-value |
|---|---|---|---|---|
| Unmatched | 21.7% | 24.2% | 0.87 | 0.067 |
| Abundance-matched (resampled) | 20.9% | 14.2% | 1.51 | 2.0e-04 |
| Matched on abundance + length | 24.8% | — | 1.55 | 8.6e-05 |
| Matched on location + abundance | — | — | 1.82 | 4.9e-07 |

The result is robust: all seven individual disorder predictors independently reproduce it (CMH odds ratios 1.31–1.77, every p ≤ 0.0056), and it holds when the disorder threshold is shifted to 30%, 40%, 60%, or 70% instead of 50%.

Sources: [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L3-L25), [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L37-L48), [location_role_report.txt](02_analyses/results/location_role_report.txt#L92-L101)

The FuzDrop control tells an equally sharp story. Unmatched, the TNTome actually has a *lower* driver fraction than the sampled control (27.1% vs 42.5% weighted) — again an abundance artifact. At equal abundance the TNTome has a mildly significant excess of predicted drivers (odds ratio 1.18, CMH p = 0.139; van Elteren z = 2.64, p = 0.0083). But the decisive test is matching *within each disorder class*: there, the TNTome shows no excess at all (disorder-class-matched odds ratio 0.92, p = 0.68). In other words, the TNTome's driver signal is real but is carried almost entirely by its elevated disorder content, not by some additional property. A repeatability check anchors FuzDrop itself: 30 proteins re-scored gave values identical to within 0.001, with zero driver-call changes.

Sources: [fuzdrop_control_report.txt](02_analyses/results/fuzdrop_control_report.txt#L1-L19), [fuzdrop_control_report.txt](02_analyses/results/fuzdrop_control_report.txt#L21-L41)

> [!TIP]
> This is the page's central lesson about reading scientific pipelines: the *unmatched* and *matched* rows of the control tables point in opposite directions. Any single number out of context can mislead; the pipeline's design — stratified matching, resampling, sensitivity sweeps — exists precisely so that conclusions survive the abundance confound.

A third control compares the TNTome against a membrane reference set built from the Human Protein Atlas, run by the five numbered scripts in `membrane_control/`; its comparison tables (`membrane_control_comparison.tsv`, `membrane_control_chisquare.tsv`) feed Figure 2 of the paper and are covered in detail in a dedicated deep-dive page.

Sources: [README.md](README.md#L125-L130)

## Finding 4 — The Driver Network Is an RNA-Processing Machine

The 209 predicted drivers that map into STRING v12.0 form a 2,200-edge network with 21 hub proteins (degree range 1–91, mean 21.1). Hub status tracks connectivity strongly (Mann-Whitney p = 5.8e-14) but, interestingly, hubs are neither more disordered nor higher-pLLPS than non-hubs — network centrality here is not simply an extension of disorder.

Sources: [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L58-L71)

Functional enrichment identifies what this network *does*, and the answer is unambiguous. The top molecular-function term is RNA binding (126 proteins, FDR = 4.9e-71), followed by mRNA binding; the top biological processes are mRNA processing and mRNA metabolic process (FDR ≈ 3e-27); and the top cellular components are the ribonucleoprotein complex and the nucleus. Even the KEGG list reads like an RNP inventory: spliceosome (27 proteins, FDR = 4.6e-22), RNA transport, mRNA surveillance — and amyotrophic lateral sclerosis (16 proteins, FDR = 3.1e-04), a disease hallmark of phase-separating RNA-binding proteins. Compartment analysis reinforces the nuclear skew: drivers are significantly enriched among nuclear proteins (odds ratio 3.31, p = 2.7e-03) and strongly depleted among ribosomal proteins (odds ratio 0.05, p = 1.9e-08).

| Top enriched term (category) | Proteins | FDR |
|---|---|---|
| RNA binding (Function) | 126 | 4.9e-71 |
| Nucleic acid binding (Function) | 138 | 2.0e-39 |
| mRNA processing (Process) | 48 | 3.0e-27 |
| Ribonucleoprotein complex (Component) | 55 | 3.7e-27 |
| Spliceosome (KEGG) | 27 | 4.6e-22 |

Sources: [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L90-L118), [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L73-L81)

## Finding 5 — Disorder and Drivers Follow a Location-and-Role Gradient

Stratifying the proteome by curated subcellular location reveals a steep gradient. Nuclear-only proteins top the table: 44.1% highly disordered and 53.7% predicted drivers. At the other pole, mitochondrial proteins are almost entirely ordered: 0% highly disordered, 1.5% drivers, and 75.4% mostly ordered. Every location-level test is significant (disorder: Kruskal-Wallis p = 2.0e-26; driver share: chi-square p = 1.0e-17). Role classes tell the same story from a functional angle — the RNA-binding/RNA-processing class (281 proteins) shows 35.2% highly disordered and 43.9% drivers, while organelle proteins show 10.6% and 8.8%.

| Group | Median PPIDR | % Highly Disordered | % Predicted Drivers |
|---|---|---|---|
| Nucleus only | 46.6% | 44.1% | 53.7% |
| Cytoskeleton | 24.1% | 30.9% | 40.0% |
| Nucleus and cytoplasm | 21.8% | 25.2% | 33.4% |
| Cytoplasm | 13.2% | 17.2% | 18.9% |
| Mitochondrion | 3.1% | 0.0% | 1.5% |

Sources: [location_role_report.txt](02_analyses/results/location_role_report.txt#L4-L25)

The network hubs concentrate in the same places: 15 of 21 sit in "nucleus and cytoplasm" and 6 in "nucleus only"; by role, 14 are RNA-binding/processing and 7 translation-machinery proteins. Meanwhile the structural machinery that *builds* nanotubes sits at the opposite extreme — the tetraspanins CD9, CD81, CD63, and CD151 have PPIDR between 0.0% and 2.2% and pLLPS around 0.11–0.14, while myosin-10 (MYH10), the one structural outlier, is 56.5% disordered and a predicted driver (pLLPS 0.845). This split — disordered RNA-processing drivers versus ordered membrane/cytoskeletal anchors — is arguably the paper's most interpretable biological picture.

Sources: [location_role_report.txt](02_analyses/results/location_role_report.txt#L27-L38), [statistical_report.txt](01_protein_table/tables_results/statistical_report.txt#L120-L130)

## Where These Numbers Live and How They Are Guaranteed

Every headline number above is regenerable from stored files. The single-row-per-protein master table (`tables_results/master_integration_table.tsv`) is built by `11_build_master_table.py` from all part-1 outputs, and the statistics quoted throughout this page come from the `statistical_report.txt` it writes alongside. The whole offline pipeline is backed by `check_reproduction.py`, which reruns the 39 no-network scripts in a temporary copy of the archive and compares every written file byte-for-byte or content-wise against the stored results — meaning every finding summarized here is machine-verifiable, not just reported.

Sources: [README.md](README.md#L122-L124), [README.md](README.md#L47-L65), [SCRIPTS.md](SCRIPTS.md#L29)

## Where to Go Next

To understand how each finding is produced rather than only what it is, follow this progression: the [Overview](1-overview) and [Quick Start](2-quick-start) pages establish the runtime setup, while [Repository Layout and Data Sources](3-repository-layout-and-data-sources) maps files to the sources cited above. For the methods behind the numbers, read [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification) for Finding 1, [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation) for how driver scores were collected, [Master Integration Table Construction](9-master-integration-table-construction) for where the statistics are computed, and [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching) for the matching logic behind Finding 3. [Reproducibility Verification Harness](16-reproducibility-verification-harness) then shows you how to re-verify every number yourself with a single command.