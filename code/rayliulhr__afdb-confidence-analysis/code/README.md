# afconf: analysing AlphaFold confidence (pLDDT and PAE) for disorder, domains and interfaces

AlphaFold and co-folding models (AlphaFold-Multimer/3, Boltz, Chai) report two confidence outputs that are as informative as the coordinates: **pLDDT** (per-residue local confidence) and **PAE** (predicted aligned error between every residue pair). `afconf` is a small, tested Python library that turns them into quantities a protein scientist can act on:

- ordered vs disordered segments from pLDDT;
- rigid domains from the PAE matrix (no structural alignment needed);
- sequence-composition features of condensate-forming proteins (low complexity, QNSGY/prion-like content, hydropathy, charge);
- interface confidence for predicted complexes from inter-chain PAE.

It is benchmarked on 11 public AlphaFold DB models against UniProt annotations, with a focus on FUS-family RNA-binding proteins, G3BP1 and PARP1.

![pLDDT tracks](https://github.com/rayliulhr/afdb-confidence-analysis/raw/HEAD/figures/01_plddt_tracks.png)

## Question

Can confidence scores alone (a) locate disordered regions and (b) split a protein into domains, and how do these relate to the sequence features that drive condensate formation?

## Data (all public)

| Source | Use | Licence |
|---|---|---|
| [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk/) model v6: coordinates, pLDDT, PAE | confidence profiles | CC-BY 4.0 (Varadi et al., *NAR* 2024) |
| [UniProt](https://rest.uniprot.org/) feature annotations | reference: `Domain`, `Zinc finger`, `DNA binding` = structured; `Region: Disordered` = disordered | CC-BY 4.0 |

Proteins: FUS, TDP-43, hnRNPA1, EWSR1, TAF15 (prion-like RNA-binding proteins); G3BP1 (stress-granule scaffold); PARP1; alpha-synuclein; p53; GFP and lysozyme (folded controls). Files are bundled in `data/` (about 1.6 MB) so everything runs offline; `scripts/fetch_data.py` re-downloads them. PAE is stored at 0.125 A resolution.

Note that no structure was predicted here. The models are published AlphaFold DB entries; this project analyses their confidence outputs.

## Methods

- **Disordered segments** (`regions.py`): 11-residue running mean of pLDDT < 50; gaps of 5 residues or fewer are bridged; stretches shorter than 20 residues are discarded, because short low-confidence loops are normal inside folded domains.
- **PAE domains** (`domains.py`): confidently predicted residues (pLDDT >= 70) are clustered with average-linkage hierarchical clustering on the symmetrised PAE, cut at a mean intra-cluster PAE of 8 A; contiguous pieces of at least 25 residues are reported as domains.
- **Sequence features** (`seqfeatures.py`): 25-residue window Shannon entropy (low complexity), 41-residue window fraction of Q/N/S/G/Y (prion-like composition), Kyte-Doolittle hydropathy, net charge per residue.
- **Interfaces** (`interface.py`): chain-pair mean PAE matrix and mean PAE over C-alpha contacts (< 8 A) for a pair of chains, for any concatenated-chain PAE matrix.
- **Benchmark** (`benchmark.py`): per-residue AUROC of (100 - pLDDT) for separating UniProt-annotated disordered residues from annotated domain residues (overlapping residues excluded); stability by leaving out each protein in turn; domain recall and precision of the PAE segmentation against annotated domains.

## Results

![Benchmark](https://github.com/rayliulhr/afdb-confidence-analysis/raw/HEAD/figures/03_benchmark.png)

| Metric | Value |
|---|---:|
| AUROC, low pLDDT vs UniProt disorder (1,845 disordered vs 1,964 structured residues, 8 proteins) | **0.996** (leave-one-protein-out range 0.995-0.997; per-protein median 0.999) |
| pLDDT < 50 as a disorder call: sensitivity / specificity | 0.85 / 0.995 |
| Disordered-segment caller (above): sensitivity / specificity | 0.84 / 1.00 |
| Spearman rho, pLDDT vs window entropy | +0.71 |
| Spearman rho, pLDDT vs window QNSGY fraction | -0.54 |
| PAE domains: recall / precision against UniProt domains (8 proteins) | 0.96 / 0.87 |

**Findings**

1. **Prion-like RNA-binding proteins are mostly low-confidence.** The five prion-like RBPs have a mean pLDDT of 57 and 59% of residues in predicted disordered segments (FUS 70%, EWSR1 71%, TAF15 76%, TDP-43 32%), against 0% for GFP and lysozyme. Their QNSGY content is 52% vs 25-28% for the other classes ([results/class_means.csv](https://github.com/rayliulhr/afdb-confidence-analysis/blob/HEAD/results/class_means.csv)).
2. **FUS is recovered correctly.** Residues 3-277 (the low-complexity, prion-like N-terminal domain) are called disordered; the RRM (283-370) and the RanBP2-type zinc finger (422-453) come out as two PAE domains matching UniProt to within a few residues ([results/pae_domains.csv](https://github.com/rayliulhr/afdb-confidence-analysis/blob/HEAD/results/pae_domains.csv)).
3. **PAE separates PARP1's modular architecture.** Nine PAE domains cover the two zinc fingers, PADR1 region, BRCT, WGR, helical and catalytic domains of PARP1 (see below); the disordered automodification linker stays out.
4. **Confidence tracks sequence composition**, so low pLDDT is a usable proxy for low-complexity, condensate-prone sequence, but it is a proxy: correlation with entropy is 0.71, not 1.
5. **Failure mode: alpha-synuclein.** The AlphaFold DB model is a confident helix (mean pLDDT 75, no segment under 50), although the protein is intrinsically disordered in solution. High pLDDT is not evidence of order for proteins that fold only on a binding partner or a membrane. Treat pLDDT as a predictor of what a model can place, and check against experiment (e.g. SEC, DLS, CD, NMR, HDX).

![PARP1 PAE](https://github.com/rayliulhr/afdb-confidence-analysis/raw/HEAD/figures/02_parp1_pae_domains.png)

**Limitations.** The UniProt `Disordered` annotations are computational (largely MobiDB-lite) rather than experimental, so the AUROC measures agreement with a curated disorder predictor, which is why it is so high; a benchmark on experimentally derived disorder (DisProt) would be the stricter test. Proteins were chosen for relevance to condensates and PAR biology, not sampled at random. Residues within a protein are not independent, hence the leave-one-protein-out range instead of residue-level confidence intervals. The interface module is unit-tested on synthetic matrices only; no complex was predicted.

## Repository layout

```
src/afconf/io.py          PDB (pLDDT in B-factor) and PAE readers
src/afconf/regions.py     pLDDT bands, ordered/disordered segmentation
src/afconf/domains.py     PAE hierarchical-clustering domains
src/afconf/seqfeatures.py entropy, QNSGY, hydropathy, charge
src/afconf/interface.py   chain-pair PAE and interface PAE
src/afconf/benchmark.py   AUROC, annotation masks, leave-one-protein-out
scripts/fetch_data.py     download AlphaFold DB + UniProt data
scripts/run_analysis.py   full analysis -> results/, figures/
notebooks/                executed walkthrough
tests/test_afconf.py      19 tests
data/  results/  figures/
```

## Reproduce

```bash
git clone https://github.com/rayliulhr/afdb-confidence-analysis && cd afdb-confidence-analysis
pip install -r requirements.txt        # or: conda env create -f environment.yml
pytest -q                              # 19 tests, about 3 s; includes a re-run of the full analysis
python scripts/run_analysis.py         # regenerates results/ and figures/
jupyter nbconvert --to notebook --execute --inplace notebooks/AFDB_confidence_walkthrough.ipynb
```

## References

- Jumper J et al. Highly accurate protein structure prediction with AlphaFold. *Nature* 2021;596:583-589.
- Varadi M et al. AlphaFold Protein Structure Database in 2024. *Nucleic Acids Res* 2024;52:D368-D375.
- Tunyasuvunakool K et al. Highly accurate protein structure prediction for the human proteome. *Nature* 2021;596:590-596 (pLDDT < 50 as a disorder predictor).
- Lancaster AK et al. PLAAC: a web and command-line application to identify proteins with prion-like amino acid composition. *Bioinformatics* 2014;30:2501-2502.
- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Res* 2025.

License: MIT. Author: Hongrui Liu ([LinkedIn](https://www.linkedin.com/in/hiddenstoriesatthebench/))
