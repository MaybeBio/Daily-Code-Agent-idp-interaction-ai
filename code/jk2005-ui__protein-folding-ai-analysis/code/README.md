# AI-Based Protein Structure Prediction: AlphaFold 3 vs. ESMFold

**Language:** Python  
**Libraries:** Biopython, NumPy, pathlib  
**AI Models:** AlphaFold 3, ESMFold  
**Fields:** Computational Biology, Bioinformatics, Structural Biology, Artificial Intelligence

## Project Overview

This project investigates the reliability and limitations of AI-based protein structure prediction through a comparative analysis of AlphaFold 3 and ESMFold.

Both models were evaluated using experimentally characterised proteins, intrinsically disordered protein regions, and a computationally generated random amino acid sequence.

The objective was to investigate how protein characteristics, biological context, and the availability of evolutionary and structural information may influence prediction confidence.

## Research Objectives

- Compare protein structures predicted by AlphaFold 3 and ESMFold.
- Investigate prediction confidence across different categories of protein sequences.
- Examine the challenges associated with predicting intrinsically disordered protein regions.
- Evaluate whether modelling interacting protein regions together improves prediction confidence.
- Investigate model behaviour when presented with a randomly generated amino acid sequence.
- Assess the limitations of AI-generated structures in the absence of experimental validation.

## Dataset and Protein Selection

| Sequence | Source | Length | Characteristics |
|---|---|---:|---|
| KRAS | PDB 4OBE | 170 aa | Experimentally characterised globular protein |
| CID | PDB 6ES5 | 45 aa | Intrinsically disordered protein region |
| NCBD | PDB 6ES5 | 50 aa | Conformationally flexible protein region |
| Random sequence | Generated using Python | 200 aa | Artificial amino acid sequence |
| CID–NCBD complex | PDB 6ES5 | 95 aa combined | Interacting protein regions |

Experimental reference information was obtained from the RCSB Protein Data Bank.

## Computational Workflow

### 1. Sequence Acquisition and Preprocessing

Protein sequences were obtained from the Protein Data Bank in FASTA format and processed using Biopython.

Python scripts were developed to:

- Parse multi-record FASTA files using `Bio.SeqIO`.
- Extract sequence identifiers, descriptions, and amino acid lengths.
- Identify individual protein chains using sequence annotations.
- Separate KRAS, CID, and NCBD into individual FASTA files.

### 2. Random Protein Sequence Generation

A random sequence of 200 amino acids was generated computationally using the 20 standard amino acids.

A fixed random seed (`427`) was used to ensure reproducibility.

The resulting sequence served as an artificial test case for investigating model behaviour when presented with a sequence lacking an established experimental structure.

### 3. AI-Based Structure Prediction

Each individual protein sequence was submitted to both ESMFold and AlphaFold 3.

CID and NCBD were additionally submitted together to AlphaFold 3 to investigate the influence of protein–protein interactions on structural prediction confidence.

Generated outputs include:

- Predicted three-dimensional protein structures
- PDB and mmCIF structural files
- Structural confidence visualizations
- AlphaFold 3 confidence JSON files
- Multiple sequence alignment and template information

### 4. Computational Confidence Analysis

A Python analysis script was developed using Biopython and NumPy to extract and compare structural confidence scores.

The analysis includes:

- Parsing PDB and mmCIF structural files using `Bio.PDB`.
- Extracting confidence values stored in the B-factor fields of predicted structures.
- Selecting C-alpha atoms to obtain residue-level confidence scores.
- Normalising ESMFold confidence values to a consistent 0–100 scale where necessary.
- Calculating mean predicted local distance difference test (pLDDT) scores.
- Comparing confidence scores between ESMFold and AlphaFold 3.
- Identifying CID and NCBD chains within the predicted complex using residue counts.
- Calculating individual chain confidence within the predicted complex.

## Evaluation Metrics

| Metric | Description |
|---|---|
| pLDDT | Local structural prediction confidence at the residue level |
| Mean pLDDT | Average local confidence across a protein chain |
| pTM | Confidence in the overall predicted structural arrangement |
| ipTM | Confidence in the predicted interface between interacting protein chains |

## Results

### AlphaFold 3 Prediction Confidence

| Protein | pTM | Interpretation |
|---|---:|---|
| KRAS | 0.93 | High overall structural confidence |
| CID | 0.50 | Limited confidence in global structure |
| NCBD | 0.50 | Limited confidence in global structure |
| Random sequence | 0.18 | Very low structural confidence |
| CID–NCBD complex | 0.67 | Improved overall confidence relative to individual predictions |

The CID–NCBD complex additionally obtained an ipTM score of **0.63**.

### Key Findings

**KRAS**

Both models generated a plausible globular structure containing alpha helices, beta sheets, and connecting loops. Predictions showed relatively high confidence and appeared visually consistent with the experimentally characterised KRAS fold.

**CID and NCBD**

Both models predicted predominantly helical structures, although confidence varied across regions. The results illustrate the challenges associated with modelling conformationally flexible and intrinsically disordered protein regions.

**CID–NCBD Complex**

AlphaFold 3 reported greater overall prediction confidence when modelling CID and NCBD together than when modelling either region individually. This highlights the potential importance of biological interaction context in protein structure prediction.

**Random Amino Acid Sequence**

Both models generated three-dimensional structures for the artificial sequence despite reporting low confidence. This demonstrates that generating a visually plausible protein structure does not necessarily establish its biological validity.

## Python Scripts

| Script | Purpose |
|---|---|
| `fasta_seq.py` | Parse FASTA records and inspect sequence information |
| `extract_seq.py` | Extract individual protein sequences and generate FASTA files |
| `random_seq.py` | Generate a reproducible random amino acid sequence |
| `results_analysis.py` | Parse predicted structures and calculate residue-level and mean confidence scores |

## Dependencies

Install the required Python libraries:

```bash
pip install biopython numpy
```

The structure prediction models were accessed externally. The Python scripts perform sequence preparation and downstream structural confidence analysis rather than training or implementing the AI models themselves.

## Limitations

- Prediction confidence does not necessarily establish experimental structural accuracy.
- Intrinsically disordered regions may adopt multiple conformations that cannot be represented by a single static structure.
- Low confidence for the random sequence does not establish that the sequence cannot form a stable structure.
- Experimental reference comparisons were primarily qualitative rather than based on quantitative structural superimposition or RMSD calculations.
- The influence of model training datasets was considered but not independently verified.
- The limited number of protein sequences prevents broad conclusions about the relative performance of the two models.

## Skills Demonstrated

- Computational biology and bioinformatics
- Biological sequence processing
- Protein structure analysis
- AI model evaluation and comparative analysis
- Python scripting
- Biopython and NumPy
- PDB, mmCIF, FASTA, and JSON data formats
- Reproducible computational workflows
- Quantitative confidence analysis
- Scientific interpretation and critical evaluation of AI predictions

## Conclusion

Both AlphaFold 3 and ESMFold generated plausible structural predictions, but prediction confidence varied considerably depending on the protein sequence and biological context.

The findings highlight the importance of evaluating AI-generated biological predictions using quantitative confidence metrics, biological knowledge, and experimental evidence rather than relying solely on visually plausible outputs.

## References and Resources

- [AlphaFold 3 — Abramson et al. (2024), Nature](https://doi.org/10.1038/s41586-024-07487-w)
- [Emergence and evolution of an interaction between intrinsically disordered proteins — Hultqvist et al. (2017)](https://doi.org/10.7554/eLife.16059)
- [RCSB Protein Data Bank — KRAS (4OBE)](https://www.rcsb.org/structure/4OBE)
- [RCSB Protein Data Bank — CID–NCBD Complex (6ES5)](https://www.rcsb.org/structure/6ES5)
- [Biopython Documentation](https://biopython.org/)
