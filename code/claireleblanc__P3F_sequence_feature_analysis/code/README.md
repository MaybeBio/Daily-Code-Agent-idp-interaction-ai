# PAX3FOXO1 analysis

This repository contains the notebooks and data used in "Neomorphic PAX3::FOXO1 Hubs Suppress Myogenic and Activate Oncogenic Gene Expression in Alveolar Rhabdomyosarcoma" by Zhong and Di Martino et al. A PhaseID experiment was conducted to determine proteins enriched in condensates driven by PAX3FOX01 IDRs. Proteins were considered enriched if their fold changes were at least 2.8 greater in the P3F1 IDR PhaseID experiment than in the “no IDR” control. We compared the sequences of this enriched set with the nuclear background. We also compared the set of depleted proteins and a larger set of enriched proteins. Those analyses are also present in the notebook (and included in our p-value corrections), but were not present in the final manuscript. 

Initially, we tested ~300 different sequence features. Many of these sequences features were similar or overlapping. We started with a broad set to try to capture all potentially relevant sequence features, and applied multiple hypothesis correction (Benjamini-Hochberg) to prevent spurious findings. The sequence features we tested were broadly related to: 
- The amount of disorder (predicted with metapredict, AIUpred, and MobiDB)
- The counts and fractions of amino acids (and amino acid types such as charged/hydrophobic/etc.) in the whole protein and in the predicted IDRs
- Sequence patterning features
- Phase separation propensity (calculated with [ParSe](https://stevewhitten.github.io/Parse_v2_FASTA/))
- NARDINI+ features (see paper [here](https://www.cell.com/cell/fulltext/S0092-8674(25)01191-2) for more details)
- IDR dimensions predicted with [Sparrow](https://github.com/idptools/sparrow)
- Protein-P3F interactions predicted with [Finches](https://github.com/idptools/finches)

To recreate the analysis: 
- Run the first part of `calculating_sequence_features.ipynb` (using `basic_env` python environment) 
- This will save an intermediate dataframe object
- Run the `calculating_sparrow_sequence_features.ipynb` notebook (using `sparrow` python environment) 
- Run the `calculating_finches_sequence_features.ipynb` notebook (using `finches` python environment) 
- Return to the `calculating_sequence_features.ipynb` notebook and generate the inputs for Nardini+ and ParSe.
- Run Nardini+ and ParSE online
- Finish running the `calculating_sequence_features.ipynb` notebook
- Run the `statistical_tests_and_figures.ipynb` notebook
