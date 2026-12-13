## Command-Line Usage

This document describes how to use the command-line interface to predict protein phase separation (LLPS) propensity, identify LLPS-driving regions, and evaluate mutation effects.

All commands should be executed from the project root directory.


### Prepare Input Sequences

The input CSV file should contain a column named Sequence, containing amino acid sequences.

Convert the amino acid sequences into SaProt-compatible sequence representations:

```
python -m src.scripts.get_saprotseq \
    --data_path sample_data/sequence_sample.csv \
    --output_path sample_data/sequence_input.csv \
    --input_column Sequence \
    --output_column SaProtSeq
```


### Predict Protein-Level LLPS Propensity

Use `predict_llps_score` to predict protein-level LLPS propensity scores. The input CSV file should contain the columns named Sequence and SaProtSeq.

LLPS score:
```
python -m src.scripts.predict_llps_score \
    --model_name ensemble \
    --data_path sample_data/sequence_input.csv \
    --score_path sample_data/output_scores.csv
```

Self-separating (PS-Self) score:
```
python -m src.scripts.predict_llps_score \
    --model_name ensemble_driver \
    --data_path sample_data/sequence_input.csv \
    --score_path sample_data/output_driver_scores.csv
```

LLPS partner (PS-Part) score:
```
python -m src.scripts.predict_llps_score \
    --model_name ensemble_partner \
    --data_path sample_data/sequence_input.csv \
    --score_path sample_data/output_partner_scores.csv
```


### Predict Region-Level LLPS Profile
Use `predict_critical_region` to generate residue-level LLPS propensity profiles and identify predicted LLPS-driving regions. The input CSV file should contain the columns named Sequence and SaProtSeq.
```
python -m src.scripts.predict_critical_region \
    --data_path sample_data/sequence_input.csv \
    --score_path sample_data/output_llps_driving_region.csv
```


### Prepare Mutation Data
The input CSV should contain the columns RefSequence (Reference protein sequence) and AltSequence (Mutant protein sequence.)

Generate SaProt-compatible representations for both sequences:

```
python -m src.scripts.get_saprotseq \
    --data_path sample_data/mutation_sample.csv \
    --output_path sample_data/mutation_tmp.csv \
    --input_column RefSequence \
    --output_column RefSaProtSeq

python -m src.scripts.get_saprotseq \
    --data_path sample_data/mutation_tmp.csv \
    --output_path sample_data/mutation_input.csv \
    --input_column AltSequence \
    --output_column AltSaProtSeq
```


### Predict Mutation Effect (Delta LLPS)
Use `predict_delta_llps` to evaluate the change in LLPS propensity between reference and mutant proteins. Negative values indicate a decrease in predicted LLPS propensity, whereas positive values indicate an increase. The input CSV file should contain the columns named RefSequence, AltSequence, RefSaProtSeq and AltSaProtSeq.
```
python -m src.scripts.predict_delta_llps \
    --data_path sample_data/mutation_input.csv \
    --score_path sample_data/output_delta_llps.csv
```


### Perform Mutagenesis Analysis
Use `predict_mutagenesis` to perform systematic mutagenesis analysis for a specified protein. The input CSV file should contain the columns named UniProtID, Sequence, and SaProtSeq. The provided uniprotid is used to identify the protein in the input file.
```
python -m src.scripts.predict_mutagenesis \
    --uniprotid Q96MU7 \
    --genesymbol YTHDC1 \
    --data_path sample_data/sequence_input.csv \
    --score_path sample_data/YTHDC1_mutagenesis.csv
```
