# Data

The scripts read the BENDER table of IDR conformational-ensemble properties
(`BENDER_BIO.csv`), which is distributed with the BENDER dataset and is not redistributed
here. Place it in this folder, or pass its path with `--bender` (and `BENDER_CSV` for
`figures/generate_figures.py`).

The released results can be inspected, and every table and figure regenerated, without it.

## Columns the code reads

| Column | Used for |
|---|---|
| `sequence` | model input |
| `kingdom` | viral sequences (`Viruses`) form the out-of-distribution set, and KESTREL's kingdom embedding |
| `cluster_id` | cluster-aware 80/10/10 split of the non-viral sequences |
| `UniProt_ID` | identifier in `splits/splits.csv` |
| `rg`, `ree`, `nu`, `delta`, `A0` | geometric targets |
| `global_efficiency`, `fragmentation_index`, `avg_clustering`, `transitivity`, `degree_assortativity` | contact-network targets (Appendix H), also used by the row filter |
| `FCR`, `NCPR`, `hydropathy_avg`, `kappa`, `SCD`, `SHD` | descriptor baseline and charge-descriptor decoding |

Rows missing the sequence or any of the ten targets are dropped, and sequences longer than
256 residues are removed, never truncated. This leaves 9,931 of 10,272 sequences, of which
1,015 are viral. `splits/splits.csv` gives the resulting assignment for every seed, so the
split can be checked without rerunning the code.
