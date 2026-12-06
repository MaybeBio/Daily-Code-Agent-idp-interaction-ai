# Results

- `summaries/`: text output of `analyze.py` for every run (plus quality checks), and of `compare.py` for each comparison.
- `figures/`: plots from `analyze.py` / `compare.py` and images from PyMOL.

Suggested figures (copy from the analysis folders):

| File | From |
|---|---|
| `figures/p53_flexibility.png` | PyMOL, coloured by RMSF (docs/pymol.md) |
| `figures/rg_compare_WT1_WT2.png` | `compare_WT1_WT2/rg_compare.png` |
| `figures/rg_compare_WT1_K120R1.png` | `compare_WT_K120R/rg_compare.png` |
| `figures/contact_map_diff_WT1_K120R1.png` | `compare_WT_K120R/contact_map_diff.png` |
| `figures/rmsf_WT1.png` | `results_WT/rmsf.png` |

Trajectories are not included (each is ~180 MB). A small protein-only trajectory can be made with:
```bash
gmx trjconv -s md.tpr -f md.xtc -o md_protein.xtc -pbc mol -center -dt 500
```
