"""Write one sites x residues matrix per dataset, for <r^-6> and ln<r^-6>.

Reads  Data/Converted/pre_r6_long.csv  (from convert_pre_to_r6.py)
Writes Data/Converted/matrices/r6/<source>_<protein>.csv      values in A^-6
       Data/Converted/matrices/ln_r6/<source>_<protein>.csv   natural log of A^-6

Layout: first column "site" (spin-label residue), then one column per residue 1..N.
Blank = not measured. In the r6 files, 0 = no detectable PRE (ratio >= 1);
those cells are blank in the ln_r6 files because ln(0) is undefined.
"""
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "Data"
OUT = DATA / "Converted" / "matrices"


def main():
    long = pd.read_csv(DATA / "Converted" / "pre_r6_long.csv")
    (OUT / "r6").mkdir(parents=True, exist_ok=True)
    (OUT / "ln_r6").mkdir(parents=True, exist_ok=True)

    for (source, protein), sub in long.groupby(["source", "protein"], sort=False):
        n = int(pd.read_csv(DATA / source / "metadata.csv").set_index("protein").loc[protein, "n_residues"])
        mat = sub.pivot(index="site", columns="residue", values="r6_A-6")
        mat = mat.reindex(columns=range(1, n + 1)).sort_index()
        mat.index.name = "site"
        mat.columns.name = None

        with np.errstate(divide="ignore"):
            ln = np.log(mat.where(mat > 0))

        name = f"{source}_{protein}.csv"
        mat.to_csv(OUT / "r6" / name)
        ln.to_csv(OUT / "ln_r6" / name)
        print(f"{name:26} {mat.shape[0]:>2} sites x {n:>3} residues | "
              f"measured {int(mat.notna().sum().sum()):>4} | zeros {int((mat == 0).sum().sum()):>3}")


if __name__ == "__main__":
    main()
