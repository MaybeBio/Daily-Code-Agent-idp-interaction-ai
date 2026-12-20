"""
make_network_table.py — LaTeX for the appendix table of contact-network descriptors (tab:network).

Reads ../results/network/summary/all_results.csv and writes source_data/table_network.tex.
Each cell gives the viral-set R^2 as mean +- s.e.m. over the three seeds.
"""

import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.normpath(os.path.join(HERE, os.pardir, "results", "network", "summary", "all_results.csv"))
OUT = os.path.join(HERE, "source_data", "table_network.tex")
TARGETS = ["global_efficiency", "fragmentation_index", "avg_clustering", "transitivity",
           "degree_assortativity"]
HEADER = (r" & \makecell{Global\\efficiency} & \makecell{Fragmentation\\index} & "
          r"\makecell{Average\\clustering} & Transitivity & \makecell{Degree\\assortativity} \\")

# (arm, row label); None draws a rule
ROWS = [("K_kestrel", "KESTREL (K)"), None,
        ("O_idp150_shallow", "IDP-ESM2-150M, shallow (O)"),
        ("N_idp150_deep", "IDP-ESM2-150M, deep (N)"),
        ("H_seqdance_shallow", "SeqDance-35M, shallow (H)"),
        ("G_seqdance_deep", "SeqDance-35M, deep (G)")]


def num(x):
    """Three decimals without the leading zero."""
    return f"{x:.3f}".lstrip("0")


def main():
    res = pd.read_csv(RES)
    ood = res[res["split"] == "ood_viruses"]
    lines = [r"\begin{table}[h]",
             r"\centering",
             r"\small",
             r"\caption{Contact-network descriptors on the viral test set, $R^2$ (mean $\pm$ s.e.m., three seeds).",
             r"KESTREL trains its contact-network heads jointly with the geometric ones, whereas the probes",
             r"are trained on the network descriptors alone.}",
             r"\label{tab:network}",
             r"\setlength{\tabcolsep}{4pt}",
             r"\begin{tabular}{@{}lccccc@{}}",
             r"\toprule",
             HEADER,
             r"\midrule"]
    for row in ROWS:
        if row is None:
            lines.append(r"\midrule")
            continue
        arm, label = row
        d = ood[ood["arm"] == arm]
        cells = []
        for t in TARGETS:
            v = d[t].values
            cells.append(f"${num(v.mean())}\\pm{num(v.std(ddof=1) / np.sqrt(len(v)))}$")
        lines.append(f"{label:<28s} & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    open(OUT, "w").write("\n".join(lines) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
