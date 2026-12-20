"""
make_tableS_reference.py: Supporting Information table of evolutionary sufficiency against the two supervised
references (KESTREL and ESM2-8M trained end to end from random weights), CALVADOS-2 labels, 10,282 release.

    python make_tableS_reference.py      # env openmpipi; writes tableS_reference.tex next to this script
Source data: NAS ACS_figures_source_data/tableS_reference_robustness.csv
"""
import glob
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
N = os.environ.get("ES_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "results_journal")) + "/"
T = ["rg", "ree", "delta", "nu", "a0"]
CFG = [("IDP-ESM2-8M", "E_frozen_shallow", "C_frozen_deep"), ("IDP-ESM2-150M", "O_idp150_shallow", "N_idp150_deep"),
       ("ProtT5-XL", "J_prott5_shallow", "I_prott5_deep"), ("SeqDance-35M", "H_seqdance_shallow", "G_seqdance_deep"),
       ("GeoGraph-2.2M", "M_geograph_shallow", "L_geograph_deep"),
       ("ESM2-8M, random weights", "F_random_shallow", "D_frozen_random")]

d = pd.concat([pd.read_csv(N + x + "/all_results.csv") for x in ["ft_results_calvados_saxs", "ft_results_calvados_extra"]]
              + [pd.read_csv(f) for f in glob.glob(N + "shuffle_test/ft_results_shuffle/results_[AB]_*_s*.csv")])
o = d[d.split == "ood_viruses"].drop_duplicates(["arm", "seed"])
K = o[o.arm == "K_kestrel"].set_index("seed")[T]
A = o[o.arm == "A_scratch"].set_index("seed")[T]
rows, lines = [], []
for name, sh, dp in CFG:
    for probe, arm in (("shallow", sh), ("deep", dp)):
        a = o[o.arm == arm].set_index("seed")[T]
        eK, eA = (a / K.loc[a.index]).mean(), (a / A.loc[a.index]).mean()
        rows.append({"model": name, "probe": probe, **{f"es_kestrel_{t}": eK[t] for t in T},
                     **{f"es_scratch_{t}": eA[t] for t in T}})
        lines.append(f"    {name} & {probe} & " + " & ".join(f"{eK[t]:.2f} / {eA[t]:.2f}" for t in T) + r" \\")
pd.DataFrame(rows).to_csv(N + "ACS_figures_source_data/tableS_reference_robustness.csv", index=False)
kr = " & ".join(f"{K[t].mean():.3f}" for t in T)
ar = " & ".join(f"{A[t].mean():.3f}" for t in T)
tex = r"""%% Supporting Information table, made by make_tableS_reference.py
\begin{table}
  \caption{Evolutionary sufficiency on held-out sequences from Viruses against KESTREL and against ESM2-8M
  trained end to end from random weights (KESTREL / ESM2-8M), CALVADOS-2 labels, mean of per-seed ratios over
  three seeds. The last two rows give the accuracy of each reference.}
  \label{tbl:reference}
  \centering\small
  \begin{tabular}{llccccc}
    \toprule
    Frozen backbone & Probe & R$_g$ & R$_{ee}$ & $\Delta$ & $\nu$ & $A_0$ \\
    \midrule
""" + "\n".join(lines) + r"""
    \midrule
    \multicolumn{2}{l}{R$^2$ of KESTREL} & """ + kr + r""" \\
    \multicolumn{2}{l}{R$^2$ of ESM2-8M trained end to end} & """ + ar + r""" \\
    \bottomrule
  \end{tabular}
\end{table}
"""
open(os.path.join(HERE, "tableS_reference.tex"), "w").write(tex)
print("wrote tableS_reference.tex")
