"""
make_paired_table.py — LaTeX for the appendix table of all paired comparisons (tab:app-paired).

Reads ../results/paired_bootstrap/bootstrap_<b>_minus_<a>_ood.csv and writes
source_data/table_paired.tex. Rows are grouped by the question they answer; each cell gives
the paired difference in viral R^2 (b - a) with its bootstrap 95% interval underneath, and the
difference is bold when the interval excludes zero.
"""

import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BOOT = os.path.normpath(os.path.join(HERE, os.pardir, "results", "paired_bootstrap"))
OUT = os.path.join(HERE, "source_data", "table_paired.tex")
TARGETS = ["rg", "ree", "nu", "delta", "a0"]

ARM = {"A": "A_scratch", "B": "B_evo_ft", "C": "C_frozen_deep", "D": "D_frozen_random",
       "E": "E_frozen_shallow", "F": "F_random_shallow", "G": "G_seqdance_deep",
       "H": "H_seqdance_shallow", "I": "I_prott5_deep", "J": "J_prott5_shallow", "K": "K_kestrel",
       "L": "L_geograph_deep", "M": "M_geograph_shallow", "N": "N_idp150_deep",
       "O": "O_idp150_shallow"}

# (group heading, [(b, a, description)]) with the row reading R^2(b) - R^2(a)
GROUPS = [
    ("Supervised ceiling", [
        ("A", "K", "ESM2-8M scratch vs.\\ KESTREL")]),
    ("Frozen evolutionary PLMs vs.\\ the ceiling", [
        ("E", "K", "IDP-ESM2-8M shallow vs.\\ KESTREL"),
        ("N", "K", "IDP-ESM2-150M deep vs.\\ KESTREL"),
        ("C", "A", "IDP-ESM2-8M deep vs.\\ scratch")]),
    ("Pretraining gain, frozen ($\\Delta_{\\mathrm{pre}}$)", [
        ("E", "F", "IDP-ESM2-8M vs.\\ random, shallow"),
        ("C", "D", "IDP-ESM2-8M vs.\\ random, deep")]),
    ("Readout (deep vs.\\ shallow probe)", [
        ("C", "E", "IDP-ESM2-8M"),
        ("N", "O", "IDP-ESM2-150M"),
        ("D", "F", "ESM2-8M, random weights"),
        ("I", "J", "ProtT5-XL"),
        ("G", "H", "SeqDance-35M"),
        ("L", "M", "GeoGraph-2.2M")]),
    ("Model scale and family", [
        ("O", "E", "IDP-ESM2 150M vs.\\ 8M, shallow"),
        ("N", "C", "IDP-ESM2 150M vs.\\ 8M, deep"),
        ("C", "I", "IDP-ESM2-8M vs.\\ ProtT5-XL, deep"),
        ("N", "I", "IDP-ESM2-150M vs.\\ ProtT5-XL, deep")]),
    ("Simulator vs.\\ evolutionary pretraining", [
        ("H", "E", "SeqDance vs.\\ IDP-ESM2-8M, shallow"),
        ("G", "C", "SeqDance vs.\\ IDP-ESM2-8M, deep"),
        ("L", "C", "GeoGraph vs.\\ IDP-ESM2-8M, deep"),
        ("L", "N", "GeoGraph vs.\\ IDP-ESM2-150M, deep"),
        ("G", "I", "SeqDance vs.\\ ProtT5-XL, deep"),
        ("L", "G", "GeoGraph vs.\\ SeqDance, deep")]),
    ("Fine-tuning", [
        ("B", "A", "evolutionary vs.\\ random init.\\ ($\\Delta_{\\mathrm{ft}}$)"),
        ("B", "C", "fine-tuned vs.\\ frozen deep")]),
]


def num(x):
    """Three decimals without the leading zero, with a typeset minus (none for -0.000)."""
    x = round(x, 3)
    s = f"{abs(x):.3f}".lstrip("0")
    return ("$-$" if x < 0 else "") + s


def cell(v, lo, hi):
    sign = "$-$" if round(v, 3) < 0 else "$+$"
    val = sign + f"{abs(v):.3f}".lstrip("0")
    if round(lo, 3) > 0 or round(hi, 3) < 0:        # judged on the interval as printed
        val = "\\textbf{" + val + "}"
    return f"\\makecell{{{val}\\\\[-1.5pt]{{\\scriptsize[{num(lo)}, {num(hi)}]}}}}"


def main():
    lines = [r"\begin{table}[p]",
             r"\centering",
             r"\footnotesize",
             r"\caption{Paired differences in viral $R^2$ between configurations (row $b-a$), with",
             r"paired-bootstrap 95\% intervals underneath (2,000 resamples of the 1,015 sequences, per-seed",
             r"differences averaged over three seeds). Bold differences have intervals that exclude zero.}",
             r"\label{tab:app-paired}",
             r"\setlength{\tabcolsep}{3.2pt}",
             r"\renewcommand{\arraystretch}{1.05}",
             r"\begin{tabular}{@{}l@{\hspace{5pt}}>{\raggedright\arraybackslash}m{1.45in}ccccc@{}}",
             r"\toprule",
             r" & Comparison & $R_g$ & $R_{ee}$ & $\nu$ & $\Delta$ & $A_0$ \\",
             r"\midrule"]
    for g, (head, rows) in enumerate(GROUPS):
        if g:
            lines.append(r"\addlinespace[3pt]")
        lines.append(rf"\multicolumn{{7}}{{@{{}}l}}{{\emph{{{head}}}}} \\")
        for b, a, desc in rows:
            f = os.path.join(BOOT, f"bootstrap_{ARM[b]}_minus_{ARM[a]}_ood.csv")
            d = pd.read_csv(f).set_index("target")
            cells = " & ".join(cell(*d.loc[t, ["delta_r2", "ci_lo", "ci_hi"]]) for t in TARGETS)
            lines.append(f"{b} $-$ {a} & {desc} & {cells} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    open(OUT, "w").write("\n".join(lines) + "\n")
    print("wrote", OUT, f"({sum(len(r) for _, r in GROUPS)} comparisons)")


if __name__ == "__main__":
    main()
