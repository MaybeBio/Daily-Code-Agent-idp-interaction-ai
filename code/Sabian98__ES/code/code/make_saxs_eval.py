"""
make_saxs_eval.py

Build the external SAXS evaluation set for finetune_arms.py --extra_eval.

Source: the construct-matched SASBDB IDP benchmark (77 constructs, 53 proteins) in
the SAXS benchmark folder. Sequences are read from the
CALVADOS-2 topology of each construct (the sequence that was simulated; the Recharged
runs use the same sequence, asserted in recharged_vs_saxs.provenance.json).

Only constructs of <= 256 residues are kept (63 of 77), the length limit of every arm, so
no prediction comes from a truncated sequence.

Columns
  sequence, kingdom          model inputs. kingdom maps the benchmark taxon onto the BENDER
                             kingdoms KESTREL was trained with (Human -> Mammals, ...);
                             taxa outside them (Other vertebrate, Synthetic, Unassigned)
                             get "Unknown", which KESTREL maps to a zero embedding, as for
                             viruses. The other arms do not use kingdom.
  rg ... degree_assortativity all NaN: there are no simulation labels for these constructs in
                             the training sense, so finetune_arms.py writes predictions only
  saxs_rg_nm, saxs_rg_err_nm, nu_saxs   experiment (nu_eff = ln(Rg/0.1963)/ln N)
  cal_rg_nm, gg_rg_nm, rech_rg_nm, nu_cal, nu_gg, nu_rech   simulations of the same construct
  traj_id, sasbdb_id, saxs_condition_id, set, taxon, calvados2_overlap, n_res
"""

import os
import hashlib
import json

import numpy as np
import pandas as pd

ZB   = "/path/to/saxs_benchmark"
TOPS = "/path/to/ES_results/Experimental Validation Traj"
OUT  = "/path/to/BENDER_BIO/saxs_eval_63.csv"
MAX_LEN = 256

THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
         "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
         "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
         "TYR": "Y", "VAL": "V"}
KINGDOM = {"Human": "Mammals", "Virus": "Viruses", "Plant": "Plants",
           "Bacteria": "Bacteria", "Fungi": "Fungi", "Protist": "Protists"}
TARGETS = ["rg", "ree", "nu", "delta", "a0", "global_efficiency", "fragmentation_index",
           "avg_clustering", "transitivity", "degree_assortativity"]


def pdb_sequence(path):
    seq, last = [], None
    with open(path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                key = (line[21], line[22:27])
                if key != last:
                    seq.append(THREE[line[17:20].strip()])
                    last = key
            elif line.startswith("ENDMDL"):
                break
    return "".join(seq)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    nu = pd.read_csv(os.path.join(ZB, "traj_vs_saxs_nu.csv"))
    rg = pd.read_csv(os.path.join(ZB, "traj_vs_saxs_rg.csv"))[["traj_id", "saxs_rg_err_nm"]]
    rech = pd.read_csv(os.path.join(ZB, "recharged_vs_saxs.csv"))
    rech = rech[["traj_id", "recharged_rg_nm", "nu_recharged"]].rename(
        columns={"recharged_rg_nm": "rech_rg_nm", "nu_recharged": "nu_rech"})

    d = nu.merge(rg, on="traj_id").merge(rech, on="traj_id", how="left")
    d["sequence"] = [pdb_sequence(os.path.join(TOPS, t, "top.pdb")) for t in d.traj_id]
    bad = d[d.sequence.str.len() != d.n_res]
    assert bad.empty, f"sequence length != n_res for {bad.traj_id.tolist()}"

    d = d[d.n_res <= MAX_LEN].reset_index(drop=True)
    d["kingdom"] = d.taxon.map(KINGDOM).fillna("Unknown")
    for t in TARGETS:
        d[t] = np.nan
    d = d.rename(columns={"traj_rg_nm": "cal_rg_nm", "mpipi_rg_nm": "gg_rg_nm",
                          "nu_traj": "nu_cal", "nu_mpipi": "nu_gg"})
    cols = (["traj_id", "sequence", "kingdom", "taxon", "set", "calvados2_overlap",
             "n_res", "sasbdb_id", "saxs_condition_id", "saxs_rg_nm", "saxs_rg_err_nm",
             "nu_saxs", "cal_rg_nm", "gg_rg_nm", "rech_rg_nm", "nu_cal", "nu_gg",
             "nu_rech"] + TARGETS)
    d = d[cols]
    d.to_csv(OUT, index=False)
    print(f"{len(d)} constructs <= {MAX_LEN} aa -> {OUT}")
    print(d.groupby(["set", "kingdom"]).size().to_string())

    prov = {"output": OUT, "rows": len(d), "max_len": MAX_LEN,
            "inputs": {f: sha(os.path.join(ZB, f)) for f in
                       ["traj_vs_saxs_nu.csv", "traj_vs_saxs_rg.csv", "recharged_vs_saxs.csv"]},
            "sequences_from": TOPS + "/<traj_id>/top.pdb",
            "script_sha256": sha(__file__)}
    json.dump(prov, open(OUT + ".provenance.json", "w"), indent=2)


if __name__ == "__main__":
    main()
