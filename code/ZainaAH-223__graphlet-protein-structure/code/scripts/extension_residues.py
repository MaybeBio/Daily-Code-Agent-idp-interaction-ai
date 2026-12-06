"""Disorder extension, step 2: one table per protein with every residue's labels and
network features.

Run from the project folder:  pixi run extension-residues   (Snakemake rule: extension_residues)
Reads:  metadata/idp_proteins.tsv, data/raw/alphafold/AF-<acc>-F1.pdb (select_idp_proteins.py)
Writes: data/processed/extension/<acc>.tsv   one row per residue
        results/extension/proteins.tsv       one row per protein (summary)
Columns per residue:
  pos, aa            UniProt position (AlphaFold model = DisProt sequence, checked) and residue
  plddt              AlphaFold confidence (B-factor column of the Cα)
  plddt_group        ordered (> plddt_ordered) / disordered (< plddt_disordered) / uncertain
                     (bands: Jumper et al. 2021; Tunyasuvunakool et al. 2021)
  disprot            1 = inside a DisProt disordered region (structural state D, consensus)
  foldindex          FoldIndex (Prilusky et al. 2005) = 2.785<H> - |<R>| - 1.151 over a
                     window centred on the residue; <H> = mean Kyte-Doolittle hydropathy
                     scaled to 0-1, <R> = mean net charge (K, R +1; D, E -1). <= 0 = disordered.
                     Near the ends the window is clipped to the sequence (own choice).
  cond_folded        1 = DisProt-disordered but pLDDT >= plddt_ordered ("conditionally folded";
                     Alderson et al. 2023)
  degree, o0..o14    node orbit counts (graphlet degree vector) for 2-4-node graphlets in the
                     Cα contact network at the main cutoff (same rules as the core: psn.py),
                     counted with ORCA (Hočevar & Demšar 2014). o0 = degree.
"""
import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import yaml
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import index_to_one, three_to_index

sys.path.insert(0, str(Path(__file__).parent))
from psn import contact_edges  # noqa: E402

full = yaml.safe_load(open("config/config.yaml"))
cfg = full["extension"]
CUTOFF = full["network"]["cutoff"]
ORCA = full["graphlets"]["orca"]
HI, LO, WIN = cfg["plddt_ordered"], cfg["plddt_disordered"], cfg["foldindex_window"]
MODELS = Path("data/raw/alphafold")
OUT = Path("data/processed/extension")
SUMMARY = Path("results/extension")
OUT.mkdir(parents=True, exist_ok=True)
SUMMARY.mkdir(parents=True, exist_ok=True)

# Kyte & Doolittle (1982) hydropathy
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4,
      "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
      "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}
CHARGE = {"K": 1, "R": 1, "D": -1, "E": -1}
ORBITS = [f"o{i}" for i in range(15)]


def foldindex(seq, window):
    """Per-residue FoldIndex (Prilusky et al. 2005), window centred on each residue."""
    h = np.array([(KD[a] + 4.5) / 9 for a in seq])          # scaled to 0-1
    q = np.array([CHARGE.get(a, 0) for a in seq], dtype=float)
    ch, cq = np.concatenate([[0], np.cumsum(h)]), np.concatenate([[0], np.cumsum(q)])
    half, n = window // 2, len(seq)
    lo = np.clip(np.arange(n) - half, 0, n)
    hi = np.clip(np.arange(n) + half + 1, 0, n)
    H = (ch[hi] - ch[lo]) / (hi - lo)
    R = (cq[hi] - cq[lo]) / (hi - lo)
    return 2.785 * H - np.abs(R) - 1.151


def orca_orbits(n_nodes, edges):
    """Node orbit counts (n_nodes x 15) for 2-4-node graphlets, via ORCA."""
    with tempfile.TemporaryDirectory() as tmp:
        inp, out = Path(tmp) / "g.in", Path(tmp) / "g.out"
        with inp.open("w") as f:
            f.write(f"{n_nodes} {len(edges)}\n")
            f.writelines(f"{u} {v}\n" for u, v in edges)
        subprocess.run([ORCA, "node", "4", str(inp), str(out)], check=True, capture_output=True)
        return np.loadtxt(out, dtype=np.int64, ndmin=2)


def model_residues(acc):
    """Cα coordinates, pLDDT, positions and sequence of the AlphaFold model."""
    path = MODELS / f"AF-{acc}-F1.pdb"
    chain = next(iter(next(iter(PDBParser(QUIET=True).get_structure(acc, path)))))
    coords, plddt, pos, seq = [], [], [], []
    for r in chain:
        if r.id[0] != " " or "CA" not in r:
            continue
        coords.append(r["CA"].coord)
        plddt.append(r["CA"].get_bfactor())
        pos.append(r.id[1])
        seq.append(index_to_one(three_to_index(r.get_resname())))
    return np.array(coords, dtype=float), np.array(plddt), np.array(pos), "".join(seq)


def regions_mask(regions, pos):
    """1 for positions inside any 'start-end' region (1-based, inclusive)."""
    mask = np.zeros(len(pos), dtype=int)
    for reg in filter(None, regions.split(";")):
        s, e = map(int, reg.split("-"))
        mask[(pos >= s) & (pos <= e)] = 1
    return mask


proteins = list(csv.DictReader(open("metadata/idp_proteins.tsv"), delimiter="\t"))
summary = []
for k, p in enumerate(proteins, 1):
    acc = p["acc"]
    coords, plddt, pos, seq = model_residues(acc)
    n = len(seq)
    if n != int(p["length"]) or not np.array_equal(pos, np.arange(1, n + 1)):
        raise SystemExit(f"{acc}: model residues do not match the DisProt sequence 1..{p['length']}")
    edges = contact_edges(coords, CUTOFF)
    orb = orca_orbits(n, edges)
    deg = np.bincount(edges.ravel(), minlength=n)
    assert (orb[:, 0] == deg).all(), f"{acc}: ORCA orbit 0 != degree"
    fi = foldindex(seq, WIN)
    dis = regions_mask(p["disprot_regions"], pos)
    group = np.where(plddt > HI, "ordered", np.where(plddt < LO, "disordered", "uncertain"))
    cond = ((dis == 1) & (plddt >= HI)).astype(int)

    with open(OUT / f"{acc}.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["pos", "aa", "plddt", "plddt_group", "disprot", "foldindex", "cond_folded",
                    "degree"] + ORBITS)
        for i in range(n):
            w.writerow([pos[i], seq[i], f"{plddt[i]:.2f}", group[i], dis[i], f"{fi[i]:.4f}",
                        cond[i], deg[i]] + orb[i].tolist())
    summary.append({"acc": acc, "length": n, "edges": len(edges),
                    "mean_degree": round(2 * len(edges) / n, 2),
                    "mean_plddt": round(float(plddt.mean()), 1),
                    "frac_plddt_disordered": round(float((plddt < LO).mean()), 3),
                    "frac_plddt_ordered": round(float((plddt > HI).mean()), 3),
                    "frac_disprot": round(float(dis.mean()), 3),
                    "frac_foldindex_disordered": round(float((fi <= 0).mean()), 3),
                    "cond_folded_residues": int(cond.sum())})
    if k % 25 == 0 or k == len(proteins):
        print(f"  {k}/{len(proteins)} proteins", flush=True)

with open(SUMMARY / "proteins.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(summary[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(summary)

# ---- quick look: how the three labels agree, over all residues
rows = [r for p in proteins for r in csv.DictReader(open(OUT / f"{p['acc']}.tsv"), delimiter="\t")]
dis = np.array([int(r["disprot"]) for r in rows])
grp = np.array([r["plddt_group"] for r in rows])
fid = np.array([float(r["foldindex"]) <= 0 for r in rows])
print(f"\n{len(proteins)} proteins, {len(rows):,} residues; Cα network at {CUTOFF} Å")
print(f"{'':>22}{'pLDDT ordered':>15}{'uncertain':>11}{'disordered':>12}{'FoldIndex<=0':>14}")
for lab, m in [("DisProt disordered", dis == 1), ("not in DisProt region", dis == 0)]:
    print(f"{lab:>22}" + "".join(f"{int(((grp == g) & m).sum()):>{w}}" for g, w in
                                    [("ordered", 15), ("uncertain", 11), ("disordered", 12)])
          + f"{int((fid & m).sum()):>14}")
print(f"conditionally folded residues (DisProt-disordered, pLDDT >= {HI}): "
      f"{int(sum(int(r['cond_folded']) for r in rows)):,}")
