"""mmCIF -> (sequence, CB coordinates) for the picked polymer entity, first chain, model 1.
Index = label_seq_id (1-based position in the entity's canonical sequence), so the
coordinates line up with the sequence ESM sees with no alignment step."""
import gzip, io, json, sys
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

def L(d, k):
    v = d.get(k, [])
    return v if isinstance(v, list) else [v]

out = {}
for pid in open("picked.txt").read().split():
    entry, ent = pid.split("_")
    with gzip.open(f"cif/{entry}.cif.gz", "rt") as f:
        d = MMCIF2Dict(f)
    ids = L(d, "_entity_poly.entity_id")
    seqs = L(d, "_entity_poly.pdbx_seq_one_letter_code_can")
    if ent not in ids:
        continue
    seq = seqs[ids.index(ent)].replace("\n", "").replace(" ", "")
    asym = [a for a, e in zip(L(d, "_struct_asym.id"), L(d, "_struct_asym.entity_id")) if e == ent]
    if not asym:
        continue
    chain = asym[0]
    xyz = np.full((len(seq), 3), np.nan)
    occ_seen = np.zeros(len(seq), bool)
    cols = [L(d, f"_atom_site.{k}") for k in
            ("label_asym_id", "label_seq_id", "label_atom_id", "label_comp_id", "label_alt_id",
             "pdbx_PDB_model_num", "Cartn_x", "Cartn_y", "Cartn_z", "group_PDB")]
    for a, s, at, comp, alt, model, x, y, z, grp in zip(*cols):
        if a != chain or model != cols[5][0] or s in (".", "?"):
            continue
        want = "CA" if comp == "GLY" else "CB"
        if at != want or alt not in (".", "A"):
            continue
        i = int(s) - 1
        if 0 <= i < len(seq) and not occ_seen[i]:
            xyz[i] = (float(x), float(y), float(z)); occ_seen[i] = True
    frac = occ_seen.mean()
    nx = seq.count("X")
    if frac < 0.8 or nx > 0.05 * len(seq) or not (60 <= len(seq) <= 300):
        continue
    out[pid] = dict(seq=seq, chain=chain, xyz=xyz.tolist(), observed=float(frac))
json.dump(out, open("structures.json", "w"))
print(f"kept {len(out)} of 320 entities")
lens = [len(v["seq"]) for v in out.values()]
print("length min/median/max", min(lens), int(np.median(lens)), max(lens))
