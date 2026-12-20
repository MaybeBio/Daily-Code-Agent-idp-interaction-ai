#!/usr/bin/env python3
"""
Predict SS8, SS3, RSA and phi/psi for a region of a protein.

  python scripts/predict.py --sequence MSNVRVSNG...  --start 38 --end 90 \
         --checkpoints results/accession/DisProt_SpMNet/seed_*.pt --out p27_38_90.tsv

  python scripts/predict.py --uniprot P46527 --start 38 --end 90 --checkpoints ...

The full protein is embedded with ProtT5 (or a 1,500-residue window centred on the region)
and the region is sliced out, as in training. With several checkpoints the SS8
probabilities, RSA and angle vectors are averaged.
"""
import argparse
import glob
import os
import sys

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import load_config, resolve  # noqa: E402
from disprot_spmnet.constants import SS3, SS8, SS8_TO_3  # noqa: E402
from disprot_spmnet.embeddings import ProtT5, context_window, fetch_uniprot  # noqa: E402
from disprot_spmnet.train import load_checkpoint  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--sequence", help="full protein sequence")
    src.add_argument("--uniprot", help="UniProt accession (sequence is downloaded)")
    ap.add_argument("--start", type=int, required=True, help="1-based first residue of the region")
    ap.add_argument("--end", type=int, required=True, help="1-based last residue of the region")
    ap.add_argument("--checkpoints", nargs="+", required=True)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    cfg = load_config(a.config)
    full = a.sequence.upper() if a.sequence else fetch_uniprot(a.uniprot, resolve(cfg["data"]["uniprot_dir"]))
    if not full:
        sys.exit("could not get the protein sequence")
    n = a.end - a.start + 1
    if not 1 <= a.start <= a.end <= len(full):
        sys.exit(f"region {a.start}-{a.end} is outside the protein (length {len(full)})")
    if n > cfg["data"]["max_len"]:
        print(f"note: region has {n} residues; the models were trained on windows of at most {cfg['data']['max_len']}")

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    lo, hi = context_window(len(full), a.start, n)
    emb = ProtT5(device=device)(full[lo - 1:hi])[a.start - lo:a.start - lo + n].astype(np.float32)
    x = torch.from_numpy(emb)[None].to(device)
    mask = torch.ones(1, n, dtype=torch.bool, device=device)

    paths = [p for pat in a.checkpoints for p in sorted(glob.glob(pat))]
    acc = {"ss8": 0, "rsa": 0, "phi": 0, "psi": 0}
    for p in paths:
        model, ck = load_checkpoint(cfg, p, device)
        if ck["spec"].get("features", "prott5") != "prott5":
            sys.exit(f"{p} was trained on '{ck['spec']['features']}' features; only ProtT5 models are supported here")
        with torch.no_grad():
            out = model(x, mask)
        acc["ss8"] = acc["ss8"] + torch.softmax(out["ss8"].float(), -1)[0].cpu().numpy()
        for t in ("rsa", "phi", "psi"):
            acc[t] = acc[t] + out[t].float()[0].cpu().numpy()
    k = len(paths)
    prob = acc["ss8"] / k
    rsa = acc["rsa"] / k
    phi = np.rad2deg(np.arctan2(acc["phi"][:, 0], acc["phi"][:, 1]))
    psi = np.rad2deg(np.arctan2(acc["psi"][:, 0], acc["psi"][:, 1]))
    pred8 = prob.argmax(1)

    region = full[a.start - 1:a.end]
    lines = ["pos\taa\tSS8\tSS3\tRSA\tphi\tpsi\t" + "\t".join(f"P({s})" for s in SS8)]
    for j in range(n):
        lines.append(f"{a.start + j}\t{region[j]}\t{SS8[pred8[j]]}\t{SS3[SS8_TO_3[pred8[j]]]}\t{rsa[j]:.3f}\t"
                     f"{phi[j]:.1f}\t{psi[j]:.1f}\t" + "\t".join(f"{v:.3f}" for v in prob[j]))
    text = "\n".join(lines) + "\n"
    print(f"{region}\n{''.join(SS8[i] for i in pred8)}  (SS8, {k} checkpoint(s))")
    if a.out:
        open(a.out, "w").write(text)
        print("saved", a.out)
    else:
        print(text)


if __name__ == "__main__":
    main()
