"""
score_dms_fitness.py

Does PLM log-likelihood track measured fitness on disordered regions?

For each ProteinGym DMS assay on a disordered region, every variant is scored with the
masked-marginal log-likelihood ratio (Meier et al. 2021; ProteinGym's zero-shot score):

    score(variant) = sum over mutated positions i of
                     log p(mut_i | wild type with i masked) - log p(wt_i | wild type with i masked)

i.e. the change in log p that the paper uses as its fitness proxy, evaluated per mutation.
One forward pass per position (each position masked once). Reported: Spearman rho between
score and DMS_score per assay, for IDP-ESM2-8M (the paper's model), general ESM2-8M and
IDP-ESM2-150M. Sequences are the ProteinGym wild-type target sequences.

Usage: python score_dms_fitness.py --ref DMS_substitutions_with_disorder.csv --assays DIR --out OUT.csv
"""

import argparse
import glob
import os

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from transformers import AutoModelForMaskedLM, AutoTokenizer

MODELS = {"IDP-ESM2-8M": "InstaDeepAI/IDP-ESM2-8M",
          "ESM2-8M (UniRef50)": "facebook/esm2_t6_8M_UR50D",
          "IDP-ESM2-150M": "InstaDeepAI/IDP-ESM2-150M"}
TOKENIZER = "facebook/esm2_t6_8M_UR50D"      # shared by all ESM-2 sizes


@torch.no_grad()
def masked_marginals(model, tok, seq, positions, device, batch=16):
    """log-softmax over the vocabulary at each 0-based position, with that position masked."""
    enc = tok(seq, return_tensors="pt")
    ids = enc["input_ids"][0]                          # <cls> seq <eos>
    out = {}
    positions = sorted(set(positions))
    for k in range(0, len(positions), batch):
        chunk = positions[k:k + batch]
        x = ids.repeat(len(chunk), 1)
        for j, p in enumerate(chunk):
            x[j, p + 1] = tok.mask_token_id            # +1 for <cls>
        logits = model(input_ids=x.to(device)).logits.float().cpu()
        for j, p in enumerate(chunk):
            out[p] = torch.log_softmax(logits[j, p + 1], dim=-1)
    return out


def parse(mutant):
    """'A12V:G15D' -> [(wt, 0-based pos, mt), ...]"""
    return [(m[0], int(m[1:-1]) - 1, m[-1]) for m in mutant.split(":")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--assays", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--device", default=None)
    a = ap.parse_args()
    device = torch.device(a.device or ("mps" if torch.backends.mps.is_available() else "cpu"))
    ref = pd.read_csv(a.ref).set_index("DMS_filename")
    tok = AutoTokenizer.from_pretrained(TOKENIZER)
    files = sorted(glob.glob(os.path.join(a.assays, "*.csv")))

    rows, per_variant = [], []
    for mname, hf in MODELS.items():
        model = AutoModelForMaskedLM.from_pretrained(hf).to(device).eval()
        for f in files:
            name = os.path.basename(f)
            seq = ref.loc[name, "target_seq"]
            df = pd.read_csv(f)
            muts = df["mutant"].map(parse)
            bad = sum(seq[p] != w for m in muts for (w, p, _) in m)
            if bad:
                raise ValueError(f"{name}: {bad} wild-type residues do not match target_seq")
            lp = masked_marginals(model, tok, seq, [p for m in muts for (_, p, _) in m], device)
            vid = lambda aa: tok.convert_tokens_to_ids(aa)
            score = np.array([sum(float(lp[p][vid(mt)] - lp[p][vid(w)]) for (w, p, mt) in m)
                              for m in muts])
            rho = spearmanr(score, df["DMS_score"]).correlation
            single = muts.map(len) == 1
            rho1 = spearmanr(score[single], df.loc[single, "DMS_score"]).correlation
            rows.append({"model": mname, "assay": name[:-4], "n_variants": len(df),
                         "n_single": int(single.sum()), "spearman": rho, "spearman_single": rho1,
                         "region": ref.loc[name, "region"],
                         "region_disorder": ref.loc[name, "region_disorder"],
                         "selection": ref.loc[name, "selection_assay"]})
            per_variant.append(pd.DataFrame({"model": mname, "assay": name[:-4],
                                             "mutant": df["mutant"], "llr": score,
                                             "DMS_score": df["DMS_score"]}))
            print(f"{mname:20s} {name[:-4]:40s} n={len(df):5d}  rho={rho:+.3f}")
        del model

    res = pd.DataFrame(rows)
    res.to_csv(a.out, index=False)
    pd.concat(per_variant).to_csv(a.out.replace(".csv", "_per_variant.csv"), index=False)
    print("\n" + res.pivot(index="assay", columns="model", values="spearman").round(3).to_string())
    print("\nmean rho:", res.groupby("model")["spearman"].mean().round(3).to_dict())


if __name__ == "__main__":
    main()
