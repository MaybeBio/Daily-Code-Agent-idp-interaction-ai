#!/usr/bin/env python3
"""
Composition-matched shuffle control for SAE features.

Residues inside each region are permuted in blocks, leaving composition exact and the
rest of the protein untouched. Block size sets the length scale that survives:

  block 1      every residue moved; only composition survives
  block 3-5    short local motifs survive; arrangement across the region does not
  block 10-20  longer stretches survive

A feature reading composition keeps its activation at every block size. One reading a
short motif loses it at block 1 and recovers once blocks exceed the motif length. One
reading arrangement across the region stays low until blocks approach region length.

Features are evaluated exactly as in the atlas. scripts/04 rescales each feature by its
maximum activation over the eval corpus before TopK selection, which changes which
features fire, so the raw checkpoint is not the object the paper reports. This script
recomputes those maxima, applies the same rescaling, and verifies the result against
the normalized peak activations recorded in the description prompts before shuffling.

Region modes:
  axis   annotated regions from a dataset mask column (all features share them)
  peaks  a window around each top protein's activation peak, for a feature with no
         matching annotation axis (one feature per run)

Usage:
  python scripts/21_shuffle_control.py \\
     --model seqdance --hf-path ChaoHou/SeqDance --layer 10 \\
     --ckpt data/sae_checkpoints/seqdance_topk_32x_k64_layer10_final.pt \\
     --atlas outputs/atlas/seqdance_topk_32x_k64_layer10 \\
     --regions axis --axis disprot-molten_globule --features 188,14136,3966

  python scripts/21_shuffle_control.py \\
     --model esm2_8m --hf-path facebook/esm2_t6_8M_UR50D --layer 4 \\
     --ckpt data/sae_checkpoints/esm2_8m_topk_32x_k64_layer4_final.pt \\
     --atlas outputs/atlas/esm2_8m_topk_32x_k64_layer4 \\
     --regions peaks --features 4236 --top-proteins 100 --window 8
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from idpinterp.eval.normalize import FeatureNormalizer     # noqa: E402
from idpinterp.models.embedder import get_embedder          # noqa: E402
from idpinterp.sae.architecture import TopKSAE              # noqa: E402

RE_EXAMPLE = re.compile(r'\((\S+)\): activation=([\d.]+)')


def regions_from_mask(mask, length):
    """Contiguous runs of '1' in a per-residue mask string, clipped to `length`."""
    if not isinstance(mask, str):
        return []
    a = (np.frombuffer(mask[:length].encode(), dtype=np.uint8) - ord("0")).astype(bool)
    d = np.diff(np.concatenate([[0], a.astype(int), [0]]))
    return [(int(s), int(e)) for s, e in zip(np.where(d == 1)[0], np.where(d == -1)[0])]


def perturbable(segment, block):
    """True if some reordering of the segment's blocks changes the sequence."""
    blocks = [segment[i:i + block] for i in range(0, len(segment), block)]
    return len(blocks) >= 2 and len(set(blocks)) >= 2


def permute_blocks(seq, spans, block, rng, max_tries=50):
    """Reorder each span's blocks, redrawing until the span actually changes."""
    chars = list(seq)
    for s, e in spans:
        seg = seq[s:e]
        if not perturbable(seg, block):
            continue
        blocks = [seg[i:i + block] for i in range(0, len(seg), block)]
        for _ in range(max_tries):
            order = rng.permutation(len(blocks))
            new = "".join(blocks[j] for j in order)
            if new != seg:
                break
        chars[s:e] = list(new)
    return "".join(chars)


@torch.no_grad()
def encode_seqs(embedder, sae, seqs, layer, device, batch_size, feats=None):
    """Yield per-sequence activations, (L, n_feats) or (L, d_hidden) if feats is None.
    Embeddings pass through float16, as the stored embeddings the SAE saw did."""
    idx = torch.as_tensor(feats, device=device) if feats is not None else None
    for i in range(0, len(seqs), batch_size):
        emb, lengths = embedder.encode_batch(seqs[i:i + batch_size], layer)
        acts = sae.encode(emb.to(device).half().float())
        if idx is not None:
            acts = acts[:, idx]
        pos = 0
        for L in lengths:
            yield acts[pos:pos + L]
            pos += L


def corpus_max_acts(embedder, sae, seqs, layer, device, batch_size):
    """Per-feature maximum of the raw TopK activations over every residue, as
    FeatureNormalizer.compute_max_activations does over the stored embeddings."""
    m = None
    for i, a in enumerate(encode_seqs(embedder, sae, seqs, layer, device, batch_size)):
        cur = a.max(dim=0).values
        m = cur if m is None else torch.maximum(m, cur)
        if (i + 1) % 500 == 0:
            print(f"    max_acts pass: {i + 1}/{len(seqs)} proteins")
    return m


def recorded_peaks(atlas, feats):
    """Normalized peak activations the atlas recorded for each feature's example and
    validation proteins, read from description_prompts.json."""
    prompts = {int(p["feature_idx"]): p for p in json.load(open(Path(atlas) / "description_prompts.json"))}
    out = {}
    for f in feats:
        if f not in prompts:
            continue
        pairs = {uid: float(v) for uid, v in RE_EXAMPLE.findall(prompts[f]["prompt"])}
        for v in prompts[f].get("val", []):
            pairs[v["uniprot_id"]] = float(v["peak_activation"])
        out[f] = pairs
    return out


def verify(embedder, sae, seq_by, atlas, feats, layer, device, batch_size):
    """Compare reproduced normalized peaks with the atlas's recorded ones."""
    rec = recorded_peaks(atlas, feats)
    report = {}
    for f in feats:
        pairs = [(u, v) for u, v in rec.get(f, {}).items() if u in seq_by]
        if len(pairs) < 3:
            report[f] = {"n": len(pairs), "status": "insufficient recorded peaks"}
            continue
        seqs = [seq_by[u] for u, _ in pairs]
        got = [float(a.max()) for a in encode_seqs(embedder, sae, seqs, layer, device,
                                                   batch_size, feats=[f])]
        want = np.array([v for _, v in pairs])
        got = np.array(got)

        def corr(a, b):
            return float(np.corrcoef(a, b)[0, 1]) if a.size >= 3 and a.std() > 0 and b.std() > 0 else None

        # The recorded set includes zero-activation negatives, which make the overall r
        # easy; agreement on the proteins that do fire is the stricter check.
        nz = want > 0
        report[f] = {"n": len(pairs), "n_nonzero": int(nz.sum()),
                     "pearson_r": corr(want, got),
                     "pearson_r_nonzero": corr(want[nz], got[nz]),
                     "mean_abs_diff": float(np.abs(want - got).mean()),
                     "max_abs_diff": float(np.abs(want - got).max())}
    return report


def paired_bootstrap(real, shuf, n_boot=10000, seed=0):
    """Percentile CI and two-sided p for the mean paired difference over regions."""
    d = np.asarray(shuf, float) - np.asarray(real, float)
    rng = np.random.default_rng(seed)
    means = d[rng.integers(0, d.size, size=(n_boot, d.size))].mean(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    p = min(1.0, 2 * min((means >= 0).mean(), (means <= 0).mean()))
    return {"delta_mean": float(d.mean()), "ci95": [float(lo), float(hi)],
            "p_two_sided": float(p)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True)
    ap.add_argument("--hf-path", required=True)
    ap.add_argument("--layer", type=int, required=True)
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--atlas", required=True, help="outputs/atlas/<run>, for verification")
    ap.add_argument("--features", required=True)
    ap.add_argument("--regions", choices=["axis", "peaks"], default="axis")
    ap.add_argument("--axis", default=None)
    ap.add_argument("--top-proteins", type=int, default=100)
    ap.add_argument("--window", type=int, default=8)
    ap.add_argument("--block-sizes", default="1,3,5,10,20")
    ap.add_argument("--reps", type=int, default=10)
    ap.add_argument("--max-proteins", type=int, default=None,
                    help="random subsample of annotated proteins (axis mode)")
    ap.add_argument("--dataset", default="data/datasets/gold_curated.parquet")
    ap.add_argument("--max-acts", default=None, help="cached max_acts .npy")
    ap.add_argument("--max-seq-len", type=int, default=1022)
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--expansion", type=int, default=32)
    ap.add_argument("--k", type=int, default=64)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--verify-features", default=None,
                    help="described features used only to verify the checkpoint and normalization")
    ap.add_argument("--force", action="store_true", help="shuffle even if verification fails")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    feats = [int(f) for f in args.features.split(",")]
    blocks = [int(b) for b in args.block_sizes.split(",")]
    if args.regions == "axis" and not args.axis:
        sys.exit("--axis is required with --regions axis")
    if args.regions == "peaks" and len(feats) != 1:
        sys.exit("--regions peaks takes exactly one feature")
    rng = np.random.default_rng(args.seed)

    gold = pd.read_parquet(args.dataset)
    seq_by = {u: s[:args.max_seq_len] for u, s in zip(gold["uniprot_id"], gold["sequence"])}
    all_uids = list(seq_by)

    embedder = get_embedder(args.model, args.hf_path, device, args.max_seq_len)
    d_in = embedder.model.config.hidden_size
    sae = TopKSAE(d_in=d_in, expansion_factor=args.expansion, k=args.k).to(device).eval()
    sae.load_state_dict(torch.load(args.ckpt, map_location=device, weights_only=True)["model_state_dict"])

    # Reproduce the atlas normalization.
    cache = Path(args.max_acts) if args.max_acts else (
        ROOT / "outputs" / "shuffle" / f"{args.model}_layer{args.layer}_max_acts.npy")
    if cache.exists():
        max_acts = torch.from_numpy(np.load(cache)).to(device)
        print(f"max_acts loaded from {cache}")
    else:
        print(f"computing max_acts over {len(all_uids)} proteins (one pass)...")
        max_acts = corpus_max_acts(embedder, sae, [seq_by[u] for u in all_uids],
                                   args.layer, device, args.batch_size)
        cache.parent.mkdir(parents=True, exist_ok=True)
        np.save(cache, max_acts.cpu().numpy())
        print(f"max_acts cached → {cache}")
    FeatureNormalizer.normalize_sae(sae, max_acts)

    # Verify against the atlas before spending the shuffle budget. A feature the atlas
    # never described has no recorded peaks; --verify-features supplies described
    # features from the same dictionary, which check the checkpoint and normalization.
    extra = [int(f) for f in args.verify_features.split(",")] if args.verify_features else []
    ver = verify(embedder, sae, seq_by, args.atlas, feats + [f for f in extra if f not in feats],
                 args.layer, device, args.batch_size)
    n_checked, n_bad = 0, 0
    print("\nverification against atlas-recorded peaks:")
    for f, v in ver.items():
        if "pearson_r" not in v:
            print(f"  feature {f:>6}  no reference peaks, not checked")
            continue
        rnz = v["pearson_r_nonzero"]
        good = (v["pearson_r"] is not None and v["pearson_r"] >= 0.95
                and (rnz is None or rnz >= 0.90) and v["mean_abs_diff"] <= 0.05)
        n_checked += 1
        n_bad += not good
        r_all = f"{v['pearson_r']:.3f}" if v["pearson_r"] is not None else "n/a"
        r_nz = f"{rnz:.3f}" if rnz is not None else "n/a"
        print(f"  feature {f:>6}  n={v['n']:2d} ({v['n_nonzero']} firing)  r={r_all}  "
              f"r_firing={r_nz}  mean|diff|={v['mean_abs_diff']:.3f}  "
              f"max|diff|={v['max_abs_diff']:.3f}  {'OK' if good else 'MISMATCH'}")
    if not args.force:
        if n_bad:
            sys.exit("\nVerification failed: reproduced activations do not match the atlas. "
                     "Inspect the numbers above; rerun with --force only if the mismatch is understood.")
        if not n_checked:
            sys.exit("\nNothing could be verified: no recorded peaks for these features. "
                     "Pass --verify-features with described features from the same atlas.")

    # Units: (uid, spans to perturb).
    if args.regions == "axis":
        col = f"mask_{args.axis.replace('-', '_')}"
        if col not in gold.columns:
            sys.exit(f"{col} not in {args.dataset}")
        units = [(u, regions_from_mask(m, len(seq_by[u])))
                 for u, m in zip(gold["uniprot_id"], gold[col])]
        units = [(u, sp) for u, sp in units if sp]
        if args.max_proteins and len(units) > args.max_proteins:
            pick = rng.choice(len(units), args.max_proteins, replace=False)
            units = [units[i] for i in sorted(pick)]
    else:
        print(f"\nlocating peaks of feature {feats[0]} over {len(all_uids)} proteins...")
        peaks = []
        for u, a in zip(all_uids, encode_seqs(embedder, sae, [seq_by[u] for u in all_uids],
                                              args.layer, device, args.batch_size, feats=feats)):
            col_ = a[:, 0]
            peaks.append((float(col_.max()), int(col_.argmax()), u))
        peaks = sorted([p for p in peaks if p[0] > 0], reverse=True)[:args.top_proteins]
        units = [(u, [(max(0, pos - args.window), min(len(seq_by[u]), pos + args.window + 1))])
                 for _, pos, u in peaks]

    n_reg = sum(len(sp) for _, sp in units)
    print(f"\n{len(units)} proteins, {n_reg} regions, blocks={blocks}, reps={args.reps}")

    def region_peaks(seqs):
        """Peak normalized activation per (unit, span, feature): array (n_reg, n_feats)."""
        rows = []
        for (_, spans), a in zip(units, encode_seqs(embedder, sae, seqs, args.layer, device,
                                                    args.batch_size, feats=feats)):
            for s, e in spans:
                rows.append(a[s:e].max(dim=0).values.float().cpu().numpy())
        return np.vstack(rows)

    real = region_peaks([seq_by[u] for u, _ in units])
    results = {}
    for B in blocks:
        mask = np.array([perturbable(seq_by[u][s:e], B) for u, spans in units for s, e in spans])
        if not mask.any():
            for f in feats:
                results.setdefault(str(f), {})[str(B)] = {
                    "n_regions": 0, "real_mean": None, "shuffled_mean": None, "retained": None}
            print(f"  block {B:>2} skipped (no region longer than one block)")
            continue
        shuf = np.mean([region_peaks([permute_blocks(seq_by[u], spans, B, rng)
                                      for u, spans in units]) for _ in range(args.reps)], axis=0)
        for j, f in enumerate(feats):
            r_, s_ = real[mask, j], shuf[mask, j]
            entry = {"n_regions": int(mask.sum()), "real_mean": float(r_.mean()),
                     "shuffled_mean": float(s_.mean()),
                     "retained": float(s_.mean() / r_.mean()) if r_.mean() > 0 else None}
            if mask.sum() >= 3:
                entry.update(paired_bootstrap(r_, s_))
            results.setdefault(str(f), {})[str(B)] = entry
        print(f"  block {B:>2} done ({int(mask.sum())}/{len(mask)} regions perturbable)")

    for f in feats:
        print(f"\nfeature {f}")
        print(f"  {'block':>5} {'n':>4} {'real':>6} {'shuf':>6} {'kept':>6} "
              f"{'delta':>7} {'95% CI':>17} {'p (2s)':>8}")
        for B in blocks:
            e = results[str(f)][str(B)]
            ci = (f"[{e['ci95'][0]:+.3f},{e['ci95'][1]:+.3f}]" if "ci95" in e else "n/a")
            kept = f"{e['retained']:.2f}" if e["retained"] is not None else "n/a"
            p = f"{e['p_two_sided']:.4f}" if "p_two_sided" in e else "n/a"
            d = f"{e['delta_mean']:+.3f}" if "delta_mean" in e else "n/a"
            rm = f"{e['real_mean']:.3f}" if e["real_mean"] is not None else "n/a"
            sm = f"{e['shuffled_mean']:.3f}" if e["shuffled_mean"] is not None else "n/a"
            print(f"  {B:>5} {e['n_regions']:>4} {rm:>6} {sm:>6} "
                  f"{kept:>6} {d:>7} {ci:>17} {p:>8}")

    tag = args.axis if args.regions == "axis" else f"peaks{feats[0]}"
    out = Path(args.out) if args.out else (
        ROOT / "outputs" / "shuffle" / f"{args.model}_layer{args.layer}_{tag}.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    json.dump({"model": args.model, "layer": args.layer, "regions": args.regions,
               "axis": args.axis, "n_proteins": len(units), "n_regions": n_reg,
               "block_sizes": blocks, "reps": args.reps, "verification": ver,
               "features": results}, open(out, "w"), indent=2)
    print(f"\nwrote → {out}")


if __name__ == "__main__":
    main()
