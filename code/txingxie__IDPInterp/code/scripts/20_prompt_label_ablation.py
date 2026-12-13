#!/usr/bin/env python3
"""
Label ablation for automated interpretation.

The description prompt written by scripts/05 names the feature's best-matching
annotation, both in its header and on every example line. A description that then
refers to that annotation is therefore partly prompted rather than discovered. This
script re-describes selected features under two prompts that differ only in whether
the annotation is present, and validates both the same way: the model predicts
activations on held-out proteins from its own description, and we report the Pearson
correlation against measured peaks. The prediction prompt never contains the
annotation, so validation is label-free in both arms.

Both arms run in the same session with the same model, so the comparison is not
confounded by model version. Each arm is sampled several times, because a single
description is stochastic and a held-out r over 12-17 proteins is noisy.

Each description is scored on two questions, fixed here before any description was
read:
  driver     does it name hydrophobic or aromatic residues?
  mechanism  does it name collapse, compaction, a hydrophobic or transient core,
             or a molten globule?
The label-free prompt contains none of these mechanism terms, so a label-free
description that uses them reached them from the sequences alone.

Inputs are the prompt files written by scripts/05:
  outputs/atlas/<run>/description_prompts.json

Usage:
  python scripts/20_prompt_label_ablation.py --dry-run \
     --atlas outputs/atlas/seqdance_topk_32x_k64_layer10 --features 14136

  GEMINI_API_KEY=... python scripts/20_prompt_label_ablation.py \
     --atlas outputs/atlas/seqdance_topk_32x_k64_layer10 \
     --features 188,14136,3966,11349 --reps 5

  # re-score an existing output with the fixed rules, no API calls
  python scripts/20_prompt_label_ablation.py \
     --score outputs/atlas/seqdance_topk_32x_k64_layer10/label_ablation.json
"""
import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent

# The two places scripts/05 writes the annotation into the description prompt.
RE_HEADER = re.compile(r' It best matches the MobiDB annotation "[^"]+" \(region-aware F1=[\d.]+\)\.')
RE_TAG = re.compile(r' \| MobiDB\[[^\]]+\]=\S+')
# scripts/05 hardcodes "ESM-2" regardless of which model the SAE was trained on.
RE_MODEL = re.compile(r'a protein language model \(ESM-2\)')

# Scoring rules, fixed before any description was read.
RE_DRIVER = re.compile(r'hydrophob|aromatic', re.I)
RE_MECHANISM = re.compile(r'collaps|compact|molten|globul|(hydrophobic|transient)\s+core', re.I)


def score(description: str) -> dict:
    return {"driver": bool(RE_DRIVER.search(description or "")),
            "mechanism": bool(RE_MECHANISM.search(description or ""))}


def ablate(prompt: str) -> str:
    return RE_TAG.sub('', RE_HEADER.sub('', prompt))


def fix_model_name(prompt: str, model_label: str) -> str:
    return RE_MODEL.sub(f'a protein language model ({model_label})', prompt)


def prediction_prompt(description: str, val_examples):
    body = "\n".join(f"  P{i+1}: {p['sequence_window']}"
                     for i, p in enumerate(val_examples))
    return (
        "A protein-language-model feature was described as follows:\n\n"
        f'"""{description}"""\n\n'
        "For each sequence window below (peak residue in [brackets]), predict this "
        "feature's activation as a number in [0, 1] (0=will not fire, 1=fires "
        "maximally). Use ONLY the description.\n\n"
        f"{body}\n\n"
        f"Respond with ONLY a JSON array of {len(val_examples)} numbers in order "
        f"P1..P{len(val_examples)}."
    )


def parse_predictions(text: str, n: int):
    m = re.search(r'\[[^\]]*\]', text, re.S)
    if not m:
        return None
    try:
        vals = json.loads(m.group(0))
    except json.JSONDecodeError:
        return None
    if not isinstance(vals, list) or len(vals) != n:
        return None
    try:
        return [float(v) for v in vals]
    except (TypeError, ValueError):
        return None


def pearson(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.size < 3 or a.std() == 0 or b.std() == 0:
        return None
    return float(np.corrcoef(a, b)[0, 1])


def make_caller(model: str, sleep: float):
    key = os.environ.get("GEMINI_API_KEY")
    if not key:
        sys.exit("GEMINI_API_KEY is not set. Export it, or pass --dry-run.")
    try:
        from google import genai
    except ImportError:
        sys.exit("google-genai is not installed. pip install google-genai")
    client = genai.Client(api_key=key)

    def call(prompt: str) -> str:
        time.sleep(sleep)
        try:
            return client.models.generate_content(model=model, contents=prompt).text
        except Exception as e:                      # noqa: BLE001 - report, do not abort the sweep
            return f"[API error: {e}]"
    return call


def summarize(rows):
    """Per feature and arm: r mean/sd over reps and how many reps hit each score."""
    print(f"\n{'feature':>8} {'arm':11} {'reps':>4} {'r mean':>7} {'r sd':>6} "
          f"{'driver':>7} {'mechanism':>10}")
    for row in rows:
        for arm in ("with_label", "label_free"):
            reps = row[arm]["reps"]
            rs = [x["pearson_r"] for x in reps if x["pearson_r"] is not None]
            sc = [score(x["description"]) for x in reps]
            n = len(reps)
            row[arm]["summary"] = {
                "n_reps": n,
                "r_mean": float(np.mean(rs)) if rs else None,
                "r_sd": float(np.std(rs, ddof=1)) if len(rs) > 1 else None,
                "driver_hits": sum(s["driver"] for s in sc),
                "mechanism_hits": sum(s["mechanism"] for s in sc),
            }
            s = row[arm]["summary"]
            r_mean = f"{s['r_mean']:.3f}" if s["r_mean"] is not None else "n/a"
            r_sd = f"{s['r_sd']:.3f}" if s["r_sd"] is not None else "n/a"
            print(f"{row['feature_idx']:>8} {arm:11} {n:>4} {r_mean:>7} {r_sd:>6} "
                  f"{s['driver_hits']:>4}/{n} {s['mechanism_hits']:>7}/{n}")
    return rows


def load_for_scoring(path):
    """Accept both the replicate format and the earlier single-run format."""
    rows = json.load(open(path))
    for row in rows:
        for arm in ("with_label", "label_free"):
            if "reps" not in row[arm]:
                row[arm] = {"reps": [{"description": row[arm]["description"],
                                      "pearson_r": row[arm]["pearson_r"]}]}
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--score", default=None,
                    help="re-score an existing label_ablation.json and exit")
    ap.add_argument("--atlas", default=None, help="outputs/atlas/<run>")
    ap.add_argument("--features", default=None, help="comma-separated feature indices")
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--model", default="gemini-3.1-flash-lite")
    ap.add_argument("--model-label", default=None,
                    help="PLM name to substitute for the hardcoded 'ESM-2' (e.g. SeqDance)")
    ap.add_argument("--sleep", type=float, default=4.1)
    ap.add_argument("--out", default=None)
    ap.add_argument("--dry-run", action="store_true",
                    help="print both prompt variants and exit without calling the API")
    args = ap.parse_args()

    if args.score:
        rows = summarize(load_for_scoring(args.score))
        out = Path(args.score).with_name(Path(args.score).stem + "_scored.json")
        json.dump(rows, open(out, "w"), indent=2)
        print(f"\nwrote → {out}")
        return
    if not (args.atlas and args.features):
        sys.exit("--atlas and --features are required unless --score is given")

    atlas = Path(args.atlas)
    prompts = json.load(open(atlas / "description_prompts.json"))
    by_idx = {int(p["feature_idx"]): p for p in prompts}
    feats = [int(f) for f in args.features.split(",")]
    missing = [f for f in feats if f not in by_idx]
    if missing:
        sys.exit(f"No prompt for feature(s) {missing} in {atlas}")

    label = args.model_label or ("SeqDance" if "seqdance" in atlas.name else "ESM-2")

    if args.dry_run:
        for f in feats:
            full = fix_model_name(by_idx[f]["prompt"], label)
            abl = ablate(full)
            print(f"\n{'='*70}\nFEATURE {f}  (val examples: {len(by_idx[f]['val'])})")
            print(f"  with-label:    {len(full):5d} chars")
            print(f"  label-free:    {len(abl):5d} chars")
            print(f"  annotation mentions removed: "
                  f"{full.count('MobiDB') - abl.count('MobiDB')}")
            print(f"\n--- LABEL-FREE PROMPT (first 1200 chars) ---\n{abl[:1200]}")
        return

    call = make_caller(args.model, args.sleep)
    results = []
    for f in feats:
        entry = by_idx[f]
        val = entry["val"]
        measured = [v["peak_activation"] for v in val]
        full = fix_model_name(entry["prompt"], label)
        row = {"feature_idx": f, "model": args.model, "n_val": len(val)}

        for arm, prompt in (("with_label", full), ("label_free", ablate(full))):
            reps = []
            for k in range(args.reps):
                desc = call(prompt)
                pred = parse_predictions(call(prediction_prompt(desc, val)), len(val))
                r = pearson(pred, measured) if pred else None
                reps.append({"description": desc, "pearson_r": r,
                             "predictions_parsed": pred is not None})
                print(f"feature {f:>6}  {arm:11}  rep {k + 1}/{args.reps}  r = "
                      + (f"{r:.3f}" if r is not None else "n/a"))
            row[arm] = {"reps": reps}
        results.append(row)

    results = summarize(results)
    out = Path(args.out) if args.out else atlas / "label_ablation_reps.json"
    json.dump(results, open(out, "w"), indent=2)
    print(f"\nwrote → {out}")


if __name__ == "__main__":
    main()
