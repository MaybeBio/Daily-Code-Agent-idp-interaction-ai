"""Split 302 structures into 20 train / 20 validation / rest test, then run the pipeline's
esm_features.main() UNCHANGED on train+val (only ROOT/OUT redirected)."""
import json, pathlib, random, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import esm_features

S = json.load(open(HERE / "structures.json"))
ids = sorted(S)
random.Random(1).shuffle(ids)
split = dict(train=ids[:20], val=ids[20:40], test=ids[40:])
json.dump(split, open(HERE / "split.json", "w"), indent=1)
print({k: len(v) for k, v in split.items()})

root = HERE / "featroot"
(root / "Data").mkdir(parents=True, exist_ok=True)
with open(root / "Data" / "sequences.fasta", "w") as f:
    for p in split["train"] + split["val"]:
        f.write(f">{p}\n{S[p]['seq']}\n")
esm_features.ROOT = root
esm_features.OUT = root / "Data" / "Features" / "esm2_650M"
esm_features.main()
