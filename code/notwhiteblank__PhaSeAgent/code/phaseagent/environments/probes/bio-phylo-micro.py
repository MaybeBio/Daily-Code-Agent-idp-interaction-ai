"""Minimal offline probe for the bio-phylo-micro official environment pool."""

from pathlib import Path
import random
import shutil
import subprocess
import tempfile

import biom
import numpy as np
import sourmash
from skbio.diversity import alpha_diversity
import dendropy  # noqa: F401
import ete3  # noqa: F401

required = [
    "vsearch",
    "FastTree",
    "clipkit",
    "snp-dists",
    "kraken2",
    "spades.py",
    "cmbuild",
    "cmscan",
    "tRNAscan-SE",
    "seqkit",
]
missing = [cmd for cmd in required if shutil.which(cmd) is None]
assert not missing, f"Missing CLI tools: {', '.join(missing)}"
iqtree_bin = shutil.which("iqtree2") or shutil.which("iqtree")
assert iqtree_bin, "iqtree / iqtree2 not found in PATH"

table = biom.Table(np.array([[1, 0], [0, 2]]), ["otu1", "otu2"], ["s1", "s2"])
assert table.shape == (2, 2)
assert np.isclose(alpha_diversity("shannon", [[1, 1]]).iloc[0], np.log(2))
sketch = sourmash.MinHash(n=10, ksize=3)
sketch.add_sequence("ACGTACGTACGT")
assert len(sketch.hashes) > 0

random.seed(429)
base = "".join(random.choice("ACGT") for _ in range(200))
with tempfile.TemporaryDirectory(prefix="pa-phylo-probe-", dir="/tmp") as tmpdir:
    root = Path(tmpdir)
    aln = root / "aln.fasta"
    seqs = []
    for i in range(5):
        s = list(base)
        for j in range(i, 200, 11 + i):
            s[j] = random.choice("ACGT")
        seqs.append(f">t{i}\n{''.join(s)}\n")
    aln.write_text("".join(seqs), encoding="utf-8")
    subprocess.run(
        [iqtree_bin, "-s", str(aln), "-m", "JC", "-nt", "1", "-seed", "429", "--prefix", str(root / "tree")],
        check=True,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert (root / "tree.treefile").is_file()
    dists = subprocess.run(["snp-dists", str(aln)], check=True, capture_output=True, text=True, timeout=30)
    assert len(dists.stdout.strip().splitlines()) == 6
print("bio-phylo-micro probe OK")
