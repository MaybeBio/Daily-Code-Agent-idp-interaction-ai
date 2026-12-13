"""Functional offline probe for the llps-cpu official environment pool."""

import json
import os
import pathlib
import subprocess
import sys

import catgranule  # noqa: F401
from finches import Mpipi_frontend
from finches.utils.folded_domain_utils import FoldedDomain  # noqa: F401
from localcider.sequenceParameters import SequenceParameters
import metapredict  # noqa: F401
import numpy as np
import pandas as pd
import phasepred  # noqa: F401
import sklearn  # noqa: F401
import xgboost  # noqa: F401

# 1. LocalCIDER
seq = SequenceParameters("ACDEFGHIKLMNPQRSTVWY")
assert seq.get_length() == 20
assert isinstance(np.zeros(4), np.ndarray)
assert pd.DataFrame({"a": [1, 2]}).shape == (2, 1)

# 2. PhaSePred CLI & strict 9-tool contract check (PScore, ESpritz, SEG, PLAAC, DeepCoil, etc.)
prefix = pathlib.Path(sys.prefix)
subprocess.run([str(prefix / "bin" / "phasepred"), "check-tools", "--strict"], check=True, capture_output=True, timeout=60)

# 3. FINCHES Mpipi epsilon
model = Mpipi_frontend(salt=0.150, dielectric=80.0)
eps = float(model.epsilon("GSGSGSGS", "RGGRGGRG"))
assert np.isfinite(eps)

# 4. MobiDB-lite local 8-predictor consensus
mobidb_src = prefix / "opt" / "mobidb-lite-src" / "src"
assert (mobidb_src / "mobidb_lite" / "__main__.py").is_file(), f"Missing MobiDB-lite at {mobidb_src}"
env = dict(os.environ, PYTHONPATH=str(mobidb_src))
calmodulin = (
    "MADQLTEEQIAEFKEAFSLFDKDGDGTITTKELGTVMRSLGQNPTEAELQDMINEVDADGNGTIDFPEFLTMMARKMKDTDSEEEIREAFRVFDKDGNGYISAAELRHVMTNLGEKLTDEEVDEMIREADIDGDGQVNYEEFVQMMTAK"
)
res = subprocess.run(
    [sys.executable, str(mobidb_src / "mobidb_lite" / "__main__.py"), "--format", "mobidb"],
    input=f">calmodulin\n{calmodulin}\n",
    text=True,
    env=env,
    check=True,
    capture_output=True,
    timeout=120,
)
records = [json.loads(line) for line in res.stdout.splitlines() if line.startswith("{")]
assert len(records) == 1, (res.stdout[-1000:], res.stderr[-1000:])
rec = records[0]
assert rec["acc"] == "calmodulin" and rec["length"] == len(calmodulin)
assert all(
    f"prediction-disorder-{name}" in rec
    for name in ("disHL", "dis465", "espD", "espN", "espX", "glo", "iupl", "iups")
)

print(f"llps-cpu probe OK (FINCHES eps={eps:.3f}, MobiDB-lite={rec['length']} aa, PhaSePred/catGRANULE ready)")
