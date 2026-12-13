"""Plant beta, per-group offsets and a sep coefficient; check regression.fit recovers them
(weighted, multiple groups), and that ridge with tiny lambda equals explicit weighted OLS with dummies."""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import regression as R
rng = np.random.default_rng(0)
n, p, G = 6000, 30, 5
og = rng.integers(0, G, n).astype(str)
P = rng.normal(size=(n, p)) * rng.uniform(0.2, 3, p) + rng.normal(size=p)   # unscaled, offset features
U = rng.uniform(0, 5, (n, 1))
beta = rng.normal(size=p) * (rng.random(p) < 0.3)
off = dict(zip(map(str, range(G)), rng.normal(0, 3, G)))
sig = rng.uniform(0.1, 1.0, n); w = 1 / sig**2
y = P @ beta + 0.7 * U[:, 0] + np.array([off[g] for g in og]) + rng.normal(size=n) * sig
obs = pd.DataFrame(dict(y=y, og=og))
for pen, lam in (("ridge", 1e-10), ("lasso", 1e-6)):
    cfg = dict(features=("attn", "sep"), penalty=pen, loss="wmse")
    scale, b, g = R.fit(P, U, obs, w, cfg, np.array([lam]), 1.5)[0]
    print(f"{pen}: max|beta_hat - beta| = {np.abs(b/scale - beta).max():.2e}   sep coef {g[0]:.4f} (true 0.7)")
# explicit weighted OLS with dummies
D = (og[:, None] == np.unique(og)).astype(float)
X = np.hstack([P, U, D]); sw = np.sqrt(w)
coef = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
scale, b, g = R.fit(P, U, obs, w, dict(features=("attn","sep"), penalty="ridge", loss="wmse"), np.array([1e-12]), 1.5)[0]
print(f"FWL vs explicit dummies OLS: beta diff {np.abs(b/scale - coef[:p]).max():.2e}, sep diff {abs(g[0]-coef[p]):.2e}")
# Huber with no outliers ~ wmse
scale, bh, gh = R.fit(P, U, obs, w, dict(features=("attn","sep"), penalty="ridge", loss="whuber"), np.array([1e-10]), 1.5)[0]
print(f"huber (delta=1.5, gaussian noise): max|beta_hat-beta| = {np.abs(bh/scale-beta).max():.2e}")
# Huber with 5% gross outliers
y2 = y.copy(); bad = rng.random(n) < 0.05; y2[bad] += rng.normal(0, 20, bad.sum()) * sig[bad]
o2 = obs.assign(y=y2)
for loss in ("wmse", "whuber"):
    scale, b2, _ = R.fit(P, U, o2, w, dict(features=("attn","sep"), penalty="ridge", loss=loss), np.array([1e-10]), 1.5)[0]
    print(f"5% outliers, {loss:6}: max|beta_hat-beta| = {np.abs(b2/scale-beta).max():.3f}")
