"""Protein-held-out CV of ln<r^-6> on alternative feature sets.

Everything except the features is regression.py, unchanged: same observations (load_observations, |i - s| >= 6),
same weights (sigma, tau from estimate_tau on each training set), same unpenalised sep = ln(1 + |i - s|) and
per-dataset offsets, same fit / predict / pooled_wmse / metrics, same inner leave-one-protein-out choice of lambda.

Feature sets (s = spin-label site, i = observed residue; all are ridge-penalised, standardised by regression.fit)
  attn    660 APC attention maps at (s, i)                         reference, = regression.py's attn_ridge
  chem    amino-acid chemistry from the sequence alone, window of +-3 residues:
            composition of the window around i (20 fractions, includes i)
            composition of the window around s (20 fractions, excludes s itself, which is the Cys-MTSL)
            product of the two windows' net charges, Q_s * Q_i (K, R = +1; D, E = -1; H = 0)
          41 features. No external scale: the fit learns one weight per amino acid ("stickiness").
  embL    ESM-2 650M layer-L residue embeddings (scripts/esm_layer_embeddings.py), compressed to k = 16
          principal components after z-scoring each of the 1280 dimensions:
            z_s (16), z_i (16), symmetric products z_s,a z_i,b + z_s,b z_i,a for a <= b (136)
          168 features: a full symmetric bilinear form h_s^T M h_i restricted to the top-16 PC subspace, plus
          additive per-residue terms. The z-scoring and PCA are fitted on the residues of the TRAINING proteins
          only, refitted in every outer and every inner fold, so the held-out protein never shapes the features.
          Note h_s is the embedding of the wild-type residue at the site (the experiment has Cys-MTSL there).

Ridge grid 1e-3..1e5 (regression.py uses 1e-3..1e3); at 1e5 the penalised features are effectively off, so the
grid reaches the separation-only model and a fold that wants "no features" is not stuck at the boundary.

Before the new runs, sep_only and attn_ridge are re-run with regression.py's own grids and compared fold by fold
with results/regression_minsep6/cv_folds.csv; the script stops if they differ.

Primary comparisons (fixed in advance): chem, emb33 (final layer), emb17 (middle layer).
The layer sweep (--sweep) is exploratory: picking the best layer from it is selection on the test folds.

Usage
  python scripts/regression_features.py            # check + primary configs
  python scripts/regression_features.py --sweep    # also layers 0, 5, 9, 13, 21, 25, 29
"""
import argparse
import time

import numpy as np
import pandas as pd

import regression as R
from esm_features import read_fasta

ROOT, FEAT = R.ROOT, R.FEAT
SEQS = read_fasta(ROOT / "Data" / "sequences.fasta")
AA = "ACDEFGHIKLMNPQRSTVWY"
CHARGE = {"K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0}
RIDGE_WIDE = np.logspace(-3, 5, 17)
N_PC = 16
TIE = 0.001            # R2c differences smaller than this count as ties in the better/worse counts


def sep_col(o):
    return np.log1p(np.abs(o.residue - o.site)).to_numpy(float)[:, None]


# ----------------------------------------------------------------------------- featurisers
# make(train_proteins) -> feats(obs) -> (P penalised, U unpenalised). obs must have a 0..n-1 index.
def make_sep(train_proteins):
    return lambda o: R.build_features(o, ("sep",))


def make_attn(train_proteins):
    return lambda o: R.build_features(o, ("attn", "sep"))


def window_tables(seq, w):
    assert set(seq) <= set(AA), f"non-standard residue in {seq}"
    L = len(seq)
    onehot = (np.array(list(seq))[:, None] == np.array(list(AA))[None]).astype(float)
    q = np.array([CHARGE.get(a, 0.0) for a in seq])
    comp_i, comp_s, Q_i, Q_s = np.empty((L, 20)), np.empty((L, 20)), np.empty(L), np.empty(L)
    for j in range(L):
        win = np.arange(max(0, j - w), min(L, j + w + 1))
        nb = win[win != j]
        comp_i[j], Q_i[j] = onehot[win].mean(0), q[win].sum()
        comp_s[j], Q_s[j] = onehot[nb].mean(0), q[nb].sum()
    return comp_i, comp_s, Q_i, Q_s


def make_chem_factory(w=3):
    tabs = {p: window_tables(s, w) for p, s in SEQS.items()}

    def make(train_proteins):
        def feats(o):
            P = np.empty((len(o), 41))
            for p, idx in o.groupby("protein").indices.items():
                ci, cs, Qi, Qs = tabs[p]
                s = o.site.to_numpy()[idx] - 1
                r = o.residue.to_numpy()[idx] - 1
                P[idx, :20], P[idx, 20:40], P[idx, 40] = ci[r], cs[s], Qs[s] * Qi[r]
            return P, sep_col(o)
        return feats
    return make


def make_emb_factory(layer, k=N_PC):
    E = {p: np.load(FEAT / f"{p}_emb_layers.npy", mmap_mode="r")[layer].astype(np.float64) for p in SEQS}
    for p, s in SEQS.items():
        assert E[p].shape == (len(s), 1280), (p, E[p].shape)
    a_idx, b_idx = np.triu_indices(k)

    def make(train_proteins):
        X = np.concatenate([E[p] for p in train_proteins])          # training residues only
        mu, sd = X.mean(0), X.std(0)
        sd[sd == 0] = 1.0
        V = np.linalg.svd((X - mu) / sd, full_matrices=False)[2][:k].T
        Z = {p: ((E[p] - mu) / sd) @ V for p in SEQS}

        def feats(o):
            P = np.empty((len(o), 2 * k + len(a_idx)))
            for p, idx in o.groupby("protein").indices.items():
                zs = Z[p][o.site.to_numpy()[idx] - 1]
                zi = Z[p][o.residue.to_numpy()[idx] - 1]
                prod = zs[:, a_idx] * zi[:, b_idx] + zs[:, b_idx] * zi[:, a_idx]
                P[idx] = np.hstack([zs, zi, prod])
            return P, sep_col(o)
        return feats
    return make


def make_emb_win_factory(layer=33, w=3, k=N_PC):
    """Layer-L embeddings averaged over a centred window of +-w residues before anything else:
    h~_j = mean of h_k over the k in [j - w, j + w] that lie inside the sequence. The denominator is the number of
    residues actually in the window, so terminal windows are shorter, not zero-padded (BOS/EOS are already dropped
    in the embedding files). The site's window includes the site itself (wild-type residue, not Cys-MTSL), unlike
    chem's site window. Then z-score, PCA and features exactly as make_emb_factory, with the PCA fitted on the
    smoothed training residues."""
    E = {}
    for p, s in SEQS.items():
        H = np.load(FEAT / f"{p}_emb_layers.npy", mmap_mode="r")[layer].astype(np.float64)
        L = len(s)
        assert H.shape == (L, 1280), (p, H.shape)
        E[p] = np.stack([H[max(0, j - w):min(L, j + w + 1)].mean(0) for j in range(L)])
    a_idx, b_idx = np.triu_indices(k)

    def make(train_proteins):
        X = np.concatenate([E[p] for p in train_proteins])          # training residues only
        mu, sd = X.mean(0), X.std(0)
        sd[sd == 0] = 1.0
        V = np.linalg.svd((X - mu) / sd, full_matrices=False)[2][:k].T
        Z = {p: ((E[p] - mu) / sd) @ V for p in SEQS}

        def feats(o):
            P = np.empty((len(o), 2 * k + len(a_idx)))
            for p, idx in o.groupby("protein").indices.items():
                zs = Z[p][o.site.to_numpy()[idx] - 1]
                zi = Z[p][o.residue.to_numpy()[idx] - 1]
                P[idx] = np.hstack([zs, zi, zs[:, a_idx] * zi[:, b_idx] + zs[:, b_idx] * zi[:, a_idx]])
            return P, sep_col(o)
        return feats
    return make


def make_aa_id_factory(site=True):
    """Amino-acid identity, no ESM. Residue i one-hot (20); with site=True also the wild-type residue at s (20)
    and the unordered pair type {aa(s), aa(i)} (210 indicators). Note the site's own residue is Cys-MTSL in the
    experiment, and with per-dataset offsets a site-only feature acts as a per-site offset."""
    TYPE = {p: np.array([AA.index(a) for a in s]) for p, s in SEQS.items()}
    pa, pb = np.triu_indices(20)
    pair_col = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(pa, pb))}
    n = 20 + (20 + len(pa) if site else 0)

    def make(train_proteins):
        def feats(o):
            P = np.zeros((len(o), n))
            for p, idx in o.groupby("protein").indices.items():
                ti = TYPE[p][o.residue.to_numpy()[idx] - 1]
                P[idx, ti] = 1.0
                if site:
                    ts = TYPE[p][o.site.to_numpy()[idx] - 1]
                    P[idx, 20 + ts] = 1.0
                    P[idx, 40 + np.array([pair_col[(min(a, b), max(a, b))] for a, b in zip(ts, ti)])] = 1.0
            return P, sep_col(o)
        return feats
    return make


def make_emb_ctx_factory(layer=33, k=N_PC):
    """Layer-L embeddings with the amino-acid identity part removed: from each residue's embedding subtract the
    mean embedding of its amino-acid type, the means taken over TRAINING residues only (types absent from the
    training proteins get the overall training mean). Then z-score, PCA and features exactly as make_emb_factory."""
    E = {p: np.load(FEAT / f"{p}_emb_layers.npy", mmap_mode="r")[layer].astype(np.float64) for p in SEQS}
    TYPE = {p: np.array([AA.index(a) for a in s]) for p, s in SEQS.items()}
    a_idx, b_idx = np.triu_indices(k)

    def make(train_proteins):
        X = np.concatenate([E[p] for p in train_proteins])
        T = np.concatenate([TYPE[p] for p in train_proteins])
        M = np.tile(X.mean(0), (20, 1))
        for t in np.unique(T):
            M[t] = X[T == t].mean(0)
        C = {p: E[p] - M[TYPE[p]] for p in SEQS}
        Xc = np.concatenate([C[p] for p in train_proteins])
        mu, sd = Xc.mean(0), Xc.std(0)
        sd[sd == 0] = 1.0
        V = np.linalg.svd((Xc - mu) / sd, full_matrices=False)[2][:k].T
        Z = {p: ((C[p] - mu) / sd) @ V for p in SEQS}

        def feats(o):
            P = np.empty((len(o), 2 * k + len(a_idx)))
            for p, idx in o.groupby("protein").indices.items():
                zs = Z[p][o.site.to_numpy()[idx] - 1]
                zi = Z[p][o.residue.to_numpy()[idx] - 1]
                P[idx] = np.hstack([zs, zi, zs[:, a_idx] * zi[:, b_idx] + zs[:, b_idx] * zi[:, a_idx]])
            return P, sep_col(o)
        return feats
    return make


def make_attn_variant_factory(kind):
    """Attention preprocessing variants (files from esm_features.py / esm_attention_variants.py):
    'apc'    apc(A + A^T)  the existing features (identical to build_features' attn)          660
    'sym'    A + A^T       symmetrised, no APC                                                 660
    'dirapc' apc(A)        both directions kept as separate features: A[s->i] and A[i->s]       1320
    'raw'    A             both directions, no APC                                              1320"""
    directional = kind in ("dirapc", "raw")

    def make(train_proteins):
        def feats(o):
            P = np.empty((len(o), 1320 if directional else 660))
            for p, idx in o.groupby("protein").indices.items():
                A = np.load(FEAT / f"{p}_attn_{kind}.npy", mmap_mode="r")
                s = o.site.to_numpy()[idx] - 1
                r = o.residue.to_numpy()[idx] - 1
                P[idx, :660] = np.asarray(A[:, s, r], dtype=np.float64).T
                if directional:
                    P[idx, 660:] = np.asarray(A[:, r, s], dtype=np.float64).T
            return P, sep_col(o)
        return feats
    return make


def concat(*makers):
    """Feature blocks side by side (all penalised with one ridge lambda after per-column standardisation)."""
    def make(train_proteins):
        fs = [m(train_proteins) for m in makers]

        def feats(o):
            out = [f(o) for f in fs]
            return np.hstack([P for P, _ in out]), out[0][1]
        return feats
    return make


# ----------------------------------------------------------------------------- CV (mirrors regression.run_config)
def run_folded(name, make, penalty, lams, obs, delta):
    cfg = dict(penalty=penalty, loss="wmse")
    groups = obs.group.to_numpy()
    rows, preds = [], np.full(len(obs), np.nan)
    for g_out in np.unique(groups):
        tr, te = groups != g_out, groups == g_out
        otr = obs[tr].reset_index(drop=True)
        ote = obs[te].reset_index(drop=True)
        tau = R.estimate_tau(otr)
        w_all = 1.0 / (obs.sigma.to_numpy() ** 2 + tau ** 2)
        wtr = w_all[tr]
        gtr = otr.group.to_numpy()
        k_best = 0
        if len(lams) > 1:
            inner = np.zeros(len(lams))
            for g_in in np.unique(gtr):
                a, b = gtr != g_in, gtr == g_in
                oa, ob = otr[a].reset_index(drop=True), otr[b].reset_index(drop=True)
                feats = make(np.unique(gtr[a]))                       # fitted on inner-training proteins
                (Pa, Ua), (Pb, Ub) = feats(oa), feats(ob)
                models = R.fit(Pa, Ua, oa, wtr[a], cfg, lams, delta)
                for k, mdl in enumerate(models):
                    inner[k] += R.pooled_wmse(ob, R.predict(Pb, Ub, mdl), wtr[b]) * b.sum()
            k_best = int(np.argmin(inner))
        feats = make(np.unique(gtr))                                  # fitted on outer-training proteins
        (Ptr, Utr), (Pte, Ute) = feats(otr), feats(ote)
        mdl = R.fit(Ptr, Utr, otr, wtr, cfg, [lams[k_best]], delta)[0]
        yhat = R.predict(Pte, Ute, mdl)
        preds[te] = yhat
        for key, idx in ote.groupby("dataset").indices.items():
            m = R.metrics(ote.iloc[idx], yhat[idx], w_all[te][idx])
            rows.append(dict(config=name, held_out=g_out, dataset=key, lam=lams[k_best], tau=tau,
                             lam_at_max=bool(len(lams) > 1 and k_best == len(lams) - 1),
                             n_features=Ptr.shape[1],
                             sep_coef=float(mdl[2][0]) if len(mdl[2]) else np.nan, **m))
    return pd.DataFrame(rows), preds


def check_against_regression_py(obs, delta):
    ref = pd.read_csv(ROOT / "results" / "regression_minsep6" / "cv_folds.csv")
    worst = 0.0
    for name, make, pen in (("sep_only", make_sep, "none"), ("attn_ridge", make_attn, "ridge")):
        lams = R.GRIDS[pen]
        df, _ = run_folded(name, make, pen, lams, obs, delta)
        r = ref[ref.config == name].set_index(["held_out", "dataset"])
        assert len(df) == len(r), (name, len(df), len(r))
        d = df.set_index(["held_out", "dataset"]).loc[r.index]
        this = 0.0
        for col in ("lam", "tau", "R2c", "spearman", "site_rho", "wrmse"):
            this = max(this, float(np.nanmax(np.abs(d[col].to_numpy(float) - r[col].to_numpy(float)))))
        worst = max(worst, this)
        print(f"  check {name:11} vs results/regression_minsep6: max |diff| over lam, tau, R2c, spearman, "
              f"site_rho, wrmse = {this:.1e}")
    if worst > 1e-8:
        raise SystemExit("runner does not reproduce regression.py; stopping")


def check_against_saved(df, name, folder):
    """Window set: each reference arm must reproduce its folds in an earlier results folder."""
    ref = pd.read_csv(folder / "cv_folds.csv")
    r = ref[ref.config == name].set_index(["held_out", "dataset"])
    assert len(df) == len(r), (name, len(df), len(r))
    d = df.set_index(["held_out", "dataset"]).loc[r.index]
    diff = max(float(np.nanmax(np.abs(d[c].to_numpy(float) - r[c].to_numpy(float))))
               for c in ("lam", "tau", "R2c", "spearman", "site_rho", "wrmse"))
    print(f"  check {name:28} vs results/{folder.name}: max |diff| over lam, tau, R2c, spearman, "
          f"site_rho, wrmse = {diff:.1e}")
    if diff > 1e-8:
        raise SystemExit(f"{name} does not reproduce results/{folder.name}; stopping")


def summarise(folds, base="sep_only"):
    s = folds.groupby("config", sort=False)[["R2c", "spearman", "site_rho", "wrmse"]].mean()
    s["n_features"] = folds.groupby("config", sort=False).n_features.first()
    s["median_lambda"] = folds.groupby("config", sort=False).lam.median()
    s["folds_lambda_at_max"] = folds.drop_duplicates(["config", "held_out"]).groupby("config", sort=False) \
        .lam_at_max.sum().astype(int)
    b = folds[folds.config == base].set_index("dataset").R2c
    # "better"/"worse" only beyond TIE: at the top of the lambda grid a model equals sep_only up to ~1e-5,
    # which must count as a tie, not a win
    s[f"datasets_beating_{base}"] = folds.groupby("config", sort=False).apply(
        lambda f: int((f.set_index("dataset").R2c - b.loc[f.dataset].to_numpy() > TIE).sum()), include_groups=False)
    s[f"datasets_worse_than_{base}"] = folds.groupby("config", sort=False).apply(
        lambda f: int((f.set_index("dataset").R2c - b.loc[f.dataset].to_numpy() < -TIE).sum()), include_groups=False)
    s["dR2c_vs_sep_min"] = folds.groupby("config", sort=False).apply(
        lambda f: float((f.set_index("dataset").R2c - b.loc[f.dataset].to_numpy()).min()), include_groups=False)
    s["dR2c_vs_sep_max"] = folds.groupby("config", sort=False).apply(
        lambda f: float((f.set_index("dataset").R2c - b.loc[f.dataset].to_numpy()).max()), include_groups=False)
    return s


def write_pairs(piv, pairs, out):
    print(f"\nPaired comparisons fixed in advance (R2c of 'with' minus 'without', per held-out dataset; "
          f"|difference| < {TIE} counts as a tie):")
    rows = []
    for a, b in pairs:
        d = piv[a] - piv[b]
        better, worse = int((d > TIE).sum()), int((d < -TIE).sum())
        rows.append(dict(comparison=f"{a}  vs  {b}", mean=d.mean(), min=d.min(), max=d.max(),
                         better=better, worse=worse, tie=len(d) - better - worse))
        print(f"  {a:22} vs {b:13}: mean {d.mean():+.3f}  range [{d.min():+.3f}, {d.max():+.3f}]  "
              f"better on {better}/8, worse on {worse}/8, tied on {len(d) - better - worse}/8")
    pd.DataFrame(rows).to_csv(out / "paired_comparisons.csv", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sigma-ratio", type=float, default=0.05)
    ap.add_argument("--delta", type=float, default=1.5)
    ap.add_argument("--min-sep", type=int, default=6)
    ap.add_argument("--sweep", action="store_true", help="also run the exploratory layer sweep")
    ap.add_argument("--resummarise", action="store_true",
                    help="recompute cv_summary.csv / paired_comparisons.csv from this set's saved cv_folds.csv")
    ap.add_argument("--set", choices=["primary", "identity", "attention", "window"], default="primary",
                    help="identity: does the final layer add anything beyond amino-acid identity? "
                         "attention: attention maps with / without symmetrisation and APC; "
                         "window: final-layer embeddings averaged over +-3 residue windows")
    args = ap.parse_args()
    out = ROOT / "results" / {"primary": f"regression_features_minsep{args.min_sep}",
                              "identity": f"regression_identity_minsep{args.min_sep}",
                              "attention": f"regression_attention_variants_minsep{args.min_sep}",
                              "window": f"regression_window_minsep{args.min_sep}"}[args.set]
    out.mkdir(parents=True, exist_ok=True)

    obs = R.load_observations(args.sigma_ratio)
    obs = obs[(obs.residue - obs.site).abs() >= args.min_sep].reset_index(drop=True)
    print(f"{len(obs)} observations, {obs.dataset.nunique()} datasets, {obs.group.nunique()} proteins")

    if args.min_sep == 6 and not args.resummarise:
        check_against_regression_py(obs, args.delta)

    pairs = []                                   # (with, without): fixed before running
    if args.set == "primary":
        configs = [("sep_only", make_sep, "none", R.GRIDS["none"]),
                   ("attn_ridge", make_attn, "ridge", RIDGE_WIDE),
                   ("chem_ridge", make_chem_factory(3), "ridge", RIDGE_WIDE),
                   ("emb33_pc16_ridge", make_emb_factory(33), "ridge", RIDGE_WIDE),
                   ("emb17_pc16_ridge", make_emb_factory(17), "ridge", RIDGE_WIDE)]
        if args.sweep:
            configs += [(f"emb{L}_pc16_ridge [sweep]", make_emb_factory(L), "ridge", RIDGE_WIDE)
                        for L in (0, 5, 9, 13, 21, 25, 29)]
    elif args.set == "window":
        # reference arms first (must reproduce regression_features_minsep6), then the one new arm, w = 3 fixed
        configs = [("sep_only", make_sep, "none", R.GRIDS["none"]),
                   ("chem_ridge", make_chem_factory(3), "ridge", RIDGE_WIDE),
                   ("emb33_pc16_ridge", make_emb_factory(33), "ridge", RIDGE_WIDE),
                   ("emb33win3_pc16", make_emb_win_factory(33, 3), "ridge", RIDGE_WIDE)]
        pairs = [("emb33win3_pc16", "emb33_pc16_ridge"), ("emb33win3_pc16", "sep_only"),
                 ("emb33win3_pc16", "chem_ridge")]
    elif args.set == "attention":
        configs = [("sep_only", make_sep, "none", R.GRIDS["none"])]
        configs += [(f"attn_{k}", make_attn_variant_factory(k), "ridge", RIDGE_WIDE)
                    for k in ("apc", "sym", "dirapc", "raw")]
        pairs = [(f"attn_{k}", "attn_apc") for k in ("sym", "dirapc", "raw")] \
            + [(f"attn_{k}", "sep_only") for k in ("apc", "sym", "dirapc", "raw")]
    else:
        aa, aa_ns, ctx = make_aa_id_factory(True), make_aa_id_factory(False), make_emb_ctx_factory(33)
        configs = [("sep_only", make_sep, "none", R.GRIDS["none"]),
                   ("aa_id", aa, "ridge", RIDGE_WIDE),
                   ("aa_id_nosite", aa_ns, "ridge", RIDGE_WIDE),
                   ("emb0_pc16", make_emb_factory(0), "ridge", RIDGE_WIDE),
                   ("emb33_pc16", make_emb_factory(33), "ridge", RIDGE_WIDE),
                   ("emb33ctx_pc16", ctx, "ridge", RIDGE_WIDE),
                   ("aa_id+emb33ctx", concat(aa, ctx), "ridge", RIDGE_WIDE),
                   ("aa_id_nosite+emb33ctx", concat(aa_ns, ctx), "ridge", RIDGE_WIDE)]
        pairs = [("aa_id+emb33ctx", "aa_id"), ("aa_id_nosite+emb33ctx", "aa_id_nosite"),
                 ("aa_id", "aa_id_nosite"), ("emb33_pc16", "aa_id"), ("emb33ctx_pc16", "sep_only")]
    if args.resummarise:                         # summaries only, from the saved folds of this set
        folds = pd.read_csv(out / "cv_folds.csv")
        assert set(folds.config) == {c[0] for c in configs}, "saved folds are from a different config list"
    else:
        folds, pred_cols = [], {}
        for name, make, pen, lams in configs:
            t0 = time.time()
            df, preds = run_folded(name, make, pen, lams, obs, args.delta)
            if args.set == "window" and name != "emb33win3_pc16" and args.min_sep == 6:
                check_against_saved(df, name, ROOT / "results" / "regression_features_minsep6")
            folds.append(df)
            pred_cols[name] = preds
            print(f"  {name:28} done in {time.time() - t0:5.1f}s", flush=True)
        folds = pd.concat(folds, ignore_index=True)
        folds.to_csv(out / "cv_folds.csv", index=False)
        pd.concat([obs[["dataset", "protein", "site", "residue", "y", "sigma"]], pd.DataFrame(pred_cols)], axis=1) \
            .to_csv(out / "cv_predictions.csv", index=False)
    summ = summarise(folds)
    summ.to_csv(out / "cv_summary.csv")
    pd.set_option("display.width", 250)
    print("\nMean over the 8 held-out datasets (protein-held-out CV, metrics after removing each dataset's offset):")
    print(summ.round(3).to_string())
    print("\nR2c by held-out dataset:")
    piv = folds.pivot(index="dataset", columns="config", values="R2c")[[c[0] for c in configs]]
    print(piv.round(3).to_string())
    if pairs:
        write_pairs(piv, pairs, out)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
