"""Numbers and figures of paper/contact_energy.tex: the checks of the contact-energy theory.

Writes paper/contact_energy_numbers.tex (keys ce.*, read with \\val as in numbers.tex) and paper/figures/ce_*.pdf.
Reads only idprg/descriptors.py and the training rows of data/proteins.csv. It needs numpy, scipy, pandas and matplotlib,
not JAX, so descriptors.py is loaded directly instead of through the package.

    python paper/make_contact_energy.py
"""
import importlib.util
import pathlib
from fractions import Fraction

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import pearsonr, spearmanr

ROOT = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("descriptors", ROOT / "idprg" / "descriptors.py")
D = importlib.util.module_from_spec(spec)
spec.loader.exec_module(D)

BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, INK2 = "#0b0b0b", "#52514e"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "legend.frameon": False,
                     "pdf.fonttype": 42, "lines.linewidth": 1.5})

# The HPS1 parameters and the simulation condition (T = 298 K, 150 mM) of the descriptor's pair table.
SIGMA = dict(A=.504, R=.656, N=.568, D=.558, C=.548, Q=.602, E=.592, G=.450, H=.608, I=.618, L=.618, K=.636, M=.618,
             F=.636, P=.556, S=.518, T=.562, W=.678, Y=.646, V=.586)                  # nm
KT = 0.0019872 * 298.0                                                                 # kcal/mol
EPS, L_B, KAPPA, RC = 0.2, 0.7147, 1.2738, 3.5                                         # kcal/mol, nm, 1/nm, nm
OUT = {}


def potential(r, sig, lam, qq):
    """HPS1 pair potential, kcal/mol: Ashbaugh-Hatch LJ cut at 4 sigma, plus Debye-Hueckel cut at 3.5 nm."""
    lj = 4 * EPS * ((sig / r) ** 12 - (sig / r) ** 6)
    u = np.where(r <= 2 ** (1 / 6) * sig, lj + (1 - lam) * EPS, lam * lj)
    u = np.where(r <= 4 * sig, u, 0.0)
    return u + np.where(r <= RC, qq * L_B * KT * np.exp(-KAPPA * r) / r, 0.0)


def pair_integral(sig, lam, qq, power, r_min=0.05):
    """-2 pi int f(r) r^power dr, on the grid of the original table. power=0 is the descriptor, power=2 is the true B2."""
    r = np.linspace(r_min * sig, max(4 * sig, RC), 20000)
    f = np.expm1(-np.clip(potential(r, sig, lam, qq) / KT, None, 700))
    return -2 * np.pi * np.trapezoid(f * r ** power, r)


def linear_fit(y, q, lam):
    x = np.column_stack([np.ones(len(y)), q, lam])
    c = np.linalg.lstsq(x, y, rcond=None)[0]
    return c, x @ c, 1 - np.sum((y - x @ c) ** 2) / np.sum((y - y.mean()) ** 2)


def pair_table():
    rows, aas = [], "ACDEFGHIKLMNPQRSTVWY"
    for i, a in enumerate(aas):
        for b in aas[i:]:
            sig = (SIGMA[a] + SIGMA[b]) / 2
            lam = (D.RESIDUES[a][1] + D.RESIDUES[b][1]) / 2
            qq = D.RESIDUES[a][0] * D.RESIDUES[b][0]
            rows.append(dict(a=a, b=b, sig=sig, lam=lam, qq=qq,
                             u0=pair_integral(sig, lam, qq, 0) / pair_integral(sig, 0, 0, 0) - 1,
                             u2=pair_integral(sig, lam, qq, 2) / pair_integral(sig, 0, 0, 2) - 1,
                             u0_full=pair_integral(sig, lam, qq, 0, 1e-3) / pair_integral(sig, 0, 0, 0, 1e-3) - 1))
    return pd.DataFrame(rows)


def kernel(x, y):
    """The formula of descriptors.contact_energy."""
    loop, tails = y - x, 1 - (y - x)
    return 1 - 6 * (loop ** 3 / 12 + tails ** 3 / 6 + loop * (x ** 2 + (1 - y) ** 2) / 2 + tails * loop ** 2 / 6)


def discrete_kernel(n, i, j):
    """K of a discrete Gaussian chain of n beads, from the mean-square distances (effective resistances) of the Laplacian."""
    def rg2(edges, m, mass):
        lap = np.zeros((m, m))
        for a, b in edges:
            if a != b:
                lap[a, a] += 1; lap[b, b] += 1; lap[a, b] -= 1; lap[b, a] -= 1
        g = np.linalg.pinv(lap)
        r = np.add.outer(np.diag(g), np.diag(g)) - 2 * g
        return (mass[:, None] * mass[None, :] * r).sum() / (2 * n ** 2)
    free = rg2([(k, k + 1) for k in range(n - 1)], n, np.ones(n))
    idx = [k if k < j else (i if k == j else k - 1) for k in range(n)]
    mass = np.ones(n - 1); mass[i] = 2
    return 1 - rg2([(idx[k], idx[k + 1]) for k in range(n - 1)], n - 1, mass) / free


def fixman_fraction():
    """int_0^1 dl l^(-3/2) int_0^(1-l) dx K(x, x + l), exactly: the inner integral is a polynomial in l."""
    def pmul(a, b):
        out = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                out[i + j] += u * v
        return out

    def ppow(a, k):
        out = [Fraction(1)]
        for _ in range(k):
            out = pmul(out, a)
        return out

    def padd(*ps):
        out = [Fraction(0)] * max(map(len, ps))
        for p in ps:
            for i, v in enumerate(p):
                out[i] += v
        return out
    t, l = [Fraction(1), Fraction(-1)], [Fraction(0), Fraction(1)]
    scale = lambda p, s: [Fraction(s) * v for v in p]
    # inner = t - t l^3 / 2 - t^4 - t^2 l^2 - 2 l t^3   (derived in the document)
    inner = padd(t, scale(pmul(t, ppow(l, 3)), Fraction(-1, 2)), scale(ppow(t, 4), -1),
                 scale(pmul(ppow(t, 2), ppow(l, 2)), -1), scale(pmul(l, ppow(t, 3)), -2))
    assert inner[0] == 0
    return sum(c / (Fraction(k) - Fraction(1, 2)) for k, c in enumerate(inner) if k >= 1)


def conditional_check(n=120, i=30, j=80, batches=100, per_batch=40000, seed=0):
    """Sample a Gaussian chain (b = 1): is <Rg^2 | r_ij> = <Rg^2>_0 [1 - K (1 - r^2 / <r^2>_0)]? Batch means give the error."""
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(batches):
        steps = rng.normal(0, np.sqrt(1 / 3), (per_batch, n - 1, 3))
        pos = np.concatenate([np.zeros((per_batch, 1, 3)), np.cumsum(steps, axis=1)], axis=1)
        rg2 = ((pos - pos.mean(1, keepdims=True)) ** 2).sum((1, 2)) / n
        r2 = ((pos[:, i] - pos[:, j]) ** 2).sum(1)
        slope, intercept = np.polyfit(r2, rg2, 1)
        vals.append(1 - intercept / rg2.mean())
    return dict(measured=np.mean(vals), se=np.std(vals, ddof=1) / np.sqrt(batches), exact=discrete_kernel(n, i, j))


def windows(q, lam, wl):
    n = len(q)
    w = max(3, int(round(n / 8))) if wl == "N/8" else wl
    if 2 * w > n:
        return None
    box = np.ones(w) / w
    qa, la = np.convolve(q, box, "valid"), np.convolve(lam, box, "valid")
    i, j = np.triu_indices(len(qa), w)
    x, y = (i + w / 2) / n, (j + w / 2) / n
    return dict(w=w, n=n, i=i, j=j, x=x, y=y, qa=qa, la=la, k=np.clip(kernel(x, y), 1e-12, None), sep=(j - i).astype(float))


def s_terms(g, c0=D.CE_C0, alpha=D.CE_ALPHA, beta=D.CE_BETA, tau=D.CE_TAU, use_kernel=True):
    e = g["w"] * (c0 + alpha * g["qa"][g["i"]] * g["qa"][g["j"]] + beta * (g["la"][g["i"]] + g["la"][g["j"]]) / 2)
    t = -e / tau - 1.5 * np.log(g["sep"])
    return t + np.log(g["k"]) if use_kernel else t, e


def train_statistics(p, c2, tau2):
    """Per-chain quantities on the training split: selection, geometry, and the same score from the true B2."""
    rows, wide = [], {wl: [] for wl in D.CE_WIDTHS}
    for s in p.sequence:
        q, lam = D.encode(s)
        q, lam = np.asarray(q, float), np.asarray(lam, float)
        r = dict(N=len(q), ce=D.contact_energy(q, lam))
        for wl, (mu, sd) in D.CE_WIDTHS.items():
            g = windows(q, lam, wl)
            if g is None:
                wide[wl].append(np.nan)
                continue
            t, _ = s_terms(g)
            pi = np.exp(t - logsumexp(t))
            top = int(np.argmax(t))
            r[f"top_{wl}"] = pi[top]
            r[f"neff_{wl}"] = 1 / np.sum(pi ** 2)
            r[f"npairs_{wl}"] = len(t)
            r[f"sep_{wl}"] = g["sep"][top] / len(q)
            r[f"k_{wl}"] = g["k"][top]
            r[f"geom_{wl}"] = logsumexp(np.log(g["k"]) - 1.5 * np.log(g["sep"]))
            r[f"S_{wl}"] = logsumexp(t)
            t2, _ = s_terms(g, *c2, tau=tau2)
            wide[wl].append(logsumexp(t2))
        rows.append(r)
    d = pd.DataFrame(rows)
    z = pd.concat([(pd.Series(v) - np.nanmean(v)) / np.nanstd(v, ddof=1) for v in wide.values()], axis=1)
    d["ce_b2"] = z.mean(axis=1, skipna=True).fillna(0.0)
    return d


def fig_geometry(path):
    xs = np.linspace(0, 1, 401)
    x, y = np.meshgrid(xs, xs)
    k = np.where(y > x, kernel(x, y), np.nan)
    fig, ax = plt.subplots(1, 2, figsize=(6.3, 2.75), layout="constrained")
    im = ax[0].imshow(k, origin="lower", extent=(0, 1, 0, 1), cmap="Blues", vmin=0, vmax=np.nanmax(k))
    ax[0].contour(x, y, k, levels=[.1, .2, .3, .4, .5], colors=INK2, linewidths=.5)
    fig.colorbar(im, ax=ax[0], shrink=.85, label=r"$K(x,y)$")
    ax[0].set(xlabel="position $x$ along the chain", ylabel="position $y>x$", title=r"a, fractional drop of $\langle R_g^2\rangle$")
    n = 200
    xi, yj = np.meshgrid(np.arange(n), np.arange(n))
    weight = np.where(yj > xi + 4, np.clip(np.abs(yj - xi), 1, None).astype(float) ** -1.5 * kernel((xi + .5) / n, (yj + .5) / n), np.nan)
    im = ax[1].imshow(np.log10(weight), origin="lower", extent=(0, 1, 0, 1), cmap="Blues", vmin=-4.5, vmax=-1.5)
    fig.colorbar(im, ax=ax[1], shrink=.85, label=r"$\log_{10}[(b-a)^{-3/2}K_{ab}]$")
    ax[1].set(xlabel="position $x$ along the chain", ylabel="position $y>x$", title="b, chain-only weight, $N=200$")
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def fig_pair(path, t, fit0, fit2):
    pairs = (("F-F", 1.0, 0.0, BLUE), ("S-S", .595, 0.0, ORANGE), ("K-K", .514, 1.0, AQUA), ("K-E", .4865, -1.0, YELLOW))
    fig, ax = plt.subplots(1, 3, figsize=(6.3, 2.35), layout="constrained")
    r = np.linspace(.3, 2.2, 2000)
    sig = .6
    for name, lam, qq, col in pairs:
        f = np.expm1(-np.clip(potential(r, sig, lam, qq) / KT, None, 700))
        ax[0].plot(r / sig, f, color=col, label=name)
        ax[1].plot(r / sig, f * r ** 2, color=col, label=name)
    ax[0].set(xlabel=r"$r/\sigma$", ylabel=r"$f(r)$", xlim=(.5, 3.6), ylim=(-1.1, 1.3), title="a, weight $r^0$: implemented")
    ax[1].set(xlabel=r"$r/\sigma$", ylabel=r"$f(r)\,r^2$ (nm$^2$)", xlim=(.5, 3.6), title="b, weight $r^2$: true $B_2$")
    ax[0].legend(loc="lower right", fontsize=7)
    ax[1].legend(loc="upper right", fontsize=7)
    for qq, col, lab in ((0.0, BLUE, "$q_iq_j=0$"), (1.0, AQUA, "$q_iq_j>0$"), (-1.0, YELLOW, "$q_iq_j<0$")):
        m = t.qq == 0 if qq == 0 else (t.qq > 0 if qq > 0 else t.qq < 0)
        ax[2].scatter(t.lam[m], t.u0[m], s=9, color=col, label=lab, linewidth=0)
    lim = np.array([t.u0.min(), t.u0.max()])
    ax[2].set(xlabel=r"$\lambda_{ij}$", ylabel=r"$u_{ij}$", title="c, the 210 pair values")
    ax[2].legend(loc="upper right", fontsize=7, handletextpad=.1)
    ax[2].set_ylim(lim[0] - .05, lim[1] + .05)
    fig.savefig(path)
    plt.close(fig)


def fig_selection(path, seq, name):
    q, lam = D.encode(seq)
    q, lam = np.asarray(q, float), np.asarray(lam, float)
    g = windows(q, lam, 9)
    m = len(g["qa"])
    fig, ax = plt.subplots(1, 3, figsize=(6.3, 2.35), layout="constrained")
    for a, tau, lab in zip(ax, (D.CE_TAU, 0.52, 100.0), (r"a, $\tau=0.06$", r"b, $\tau=0.52$", r"c, $\tau=100$")):
        t, _ = s_terms(g, tau=tau)
        pi = np.exp(t - logsumexp(t))
        top = np.full((m, m), np.nan)
        top[g["j"], g["i"]] = np.log10(np.clip(pi, 1e-8, None))
        im = a.imshow(top, origin="lower", extent=(0, m, 0, m), cmap="Blues", vmin=-6, vmax=0)
        neff = 1 / np.sum(pi ** 2)
        if tau == D.CE_TAU:
            at = int(np.argmax(pi))
            a.plot(g["i"][at] + .5, g["j"][at] + .5, "o", ms=9, mfc="none", mec=ORANGE, mew=1.2, clip_on=False)
        a.set(xlabel="window start $a$", title=lab)
        a.text(.96, .06, rf"$n_{{\rm eff}}={neff:,.0f}$", transform=a.transAxes, ha="right", color=INK)
    ax[0].set_ylabel("window start $b$")
    fig.colorbar(im, ax=ax, shrink=.85, label=r"$\log_{10}\pi_{ab}$")
    fig.savefig(path)
    plt.close(fig)


def main():
    t = pair_table()
    fit0, pred0, r2_0 = linear_fit(t.u0.to_numpy(), t.qq.to_numpy(), t.lam.to_numpy())
    fit2, pred2, r2_2 = linear_fit(t.u2.to_numpy(), t.qq.to_numpy(), t.lam.to_numpy())
    fitf, _, _ = linear_fit(t.u0_full.to_numpy(), t.qq.to_numpy(), t.lam.to_numpy())
    tau2 = D.CE_TAU * pred2.std() / pred0.std()
    OUT.update({
        "ce.fit0.c0": fit0[0], "ce.fit0.alpha": fit0[1], "ce.fit0.beta": fit0[2], "ce.fit0.r2": r2_0,
        "ce.fit2.c0": fit2[0], "ce.fit2.alpha": fit2[1], "ce.fit2.beta": fit2[2], "ce.fit2.r2": r2_2,
        "ce.fitfull.c0": fitf[0], "ce.fitfull.alpha": fitf[1], "ce.fitfull.beta": fitf[2],
        "ce.fit0.ratio": fit0[1] / -fit0[2], "ce.fit2.ratio": fit2[1] / -fit2[2], "ce.tau2": tau2,
        "ce.fit0.err": max(abs(fit0[0] - D.CE_C0), abs(fit0[1] - D.CE_ALPHA), abs(fit0[2] - D.CE_BETA)),
        "ce.rank_u0_u2": spearmanr(t.u0, t.u2).statistic, "ce.pearson_u0_u2": pearsonr(t.u0, t.u2).statistic,
        "ce.u0.min": t.u0.min(), "ce.u0.max": t.u0.max(), "ce.u2.min": t.u2.min(), "ce.u2.max": t.u2.max(),
    })
    for a, b, key in (("E", "K", "EK"), ("F", "F", "FF"), ("S", "S", "SS"), ("K", "K", "KK"), ("P", "P", "PP"), ("R", "R", "RR")):
        row = t[(t.a == min(a, b)) & (t.b == max(a, b))].iloc[0]
        OUT[f"ce.u0.{key}"], OUT[f"ce.u2.{key}"] = row.u0, row.u2
    neutral = t[t.qq == 0]
    same = neutral.groupby("lam").u0.agg(["min", "max", "count"])
    OUT["ce.neutral_spread"] = (same["max"] - same["min"]).max()
    OUT["ce.residual_max"] = np.abs(t.u0 - pred0).max()
    OUT["ce.debye"] = 1 / KAPPA
    OUT["ce.well"] = EPS / KT
    OUT["ce.tau_match"] = -D.CE_BETA / (EPS / KT)
    OUT["ce.sharpen"] = OUT["ce.tau_match"] / D.CE_TAU

    OUT["ce.k_ends"], OUT["ce.k_mid"], OUT["ce.k_endloop"], OUT["ce.k_midloop"] = kernel(0., 1.), kernel(.25, .75), kernel(0., .1), kernel(.45, .55)
    xs = np.linspace(0, 1, 801)
    x, y = np.meshgrid(xs, xs)
    k = np.where(y > x, kernel(x, y), -1)
    at = np.unravel_index(np.argmax(k), k.shape)
    OUT["ce.k_max"], OUT["ce.k_max_x"], OUT["ce.k_max_y"] = k[at], x[at], y[at]
    for label, (u, v) in dict(a=(0, 1), b=(.25, .75), c=(0, .1), d=(.45, .55), e=(.1, .4)).items():
        n = 1500
        OUT[f"ce.disc.{label}"] = discrete_kernel(n, int(round(u * (n - 1))), int(round(v * (n - 1))))
        OUT[f"ce.cont.{label}"] = kernel(float(u), float(v))
    frac = fixman_fraction()
    OUT["ce.fixman_exact"] = str(frac)
    cc = conditional_check()
    OUT["ce.cond.measured"], OUT["ce.cond.se"], OUT["ce.cond.exact"] = cc["measured"], cc["se"], cc["exact"]

    p = pd.read_csv(ROOT / "data" / "proteins.csv")
    p = p[p.split == "train"].reset_index(drop=True)
    d = train_statistics(p, fit2, tau2)
    OUT["ce.repro_max"] = np.abs(d.ce - p.contact_energy).max()
    OUT["ce.n_train"] = len(p)
    OUT["ce.rank_ce_b2"] = spearmanr(d.ce, d.ce_b2).statistic
    OUT["ce.pearson_ce_b2"] = pearsonr(d.ce, d.ce_b2).statistic
    OUT["ce.rank_ce_lnN"] = spearmanr(d.ce, np.log(d.N)).statistic
    for wl, key in ((5, "5"), (9, "9"), (15, "15"), ("N/8", "N8")):
        m = d[f"S_{wl}"].notna()
        OUT[f"ce.top.{key}"] = d.loc[m, f"top_{wl}"].median()
        OUT[f"ce.neff.{key}"] = d.loc[m, f"neff_{wl}"].median()
        OUT[f"ce.npairs.{key}"] = d.loc[m, f"npairs_{wl}"].median()
        OUT[f"ce.sep.{key}"] = d.loc[m, f"sep_{wl}"].median()
        OUT[f"ce.k.{key}"] = d.loc[m, f"k_{wl}"].median()
        x_, y_ = d.loc[m, f"geom_{wl}"], d.loc[m, f"S_{wl}"]
        OUT[f"ce.geomsd.{key}"], OUT[f"ce.Ssd.{key}"] = x_.std(), y_.std()
        OUT[f"ce.rank_geom_N.{key}"] = spearmanr(x_, d.loc[m, "N"]).statistic

    examples = dict(diblock="E" * 50 + "K" * 50, twoblocks=("E" * 25 + "K" * 25) * 2, alternating="EK" * 50, polyK="K" * 100,
                    polyS="S" * 100, polyP="P" * 100)
    for name, seq in examples.items():
        q, lam = D.encode(seq)
        OUT[f"ce.ex.{name}"] = D.contact_energy(q, lam)
    i = int(np.argmin(np.abs(d.ce - d.ce.quantile(.95) + 0 * d.N) + 1e3 * (d.N < 120) + 1e3 * (d.N > 200)))
    OUT["ce.fig.id"], OUT["ce.fig.N"], OUT["ce.fig.ce"] = str(p.id[i]), int(p.N[i]), d.ce[i]

    figures = ROOT / "paper" / "figures"
    fig_geometry(figures / "ce_geometry.pdf")
    fig_pair(figures / "ce_pair.pdf", t, fit0, fit2)
    fig_selection(figures / "ce_selection.pdf", p.sequence[i], f"protein {p.id[i]}")

    lines = ["%% Generated by paper/make_contact_energy.py -- do not edit; rerun the script instead.", "\\makeatletter"]
    for key, v in OUT.items():
        if isinstance(v, str):
            text = v
        elif isinstance(v, (int, np.integer)):
            text = f"{int(v):,}".replace(",", "{,}")
        elif abs(v) >= 1000:
            text = f"{v:,.0f}".replace(",", "{,}")
        elif v != 0 and abs(v) < 1e-3:
            base, exponent = f"{v:.1e}".split("e")
            text = f"\\ensuremath{{{base}\\times10^{{{int(exponent)}}}}}"
        else:
            text = f"{v:.4g}".replace("-", "\\ensuremath{-}")
        lines.append(f"\\num@set{{{key}}}{{{text}}}{{{v}}}")
    lines.append("\\makeatother")
    (ROOT / "paper" / "contact_energy_numbers.tex").write_text("\n".join(lines) + "\n")
    for key, v in OUT.items():
        print(f"{key:24s} {v}")


if __name__ == "__main__":
    main()
