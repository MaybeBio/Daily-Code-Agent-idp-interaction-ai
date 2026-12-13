"""Needleman-Wunsch global alignment of every protein pair, to check for homology.

Scoring follows EMBOSS needle's defaults:
  BLOSUM62, gap open 10, gap extend 0.5 (a gap of length L costs 10 + 0.5(L-1)),
  end gaps free, so a short protein is not punished for overhanging a long one.
Affine gaps use Gotoh's three states: M (residue-residue), X (residue of a vs gap),
Y (gap vs residue of b).

For each pair it reports
  score     raw alignment score
  identity  identical aligned positions / length of the shorter sequence
  z         (score - mean of shuffled scores) / sd of shuffled scores, where b is
            shuffled N times. Shuffling keeps b's amino-acid composition, so z asks
            whether the ORDER of residues matches better than composition alone would.
            This matters for low-complexity IDPs, whose composition alone can give
            high identity without any shared ancestry.
  p_emp     fraction of shuffles scoring >= the real score

Usage
  python scripts/needleman_wunsch.py                  # all pairs in Data/sequences.fasta
  python scripts/needleman_wunsch.py --shuffles 1000
"""
import argparse
import itertools
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]

AA = "ARNDCQEGHILKMFPSTWYV"
BLOSUM62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""
BLOSUM62 = np.array([[float(x) for x in r.split()] for r in BLOSUM62_ROWS.strip().splitlines()])
IDX = {a: i for i, a in enumerate(AA)}
NEG = -1e9


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        elif line:
            seqs[name] += line
    return seqs


def encode(seq):
    return np.array([IDX[c] for c in seq])


def align(a, b, gap_open=10.0, gap_ext=0.5):
    """Full Gotoh DP with traceback. Returns score, aligned strings, identities."""
    n, m = len(a), len(b)
    S = BLOSUM62[encode(a)][:, encode(b)]
    M = np.full((n + 1, m + 1), NEG); X = np.full((n + 1, m + 1), NEG); Y = np.full((n + 1, m + 1), NEG)
    pM = np.zeros((n + 1, m + 1), int); pX = np.zeros((n + 1, m + 1), int); pY = np.zeros((n + 1, m + 1), int)
    M[0, 0] = 0.0
    X[1:, 0] = 0.0          # free leading gaps
    Y[0, 1:] = 0.0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            c = (M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1])
            k = int(np.argmax(c)); M[i, j] = S[i - 1, j - 1] + c[k]; pM[i, j] = k
            c = (M[i - 1, j] - gap_open, X[i - 1, j] - gap_ext, Y[i - 1, j] - gap_open)
            k = int(np.argmax(c)); X[i, j] = c[k]; pX[i, j] = k
            c = (M[i, j - 1] - gap_open, X[i, j - 1] - gap_open, Y[i, j - 1] - gap_ext)
            k = int(np.argmax(c)); Y[i, j] = c[k]; pY[i, j] = k

    # free trailing gaps: best cell anywhere on the last row or last column
    best, end = NEG, None
    for i, j in [(n, j) for j in range(m + 1)] + [(i, m) for i in range(n + 1)]:
        for s, T in enumerate((M, X, Y)):
            if T[i, j] > best:
                best, end = T[i, j], (i, j, s)

    i, j, s = end
    # Alignment is built back to front and reversed at the end.
    # Free trailing overhang: whatever lies past the end cell in b (end on last row) or a (last column).
    top, bot = [], []
    for k in range(m - 1, j - 1, -1):
        top.append("-"); bot.append(b[k])
    for k in range(n - 1, i - 1, -1):
        top.append(a[k]); bot.append("-")
    ident = 0
    while i > 0 and j > 0:
        if s == 0:
            ident += a[i - 1] == b[j - 1]
            top.append(a[i - 1]); bot.append(b[j - 1]); s = pM[i, j]; i, j = i - 1, j - 1
        elif s == 1:
            top.append(a[i - 1]); bot.append("-"); s = pX[i, j]; i -= 1
        else:
            top.append("-"); bot.append(b[j - 1]); s = pY[i, j]; j -= 1
    while i > 0:
        top.append(a[i - 1]); bot.append("-"); i -= 1
    while j > 0:
        top.append("-"); bot.append(b[j - 1]); j -= 1
    return best, "".join(reversed(top)), "".join(reversed(bot)), ident


def score_only(ia, ib, gap_open=10.0, gap_ext=0.5):
    """Same recurrences as align(), vectorised along each row (no traceback).

    Within a row, Y[j] = max(H[j-1] - open, Y[j-1] - ext) with H = max(M, X), which
    unrolls to Y[j] = max_{k<j}(H[k] + k*ext) - open - (j-1)*ext: a prefix maximum.
    """
    n, m = len(ia), len(ib)
    S = BLOSUM62[ia][:, ib]
    jj = np.arange(m + 1, dtype=float)
    M = np.full(m + 1, NEG); X = np.full(m + 1, NEG); Y = np.full(m + 1, 0.0)
    M[0] = 0.0; Y[0] = NEG
    edge = NEG                                   # best over the last column
    for i in range(1, n + 1):
        Mn = np.full(m + 1, NEG); Xn = np.full(m + 1, NEG)
        Mn[1:] = S[i - 1] + np.maximum(np.maximum(M[:-1], X[:-1]), Y[:-1])
        Xn[1:] = np.maximum(np.maximum(M[1:] - gap_open, X[1:] - gap_ext), Y[1:] - gap_open)
        Xn[0] = 0.0
        H = np.maximum(Mn, Xn)
        P = np.maximum.accumulate(H + jj * gap_ext)
        Yn = np.full(m + 1, NEG)
        Yn[1:] = P[:-1] - gap_open - (jj[1:] - 1) * gap_ext
        M, X, Y = Mn, Xn, Yn
        edge = max(edge, M[m], X[m], Y[m])
    return max(edge, M.max(), X.max(), Y.max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", default=str(ROOT / "Data" / "sequences.fasta"))
    ap.add_argument("--shuffles", type=int, default=500)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--gap-open", type=float, default=10.0)
    ap.add_argument("--gap-ext", type=float, default=0.5)
    ap.add_argument("--out", default=str(ROOT / "Data" / "Homology"))
    a = ap.parse_args()

    seqs = read_fasta(a.fasta)
    names = list(seqs)
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    rows, aln_txt = [], []
    for p, q in itertools.combinations(names, 2):
        sa, sb = seqs[p], seqs[q]
        score, ta, tb, ident = align(sa, sb, a.gap_open, a.gap_ext)
        ia, ib = encode(sa), encode(sb)
        assert abs(score - score_only(ia, ib, a.gap_open, a.gap_ext)) < 1e-6, (p, q)
        shuf = np.array([score_only(ia, rng.permutation(ib), a.gap_open, a.gap_ext) for _ in range(a.shuffles)])
        z = (score - shuf.mean()) / shuf.std(ddof=1)
        rows.append(dict(a=p, b=q, len_a=len(sa), len_b=len(sb), score=score,
                         identity=ident / min(len(sa), len(sb)), identical=ident,
                         shuffle_mean=shuf.mean(), shuffle_sd=shuf.std(ddof=1), z=z,
                         p_emp=(np.sum(shuf >= score) + 1) / (a.shuffles + 1)))
        mid = "".join("|" if x == y and x != "-" else ("." if x != "-" and y != "-" else " ") for x, y in zip(ta, tb))
        aln_txt.append(f"## {p} vs {q}  score {score:.1f}  identity {ident}/{min(len(sa), len(sb))}  z {z:.1f}\n"
                       + "\n".join(f"{p[:6]:>6} {ta[k:k + 70]}\n{'':6} {mid[k:k + 70]}\n{q[:6]:>6} {tb[k:k + 70]}\n"
                                   for k in range(0, len(ta), 70)))

    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(out / "nw_pairs.csv", index=False)
    (out / "nw_alignments.txt").write_text("\n".join(aln_txt))

    def square(col, fmt):
        t = pd.DataFrame("", index=names, columns=names)
        for r in rows:
            t.loc[r["a"], r["b"]] = t.loc[r["b"], r["a"]] = fmt(r[col])
        for nme in names:
            t.loc[nme, nme] = "-"
        return t

    print(f"BLOSUM62, open {a.gap_open}, extend {a.gap_ext}, free end gaps, {a.shuffles} shuffles\n")
    print("% identity (identical aligned positions / shorter length)")
    print(square("identity", lambda v: f"{100 * v:.0f}").to_string(), "\n")
    print("z-score vs composition-preserving shuffles")
    print(square("z", lambda v: f"{v:.1f}").to_string(), "\n")
    print(df.sort_values("z", ascending=False)[["a", "b", "score", "identity", "z", "p_emp"]]
          .round({"score": 1, "identity": 3, "z": 2, "p_emp": 4}).to_string(index=False))


if __name__ == "__main__":
    main()
