"""Palette checks used for the figure colours: OKLab lightness band, chroma floor, pairwise
colour-vision-deficiency separation (Machado et al. 2009 protan/deutan/tritan matrices),
normal-vision separation and contrast against the surface.

    python validate_palette.py "#hex1,#hex2,..." [all|adjacent]
"""
import math, sys, itertools
BAND = {"light": (0.43, 0.77)}; CHROMA_FLOOR = 0.10; CVD_TARGET, CVD_FLOOR = 8.0, 6.0
NORMAL_FLOOR = 15.0; CONTRAST_MIN = 3.0
MACHADO = {"protan": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
           "deutan": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]],
           "tritan": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]]}
s2lin = lambda c: c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
lin = lambda h: [s2lin(int(h.lstrip("#")[i:i+2], 16) / 255) for i in (0, 2, 4)]
def rel(h): r, g, b = lin(h); return 0.2126*r + 0.7152*g + 0.0722*b
def contrast(a, b): hi, lo = sorted([rel(a), rel(b)], reverse=True); return (hi + .05) / (lo + .05)
def oklab_lin(c):
    r, g, b = c
    l = (0.4122214708*r + 0.5363325363*g + 0.0514459929*b) ** (1/3)
    m = (0.2119034982*r + 0.6806995451*g + 0.1073969566*b) ** (1/3)
    s = (0.0883024619*r + 0.2817188376*g + 0.6299787005*b) ** (1/3)
    return (0.2104542553*l + 0.7936177850*m - 0.0040720468*s, 1.9779984951*l - 2.4285922050*m + 0.4505937099*s,
            0.0259040371*l + 0.7827717662*m - 0.8086757660*s)
def sim(h, k):
    r, g, b = lin(h); M = MACHADO[k]; cl = lambda x: max(0, min(1, x))
    return [cl(M[i][0]*r + M[i][1]*g + M[i][2]*b) for i in range(3)]
def dE(a, b, k=None):
    A = oklab_lin(sim(a, k) if k else lin(a)); B = oklab_lin(sim(b, k) if k else lin(b))
    return 100 * math.dist(A, B)
def validate(pal, surface="#ffffff", pairs="all"):
    lo, hi = BAND["light"]; out = []
    L = {c: oklab_lin(lin(c)) for c in pal}
    off = [(c, round(L[c][0], 3)) for c in pal if not lo <= L[c][0] <= hi]
    out.append(("Lightness band", "PASS" if not off else "FAIL", off or f"all in {lo}-{hi}"))
    lowc = [(c, round(math.hypot(*L[c][1:]), 3)) for c in pal if math.hypot(*L[c][1:]) < CHROMA_FLOOR]
    out.append(("Chroma floor", "PASS" if not lowc else "FAIL", lowc or f"all >= {CHROMA_FLOOR}"))
    pl = list(itertools.combinations(range(len(pal)), 2)) if pairs == "all" else [(i, i+1) for i in range(len(pal)-1)]
    w = min((dE(pal[i], pal[j], k), k, pal[i], pal[j]) for k in ("protan", "deutan") for i, j in pl)
    st = "PASS" if w[0] >= CVD_TARGET else "WARN (needs secondary encoding)" if w[0] >= CVD_FLOOR else "FAIL"
    out.append(("CVD separation", st, f"worst {w[2]}<->{w[3]} dE {w[0]:.1f} ({w[1]})"))
    n = min((dE(pal[i], pal[j]), pal[i], pal[j]) for i, j in pl)
    out.append(("Normal-vision floor", "PASS" if n[0] >= NORMAL_FLOOR else "FAIL", f"worst {n[1]}<->{n[2]} dE {n[0]:.1f}"))
    lowct = [(c, round(contrast(c, surface), 2)) for c in pal if contrast(c, surface) < CONTRAST_MIN]
    out.append(("Contrast vs surface", "PASS" if not lowct else "WARN (needs visible labels)", lowct or "all >= 3:1"))
    return out
if __name__ == "__main__":
    pal = sys.argv[1].split(","); pairs = sys.argv[2] if len(sys.argv) > 2 else "all"
    print(f"Palette ({pairs} pairs, white surface): {pal}")
    for name, st, det in validate(pal, pairs=pairs): print(f"  {st:32s} {name:20s} {det}")
