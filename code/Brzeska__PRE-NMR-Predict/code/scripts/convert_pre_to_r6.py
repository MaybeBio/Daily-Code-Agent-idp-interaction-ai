"""Convert experimental PRE data (Gamma2 rates or Ipara/Idia ratios) to <r^-6>.

Pipeline
  1. Intensity ratio -> Gamma2 (HSQC: INEPT decay x detection line broadening)
         I = R2 exp(-Gamma2 t) / (R2 + Gamma2)
     inverted with the Lambert W function:
         Gamma2 = W(R2 t exp(R2 t) / I) / t - R2
  2. Gamma2 -> <r^-6> (Solomon-Bloembergen, Battiste & Wagner 2000)
         Gamma2 = K <r^-6> [4 tau_c + 3 tau_c / (1 + wH^2 tau_c^2)]

Usage
  python scripts/convert_pre_to_r6.py                 # defaults below
  python scripts/convert_pre_to_r6.py --tau-c-ns 5    # try another tau_c
"""
import argparse
import pathlib

import numpy as np
import pandas as pd
from scipy.special import lambertw

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "Data"

# Physical constants (SI)
MU0_4PI = 1e-7            # T m / A
GAMMA_H = 2.6752218744e8  # rad s^-1 T^-1
G_E = 2.0023              # free-electron g (nitroxide ~2.006; difference ~0.3% in K)
MU_B = 9.2740100783e-24   # J / T
S = 0.5                   # nitroxide electron spin

# K = (1/15) (mu0/4pi)^2 gammaH^2 g^2 muB^2 S(S+1), converted m^6 -> A^6
K_SI = (1 / 15) * MU0_4PI**2 * GAMMA_H**2 * G_E**2 * MU_B**2 * S * (S + 1)  # m^6 s^-2
K_A6 = K_SI * 1e60                                                          # A^6 s^-2

# Datasets kept for the seven-protein set (FUS12E, ACBP, Abeta40, PaaA2 excluded)
DATASETS = [
    ("Tesei2021", "OPN"), ("Tesei2021", "FUS"), ("Tesei2021", "Sic1"),
    ("Tesei2021", "aSyn"), ("Tesei2021", "A2"),
    ("Robustelli2018", "aSyn"), ("Robustelli2018", "ACTR"), ("Robustelli2018", "drkN"),
]
DEFAULT_FIELD_MHZ = 800.0   # used where the source field is unknown (affects result <1%)

# Spin-label sites dropped because the same experiment is already in another dataset (checked 2026-12-08):
# Robustelli aSyn sites 24, 42, 62, 87, 103 are the Tesei aSyn measurements again (same residues, ratios agree to
# ~0.005, Pearson r 0.99-1.00; Robustelli's are rounded to 2 decimals). Tesei's copy (6 decimals) is kept.
DUPLICATE_SITES = {("Robustelli2018", "aSyn"): {24, 42, 62, 87, 103}}


def ratio_to_gamma2(I, r2, t):
    """Invert I = r2 exp(-G t)/(r2 + G) for G. Ratios >= 1 map to G = 0."""
    I = np.asarray(I, dtype=float)
    G = np.full(I.shape, np.nan)
    ok = I > 0
    clip = ok & (I >= 1)
    mid = ok & (I < 1)
    G[clip] = 0.0
    arg = r2 * t * np.exp(r2 * t) / I[mid]
    G[mid] = lambertw(arg, 0).real / t - r2
    return G


def gamma2_err_from_ratio(I, sI, G, r2, t):
    """Propagate sigma_I to sigma_Gamma2: |dI/dG| = I (t + 1/(r2 + G))."""
    return sI / (I * (t + 1.0 / (r2 + G)))


def spectral_term(tau_c, field_mhz):
    wH = 2 * np.pi * field_mhz * 1e6
    return 4 * tau_c + 3 * tau_c / (1 + (wH * tau_c) ** 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tau-c-ns", type=float, default=4.0, help="one tau_c for every dataset (ns)")
    ap.add_argument("--r2-dia", type=float, default=10.0, help="diamagnetic 1H R2 for ratio data (s^-1)")
    ap.add_argument("--inept-ms", type=float, default=10.0, help="total INEPT time for ratio data (ms)")
    ap.add_argument("--low-ratio", type=float, default=0.05, help="flag ratios below this")
    ap.add_argument("--out", default=str(DATA / "Converted"))
    a = ap.parse_args()

    tau_c, r2, t = a.tau_c_ns * 1e-9, a.r2_dia, a.inept_ms * 1e-3
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    rows, params = [], []
    for source, protein in DATASETS:
        meta = pd.read_csv(DATA / source / "metadata.csv").set_index("protein").loc[protein]
        df = pd.read_csv(DATA / source / f"{protein}_expPREs.csv")
        is_ratio = "ratio" in str(meta["observable"]).lower()
        field = float(meta["proton_freq_MHz"]) if "proton_freq_MHz" in meta.index else DEFAULT_FIELD_MHZ
        field_src = "source metadata" if "proton_freq_MHz" in meta.index else "assumed default"
        J = spectral_term(tau_c, field)
        sites = [int(c[1:-6]) for c in df.columns if c.startswith("L") and c.endswith("_value")]
        dup = DUPLICATE_SITES.get((source, protein), set())
        if dup:
            assert dup <= set(sites), (source, protein, dup - set(sites))
            sites = [s for s in sites if s not in dup]
            print(f"{source} {protein}: dropped duplicate sites {sorted(dup)} (same experiment as another dataset)")

        for s in sites:
            v = df[f"L{s}_value"].to_numpy(float)
            e = df[f"L{s}_error"].to_numpy(float) if f"L{s}_error" in df else np.full(v.shape, np.nan)
            keep = ~np.isnan(v)
            res = df["residue"].to_numpy()[keep]
            aa = df["aa"].to_numpy()[keep] if "aa" in df else np.full(keep.sum(), "")
            v, e = v[keep], e[keep]

            flags = np.full(v.shape, "", dtype=object)
            if is_ratio:
                G = ratio_to_gamma2(v, r2, t)
                sG = gamma2_err_from_ratio(v, e, np.where(np.isnan(G), 0, G), r2, t)
                flags[v >= 1] = "ratio>=1 (Gamma2 set to 0)"
                flags[(v > 0) & (v < a.low_ratio)] = f"ratio<{a.low_ratio} (Gamma2 poorly constrained)"
                flags[v <= 0] = "ratio<=0 (not convertible)"
            else:
                G, sG = v.copy(), e.copy()
                flags[G <= 0] = "Gamma2<=0"
                G = np.where(G < 0, 0.0, G)

            r6 = G / (K_A6 * J)
            sr6 = sG / (K_A6 * J)
            with np.errstate(divide="ignore"):
                reff = np.where(r6 > 0, r6 ** (-1 / 6), np.nan)

            rows.append(pd.DataFrame({
                "source": source, "protein": protein, "site": s, "residue": res, "aa": aa,
                "observable": "ratio" if is_ratio else "Gamma2",
                "value_raw": v, "error_raw": e,
                "gamma2_s-1": G, "gamma2_err_s-1": sG,
                "r6_A-6": r6, "r6_err_A-6": sr6, "r_eff_A": reff,
                "flag": flags,
            }))

        params.append({
            "source": source, "protein": protein, "observable": "ratio" if is_ratio else "Gamma2",
            "temp_K": meta.get("temp_K", np.nan), "field_MHz": field, "field_source": field_src,
            "tau_c_ns": a.tau_c_ns, "r2_dia_s-1": r2 if is_ratio else np.nan,
            "inept_ms": a.inept_ms if is_ratio else np.nan,
            "spectral_term_ns": J * 1e9, "K_A6_s-2": K_A6,
        })

    long = pd.concat(rows, ignore_index=True)
    long.to_csv(out / "pre_r6_long.csv", index=False)
    pd.DataFrame(params).to_csv(out / "parameters.csv", index=False)
    print(f"K = {K_A6:.4e} A^6 s^-2 ({K_SI * 1e12:.4e} cm^6 s^-2)")
    print(f"wrote {len(long)} rows -> {out / 'pre_r6_long.csv'}")


if __name__ == "__main__":
    main()
