"""Primary published pre-DMS physical-chemistry scales for ThermoIDP.

All amino-acid scales are drawn strictly from pre-DMS experimental and
statistical-mechanics primary literature (1978-1999) plus CALVADOS-2 monomeric
IDP force-field parameters (2023) and TOP-IDP disorder propensities (2008).
Zero DMS training labels or amyloid-fitted empirical parameters are used.

References:
    1. Wimley, W. C., & White, S. H. (1996). Nat. Struct. Biol. 3(10):842-848.
       Water-to-POPC bilayer interface transfer free energies (dG_wif, kcal/mol).
    2. Wimley, W. C., Creamer, T. P., & White, S. H. (1996). Biochemistry 35(16):5109-5124;
       White, S. H., & Wimley, W. C. (1999). Annu. Rev. Biophys. Biomol. Struct. 28:319-365.
       Water-to-n-octanol whole-residue transfer free energies (dG_woct, kcal/mol).
    3. Kyte, J., & Doolittle, R. F. (1982). J. Mol. Biol. 157(1):105-132.
       Hydropathy index.
    4. Chou, P. Y., & Fasman, G. D. (1978). Adv. Enzymol. Relat. Areas Mol. Biol. 47:45-148.
       Globular PDB conformational parameters P_beta and P_alpha.
    5. Pace, C. N., & Scholtz, J. M. (1998). Biophys. J. 75(1):422-427.
       Experimental alpha-helix propensity scale (kcal/mol; Ala=0.00, Pro=3.16).
    6. Tesei, G., & Lindorff-Larsen, K. (2023). Open Res. Europe 2:94.
       CALVADOS-2 stickiness (lambda) and physiological pH 7.4 charge.
    7. Campen, A., et al. (2008). Protein Pept. Lett. 15(9):956-963.
       TOP-IDP amino-acid intrinsic disorder propensity scale.
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

RT_KCAL: float = 0.5921868  # R * 298 K in kcal/mol (8.3145 * 298 / 4184)
AA20: str = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX: Dict[str, int] = {aa: idx for idx, aa in enumerate(AA20)}
AROMATIC_SET = frozenset("FWY")
PRO_GLY_SET = frozenset("PG")

# Wimley, Creamer & White (1996, Biochemistry 35:5109; White Lab UC Irvine)
# Water -> n-octanol whole-residue transfer free energies (kcal/mol, pH 7.4)
WW_OCT: Dict[str, float] = {
    "A":  0.50, "R":  1.81, "N":  0.85, "D":  3.64, "C": -0.02,
    "Q":  0.77, "E":  3.63, "G":  1.15, "H":  0.11, "I": -1.12,
    "L": -1.25, "K":  2.80, "M": -0.67, "F": -1.71, "P":  0.14,
    "S":  0.46, "T":  0.25, "W": -2.09, "Y": -0.71, "V": -0.46,
}

# Wimley & White (1996, Nat. Struct. Biol. 3:842; White Lab UC Irvine)
# Water -> POPC bilayer interface transfer free energies (kcal/mol, pH 7.4)
WW_IF: Dict[str, float] = {
    "A":  0.17, "R":  0.81, "N":  0.42, "D":  1.23, "C": -0.24,
    "Q":  0.58, "E":  2.02, "G":  0.01, "H":  0.17, "I": -0.31,
    "L": -0.56, "K":  0.99, "M": -0.23, "F": -1.13, "P":  0.45,
    "S":  0.13, "T":  0.14, "W": -1.85, "Y": -0.94, "V":  0.07,
}

# Pace & Scholtz (1998, Biophys. J. 75:422)
# Experimental alpha-helix propensity (kcal/mol relative to Ala = 0.00)
PACE_HELIX: Dict[str, float] = {
    "A": 0.00, "R": 0.21, "N": 0.65, "D": 0.69, "C": 0.68,
    "Q": 0.39, "E": 0.40, "G": 1.00, "H": 0.61, "I": 0.41,
    "L": 0.21, "K": 0.26, "M": 0.24, "F": 0.54, "P": 3.16,
    "S": 0.50, "T": 0.66, "W": 0.49, "Y": 0.53, "V": 0.61,
}

# Chou & Fasman (1978, Adv. Enzymol. 47:45) conformational parameters
CF_BETA: Dict[str, float] = {
    "A": 0.83, "R": 0.93, "N": 0.89, "D": 0.54, "C": 1.19,
    "Q": 1.10, "E": 0.37, "G": 0.75, "H": 0.87, "I": 1.60,
    "L": 1.30, "K": 0.74, "M": 1.05, "F": 1.38, "P": 0.55,
    "S": 0.75, "T": 1.19, "W": 1.37, "Y": 1.47, "V": 1.70,
}

CF_ALPHA: Dict[str, float] = {
    "A": 1.42, "R": 0.98, "N": 0.67, "D": 1.01, "C": 0.70,
    "Q": 1.11, "E": 1.51, "G": 0.57, "H": 1.00, "I": 1.08,
    "L": 1.21, "K": 1.14, "M": 1.45, "F": 1.13, "P": 0.57,
    "S": 0.77, "T": 0.83, "W": 1.08, "Y": 0.69, "V": 1.06,
}

# Kyte & Doolittle (1982, J. Mol. Biol. 157:105) hydropathy index
KD_HYDRO: Dict[str, float] = {
    "A":  1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C":  2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I":  4.5,
    "L":  3.8, "K": -3.9, "M":  1.9, "F":  2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V":  4.2,
}

# CALVADOS-2 stickiness & charge at pH 7.4 (Tesei & Lindorff-Larsen 2023)
CALVADOS_LAM: Dict[str, float] = {
    "R": 0.730762476752, "D": 0.041604048061, "N": 0.425585900979,
    "E": 0.000693546096, "K": 0.179021173899, "H": 0.466366729056,
    "Q": 0.393431855106, "S": 0.462541681161, "C": 0.561543509914,
    "G": 0.705884373367, "T": 0.371316297627, "A": 0.274329796904,
    "M": 0.530848113434, "Y": 0.977461144934, "V": 0.208376960817,
    "W": 0.989376474037, "L": 0.644000500778, "I": 0.542362361067,
    "P": 0.359312657636, "F": 0.867235898206,
}

CALVADOS_Q: Dict[str, float] = {aa: 0.0 for aa in AA20}
CALVADOS_Q.update({
    "R": 1.0,
    "K": 1.0,
    "D": -1.0,
    "E": -1.0,
    "H": 1.0 / (1.0 + 10.0 ** (7.4 - 6.0)),
})

# Campen et al. (2008, Protein Pept. Lett. 15:956) TOP-IDP disorder propensity
TOP_IDP: Dict[str, float] = {
    "W": -0.884, "F": -0.697, "Y": -0.510, "I": -0.486, "M": -0.397,
    "L": -0.326, "V": -0.121, "N":  0.007, "C":  0.020, "T":  0.059,
    "A":  0.060, "G":  0.166, "R":  0.180, "D":  0.192, "H":  0.303,
    "Q":  0.318, "K":  0.586, "S":  0.341, "E":  0.736, "P":  0.987,
}

# Debye-Huckel in-register parallel cross-beta stacking unit
# (d_beta = 0.48 nm, l_B = 0.7155 nm, kappa = 1.274 nm^-1 at 298 K, 0.15 M NaCl)
U_STACK_KCAL: float = 2.0 * 0.7155 * RT_KCAL / 0.48 * math.exp(-1.274 * 0.48)

# Gouy-Chapman anionic membrane electrostatic stabilization per +1 charge (-25 mV)
G_MEM_ANIONIC_KCAL: float = -0.58

# Derived per-amino-acid tuples indexed by AA_TO_IDX (0..19)
def _tup(table: Dict[str, float]) -> Tuple[float, ...]:
    return tuple(float(table[aa]) for aa in AA20)


TUP_WW_OCT: Tuple[float, ...] = _tup(WW_OCT)
TUP_WW_SC: Tuple[float, ...] = tuple(v - WW_OCT["G"] for v in TUP_WW_OCT)
TUP_WW_IF: Tuple[float, ...] = _tup(WW_IF)
TUP_KD_HYDRO: Tuple[float, ...] = _tup(KD_HYDRO)
TUP_KD_KCAL: Tuple[float, ...] = tuple(-0.5 * v for v in TUP_KD_HYDRO)
TUP_KD_NORM: Tuple[float, ...] = tuple((v + 4.5) / 9.0 for v in TUP_KD_HYDRO)
TUP_IS_PRO: Tuple[float, ...] = tuple(1.0 if aa == "P" else 0.0 for aa in AA20)
TUP_IS_AROM: Tuple[float, ...] = tuple(1.0 if aa in AROMATIC_SET else 0.0 for aa in AA20)
TUP_IS_PRO_GLY: Tuple[float, ...] = tuple(1.0 if aa in PRO_GLY_SET else 0.0 for aa in AA20)
TUP_Q: Tuple[float, ...] = _tup(CALVADOS_Q)
TUP_ABS_Q: Tuple[float, ...] = tuple(abs(v) for v in TUP_Q)
TUP_LAM: Tuple[float, ...] = _tup(CALVADOS_LAM)
TUP_TOP_IDP: Tuple[float, ...] = _tup(TOP_IDP)
TUP_CF_BETA: Tuple[float, ...] = _tup(CF_BETA)
TUP_CF_ALPHA: Tuple[float, ...] = _tup(CF_ALPHA)
TUP_PACE_HELIX: Tuple[float, ...] = _tup(PACE_HELIX)

TUP_DG_BETA_CF: Tuple[float, ...] = tuple(-RT_KCAL * math.log(b) for b in TUP_CF_BETA)
TUP_DG_BETA: Tuple[float, ...] = tuple(
    -RT_KCAL * math.log(b) + 3.16 * p for b, p in zip(TUP_CF_BETA, TUP_IS_PRO)
)
TUP_DG_BA: Tuple[float, ...] = tuple(
    -RT_KCAL * math.log(b / a) + 3.16 * p
    for b, a, p in zip(TUP_CF_BETA, TUP_CF_ALPHA, TUP_IS_PRO)
)
TUP_DG_HELIX_ABS: Tuple[float, ...] = tuple(v - 0.40 for v in TUP_PACE_HELIX)
