"""Core zero-dependency ThermoIDP statistical-mechanical scoring engine.

Implements the exact O(L) wild-type precomputation + O(m*k + m^2) incremental
variant update for ThermoIDP (`ZS_Additive`, `ZS_2Macro`, `ZS_3Macro`, and
optional CALVADOS-2 `ZS_3Macro_CG`), guaranteeing < 1e-12 numerical parity with
full-sequence O(L^2) evaluation.

Runs with ZERO required third-party dependencies (pure Python standard library).
Automatically accelerates large variant batches when NumPy is installed.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
import gzip
import math
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from .fusion import fuse_af2_gated, fuse_plm_scores
from .scales import (
    AA20,
    AA_TO_IDX,
    G_MEM_ANIONIC_KCAL,
    RT_KCAL,
    TUP_ABS_Q,
    TUP_DG_BA,
    TUP_DG_BETA,
    TUP_DG_BETA_CF,
    TUP_DG_HELIX_ABS,
    TUP_IS_AROM,
    TUP_IS_PRO,
    TUP_IS_PRO_GLY,
    TUP_KD_KCAL,
    TUP_KD_NORM,
    TUP_LAM,
    TUP_PACE_HELIX,
    TUP_Q,
    TUP_TOP_IDP,
    TUP_WW_IF,
    TUP_WW_OCT,
    TUP_WW_SC,
    U_STACK_KCAL,
)

try:
    from ._numpy_backend import NumpyEngine as _NumpyEngine  # type: ignore

    HAS_NUMPY: bool = True
except Exception:
    _NumpyEngine = None  # type: ignore[assignment]
    HAS_NUMPY = False

try:
    import thermoidp_rs as _thermoidp_rs  # type: ignore[import-not-found]

    HAS_RUST: bool = True
except ImportError:
    _thermoidp_rs = None  # type: ignore[assignment]
    HAS_RUST = False


_MODE_ALIASES: Dict[str, str] = {
    "zs_additive": "zs_additive",
    "additive": "zs_additive",
    "zs_2macro": "zs_2macro",
    "2macro": "zs_2macro",
    "zs_3macro": "zs_3macro",
    "zs_3macro_seq": "zs_3macro",
    "3macro": "zs_3macro",
    "3macro_seq": "zs_3macro",
    "zs_3macro_cg": "zs_3macro_cg",
    "3macro_cg": "zs_3macro_cg",
}

MutationInput = Union[str, Sequence[Tuple[int, str]]]


@dataclass(frozen=True)
class WTMacrostateSummary:
    """Wild-type equilibrium macrostate potentials and Boltzmann weights."""

    phi_dry_beta: float
    phi_int_beta: float
    phi_mix_beta: float
    phi_amph_alpha: float
    neg_g_core_elec: float
    p_dry_wt: float
    p_int_wt: float
    p_amph_wt: float
    p_beta_wt: float

    def to_dict(self) -> Dict[str, float]:
        return {
            "phi_dry_beta": self.phi_dry_beta,
            "phi_int_beta": self.phi_int_beta,
            "phi_mix_beta": self.phi_mix_beta,
            "phi_amph_alpha": self.phi_amph_alpha,
            "neg_g_core_elec": self.neg_g_core_elec,
            "P_dry_wt": self.p_dry_wt,
            "P_int_wt": self.p_int_wt,
            "P_amph_wt": self.p_amph_wt,
            "P_beta_wt": self.p_beta_wt,
        }


@dataclass(frozen=True)
class BiophysicalBreakdown:
    """Exact thermodynamic channel & physical-chemistry scale breakdown (kcal/mol).

    Channel fields (`d_phi_*`, `d_neg_core_elec`) are exact grand-canonical free
    energy shifts; in `zs_additive` mode:
        `score == d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec`.

    Local residue-scale fields are exact sums of the underlying published
    physical-chemistry tables across substituted sites (negative kcal/mol favors
    burial or secondary-structure stability; positive `d_phi_*` favors assembly):
        `0.5 * (hydropathy_kd_kcal + octanol_transfer_kcal) + beta_propensity_kcal
         + proline_penalty_kcal + charge_stack_kcal == sum(delta g_mix_b)`
        `interface_transfer_kcal + helix_propensity_kcal == sum(delta g_hel_a)`
    """

    d_phi_dry_beta: float
    d_phi_int_beta: float
    d_phi_mix_beta: float
    d_phi_amph_alpha: float
    d_neg_core_elec: float
    d_f_3macro: float
    hydropathy_kd_kcal: float
    octanol_transfer_kcal: float
    interface_transfer_kcal: float
    beta_propensity_kcal: float
    helix_propensity_kcal: float
    proline_penalty_kcal: float
    charge_stack_kcal: float
    delta_charge: float
    delta_aromatic: int
    delta_proline_glycine: int

    def to_dict(self) -> Dict[str, Union[float, int]]:
        return {
            "d_phi_dry_beta": self.d_phi_dry_beta,
            "d_phi_int_beta": self.d_phi_int_beta,
            "d_phi_mix_beta": self.d_phi_mix_beta,
            "d_phi_amph_alpha": self.d_phi_amph_alpha,
            "d_neg_core_elec": self.d_neg_core_elec,
            "d_f_3macro": self.d_f_3macro,
            "hydropathy_kd_kcal": self.hydropathy_kd_kcal,
            "octanol_transfer_kcal": self.octanol_transfer_kcal,
            "interface_transfer_kcal": self.interface_transfer_kcal,
            "beta_propensity_kcal": self.beta_propensity_kcal,
            "helix_propensity_kcal": self.helix_propensity_kcal,
            "proline_penalty_kcal": self.proline_penalty_kcal,
            "charge_stack_kcal": self.charge_stack_kcal,
            "delta_charge": self.delta_charge,
            "delta_aromatic": self.delta_aromatic,
            "delta_proline_glycine": self.delta_proline_glycine,
        }


@dataclass(frozen=True)
class MutationScore:
    """Zero-shot ThermoIDP score and biophysical decomposition for one variant."""

    mutant: str
    score: float
    mode: str
    n_mutations: int
    d_phi_mix_beta: float
    d_phi_amph_alpha: float
    d_neg_core_elec: float
    d_phi_dry_beta: float
    d_phi_int_beta: float
    d_f_3macro: float
    breakdown: BiophysicalBreakdown
    mutated_sequence: Optional[str] = None

    def to_dict(self, *, flatten_breakdown: bool = False) -> Dict[str, Any]:
        out: Dict[str, Any] = {
            "mutant": self.mutant,
            "score": self.score,
            "mode": self.mode,
            "n_mutations": self.n_mutations,
            "d_phi_mix_beta": self.d_phi_mix_beta,
            "d_phi_amph_alpha": self.d_phi_amph_alpha,
            "d_neg_core_elec": self.d_neg_core_elec,
            "d_phi_dry_beta": self.d_phi_dry_beta,
            "d_phi_int_beta": self.d_phi_int_beta,
            "d_f_3macro": self.d_f_3macro,
        }
        if self.mutated_sequence is not None:
            out["mutated_sequence"] = self.mutated_sequence
        if flatten_breakdown:
            out.update(self.breakdown.to_dict())
        else:
            out["breakdown"] = self.breakdown.to_dict()
        return out


def _softplus_scalar(x: float) -> float:
    if x > 30.0:
        return x
    if x < -50.0:
        return math.log1p(math.exp(-50.0))
    return math.log1p(math.exp(x))


def _lse2(a: float, b: float, temp: float) -> float:
    mx = a if a >= b else b
    return mx + temp * math.log(math.exp((a - mx) / temp) + math.exp((b - mx) / temp))


def _lse3(a: float, b: float, c: float, temp: float) -> float:
    mx = a if a >= b else b
    if c > mx:
        mx = c
    return mx + temp * math.log(
        math.exp((a - mx) / temp) + math.exp((b - mx) / temp) + math.exp((c - mx) / temp)
    )


def _exp_sweep_1d_pure(v: Sequence[float], a: float) -> Tuple[List[float], List[float]]:
    L = len(v)
    f = [0.0] * L
    b = [0.0] * L
    val = 0.0
    for i in range(L):
        val = v[i] + a * val
        f[i] = val
    val = 0.0
    for i in range(L - 1, -1, -1):
        val = v[i] + a * val
        b[i] = val
    return f, b


def clean_sequence(seq: str) -> str:
    """Strip whitespace and FASTA header lines (if present) and validate 20 canonical AAs."""
    lines = [ln.strip() for ln in seq.strip().splitlines() if ln.strip() and not ln.strip().startswith(">")]
    cleaned = "".join(lines).replace(" ", "").upper()
    if not cleaned:
        raise ValueError("Sequence is empty.")
    invalid = sorted({c for c in cleaned if c not in AA_TO_IDX})
    if invalid:
        raise ValueError(
            f"Sequence contains non-canonical amino acid symbol(s): {', '.join(invalid)}. "
            f"Expected 20 standard amino acids ({AA20})."
        )
    return cleaned


def seq_to_idx(seq: str) -> List[int]:
    """Convert a validated amino-acid sequence into integer indices in [0, 19]."""
    cleaned = clean_sequence(seq)
    return [AA_TO_IDX[c] for c in cleaned]


def parse_mutant_string(
    mutant: str,
    offset: int = 1,
    wt_seq: Optional[str] = None,
    validate_wt: bool = True,
) -> List[Tuple[int, str]]:
    """Parse a mutant specification (e.g. 'E22G' or 'E22G:D23N') into 0-based [(pos, to_aa), ...].

    Supports 'WT' or '' (returns empty list) and ':' or '+' multi-mutant delimiters.
    """
    raw = mutant.strip()
    if not raw or raw.upper() == "WT":
        return []

    tokens = [tok.strip() for tok in raw.replace("+", ":").split(":") if tok.strip()]
    parsed: List[Tuple[int, str]] = []
    seen_pos: Dict[int, str] = {}
    wt_upper = clean_sequence(wt_seq) if wt_seq is not None else None

    for tok in tokens:
        if len(tok) < 3:
            raise ValueError(f"Malformed mutation token {tok!r} in {mutant!r}; expected format like 'E22G'.")
        from_aa = tok[0].upper()
        to_aa = tok[-1].upper()
        pos_str = tok[1:-1]
        try:
            pos_num = int(pos_str)
        except ValueError as exc:
            raise ValueError(f"Invalid residue position {pos_str!r} in mutation {tok!r}.") from exc

        if to_aa not in AA_TO_IDX:
            raise ValueError(f"Invalid target amino acid {to_aa!r} in mutation {tok!r}.")
        pos = pos_num - offset
        if pos < 0:
            raise ValueError(
                f"Mutation {tok!r} maps to negative 0-based position {pos} with offset={offset}."
            )
        if wt_upper is not None:
            if pos >= len(wt_upper):
                raise ValueError(
                    f"Mutation {tok!r} (0-based pos {pos}) out of range for sequence of length {len(wt_upper)} "
                    f"(offset={offset})."
                )
            if validate_wt and from_aa != wt_upper[pos]:
                raise ValueError(
                    f"WT residue mismatch for {tok!r}: expected {wt_upper[pos]!r} at position {pos_num} "
                    f"(0-based index {pos}, offset={offset}), got {from_aa!r}."
                )
        if pos in seen_pos:
            raise ValueError(f"Duplicate position {pos_num} in multi-mutant {mutant!r}.")
        seen_pos[pos] = to_aa
        parsed.append((pos, to_aa))

    return parsed


def format_mutant_string(
    wt_seq: str,
    subs: Sequence[Tuple[int, str]],
    offset: int = 1,
) -> str:
    """Format 0-based [(pos, to_aa), ...] into canonical 'E22G:D23N' notation."""
    if not subs:
        return "WT"
    return ":".join(f"{wt_seq[p]}{p + offset}{aa}" for p, aa in subs)


def apply_mutation(
    wt_seq: str,
    mutant: MutationInput,
    offset: int = 1,
    validate_wt: bool = True,
) -> str:
    """Apply a mutation string or 0-based substitution list to `wt_seq`."""
    cleaned = clean_sequence(wt_seq)
    subs = (
        parse_mutant_string(mutant, offset=offset, wt_seq=cleaned, validate_wt=validate_wt)
        if isinstance(mutant, str)
        else [(int(p), str(aa).upper()) for p, aa in mutant]
    )
    chars = list(cleaned)
    for pos, aa in subs:
        if pos < 0 or pos >= len(chars):
            raise ValueError(f"Position {pos} out of bounds for sequence of length {len(chars)}.")
        if aa not in AA_TO_IDX:
            raise ValueError(f"Invalid amino acid {aa!r}.")
        chars[pos] = aa
    return "".join(chars)


def compute_disorder_descriptors(seq: str) -> Dict[str, float]:
    """Compute zero-shot sequence-only intrinsic disorder descriptors (pure stdlib).

    Includes Uversky (2000) charge-hydropathy boundary distance (`uversky_ch_dist > 0`
    indicates natively disordered side), Campen et al. (2008) TOP-IDP mean propensity,
    FCR, NCPR, CALVADOS-2 stickiness, order/disorder-promoting fractions, and Shannon entropy.
    """
    cleaned = clean_sequence(seq)
    idx = [AA_TO_IDX[c] for c in cleaned]
    L = len(idx)

    mean_h = sum(TUP_KD_NORM[i] for i in idx) / L
    ncpr = sum(TUP_Q[i] for i in idx) / L
    abs_r = abs(ncpr)
    uversky_dist = (abs_r + 1.151) / 2.785 - mean_h
    fcr = sum(TUP_ABS_Q[i] for i in idx) / L
    mean_top_idp = sum(TUP_TOP_IDP[i] for i in idx) / L
    mean_lam = sum(TUP_LAM[i] for i in idx) / L

    frac_order = sum(1 for c in cleaned if c in "WFYILVCN") / L
    frac_disorder = sum(1 for c in cleaned if c in "PESQKAG") / L

    counts = [0] * 20
    for i in idx:
        counts[i] += 1
    entropy = 0.0
    for c in counts:
        if c > 0:
            p = c / L
            entropy -= p * math.log2(p)

    return {
        "L": float(L),
        "uversky_ch_dist": uversky_dist,
        "mean_H_uversky": mean_h,
        "abs_net_charge": abs_r,
        "FCR": fcr,
        "NCPR": ncpr,
        "mean_top_idp": mean_top_idp,
        "mean_lam": mean_lam,
        "frac_order": frac_order,
        "frac_disorder": frac_disorder,
        "shannon_entropy": entropy,
    }


def compute_polymer_descriptors(seq: str, pH: float = 7.4) -> Dict[str, float]:
    """Analytical IDP polymer scaling descriptors (Sawle-Ghosh SCD, Zheng SHD, FCR, NCPR)."""
    cleaned = clean_sequence(seq)
    idx = [AA_TO_IDX[c] for c in cleaned]
    L = len(idx)
    q = [TUP_Q[i] for i in idx]
    q_his = 1.0 / (1.0 + 10.0 ** (pH - 6.0))
    for i, ch in enumerate(cleaned):
        if ch == "H":
            q[i] = q_his
    q[0] += 1.0
    q[-1] -= 1.0
    lam = [TUP_LAM[i] for i in idx]

    scd_sum = 0.0
    shd_sum = 0.0
    for i in range(L - 1):
        qi = q[i]
        li = lam[i]
        for j in range(i + 1, L):
            sep = j - i
            scd_sum += qi * q[j] * math.sqrt(sep)
            shd_sum += (li + lam[j]) / sep

    return {
        "L": float(L),
        "SCD": scd_sum / L,
        "SHD": shd_sum / L,
        "FCR": sum(TUP_ABS_Q[i] for i in idx) / L,
        "NCPR": sum(TUP_Q[i] for i in idx) / L,
        "mean_lam": sum(lam) / L,
    }


def _normalize_mode(mode: str) -> str:
    norm = _MODE_ALIASES.get(mode.strip().lower())
    if norm is None:
        valid = ", ".join(sorted({"zs_additive", "zs_2macro", "zs_3macro", "zs_3macro_cg"}))
        raise ValueError(f"Unknown scoring mode {mode!r}. Expected one of: {valid}.")
    return norm


class ThermoIDPPredictor:
    """Zero-parameter statistical-mechanical predictor for IDP self-assembly & nucleation.

    Uses exact O(L) wild-type precomputation and O(m*k + m^2) incremental variant
    updates with < 1e-12 numerical agreement to brute-force O(L^2) sequence scoring.
    Requires zero third-party dependencies; optionally accelerates via NumPy when
    available (`backend="auto"`).
    """

    def __init__(
        self,
        k_b: int = 13,
        k_a: int = 11,
        hb_offset: float = RT_KCAL,
        l_s: float = 15.0,
        T_macro: float = RT_KCAL,
        stack_mult: float = 1.5,
        beta_mode: str = "sqrt_k",
        gate_cg: bool = True,
        backend: str = "auto",
    ) -> None:
        if backend not in ("auto", "pure", "numpy", "rust"):
            raise ValueError(f"Unknown backend {backend!r}; expected 'auto', 'pure', 'numpy', or 'rust'.")
        if backend == "numpy" and not HAS_NUMPY:
            raise ImportError("NumPy backend requested, but numpy is not installed.")
        if backend == "rust" and not HAS_RUST:
            raise ImportError(
                "Rust backend requested, but thermoidp-rs is not installed. "
                "Install with: pip install 'thermoidp[fast]' or uv add 'thermoidp[fast]'."
            )

        self.k_b = int(k_b)
        self.k_a = int(k_a)
        self.hb_offset = float(hb_offset)
        self.l_s = float(l_s)
        self.T_macro = float(T_macro)
        self.stack_mult = float(stack_mult)
        self.beta_mode = beta_mode
        self.gate_cg = bool(gate_cg)
        self.backend = backend

        self._is_default_physics = (
            self.k_b == 13
            and self.k_a == 11
            and math.isclose(self.hb_offset, RT_KCAL, abs_tol=1e-12)
            and math.isclose(self.l_s, 15.0, abs_tol=1e-12)
            and math.isclose(self.T_macro, RT_KCAL, abs_tol=1e-12)
            and math.isclose(self.stack_mult, 1.5, abs_tol=1e-12)
            and self.beta_mode == "sqrt_k"
        )

        self.g_dry_b = tuple(
            TUP_KD_KCAL[i] + TUP_DG_BA[i] + self.stack_mult * U_STACK_KCAL * (TUP_Q[i] ** 2)
            for i in range(20)
        )
        self.g_int_b = tuple(
            (TUP_WW_OCT[i] - self.hb_offset) + TUP_DG_BETA[i] + self.stack_mult * U_STACK_KCAL * (TUP_Q[i] ** 2)
            for i in range(20)
        )
        self.g_mix_b = tuple(
            0.5 * (TUP_KD_KCAL[i] + TUP_WW_SC[i]) + TUP_DG_BETA[i] + self.stack_mult * U_STACK_KCAL * (TUP_Q[i] ** 2)
            for i in range(20)
        )
        self.g_hel_a = tuple(TUP_WW_IF[i] + TUP_DG_HELIX_ABS[i] for i in range(20))
        self._dhv_tbl = tuple(-v for v in TUP_WW_SC)

        self._np_engine = (
            _NumpyEngine(
                k_b=self.k_b,
                k_a=self.k_a,
                hb_offset=self.hb_offset,
                l_s=self.l_s,
                stack_mult=self.stack_mult,
                beta_mode=self.beta_mode,
            )
            if (HAS_NUMPY and _NumpyEngine is not None and backend not in ("pure", "rust"))
            else None
        )

    def _prepare_wt_state_pure(self, wt_idx: Sequence[int]) -> Dict[str, Any]:
        L = len(wt_idx)
        k_b = min(self.k_b, L)
        k_a = min(self.k_a, L)

        lo_b = [max(0, i - k_b + 1) for i in range(L)]
        hi_b = [min(L - k_b, i) for i in range(L)]
        inv_cnt_kb = [1.0 / ((hi_b[i] - lo_b[i] + 1) * k_b) for i in range(L)]

        lo_a = [max(0, i - k_a + 1) for i in range(L)]
        hi_a = [min(L - k_a, i) for i in range(L)]
        inv_cnt_ka = [1.0 / ((hi_a[i] - lo_a[i] + 1) * k_a) for i in range(L)]

        deg100 = 100.0 * math.pi / 180.0
        cos_a = [math.cos(i * deg100) for i in range(L)]
        sin_a = [math.sin(i * deg100) for i in range(L)]

        if self.beta_mode == "k":
            b_b, b_a = float(k_b) / RT_KCAL, float(k_a) / RT_KCAL
        elif self.beta_mode == "1":
            b_b, b_a = 1.0 / RT_KCAL, 1.0 / RT_KCAL
        else:
            b_b, b_a = math.sqrt(k_b) / RT_KCAL, math.sqrt(k_a) / RT_KCAL

        a_exp = math.exp(-1.0 / self.l_s)
        a_pow = [a_exp ** i for i in range(L)]

        q = [TUP_Q[aa] for aa in wt_idx]
        aq = [TUP_ABS_Q[aa] for aa in wt_idx]

        cs_q = [0.0] * (L + 1)
        cs_aq = [0.0] * (L + 1)
        sq = saq = 0.0
        for i in range(L):
            sq += q[i]
            saq += aq[i]
            cs_q[i + 1] = sq
            cs_aq[i + 1] = saq

        qf, qb = _exp_sweep_1d_pure(q, a_exp)
        Q_scr = [qf[i] + qb[i] - q[i] for i in range(L)]

        n_wb = L - k_b + 1
        wqb = [cs_q[w + k_b] - cs_q[w] for w in range(n_wb)]
        waqb = [cs_aq[w + k_b] - cs_aq[w] for w in range(n_wb)]
        q_pen_b = [0.5 * U_STACK_KCAL * (wqb[w] * wqb[w]) + 0.5 * U_STACK_KCAL * waqb[w] for w in range(n_wb)]

        def _wt_beta(g_tbl: Tuple[float, ...]) -> Tuple[List[float], List[float], float]:
            cs = [0.0] * (L + 1)
            acc = 0.0
            for i in range(L):
                acc += g_tbl[wt_idx[i]]
                cs[i + 1] = acc
            csw = [0.0] * (n_wb + 1)
            acc_w = 0.0
            for w in range(n_wb):
                acc_w += (cs[w + k_b] - cs[w]) + q_pen_b[w]
                csw[w + 1] = acc_w
            g_res = [(csw[hi_b[i] + 1] - csw[lo_b[i]]) * inv_cnt_kb[i] for i in range(L)]
            sp = [_softplus_scalar(-b_b * g_res[i]) for i in range(L)]
            phi = sum(sp) / b_b
            return g_res, sp, phi

        gd, sp_d, phi_dry = _wt_beta(self.g_dry_b)
        gi, sp_i, phi_int = _wt_beta(self.g_int_b)
        gm, sp_m, phi_mix = _wt_beta(self.g_mix_b)

        cs_h = [0.0] * (L + 1)
        cs_hx = [0.0] * (L + 1)
        cs_hy = [0.0] * (L + 1)
        sh = shx = shy = 0.0
        for i in range(L):
            aa = wt_idx[i]
            sh += self.g_hel_a[aa]
            hv = self._dhv_tbl[aa]
            shx += hv * cos_a[i]
            shy += hv * sin_a[i]
            cs_h[i + 1] = sh
            cs_hx[i + 1] = shx
            cs_hy[i + 1] = shy

        n_wa = L - k_a + 1
        w_h = [cs_h[w + k_a] - cs_h[w] for w in range(n_wa)]
        w_hx = [cs_hx[w + k_a] - cs_hx[w] for w in range(n_wa)]
        w_hy = [cs_hy[w + k_a] - cs_hy[w] for w in range(n_wa)]
        w_qa = [cs_q[w + k_a] - cs_q[w] for w in range(n_wa)]
        w_a = [
            w_h[w] - 0.5 * math.hypot(w_hx[w], w_hy[w]) + G_MEM_ANIONIC_KCAL * w_qa[w]
            for w in range(n_wa)
        ]
        cswa = [0.0] * (n_wa + 1)
        acc_a = 0.0
        for w in range(n_wa):
            acc_a += w_a[w]
            cswa[w + 1] = acc_a
        ga = [(cswa[hi_a[i] + 1] - cswa[lo_a[i]]) * inv_cnt_ka[i] for i in range(L)]
        sp_a = [_softplus_scalar(-b_a * ga[i]) for i in range(L)]
        phi_amph = sum(sp_a) / b_a

        p_core = [0.0] * L
        for i in range(L):
            m_gi = gd[i] if gd[i] <= gi[i] else gi[i]
            z = b_b * m_gi
            if z < -40.0:
                z = -40.0
            elif z > 40.0:
                z = 40.0
            p_core[i] = 1.0 / (1.0 + math.exp(z))

        A_wt = sum(p_core[i] * Q_scr[i] * Q_scr[i] for i in range(L))
        B_wt = sum(p_core)
        g_celec_wt = (A_wt / (B_wt + 1.0)) * RT_KCAL

        pQ = [p_core[i] * Q_scr[i] for i in range(L)]
        c_f, c_b = _exp_sweep_1d_pure(pQ, a_exp)
        C_vec = [c_f[i] + c_b[i] - pQ[i] for i in range(L)]

        a2 = a_exp * a_exp
        L2_vec, R2_vec = _exp_sweep_1d_pure(p_core, a2)
        cs_p = [0.0] * (L + 1)
        acc_p = 0.0
        for i in range(L):
            acc_p += p_core[i]
            cs_p[i + 1] = acc_p

        return {
            "L": L,
            "k_b": k_b,
            "k_a": k_a,
            "n_wb": n_wb,
            "n_wa": n_wa,
            "wt_idx": list(wt_idx),
            "wt_v": [phi_dry, phi_int, phi_mix, phi_amph, -g_celec_wt],
            "lo_b": lo_b,
            "hi_b": hi_b,
            "inv_cnt_kb": inv_cnt_kb,
            "lo_a": lo_a,
            "hi_a": hi_a,
            "inv_cnt_ka": inv_cnt_ka,
            "cos_a": cos_a,
            "sin_a": sin_a,
            "b_b": b_b,
            "b_a": b_a,
            "inv_bb": 1.0 / b_b,
            "inv_ba": 1.0 / b_a,
            "a_pow": a_pow,
            "wqb": wqb,
            "gd": gd,
            "gi": gi,
            "gm": gm,
            "sp_d": sp_d,
            "sp_i": sp_i,
            "sp_m": sp_m,
            "w_h": w_h,
            "w_hx": w_hx,
            "w_hy": w_hy,
            "w_qa": w_qa,
            "w_a": w_a,
            "ga": ga,
            "sp_a": sp_a,
            "p_core": p_core,
            "Q_scr": Q_scr,
            "A_wt": A_wt,
            "B_wt": B_wt,
            "C_vec": C_vec,
            "L2_vec": L2_vec,
            "R2_vec": R2_vec,
            "cs_p": cs_p,
        }

    def _eval_single_pure(self, st: Dict[str, Any], p: int, ma: int) -> Tuple[float, float, float, float, float]:
        wa: int = st["wt_idx"][p]
        if ma == wa:
            return (0.0, 0.0, 0.0, 0.0, 0.0)

        L: int = st["L"]
        k_b: int = st["k_b"]
        k_a: int = st["k_a"]
        b_b: float = st["b_b"]
        b_a: float = st["b_a"]

        dq = TUP_Q[ma] - TUP_Q[wa]
        daq = TUP_ABS_Q[ma] - TUP_ABS_Q[wa]
        dg_dry = self.g_dry_b[ma] - self.g_dry_b[wa]
        dg_int = self.g_int_b[ma] - self.g_int_b[wa]
        dg_mix = self.g_mix_b[ma] - self.g_mix_b[wa]
        dg_hel = self.g_hel_a[ma] - self.g_hel_a[wa]
        dhv = self._dhv_tbl[ma] - self._dhv_tbl[wa]

        # Beta channels: O(k_b) prefix-sum patch
        wb0 = p - k_b + 1 if p - k_b + 1 > 0 else 0
        wb1 = p if p < st["n_wb"] - 1 else st["n_wb"] - 1
        n_wb_loc = wb1 - wb0 + 1
        wqb = st["wqb"]
        csw_d = [0.0] * (n_wb_loc + 1)
        csw_i = [0.0] * (n_wb_loc + 1)
        csw_m = [0.0] * (n_wb_loc + 1)
        sd = si = sm = 0.0
        for idx_w in range(n_wb_loc):
            w = wb0 + idx_w
            dq_pen = 0.5 * U_STACK_KCAL * (2.0 * wqb[w] * dq + dq * dq + daq)
            sd += dg_dry + dq_pen
            si += dg_int + dq_pen
            sm += dg_mix + dq_pen
            csw_d[idx_w + 1] = sd
            csw_i[idx_w + 1] = si
            csw_m[idx_w + 1] = sm

        rb0 = wb0
        rb1 = wb1 + k_b - 1
        if rb1 >= L:
            rb1 = L - 1

        lo_b = st["lo_b"]
        hi_b = st["hi_b"]
        inv_cnt_kb = st["inv_cnt_kb"]
        gd = st["gd"]
        gi = st["gi"]
        gm = st["gm"]
        sp_d = st["sp_d"]
        sp_i = st["sp_i"]
        sp_m = st["sp_m"]
        p_core = st["p_core"]
        Q_scr = st["Q_scr"]
        a_pow = st["a_pow"]

        sum_dsp_d = 0.0
        sum_dsp_i = 0.0
        sum_dsp_m = 0.0
        sum_dp = 0.0
        sum_dp_q2 = 0.0
        for r in range(rb0, rb1 + 1):
            u_lo = (lo_b[r] if lo_b[r] > wb0 else wb0) - wb0
            u_hi = (hi_b[r] if hi_b[r] < wb1 else wb1) - wb0 + 1
            sc = inv_cnt_kb[r]
            gd_new = gd[r] + (csw_d[u_hi] - csw_d[u_lo]) * sc
            gi_new = gi[r] + (csw_i[u_hi] - csw_i[u_lo]) * sc
            gm_new = gm[r] + (csw_m[u_hi] - csw_m[u_lo]) * sc

            sum_dsp_d += _softplus_scalar(-b_b * gd_new) - sp_d[r]
            sum_dsp_i += _softplus_scalar(-b_b * gi_new) - sp_i[r]
            sum_dsp_m += _softplus_scalar(-b_b * gm_new) - sp_m[r]

            m_gi = gd_new if gd_new <= gi_new else gi_new
            z = b_b * m_gi
            if z < -40.0:
                z = -40.0
            elif z > 40.0:
                z = 40.0
            dp = (1.0 / (1.0 + math.exp(z))) - p_core[r]
            sum_dp += dp
            dist = r - p if r >= p else p - r
            q_loc = Q_scr[r] + dq * a_pow[dist]
            sum_dp_q2 += dp * q_loc * q_loc

        dphi_dry = sum_dsp_d * st["inv_bb"]
        dphi_int = sum_dsp_i * st["inv_bb"]
        dphi_mix = sum_dsp_m * st["inv_bb"]

        # Amphipathic helix channel: O(k_a) prefix-sum patch
        wa0 = p - k_a + 1 if p - k_a + 1 > 0 else 0
        wa1 = p if p < st["n_wa"] - 1 else st["n_wa"] - 1
        n_wa_loc = wa1 - wa0 + 1
        dhx = dhv * st["cos_a"][p]
        dhy = dhv * st["sin_a"][p]
        w_h = st["w_h"]
        w_hx = st["w_hx"]
        w_hy = st["w_hy"]
        w_qa = st["w_qa"]
        w_a = st["w_a"]

        csw_a = [0.0] * (n_wa_loc + 1)
        sa = 0.0
        for idx_w in range(n_wa_loc):
            w = wa0 + idx_w
            hx = w_hx[w] + dhx
            hy = w_hy[w] + dhy
            dwa = ((w_h[w] + dg_hel) - 0.5 * math.hypot(hx, hy) + G_MEM_ANIONIC_KCAL * (w_qa[w] + dq)) - w_a[w]
            sa += dwa
            csw_a[idx_w + 1] = sa

        ra0 = wa0
        ra1 = wa1 + k_a - 1
        if ra1 >= L:
            ra1 = L - 1
        lo_a = st["lo_a"]
        hi_a = st["hi_a"]
        inv_cnt_ka = st["inv_cnt_ka"]
        ga = st["ga"]
        sp_a = st["sp_a"]
        sum_dsp_a = 0.0
        for r in range(ra0, ra1 + 1):
            u_lo = (lo_a[r] if lo_a[r] > wa0 else wa0) - wa0
            u_hi = (hi_a[r] if hi_a[r] < wa1 else wa1) - wa0 + 1
            ga_new = ga[r] + (csw_a[u_hi] - csw_a[u_lo]) * inv_cnt_ka[r]
            sum_dsp_a += _softplus_scalar(-b_a * ga_new) - sp_a[r]
        dphi_amph = sum_dsp_a * st["inv_ba"]

        # Core-coupled electrostatics: O(1) Green's update + local patch
        B_mut = st["B_wt"] + sum_dp
        D_pp = st["L2_vec"][p] + st["R2_vec"][p] - p_core[p]
        A_mut = st["A_wt"] + 2.0 * dq * st["C_vec"][p] + (dq * dq) * D_pp + sum_dp_q2
        dneg_celec = -(A_mut / (B_mut + 1.0)) * RT_KCAL - st["wt_v"][4]
        return (dphi_dry, dphi_int, dphi_mix, dphi_amph, dneg_celec)

    def _eval_multi_pure(
        self,
        st: Dict[str, Any],
        subs: Sequence[Tuple[int, int]],
    ) -> Tuple[float, float, float, float, float]:
        wt_idx = st["wt_idx"]
        pos_list: List[int] = []
        dq_list: List[float] = []
        daq_list: List[float] = []
        dg_dry_l: List[float] = []
        dg_int_l: List[float] = []
        dg_mix_l: List[float] = []
        dg_hel_l: List[float] = []
        dhv_l: List[float] = []

        for p, ma in subs:
            wa = wt_idx[p]
            if ma == wa:
                continue
            pos_list.append(p)
            dq_list.append(TUP_Q[ma] - TUP_Q[wa])
            daq_list.append(TUP_ABS_Q[ma] - TUP_ABS_Q[wa])
            dg_dry_l.append(self.g_dry_b[ma] - self.g_dry_b[wa])
            dg_int_l.append(self.g_int_b[ma] - self.g_int_b[wa])
            dg_mix_l.append(self.g_mix_b[ma] - self.g_mix_b[wa])
            dg_hel_l.append(self.g_hel_a[ma] - self.g_hel_a[wa])
            dhv_l.append(self._dhv_tbl[ma] - self._dhv_tbl[wa])

        if not pos_list:
            return (0.0, 0.0, 0.0, 0.0, 0.0)
        if len(pos_list) == 1:
            return self._eval_single_pure(st, pos_list[0], subs[0][1] if len(subs) == 1 else next(ma for p, ma in subs if p == pos_list[0]))

        k_b: int = st["k_b"]
        k_a: int = st["k_a"]
        b_b: float = st["b_b"]
        b_a: float = st["b_a"]
        n_wb: int = st["n_wb"]
        n_wa: int = st["n_wa"]

        wb_set: Dict[int, List[float]] = {}
        for p, dq, daq, dd, di, dm in zip(pos_list, dq_list, daq_list, dg_dry_l, dg_int_l, dg_mix_l):
            w0 = max(0, p - k_b + 1)
            w1 = min(n_wb - 1, p)
            for w in range(w0, w1 + 1):
                cur = wb_set.get(w)
                if cur is None:
                    wb_set[w] = [dq, daq, dd, di, dm]
                else:
                    cur[0] += dq
                    cur[1] += daq
                    cur[2] += dd
                    cur[3] += di
                    cur[4] += dm

        wqb = st["wqb"]
        rb_acc: Dict[int, List[float]] = {}
        for w, (dq, daq, dd, di, dm) in wb_set.items():
            dq_pen = 0.5 * U_STACK_KCAL * (2.0 * wqb[w] * dq + dq * dq + daq)
            dwd = dd + dq_pen
            dwi = di + dq_pen
            dwm = dm + dq_pen
            for r in range(w, w + k_b):
                cur = rb_acc.get(r)
                if cur is None:
                    rb_acc[r] = [dwd, dwi, dwm]
                else:
                    cur[0] += dwd
                    cur[1] += dwi
                    cur[2] += dwm

        inv_cnt_kb = st["inv_cnt_kb"]
        gd = st["gd"]
        gi = st["gi"]
        gm = st["gm"]
        sp_d = st["sp_d"]
        sp_i = st["sp_i"]
        sp_m = st["sp_m"]
        p_core = st["p_core"]
        Q_scr = st["Q_scr"]
        a_pow = st["a_pow"]

        sum_dsp_d = 0.0
        sum_dsp_i = 0.0
        sum_dsp_m = 0.0
        r_keys = list(rb_acc.keys())
        dp_list: List[float] = []
        sum_dp = 0.0
        for r in r_keys:
            vals = rb_acc[r]
            sc = inv_cnt_kb[r]
            gd_new = gd[r] + vals[0] * sc
            gi_new = gi[r] + vals[1] * sc
            gm_new = gm[r] + vals[2] * sc
            sum_dsp_d += _softplus_scalar(-b_b * gd_new) - sp_d[r]
            sum_dsp_i += _softplus_scalar(-b_b * gi_new) - sp_i[r]
            sum_dsp_m += _softplus_scalar(-b_b * gm_new) - sp_m[r]
            m_gi = gd_new if gd_new <= gi_new else gi_new
            z = b_b * m_gi
            if z < -40.0:
                z = -40.0
            elif z > 40.0:
                z = 40.0
            dp = (1.0 / (1.0 + math.exp(z))) - p_core[r]
            dp_list.append(dp)
            sum_dp += dp

        dphi_dry = sum_dsp_d * st["inv_bb"]
        dphi_int = sum_dsp_i * st["inv_bb"]
        dphi_mix = sum_dsp_m * st["inv_bb"]

        cos_a = st["cos_a"]
        sin_a = st["sin_a"]
        wa_set: Dict[int, List[float]] = {}
        for p, dq, dh, dhv in zip(pos_list, dq_list, dg_hel_l, dhv_l):
            w0 = max(0, p - k_a + 1)
            w1 = min(n_wa - 1, p)
            dhx = dhv * cos_a[p]
            dhy = dhv * sin_a[p]
            for w in range(w0, w1 + 1):
                cur = wa_set.get(w)
                if cur is None:
                    wa_set[w] = [dq, dh, dhx, dhy]
                else:
                    cur[0] += dq
                    cur[1] += dh
                    cur[2] += dhx
                    cur[3] += dhy

        ra_acc: Dict[int, float] = {}
        w_h = st["w_h"]
        w_hx = st["w_hx"]
        w_hy = st["w_hy"]
        w_qa = st["w_qa"]
        w_a = st["w_a"]
        for w, (dq, dh, dhx, dhy) in wa_set.items():
            hx = w_hx[w] + dhx
            hy = w_hy[w] + dhy
            dwa = ((w_h[w] + dh) - 0.5 * math.hypot(hx, hy) + G_MEM_ANIONIC_KCAL * (w_qa[w] + dq)) - w_a[w]
            for r in range(w, w + k_a):
                ra_acc[r] = ra_acc.get(r, 0.0) + dwa

        inv_cnt_ka = st["inv_cnt_ka"]
        ga = st["ga"]
        sp_a = st["sp_a"]
        sum_dsp_a = 0.0
        for r, val_a in ra_acc.items():
            ga_new = ga[r] + val_a * inv_cnt_ka[r]
            sum_dsp_a += _softplus_scalar(-b_a * ga_new) - sp_a[r]
        dphi_amph = sum_dsp_a * st["inv_ba"]

        B_mut = st["B_wt"] + sum_dp
        q_pos = [p for p, dq in zip(pos_list, dq_list) if dq != 0.0]
        q_dq = [dq for dq in dq_list if dq != 0.0]

        A_base: float = st["A_wt"]
        C_vec = st["C_vec"]
        L2_vec = st["L2_vec"]
        R2_vec = st["R2_vec"]
        cs_p = st["cs_p"]

        nq = len(q_pos)
        for i in range(nq):
            pi = q_pos[i]
            dqi = q_dq[i]
            A_base += 2.0 * dqi * C_vec[pi]
            D_ii = L2_vec[pi] + R2_vec[pi] - p_core[pi]
            A_base += dqi * dqi * D_ii
            for j in range(i + 1, nq):
                pj = q_pos[j]
                dqj = q_dq[j]
                lo, hi = (pi, pj) if pi < pj else (pj, pi)
                D_ij = a_pow[hi - lo] * (L2_vec[lo] + (cs_p[hi] - cs_p[lo + 1]) + R2_vec[hi])
                A_base += 2.0 * dqi * dqj * D_ij

        sum_dp_q2 = 0.0
        for r, dp in zip(r_keys, dp_list):
            q_loc = Q_scr[r]
            for pi, dqi in zip(q_pos, q_dq):
                dist = r - pi if r >= pi else pi - r
                q_loc += dqi * a_pow[dist]
            sum_dp_q2 += dp * q_loc * q_loc

        A_mut = A_base + sum_dp_q2
        dneg_celec = -(A_mut / (B_mut + 1.0)) * RT_KCAL - st["wt_v"][4]
        return (dphi_dry, dphi_int, dphi_mix, dphi_amph, dneg_celec)

    def _compute_local_scale_deltas(
        self,
        wt_idx: Sequence[int],
        subs_idx: Sequence[Tuple[int, int]],
    ) -> Tuple[float, float, float, float, float, float, float, float, int, int]:
        d_kd = 0.0
        d_oct = 0.0
        d_if = 0.0
        d_beta = 0.0
        d_hel = 0.0
        d_pro = 0.0
        d_qstack = 0.0
        d_q = 0.0
        d_arom = 0
        d_pg = 0
        u_mult = self.stack_mult * U_STACK_KCAL

        for p, ma in subs_idx:
            wa = wt_idx[p]
            if ma == wa:
                continue
            d_kd += TUP_KD_KCAL[ma] - TUP_KD_KCAL[wa]
            d_oct += TUP_WW_OCT[ma] - TUP_WW_OCT[wa]
            d_if += TUP_WW_IF[ma] - TUP_WW_IF[wa]
            d_beta += TUP_DG_BETA_CF[ma] - TUP_DG_BETA_CF[wa]
            d_hel += TUP_PACE_HELIX[ma] - TUP_PACE_HELIX[wa]
            d_pro += 3.16 * (TUP_IS_PRO[ma] - TUP_IS_PRO[wa])
            d_qstack += u_mult * (TUP_Q[ma] * TUP_Q[ma] - TUP_Q[wa] * TUP_Q[wa])
            d_q += TUP_Q[ma] - TUP_Q[wa]
            d_arom += int(TUP_IS_AROM[ma] - TUP_IS_AROM[wa])
            d_pg += int(TUP_IS_PRO_GLY[ma] - TUP_IS_PRO_GLY[wa])

        return (d_kd, d_oct, d_if, d_beta, d_hel, d_pro, d_qstack, d_q, d_arom, d_pg)

    def evaluate_wt(self, wt_seq: str) -> WTMacrostateSummary:
        """Compute wild-type macrostate potentials and 3-state Boltzmann weights."""
        wt_idx = seq_to_idx(wt_seq)
        st = self._prepare_wt_state_pure(wt_idx)
        wt_v = st["wt_v"]
        T = self.T_macro
        wt3 = [wt_v[0], wt_v[1], wt_v[3]]
        mx = max(wt3)
        exps = [math.exp((v - mx) / T) for v in wt3]
        z = sum(exps)
        w3 = [e / z for e in exps]
        return WTMacrostateSummary(
            phi_dry_beta=wt_v[0],
            phi_int_beta=wt_v[1],
            phi_mix_beta=wt_v[2],
            phi_amph_alpha=wt_v[3],
            neg_g_core_elec=wt_v[4],
            p_dry_wt=w3[0],
            p_int_wt=w3[1],
            p_amph_wt=w3[2],
            p_beta_wt=w3[0] + w3[1],
        )

    def _can_use_rust(self) -> bool:
        return (
            HAS_RUST
            and _thermoidp_rs is not None
            and self.backend in ("auto", "rust")
            and self._is_default_physics
        )

    def score_variants_raw(
        self,
        wt_seq: str,
        mut_specs: Sequence[Sequence[Tuple[int, str]]],
        calvados_fep: Optional[Dict[str, Sequence[float]]] = None,
    ) -> Dict[str, Any]:
        """Compute all macrostate score vectors and WT summary (compatible with reference API)."""
        cleaned = clean_sequence(wt_seq)
        wt_idx = [AA_TO_IDX[c] for c in cleaned]
        mut_specs_str: List[List[Tuple[int, str]]] = [
            [(int(p), str(aa).upper()) for p, aa in subs] for subs in mut_specs
        ]
        mut_specs_idx: List[List[Tuple[int, int]]] = [
            [(p, AA_TO_IDX[aa]) for p, aa in subs] for subs in mut_specs_str
        ]

        wt_v: List[float]
        deltas: List[Tuple[float, float, float, float, float]]

        if self._can_use_rust() and hasattr(_thermoidp_rs, "score_deltas_idx"):
            raw_wt_v, raw_deltas = _thermoidp_rs.score_deltas_idx(cleaned, mut_specs_str)
            wt_v = [float(x) for x in raw_wt_v]
            deltas = [
                (float(d[0]), float(d[1]), float(d[2]), float(d[3]), float(d[4]))
                for d in raw_deltas
            ]
        elif self._can_use_rust() and hasattr(_thermoidp_rs, "score_mutations"):
            st_wt = self._prepare_wt_state_pure(wt_idx)
            wt_v = st_wt["wt_v"]
            mut_strs = [format_mutant_string(cleaned, subs, offset=1) for subs in mut_specs_str]
            rs_rows = _thermoidp_rs.score_mutations(cleaned, mut_strs, mode="zs_additive", offset=1)
            deltas = [
                (
                    float(row["d_phi_dry_beta"]),
                    float(row["d_phi_int_beta"]),
                    float(row["d_phi_mix_beta"]),
                    float(row["d_phi_amph_alpha"]),
                    float(row["d_neg_core_elec"]),
                )
                for row in rs_rows
            ]
        else:
            use_numpy = self._np_engine is not None and (self.backend == "numpy" or len(mut_specs_idx) >= 64)
            if use_numpy and self._np_engine is not None:
                wt_v, deltas = self._np_engine.score_deltas(wt_idx, mut_specs_idx)
            else:
                st = self._prepare_wt_state_pure(wt_idx)
                wt_v = st["wt_v"]
                deltas = []
                for subs in mut_specs_idx:
                    if not subs:
                        deltas.append((0.0, 0.0, 0.0, 0.0, 0.0))
                    elif len(subs) == 1:
                        deltas.append(self._eval_single_pure(st, subs[0][0], subs[0][1]))
                    else:
                        deltas.append(self._eval_multi_pure(st, subs))

        T = self.T_macro
        wt3 = [wt_v[0], wt_v[1], wt_v[3]]
        mx3 = max(wt3)
        exps = [math.exp((v - mx3) / T) for v in wt3]
        z3 = sum(exps)
        w3 = [e / z3 for e in exps]
        p_beta_wt = w3[0] + w3[1]

        wt_lse2 = _lse2(wt_v[2], wt_v[3], T)
        wt_lse3 = _lse3(wt_v[0], wt_v[1], wt_v[3], T)

        n = len(deltas)
        pred_additive = [0.0] * n
        pred_2macro = [0.0] * n
        dF_3macro = [0.0] * n
        pred_3macro_seq = [0.0] * n
        dPhi_dry = [0.0] * n
        dPhi_int = [0.0] * n
        dPhi_mix = [0.0] * n
        dPhi_amph = [0.0] * n
        dNeg_celec = [0.0] * n

        for i, (dd, di, dm, da, de) in enumerate(deltas):
            dPhi_dry[i] = dd
            dPhi_int[i] = di
            dPhi_mix[i] = dm
            dPhi_amph[i] = da
            dNeg_celec[i] = de
            pred_additive[i] = dm + da + de
            pred_2macro[i] = (_lse2(wt_v[2] + dm, wt_v[3] + da, T) - wt_lse2) + de
            df3 = _lse3(wt_v[0] + dd, wt_v[1] + di, wt_v[3] + da, T) - wt_lse3
            dF_3macro[i] = df3
            pred_3macro_seq[i] = df3 + de

        if calvados_fep is not None:
            cg_gate = p_beta_wt if self.gate_cg else 1.0
            df_mono = calvados_fep["dF_mono"]
            drg = calvados_fep.get("dRg_reweight", [0.0] * n)
            cg_dF_kcal = [cg_gate * (-float(v) / 4.184) for v in df_mono]
            cg_dRg_term = [cg_gate * (-float(v) * 5.0) for v in drg]
            pred_3macro_cg = [s + c for s, c in zip(pred_3macro_seq, cg_dF_kcal)]
        else:
            cg_dF_kcal = [0.0] * n
            cg_dRg_term = [0.0] * n
            pred_3macro_cg = list(pred_3macro_seq)

        return {
            "wt_macrostates": {
                "phi_dry_beta": wt_v[0],
                "phi_int_beta": wt_v[1],
                "phi_mix_beta": wt_v[2],
                "phi_amph_alpha": wt_v[3],
                "neg_g_core_elec": wt_v[4],
                "P_dry_wt": w3[0],
                "P_int_wt": w3[1],
                "P_amph_wt": w3[2],
                "P_beta_wt": p_beta_wt,
            },
            "pred_additive": pred_additive,
            "pred_2macro": pred_2macro,
            "pred_3macro_seq": pred_3macro_seq,
            "pred_3macro_cg": pred_3macro_cg,
            "dF_3macro": dF_3macro,
            "dNeg_core_elec": dNeg_celec,
            "dPhi_dry_beta": dPhi_dry,
            "dPhi_int_beta": dPhi_int,
            "dPhi_mix_beta": dPhi_mix,
            "dPhi_amph_alpha": dPhi_amph,
            "cg_dF_kcal": cg_dF_kcal,
            "cg_dRg_term": cg_dRg_term,
        }

    def score_mutations(
        self,
        wt_seq: str,
        mutations: Sequence[MutationInput],
        mode: str = "zs_additive",
        *,
        offset: int = 1,
        validate_wt: bool = True,
        include_sequence: bool = False,
        calvados_fep: Optional[Dict[str, Sequence[float]]] = None,
    ) -> List[MutationScore]:
        """Score a list of mutations with exact biophysical component breakdowns."""
        cleaned = clean_sequence(wt_seq)
        wt_idx = [AA_TO_IDX[c] for c in cleaned]
        norm_mode = _normalize_mode(mode)

        mut_names: List[str] = []
        mut_specs: List[List[Tuple[int, str]]] = []
        for item in mutations:
            if isinstance(item, str):
                subs = parse_mutant_string(item, offset=offset, wt_seq=cleaned, validate_wt=validate_wt)
                mut_names.append(item.strip() or "WT")
            else:
                subs = [(int(p), str(aa).upper()) for p, aa in item]
                for p, aa in subs:
                    if p < 0 or p >= len(cleaned):
                        raise ValueError(f"Position {p} out of range for sequence of length {len(cleaned)}.")
                    if aa not in AA_TO_IDX:
                        raise ValueError(f"Invalid target amino acid {aa!r}.")
                mut_names.append(format_mutant_string(cleaned, subs, offset=offset))
            mut_specs.append(subs)

        raw = self.score_variants_raw(cleaned, mut_specs, calvados_fep=calvados_fep)
        score_key = {
            "zs_additive": "pred_additive",
            "zs_2macro": "pred_2macro",
            "zs_3macro": "pred_3macro_seq",
            "zs_3macro_cg": "pred_3macro_cg",
        }[norm_mode]
        scores = raw[score_key]

        results: List[MutationScore] = []
        for i, (mname, subs) in enumerate(zip(mut_names, mut_specs)):
            subs_idx = [(p, AA_TO_IDX[aa]) for p, aa in subs]
            (
                d_kd,
                d_oct,
                d_if,
                d_beta,
                d_hel,
                d_pro,
                d_qstack,
                d_q,
                d_arom,
                d_pg,
            ) = self._compute_local_scale_deltas(wt_idx, subs_idx)

            dd = raw["dPhi_dry_beta"][i]
            di = raw["dPhi_int_beta"][i]
            dm = raw["dPhi_mix_beta"][i]
            da = raw["dPhi_amph_alpha"][i]
            de = raw["dNeg_core_elec"][i]
            df3 = raw["dF_3macro"][i]

            breakdown = BiophysicalBreakdown(
                d_phi_dry_beta=dd,
                d_phi_int_beta=di,
                d_phi_mix_beta=dm,
                d_phi_amph_alpha=da,
                d_neg_core_elec=de,
                d_f_3macro=df3,
                hydropathy_kd_kcal=d_kd,
                octanol_transfer_kcal=d_oct,
                interface_transfer_kcal=d_if,
                beta_propensity_kcal=d_beta,
                helix_propensity_kcal=d_hel,
                proline_penalty_kcal=d_pro,
                charge_stack_kcal=d_qstack,
                delta_charge=d_q,
                delta_aromatic=d_arom,
                delta_proline_glycine=d_pg,
            )

            mseq: Optional[str] = None
            if include_sequence:
                chars = list(cleaned)
                for p, aa in subs:
                    chars[p] = aa
                mseq = "".join(chars)

            results.append(
                MutationScore(
                    mutant=mname,
                    score=scores[i],
                    mode=norm_mode,
                    n_mutations=len(subs),
                    d_phi_mix_beta=dm,
                    d_phi_amph_alpha=da,
                    d_neg_core_elec=de,
                    d_phi_dry_beta=dd,
                    d_phi_int_beta=di,
                    d_f_3macro=df3,
                    breakdown=breakdown,
                    mutated_sequence=mseq,
                )
            )
        return results


def score_mutations(
    wt_seq: str,
    mutations: Sequence[MutationInput],
    mode: str = "zs_additive",
    *,
    offset: int = 1,
    validate_wt: bool = True,
    include_sequence: bool = False,
    backend: str = "auto",
) -> List[MutationScore]:
    """Score single or multi-point mutations of `wt_seq` with zero learned parameters.

    Args:
        wt_seq: Wild-type amino acid sequence (or FASTA string).
        mutations: Sequence of mutation strings (e.g. `["E22G", "A21G", "E22G:D23N"]`)
            or 0-based substitution lists `[[(21, "G")], ...]`.
        mode: Scoring tier: `"zs_additive"` (default, switching-free, robust to domain cropping),
            `"zs_2macro"`, `"zs_3macro"`, or `"zs_3macro_cg"`.
        offset: 1-based starting coordinate of `wt_seq` (default: 1).
        validate_wt: Verify wild-type residue identity in mutation strings (default: True).
        include_sequence: Attach full `mutated_sequence` on each result (default: False).
        backend: Execution backend (`"auto"`, `"pure"`, or `"numpy"`).

    Returns:
        List of `MutationScore` dataclasses with total score and biophysical breakdown.
    """
    predictor = ThermoIDPPredictor(backend=backend)
    return predictor.score_mutations(
        wt_seq,
        mutations,
        mode=mode,
        offset=offset,
        validate_wt=validate_wt,
        include_sequence=include_sequence,
    )


def scan_single_mutants(
    wt_seq: str,
    mode: str = "zs_additive",
    *,
    offset: int = 1,
    include_synonymous: bool = False,
    backend: str = "auto",
) -> List[MutationScore]:
    """Exhaustively score all 19 * L (or 20 * L) single substitutions of `wt_seq`."""
    cleaned = clean_sequence(wt_seq)
    muts: List[str] = []
    for i, wt_aa in enumerate(cleaned):
        pos = i + offset
        for aa in AA20:
            if not include_synonymous and aa == wt_aa:
                continue
            muts.append(f"{wt_aa}{pos}{aa}")
    return score_mutations(cleaned, muts, mode=mode, offset=offset, validate_wt=False, backend=backend)


def score_dms_csv(
    input_csv: Union[str, Path],
    wt_seq: str,
    output_csv: Optional[Union[str, Path]] = None,
    *,
    mode: str = "zs_additive",
    mutant_col: str = "mutant",
    score_col: str = "thermoidp_score",
    offset: int = 1,
    include_components: bool = False,
    plm_col: Optional[str] = None,
    plddt_col: Optional[str] = None,
    fused_col: str = "thermoidp_fused_score",
    fusion_weight: float = 0.20,
    fusion_alpha: float = 0.70,
    validate_wt: bool = True,
    backend: str = "auto",
) -> List[Dict[str, Any]]:
    """Score a DMS substitution CSV (or `.csv.gz`) with zero label access.

    Optionally performs strictly zero-shot fusion when `plm_col` is specified
    (using `fuse_af2_gated` if `plddt_col` is also given, else `fuse_plm_scores`).
    """
    in_path = Path(input_csv)
    if str(in_path).endswith(".gz"):
        with gzip.open(in_path, "rt", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            in_fields = list(reader.fieldnames or [])
            rows = list(reader)
    else:
        with in_path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            in_fields = list(reader.fieldnames or [])
            rows = list(reader)

    if mutant_col not in in_fields:
        raise ValueError(f"Column {mutant_col!r} not found in {in_path}; columns: {in_fields}")

    mutants = [r[mutant_col] for r in rows]
    scored = score_mutations(
        wt_seq,
        mutants,
        mode=mode,
        offset=offset,
        validate_wt=validate_wt,
        backend=backend,
    )
    thermo_vals = [s.score for s in scored]

    fused_vals: Optional[List[float]] = None
    if plm_col is not None:
        if plm_col not in in_fields:
            raise ValueError(f"pLM column {plm_col!r} not found in {in_path}.")
        plm_vals = [
            float(r[plm_col]) if (r[plm_col] is not None and r[plm_col].strip() != "") else float("nan")
            for r in rows
        ]
        if plddt_col is not None:
            if plddt_col not in in_fields:
                raise ValueError(f"pLDDT column {plddt_col!r} not found in {in_path}.")
            plddt_vals: List[Optional[float]] = [
                float(r[plddt_col]) if (r[plddt_col] is not None and r[plddt_col].strip() != "") else None
                for r in rows
            ]
            fused_vals = fuse_af2_gated(plm_vals, thermo_vals, plddt_vals, alpha=fusion_alpha)  # type: ignore[assignment]
        else:
            fused_vals = fuse_plm_scores(plm_vals, thermo_vals, weight=fusion_weight)  # type: ignore[assignment]

    extra_fields = [score_col]
    comp_keys = [
        "d_phi_mix_beta",
        "d_phi_amph_alpha",
        "d_neg_core_elec",
        "d_phi_dry_beta",
        "d_phi_int_beta",
        "d_f_3macro",
        "hydropathy_kd_kcal",
        "octanol_transfer_kcal",
        "interface_transfer_kcal",
        "beta_propensity_kcal",
        "helix_propensity_kcal",
        "proline_penalty_kcal",
        "charge_stack_kcal",
        "delta_charge",
        "delta_aromatic",
        "delta_proline_glycine",
    ]
    if include_components:
        extra_fields.extend(comp_keys)
    if fused_vals is not None:
        extra_fields.append(fused_col)

    out_rows: List[Dict[str, Any]] = []
    for idx, (row, res) in enumerate(zip(rows, scored)):
        out_r: Dict[str, Any] = dict(row)
        out_r[score_col] = res.score
        if include_components:
            bd = res.breakdown.to_dict()
            for k in comp_keys:
                out_r[k] = bd[k]
        if fused_vals is not None:
            out_r[fused_col] = fused_vals[idx]
        out_rows.append(out_r)

    if output_csv is not None:
        out_path = Path(output_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_fields = list(in_fields) + [f for f in extra_fields if f not in in_fields]
        with out_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=out_fields, lineterminator="\n")
            writer.writeheader()
            for r in out_rows:
                formatted = {}
                for k in out_fields:
                    val = r[k]
                    if isinstance(val, float):
                        formatted[k] = f"{val:.8f}"
                    else:
                        formatted[k] = val
                writer.writerow(formatted)

    return out_rows


def simulate_calvados2_rg(
    seq: str,
    *,
    temp_k: float = 298.0,
    ionic_m: float = 0.15,
    ph: float = 7.4,
    **kwargs: Any,
) -> Dict[str, Any]:
    """Run CALVADOS-2 coarse-grained Langevin MD for IDP radius of gyration (R_g).

    Requires the optional native Rust accelerator (`pip install 'thermoidp[cg]'`
    or `uv add 'thermoidp[cg]'`).
    """
    cleaned = clean_sequence(seq)
    if not HAS_RUST or _thermoidp_rs is None or not hasattr(_thermoidp_rs, "simulate_calvados2_rg"):
        raise ImportError(
            "CALVADOS-2 Langevin MD simulation requires the optional native Rust extension "
            "`thermoidp-rs`. Install with: pip install 'thermoidp[cg]' or uv add 'thermoidp[cg]'."
        )
    return dict(_thermoidp_rs.simulate_calvados2_rg(cleaned, temp_k=temp_k, ionic_m=ionic_m, ph=ph, **kwargs))

