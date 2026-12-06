"""Exact (< 1e-12) numerical parity tests against brute-force and audited references."""

from __future__ import annotations

import math
import random
from typing import List, Sequence, Tuple

from thermoidp import (
    AA20,
    AA_TO_IDX,
    G_MEM_ANIONIC_KCAL,
    HAS_NUMPY,
    PRESETS,
    RT_KCAL,
    U_STACK_KCAL,
    ThermoIDPPredictor,
)
from thermoidp.scales import TUP_ABS_Q, TUP_Q, TUP_WW_SC


def _brute_force_eval_sequence_pure(seq: str, pred: ThermoIDPPredictor) -> Tuple[float, float, float, float, float]:
    """Independent unoptimized O(L^2) brute-force oracle in pure Python."""
    idx = [AA_TO_IDX[c] for c in seq]
    L = len(idx)
    k_b = min(pred.k_b, L)
    k_a = min(pred.k_a, L)
    b_b = math.sqrt(k_b) / RT_KCAL
    b_a = math.sqrt(k_a) / RT_KCAL

    q = [TUP_Q[a] for a in idx]
    aq = [TUP_ABS_Q[a] for a in idx]

    Q_scr = [
        sum(q[j] * math.exp(-abs(i - j) / pred.l_s) for j in range(L))
        for i in range(L)
    ]

    n_wb = L - k_b + 1
    q_pen = []
    for w in range(n_wb):
        wq = sum(q[w : w + k_b])
        waq = sum(aq[w : w + k_b])
        q_pen.append(0.5 * U_STACK_KCAL * (wq * wq) + 0.5 * U_STACK_KCAL * waq)

    def _softplus(x: float) -> float:
        if x > 30.0:
            return x
        if x < -50.0:
            return math.log1p(math.exp(-50.0))
        return math.log1p(math.exp(x))

    def _beta_phi(g_tbl: Sequence[float]) -> Tuple[float, List[float]]:
        w_vals = [sum(g_tbl[idx[j]] for j in range(w, w + k_b)) + q_pen[w] for w in range(n_wb)]
        g_res = []
        for i in range(L):
            lo = max(0, i - k_b + 1)
            hi = min(n_wb - 1, i)
            g_res.append(sum(w_vals[lo : hi + 1]) / ((hi - lo + 1) * k_b))
        phi = sum(_softplus(-b_b * g) for g in g_res) / b_b
        return phi, g_res

    phi_dry, gd = _beta_phi(pred.g_dry_b)
    phi_int, gi = _beta_phi(pred.g_int_b)
    phi_mix, _ = _beta_phi(pred.g_mix_b)

    n_wa = L - k_a + 1
    deg100 = 100.0 * math.pi / 180.0
    w_a = []
    for w in range(n_wa):
        wh = sum(pred.g_hel_a[idx[j]] for j in range(w, w + k_a))
        hx = sum((-TUP_WW_SC[idx[j]]) * math.cos(j * deg100) for j in range(w, w + k_a))
        hy = sum((-TUP_WW_SC[idx[j]]) * math.sin(j * deg100) for j in range(w, w + k_a))
        wq = sum(q[w : w + k_a])
        w_a.append(wh - 0.5 * math.hypot(hx, hy) + G_MEM_ANIONIC_KCAL * wq)
    ga = []
    for i in range(L):
        lo = max(0, i - k_a + 1)
        hi = min(n_wa - 1, i)
        ga.append(sum(w_a[lo : hi + 1]) / ((hi - lo + 1) * k_a))
    phi_amph = sum(_softplus(-b_a * g) for g in ga) / b_a

    p_core = [1.0 / (1.0 + math.exp(max(-40.0, min(40.0, b_b * min(gd[i], gi[i]))))) for i in range(L)]
    g_celec = sum(p_core[i] * Q_scr[i] * Q_scr[i] for i in range(L)) / (sum(p_core) + 1.0) * RT_KCAL
    return (phi_dry, phi_int, phi_mix, phi_amph, -g_celec)


def test_exact_parity_against_brute_force_all_presets_and_multis() -> None:
    """Incremental pure-stdlib engine matches brute-force O(L^2) oracle to < 1e-12."""
    pred_pure = ThermoIDPPredictor(backend="pure")
    rng = random.Random(2026)

    for key, preset in PRESETS.items():
        seq = preset.sequence
        L = len(seq)
        wt_ref = _brute_force_eval_sequence_pure(seq, pred_pure)

        specs: List[List[Tuple[int, str]]] = [
            [],
            [(0, "P")],
            [(0, seq[0])],
            [(L - 1, "W")],
            [(0, "D"), (L - 1, "K")],
            [(L // 2, "E"), (L // 2 + 1, "R"), (L // 2 + 3, "F")],
        ]
        # Random singles and multi-mutants (depths 1..6)
        for _ in range(25):
            depth = rng.choice([1, 1, 2, 3, 4, 6])
            positions = rng.sample(range(L), depth)
            specs.append([(p, rng.choice(AA20)) for p in positions])

        raw = pred_pure.score_variants_raw(seq, specs)
        for i, subs in enumerate(specs):
            mut_seq = list(seq)
            for p, aa in subs:
                mut_seq[p] = aa
            m_ref = _brute_force_eval_sequence_pure("".join(mut_seq), pred_pure)
            dm_ref = [m_ref[j] - wt_ref[j] for j in range(5)]
            add_ref = dm_ref[2] + dm_ref[3] + dm_ref[4]

            assert abs(raw["dPhi_dry_beta"][i] - dm_ref[0]) < 1e-12, f"{key}[{i}] dry mismatch"
            assert abs(raw["dPhi_int_beta"][i] - dm_ref[1]) < 1e-12, f"{key}[{i}] int mismatch"
            assert abs(raw["dPhi_mix_beta"][i] - dm_ref[2]) < 1e-12, f"{key}[{i}] mix mismatch"
            assert abs(raw["dPhi_amph_alpha"][i] - dm_ref[3]) < 1e-12, f"{key}[{i}] amph mismatch"
            assert abs(raw["dNeg_core_elec"][i] - dm_ref[4]) < 1e-12, f"{key}[{i}] elec mismatch"
            assert abs(raw["pred_additive"][i] - add_ref) < 1e-12, f"{key}[{i}] additive mismatch"


def test_short_sequence_edge_cases() -> None:
    """Sequences shorter than k_b=13 / k_a=11 match brute-force oracle to < 1e-12."""
    pred_pure = ThermoIDPPredictor(backend="pure")
    for seq in ("KLVFF", "DAEFRHDSGY", "KLVFFAEDVGSN"):
        wt_ref = _brute_force_eval_sequence_pure(seq, pred_pure)
        specs = [[(0, "P")], [(len(seq) - 1, "D")], [(0, "W"), (len(seq) - 1, "K")]]
        raw = pred_pure.score_variants_raw(seq, specs)
        for i, subs in enumerate(specs):
            chars = list(seq)
            for p, aa in subs:
                chars[p] = aa
            m_ref = _brute_force_eval_sequence_pure("".join(chars), pred_pure)
            add_ref = (m_ref[2] - wt_ref[2]) + (m_ref[3] - wt_ref[3]) + (m_ref[4] - wt_ref[4])
            assert abs(raw["pred_additive"][i] - add_ref) < 1e-12


def test_pure_vs_numpy_backend_parity() -> None:
    """When NumPy is installed, pure-stdlib and NumPy backends agree to < 1e-12."""
    if not HAS_NUMPY:
        return
    pred_pure = ThermoIDPPredictor(backend="pure")
    pred_np = ThermoIDPPredictor(backend="numpy")
    rng = random.Random(1337)

    for preset in PRESETS.values():
        seq = preset.sequence
        L = len(seq)
        # Include enough singles and >= 20 multis to exercise both vectorized fast paths
        specs: List[List[Tuple[int, str]]] = [
            [(p, rng.choice(AA20))] for p in range(L)
        ]
        for _ in range(30):
            depth = rng.choice([2, 3, 4, 5])
            positions = rng.sample(range(L), depth)
            specs.append([(p, rng.choice(AA20)) for p in positions])

        r_pure = pred_pure.score_variants_raw(seq, specs)
        r_np = pred_np.score_variants_raw(seq, specs)
        for field in (
            "pred_additive",
            "pred_2macro",
            "pred_3macro_seq",
            "dF_3macro",
            "dPhi_dry_beta",
            "dPhi_int_beta",
            "dPhi_mix_beta",
            "dPhi_amph_alpha",
            "dNeg_core_elec",
        ):
            for a, b in zip(r_pure[field], r_np[field]):
                assert abs(a - b) < 1e-12, f"Backend mismatch on {field}: {a} vs {b}"
