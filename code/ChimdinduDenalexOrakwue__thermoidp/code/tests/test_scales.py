"""Tests for primary-source physical-chemistry scales and biophysical invariants."""

from __future__ import annotations

import math

from thermoidp import (
    AA20,
    CALVADOS_LAM,
    CALVADOS_Q,
    CF_ALPHA,
    CF_BETA,
    KD_HYDRO,
    PACE_HELIX,
    PRESETS,
    RT_KCAL,
    TOP_IDP,
    U_STACK_KCAL,
    WW_IF,
    WW_OCT,
    ThermoIDPPredictor,
    compute_disorder_descriptors,
    score_mutations,
)


def test_published_scale_tables_exact() -> None:
    """Verify primary-source White Lab Wimley-White (1996), KD82, CF78, Pace98 tables."""
    for table in (WW_OCT, WW_IF, KD_HYDRO, CF_BETA, CF_ALPHA, PACE_HELIX, CALVADOS_LAM, CALVADOS_Q, TOP_IDP):
        assert len(table) == 20
        assert set(table.keys()) == set(AA20)

    # White Lab UC Irvine Wimley-White (1996) primary values
    assert WW_OCT["F"] == -1.71
    assert WW_OCT["W"] == -2.09
    assert WW_OCT["Y"] == -0.71
    assert WW_OCT["V"] == -0.46
    assert WW_OCT["I"] == -1.12
    assert WW_OCT["L"] == -1.25
    assert WW_OCT["G"] == 1.15
    assert WW_OCT["D"] == 3.64
    assert WW_OCT["E"] == 3.63

    assert WW_IF["F"] == -1.13
    assert WW_IF["W"] == -1.85
    assert WW_IF["Y"] == -0.94
    assert WW_IF["V"] == 0.07
    assert WW_IF["I"] == -0.31
    assert WW_IF["L"] == -0.56
    assert WW_IF["G"] == 0.01
    assert WW_IF["D"] == 1.23
    assert WW_IF["E"] == 2.02

    assert PACE_HELIX["A"] == 0.00
    assert PACE_HELIX["P"] == 3.16
    assert KD_HYDRO["I"] == 4.5
    assert KD_HYDRO["R"] == -4.5
    assert math.isclose(RT_KCAL, 0.5921868, abs_tol=1e-12)
    assert math.isclose(
        U_STACK_KCAL,
        2.0 * 0.7155 * RT_KCAL / 0.48 * math.exp(-1.274 * 0.48),
        abs_tol=1e-15,
    )


def test_biophysical_amyloid_sign_invariants() -> None:
    """Verify canonical fAD (Abeta42), ALS (TDP-43), and PD (aSyn) biophysical signs."""
    # Abeta42: fAD Arctic E22G, Dutch E22Q, Iowa D23N > WT (0) > core disruption I31D, I32P
    ab = PRESETS["A4_HUMAN"]
    res_add = score_mutations(ab.sequence, ["E22G", "E22Q", "D23N", "WT", "I31D", "I32P"], mode="zs_additive")
    assert res_add[0].score > 0.0
    assert res_add[1].score > 0.0
    assert res_add[2].score > 0.0
    assert res_add[3].score == 0.0
    assert res_add[4].score < -0.5
    assert res_add[5].score < -0.5

    res_3m = score_mutations(ab.sequence, ["E22G", "E22Q", "D23N", "I31D", "I32P"], mode="zs_3macro")
    assert res_3m[0].score > 0.5 and res_3m[1].score > 0.0 and res_3m[2].score > 0.0
    assert res_3m[3].score < -1.0 and res_3m[4].score < -1.0

    # TDP-43 LCD (offset=267): A321V accelerates solid aggregation (>0); I318P & Q331K disrupt (<0)
    td = PRESETS["TADBP_HUMAN"]
    td_res = score_mutations(td.sequence, ["A321V", "I318P", "Q331K"], mode="zs_3macro", offset=267)
    assert td_res[0].score > 0.0
    assert td_res[1].score < 0.0
    assert td_res[2].score < 0.0

    # alpha-Synuclein: V70P & V71D disrupt amphipathic membrane helix (<0)
    sy = PRESETS["SYUA_HUMAN"]
    sy_res = score_mutations(sy.sequence, ["V70P", "V71D"], mode="zs_3macro", offset=1)
    assert sy_res[0].score < 0.0
    assert sy_res[1].score < 0.0


def test_local_breakdown_algebraic_identities() -> None:
    """Verify local physical-chemistry breakdown terms sum identically to g_mix_b and g_hel_a deltas."""
    pred = ThermoIDPPredictor(backend="pure")
    ab = PRESETS["A4_HUMAN"].sequence
    muts = ["E22G", "A21G", "D23N", "I31D", "I32P", "F19W", "E22G:D23N:I31P"]
    results = pred.score_mutations(ab, muts, mode="zs_additive")

    for r in results:
        # Exact channel sum identity in zs_additive
        assert abs((r.d_phi_mix_beta + r.d_phi_amph_alpha + r.d_neg_core_elec) - r.score) < 1e-14
        # Exact local scale identity for g_mix_b and g_hel_a
        bd = r.breakdown
        reconstructed_mix = (
            0.5 * (bd.hydropathy_kd_kcal + bd.octanol_transfer_kcal)
            + bd.beta_propensity_kcal
            + bd.proline_penalty_kcal
            + bd.charge_stack_kcal
        )
        reconstructed_hel = bd.interface_transfer_kcal + bd.helix_propensity_kcal

        # Compare directly against predictor residue tables
        from thermoidp.core import parse_mutant_string
        from thermoidp.scales import AA_TO_IDX

        subs = parse_mutant_string(r.mutant, offset=1, wt_seq=ab)
        exact_mix = sum(pred.g_mix_b[AA_TO_IDX[aa]] - pred.g_mix_b[AA_TO_IDX[ab[p]]] for p, aa in subs)
        exact_hel = sum(pred.g_hel_a[AA_TO_IDX[aa]] - pred.g_hel_a[AA_TO_IDX[ab[p]]] for p, aa in subs)
        assert abs(reconstructed_mix - exact_mix) < 1e-14
        assert abs(reconstructed_hel - exact_hel) < 1e-14


def test_disorder_descriptors() -> None:
    """Uversky CH and TOP-IDP separate charged IDP from hydrophobic core sequence."""
    idp_seq = "EKEKEKSPSQSGEKEKEKSPSQSGEKEKEKSPSQSG"
    hyd_seq = "IVLFWVAIVLFWVAIVLFWVAIVLFWVAIVLFWVAI"
    d_idp = compute_disorder_descriptors(idp_seq)
    d_hyd = compute_disorder_descriptors(hyd_seq)
    assert d_idp["uversky_ch_dist"] > 0.0
    assert d_hyd["uversky_ch_dist"] < 0.0
    assert d_idp["mean_top_idp"] > d_hyd["mean_top_idp"]
