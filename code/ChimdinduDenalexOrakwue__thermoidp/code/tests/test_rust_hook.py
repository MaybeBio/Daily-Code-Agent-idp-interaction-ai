"""Tests for optional native Rust (`thermoidp_rs`) auto-acceleration hooks."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from thermoidp import PRESETS, ThermoIDPPredictor, core, fusion, simulate_calvados2_rg


def test_missing_rust_raises_helpful_error(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(core, "HAS_RUST", False)
    monkeypatch.setattr(core, "_thermoidp_rs", None)
    with pytest.raises(ImportError, match="thermoidp\\[fast\\]"):
        ThermoIDPPredictor(backend="rust")
    with pytest.raises(ImportError, match="thermoidp\\[cg\\]"):
        simulate_calvados2_rg(PRESETS["A4_HUMAN"].sequence)


def test_rust_score_mutations_hook_dispatch(monkeypatch: pytest.MonkeyPatch) -> None:
    ab = PRESETS["A4_HUMAN"].sequence
    ref_pred = ThermoIDPPredictor(backend="pure")
    ref_res = ref_pred.score_mutations(ab, ["E22G", "I31D", "E22G:D23N"], mode="zs_additive")

    called = {"count": 0}

    def fake_score_mutations(wt_seq, muts, mode="zs_additive", offset=1):
        called["count"] += 1
        out = ref_pred.score_mutations(wt_seq, muts, mode=mode, offset=offset)
        return [
            {
                "mutant": r.mutant,
                "score": r.score,
                "mode": r.mode,
                "n_mutations": r.n_mutations,
                "d_phi_dry_beta": r.d_phi_dry_beta,
                "d_phi_int_beta": r.d_phi_int_beta,
                "d_phi_mix_beta": r.d_phi_mix_beta,
                "d_phi_amph_alpha": r.d_phi_amph_alpha,
                "d_neg_core_elec": r.d_neg_core_elec,
                "d_f_3macro": r.d_f_3macro,
            }
            for r in out
        ]

    def fake_calvados(seq, temp_k=298.0, ionic_m=0.15, ph=7.4):
        return {"rg_mean_nm": 1.62, "seq_len": len(seq), "temp_k": temp_k}

    fake_rs = SimpleNamespace(
        score_mutations=fake_score_mutations,
        simulate_calvados2_rg=fake_calvados,
    )
    monkeypatch.setattr(core, "HAS_RUST", True)
    monkeypatch.setattr(core, "_thermoidp_rs", fake_rs)

    rs_pred = ThermoIDPPredictor(backend="rust")
    rs_res = rs_pred.score_mutations(ab, ["E22G", "I31D", "E22G:D23N"], mode="zs_additive")
    assert called["count"] == 1
    for a, b in zip(ref_res, rs_res):
        assert abs(a.score - b.score) < 1e-14
        assert abs(a.d_phi_mix_beta - b.d_phi_mix_beta) < 1e-14

    rg = simulate_calvados2_rg(ab)
    assert rg["rg_mean_nm"] == 1.62


def test_rust_fusion_hook_dispatch(monkeypatch: pytest.MonkeyPatch) -> None:
    called = {"plm": 0, "af2": 0}

    def fake_plm(plm, th, weight=0.2, standardize="zscore"):
        called["plm"] += 1
        return [1.0] * len(plm)

    def fake_af2(plm, th, plddt, **kwargs):
        called["af2"] += 1
        return [2.0] * len(plm)

    monkeypatch.setattr(fusion, "_thermoidp_rs", SimpleNamespace(fuse_plm_scores=fake_plm, fuse_af2_gated=fake_af2))
    assert fusion.fuse_plm_scores([0.1, 0.2], [0.3, 0.4]) == [1.0, 1.0]
    assert fusion.fuse_af2_gated([0.1, 0.2], [0.3, 0.4], [50.0, 90.0]) == [2.0, 2.0]
    assert called == {"plm": 1, "af2": 1}
