import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from afconf import benchmark, domains, interface, io, regions, seqfeatures  # noqa: E402

PDB = """ATOM      1  N   MET A   1      10.000  10.000  10.000  1.00 91.50           N
ATOM      2  CA  MET A   1      11.000  10.000  10.000  1.00 91.50           C
ATOM      3  CA  GLY A   2      14.800  10.000  10.000  1.00 45.25           C
ATOM      4  CA  TYR B   1      20.000  10.000  10.000  1.00 70.00           C
"""


def test_parse_pdb_reads_sequence_plddt_and_chains():
    m = io.parse_pdb(PDB, "X")
    assert m.sequence == "MGY"
    assert m.plddt.tolist() == [91.5, 45.25, 70.0]
    assert m.chain_ids.tolist() == ["A", "A", "B"]
    assert m.ca_xyz.shape == (3, 3)


def test_parse_pdb_rejects_empty():
    with pytest.raises(ValueError):
        io.parse_pdb("HEADER nothing")


def test_bundled_models_match_uniprot_length():
    for f in (ROOT / "data" / "models").glob("*.pdb.gz"):
        acc = f.name.split(".")[0]
        m = io.read_model(f)
        ann = io.read_uniprot_features(ROOT / "data" / "uniprot" / f"{acc}.json")
        assert len(m) == ann["length"], acc
        assert io.read_pae(ROOT / "data" / "pae" / f"{acc}.npz").shape == (len(m), len(m))


def test_pae_roundtrip_resolution_and_range():
    pae = io.read_pae(ROOT / "data" / "pae" / "P35637.npz")
    assert pae.min() >= 0 and pae.max() <= 31.875


def test_band_fractions_sum_to_one():
    f = regions.band_fractions(np.array([10, 55, 75, 95, 49.9, 90.0]))
    assert sum(f.values()) == pytest.approx(1.0)
    assert f["very high (>=90)"] == pytest.approx(2 / 6)


def test_smooth_preserves_constants_and_length():
    x = np.full(30, 7.0)
    assert np.allclose(regions.smooth(x, 11), 7.0)
    assert len(regions.smooth(np.arange(10), 5)) == 10


def test_runs():
    assert regions.runs([0, 1, 1, 0, 1]) == [(1, 3), (4, 5)]
    assert regions.runs([0, 0]) == []


def test_disordered_mask_finds_long_low_region_and_ignores_short_loop():
    p = np.full(200, 90.0)
    p[60:70] = 30          # short loop: must be ignored (< min_len)
    p[120:180] = 30        # long region
    m = regions.disordered_mask(p)
    assert m[130:170].all() and not m[:100].any()


def test_disordered_mask_bridges_small_gap():
    p = np.full(150, 30.0)
    p[70:73] = 80          # 3-residue spike inside a disordered region
    assert regions.disordered_mask(p, window=1).all()


def test_segments_cover_sequence_exactly():
    p = np.r_[np.full(80, 90.0), np.full(60, 30.0), np.full(40, 90.0)]
    seg = regions.segments(p)
    assert sum(s["length"] for s in seg) == len(p)
    assert [s["state"] for s in seg] == ["ordered", "disordered", "ordered"]


def _two_domain_pae(n1=60, n2=70, inter=25.0, intra=2.0):
    n = n1 + n2
    pae = np.full((n, n), inter)
    pae[:n1, :n1] = intra
    pae[n1:, n1:] = intra
    return pae


def test_pae_domains_split_two_domains():
    pae = _two_domain_pae()
    doms = domains.pae_domains(pae, np.full(130, 90.0))
    assert [(d["start"], d["end"]) for d in doms] == [(1, 60), (61, 130)]


def test_pae_domains_single_rigid_protein_is_one_domain_and_ignores_low_confidence():
    n = 120
    plddt = np.full(n, 90.0)
    plddt[80:] = 30
    doms = domains.pae_domains(np.full((n, n), 3.0), plddt)
    assert [(d["start"], d["end"]) for d in doms] == [(1, 80)]


def test_windowed_entropy_low_complexity_vs_diverse():
    low = seqfeatures.windowed_entropy("G" * 40 + "SGSGSGSG" * 5, 25)
    div = seqfeatures.windowed_entropy("ACDEFGHIKLMNPQRSTVWY" * 4, 25)
    assert low[20] < 0.1
    assert div[40] > 4.0


def test_prion_like_fraction_and_composition():
    s = "QNSGY" * 10 + "AAAAA" * 10
    f = seqfeatures.prion_like_fraction(s, 11)
    assert f[10] == pytest.approx(1.0) and f[-5] == pytest.approx(0.0)
    c = seqfeatures.composition_table("GGGGAAAAYY")
    assert c["frac_G"] == pytest.approx(0.4) and c["frac_aromatic"] == pytest.approx(0.2)


def test_chain_pair_pae_and_interface_metrics():
    lengths = [30, 20]
    pae = np.full((50, 50), 20.0)
    pae[:30, :30] = 2.0
    pae[30:, 30:] = 2.0
    pae[25:30, 30:35] = 3.0     # confident interface block
    pae[30:35, 25:30] = 3.0
    cp = interface.chain_pair_pae(pae, lengths)
    assert cp.shape == (2, 2) and cp[0, 0] == pytest.approx(2.0) and cp[0, 1] > 15
    xyz = np.zeros((50, 3))
    xyz[:, 0] = np.r_[np.arange(30) * 3.8, 200 + np.arange(20) * 3.8]
    xyz[30:35, 0] = xyz[29, 0] + 4.0 + np.arange(5) * 0.1   # chain B start touches chain A end
    res = interface.interface_pae(pae, xyz, lengths, cutoff=8.0)
    assert res["n_interface_a"] > 0 and res["n_interface_b"] > 0
    assert res["mean_pae"] < 6 and res["frac_pairs_lt5"] > 0.5


def test_interface_pae_no_contact_returns_nan():
    xyz = np.zeros((10, 3)); xyz[5:, 0] = 500
    r = interface.interface_pae(np.ones((10, 10)), xyz, [5, 5])
    assert r["n_interface_a"] == 0 and np.isnan(r["mean_pae"])


def test_auroc_known_values():
    assert benchmark.auroc([3, 4, 5], [0, 1, 2]) == 1.0
    assert benchmark.auroc([0, 1, 2], [3, 4, 5]) == 0.0
    assert benchmark.auroc([1, 1], [1, 1]) == 0.5
    rng = np.random.default_rng(1)
    assert benchmark.auroc(rng.normal(0, 1, 4000), rng.normal(0, 1, 4000)) == pytest.approx(0.5, abs=0.03)


def test_annotation_masks_exclude_overlap():
    feats = [{"type": "Region", "start": 1, "end": 50, "description": "Disordered"},
             {"type": "Domain", "start": 40, "end": 80, "description": "RRM"}]
    dis, stru = benchmark.annotation_masks(feats, 100)
    assert dis.sum() == 39 and stru.sum() == 30 and not (dis & stru).any()


def test_published_headline_numbers_reproduce():
    sys.path.insert(0, str(ROOT / "scripts"))
    import run_analysis  # noqa: E402
    out = run_analysis.main()
    assert out["auroc_lowplddt_vs_uniprot_disorder"] > 0.98
    assert out["spearman_plddt_vs_entropy25"][0] > 0.5
    assert out["pae_domain_recall_mean"] > 0.9
