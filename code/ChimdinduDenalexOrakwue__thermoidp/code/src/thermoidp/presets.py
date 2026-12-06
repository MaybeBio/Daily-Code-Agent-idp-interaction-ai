"""Built-in amyloid / IDP preset sequences and verified ProteinGym v1.3 metrics."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple


@dataclass(frozen=True)
class PresetProtein:
    """Canonical disordered amyloid / self-assembly benchmark preset."""

    key: str
    uniprot_id: str
    name: str
    short_name: str
    dms_id: str
    sequence: str
    domain_range: str
    uniprot_start: int
    assay_polarity: int  # +1: higher score = higher DMS_score; -1: inverse toxicity readout
    n_variants: int
    zs_additive_spearman: float
    zs_3macro_cg_spearman: float
    example_mutations: Tuple[str, ...]
    example_offset: int
    notes: str


PRESETS: Dict[str, PresetProtein] = {
    "A4_HUMAN": PresetProtein(
        key="A4_HUMAN",
        uniprot_id="A4_HUMAN",
        name="Amyloid-beta 42 (APP 672-713)",
        short_name="Abeta42",
        dms_id="A4_HUMAN_Seuma_2022",
        sequence="DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA",
        domain_range="672-713",
        uniprot_start=672,
        assay_polarity=+1,
        n_variants=14811,
        zs_additive_spearman=0.4055,
        zs_3macro_cg_spearman=0.4747,
        example_mutations=("E22G", "A21G", "D23N", "E22Q", "E22K", "I31D", "I32P", "E22G:D23N"),
        example_offset=1,
        notes=(
            "Seuma et al. (2022) yeast DHFR nucleation DMS (796 singles + 14,015 doubles). "
            "Use offset=1 for standard Abeta42 numbering (E22G Arctic) or offset=672 for full APP numbering (E693G)."
        ),
    ),
    "TADBP_HUMAN": PresetProtein(
        key="TADBP_HUMAN",
        uniprot_id="TADBP_HUMAN",
        name="TDP-43 Low-Complexity Domain (267-414)",
        short_name="TDP-43 LCD",
        dms_id="TADBP_HUMAN_Bolognesi_2019",
        sequence=(
            "NRQLERSGRFGGNPGGFGNQGGFGNSRGGGAGLGNNQGSNMGGGMNFGAFSINPAMMAAAQAALQSSW"
            "GMMGMLASQQNQSGPSGNNQNQGNMQREPNQAFGSGNNSYSGSNSGAAIGWGSASNAGSGSGFNGGFG"
            "SSMDSKSSGWGM"
        ),
        domain_range="267-414",
        uniprot_start=267,
        assay_polarity=-1,
        n_variants=1196,
        zs_additive_spearman=-0.7145,
        zs_3macro_cg_spearman=-0.7241,
        example_mutations=("A321V", "M337V", "G294A", "G298S", "Q331K", "I318P"),
        example_offset=267,
        notes=(
            "Bolognesi et al. (2019) yeast toxicity DMS (1,196 singles). "
            "Solid cross-beta aggregation reduces toxicity in yeast, producing a strong inverse "
            "biophysical correlation (rho = -0.7145). Use offset=267 for UniProt ALS numbering (A321V) "
            "or offset=1 for 1-based LCD numbering (A55V)."
        ),
    ),
    "SYUA_HUMAN": PresetProtein(
        key="SYUA_HUMAN",
        uniprot_id="SYUA_HUMAN",
        name="Alpha-Synuclein (1-140)",
        short_name="alpha-Synuclein",
        dms_id="SYUA_HUMAN_Newberry_2020",
        sequence=(
            "MDVYMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLFVGSKTKEGVVHGVATVAEKTKEQVTNVGG"
            "AVVTGVTAVAQKTVEGAGSIAAATGYVKKDQLGKNEEGAPQEGILEDMPVDPDNEAFEMPSEEGFQDF"
            "EPEA"
        ),
        domain_range="1-140",
        uniprot_start=1,
        assay_polarity=+1,
        n_variants=2497,
        zs_additive_spearman=0.4945,
        zs_3macro_cg_spearman=0.5131,
        example_mutations=("A53T", "A30P", "E46K", "G51D", "V70P", "V71D"),
        example_offset=1,
        notes=(
            "Newberry et al. (2020) yeast membrane-toxicity DMS (2,497 singles; exact ProteinGym v1.3 target_seq). "
            "Driven predominantly by amphipathic membrane-interface alpha-helix formation."
        ),
    ),
}

_ALIASES: Dict[str, str] = {
    "a4": "A4_HUMAN",
    "a4_human": "A4_HUMAN",
    "abeta": "A4_HUMAN",
    "abeta42": "A4_HUMAN",
    "a4_human_seuma_2022": "A4_HUMAN",
    "tadbp": "TADBP_HUMAN",
    "tadbp_human": "TADBP_HUMAN",
    "tdp43": "TADBP_HUMAN",
    "tdp-43": "TADBP_HUMAN",
    "tdp43_lcd": "TADBP_HUMAN",
    "tadbp_human_bolognesi_2019": "TADBP_HUMAN",
    "syua": "SYUA_HUMAN",
    "syua_human": "SYUA_HUMAN",
    "asyn": "SYUA_HUMAN",
    "alpha-synuclein": "SYUA_HUMAN",
    "alphasyn": "SYUA_HUMAN",
    "syua_human_newberry_2020": "SYUA_HUMAN",
}


def get_preset(name: str) -> PresetProtein:
    """Look up a built-in preset by UniProt ID or common alias (case-insensitive)."""
    key = _ALIASES.get(name.strip().lower())
    if key is None:
        valid = ", ".join(sorted(PRESETS.keys()))
        raise KeyError(f"Unknown preset {name!r}. Available presets: {valid}")
    return PRESETS[key]
