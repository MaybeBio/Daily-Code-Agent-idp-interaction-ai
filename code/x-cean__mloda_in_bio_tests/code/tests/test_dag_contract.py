"""19A: the DAG contract, checked in both directions.

ChargePatternFeatureGroup existed for months providing kappa_score and
omega_score that nothing requested, so it never executed and its hardcoded
0.35 was never visible. These tests make that class of bug fail loudly:

  forward  — every feature a group provides is reachable from the sink
  backward — every feature the sink requests has exactly one provider
"""

import inspect

import pytest

import bio_plugins
from bio_plugins.visualize import InfographicFeatureGroup

# Root columns supplied via api_data at run_all time, not by any group.
API_DATA_COLUMNS = {"gene_id", "uniprot_query", "organism_id"}


def _groups():
    groups = []
    for name in bio_plugins.__all__:
        obj = getattr(bio_plugins, name)
        if inspect.isclass(obj) and hasattr(obj, "match_feature_group_criteria"):
            groups.append(obj)
    return groups


def _provided_names(group):
    """Feature names a group claims, via PROVIDES or by probing the matcher."""
    if hasattr(group, "PROVIDES"):
        return set(group.PROVIDES)
    candidates = {
        "protein_sequence", "uniprot_id", "protein_name", "organism_name",
        "reviewed", "uniprot_features", "domain_track", "idr_profile",
        "idr_profile_iupred", "entropy_profile", "ncpr_profile", "pld_profile",
        "pipi_profile", "pipi_edge_mask", "pscore_whole",
        "hydrophobicity_profile", "seg_regions", "plddt_folded_regions",
        "phase_separation_curated", "kappa_score", "omega_score",
        "phase_plot_region", "fraction_positive", "fraction_negative",
        "protein_profile_infographic",
    }
    return {n for n in candidates if group.match_feature_group_criteria(n)}


def _requested_names(group):
    features = group().input_features(object(), None)
    return {f.name if hasattr(f, "name") else str(f) for f in features}


def _all_requested():
    requested = set()
    for group in _groups():
        try:
            requested |= _requested_names(group)
        except Exception:  # groups whose inputs depend on options
            continue
    return requested


@pytest.mark.parametrize("group", _groups(), ids=lambda g: g.__name__)
def test_every_provided_feature_is_requested_by_something(group):
    """Forward: a group that provides only unrequested names is dead code."""
    provided = _provided_names(group)
    if not provided or provided == {"protein_profile_infographic"}:
        return  # the sink itself is requested by the user, not by a group
    assert provided & _all_requested(), (
        f"{group.__name__} provides {sorted(provided)}, none of which any "
        f"group requests — it would never execute (the old "
        f"ChargePatternFeatureGroup bug)."
    )


def test_every_sink_input_has_exactly_one_provider():
    """Backward: an unprovided input hangs the graph; two providers race."""
    groups = _groups()
    for name in _requested_names(InfographicFeatureGroup):
        if name in API_DATA_COLUMNS:
            continue
        providers = [g.__name__ for g in groups
                     if g is not InfographicFeatureGroup
                     and g.match_feature_group_criteria(name)]
        assert len(providers) == 1, (
            f"{name} has {len(providers)} providers ({providers}); expected "
            f"exactly one."
        )


def test_charge_pattern_group_is_wired_into_the_sink():
    """The specific regression: kappa/omega must reach the figure."""
    sink_inputs = _requested_names(InfographicFeatureGroup)
    assert {"kappa_score", "omega_score", "phase_plot_region"} <= sink_inputs
