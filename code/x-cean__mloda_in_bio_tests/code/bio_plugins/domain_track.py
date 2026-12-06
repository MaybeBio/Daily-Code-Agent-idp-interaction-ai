import pandas as pd
from mloda.provider import FeatureGroup

from ._http import FetchError
from ._mobidb import fetch_mobidb

# The lanes the figure draws. Domain and Zinc finger are folded structure
# (also shaded down through every trace row); Region carries the curated
# "Disordered" spans (ground truth for panel 1) and Compositional bias the
# low-complexity spans (ground truth for panel 6).
LANE_TYPES = ("Domain", "Zinc finger", "Region", "Compositional bias")

FOLDED_TYPES = ("Domain", "Zinc finger")


class DomainTrackFeatureGroup(FeatureGroup):
    """
    Normalizes UniProt's curated features array into the spans the figure's
    feature track draws. Pfam (via MobiDB) is used only as a silent
    cross-check: a Pfam domain with no overlapping UniProt annotation is
    warned about, never drawn.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name == "domain_track"

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="uniprot_features"), Feature(name="uniprot_id")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        tracks = []
        for _, row in data.iterrows():
            track = cls._normalize(row["uniprot_features"] or [])
            cls._pfam_cross_check(row["uniprot_id"], track)
            tracks.append(track)
        data["domain_track"] = tracks
        return data

    @staticmethod
    def _normalize(uniprot_features):
        track = []
        for feature in uniprot_features:
            if feature.get("type") not in LANE_TYPES:
                continue
            location = feature.get("location", {})
            start = location.get("start", {}).get("value")
            end = location.get("end", {}).get("value")
            if start is None or end is None:
                # Positionally unresolved feature; nothing to draw.
                continue
            track.append(
                {
                    "type": feature["type"],
                    "start": int(start),
                    "end": int(end),
                    "description": feature.get("description", ""),
                }
            )
        return track

    @staticmethod
    def _pfam_cross_check(accession, track):
        try:
            mobidb = fetch_mobidb(accession)
        except FetchError:
            return  # cross-check is best-effort; MobiDB failure handled by panel 1
        pfam = mobidb.get("homology-domain-pfam")
        if not pfam:
            return

        folded = [t for t in track if t["type"] in FOLDED_TYPES]
        regions = pfam.get("regions") or []
        ids = pfam.get("regions_ids") or [""] * len(regions)
        names = pfam.get("regions_names") or [""] * len(regions)
        for (start, end), pfam_id, name in zip(regions, ids, names):
            overlaps = any(
                t["start"] <= end and start <= t["end"] for t in folded
            )
            if not overlaps:
                print(
                    f"Warning: Pfam {pfam_id} ({name}) at {start}-{end} has no "
                    f"overlapping UniProt Domain/Zinc finger annotation for "
                    f"{accession}"
                )
