import math
from collections import Counter

import pandas as pd
from mloda.provider import FeatureGroup

from ._cache import cached_get_json
from ._http import FetchError
from ._mobidb import AGGREGATE_SUFFIXES, fetch_mobidb
from ._windows import sliding_windows

IUPRED_URL = "https://iupred3.elte.hu/iupred3/long/{accession}.json"

# Window sizes are a choice, so they live here and are printed on the figure.
NCPR_WINDOW = 10      # Das-Pappu convention (even: 4 before, 5 after)
ENTROPY_WINDOW = 21   # complexity is normally read at this width


class MolPhaseFeaturesFeatureGroup(FeatureGroup):
    """
    Per-residue profiles from the sequence plus the two disorder authorities:

    - idr_profile: MobiDB-lite consensus scores (primary; None if MobiDB is
      unavailable)
    - idr_profile_iupred: IUPred3 long (the divergence reference; None if
      IUPred3 is unavailable or fails its length/sequence cross-checks)
    - plddt_folded_regions / seg_regions / phase_separation_curated: carried
      from the same MobiDB record for folded-region shading, panel-6
      reference marks, and the header curation flag
    - entropy_profile: Shannon entropy / log2(20) (SEG's K2 quantity),
      window 21
    - ncpr_profile: (R+K - D+E)/window, window 10 (Das-Pappu convention;
      see _windows for why this stays hand-rolled)
    - fcr_profile: (R+K + D+E)/window, same window as NCPR

    pld_profile moved to PlaacFeatureGroup (the real HMM).

    Disorder failures degrade symmetrically and loudly: one source down means
    its column is None and the figure annotates the absence; both down is a
    hard raise. There is no synthetic fallback curve.
    """

    PROVIDES = [
        "idr_profile",
        "idr_profile_iupred",
        "entropy_profile",
        "ncpr_profile",
        "fcr_profile",
        "plddt_folded_regions",
        "seg_regions",
        "phase_separation_curated",
    ]

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in cls.PROVIDES

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence"), Feature(name="uniprot_id")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        results = {name: [] for name in cls.PROVIDES}

        # Per-profile window sizes, stated on the figure. NCPR follows the
        # Das-Pappu literature convention of 10; entropy keeps 21, the
        # width SEG-style complexity is normally read at.
        entropy_window = ENTROPY_WINDOW
        ncpr_window = NCPR_WINDOW

        for seq, uid in zip(data["protein_sequence"], data["uniprot_id"]):
            if not isinstance(seq, str) or len(seq) == 0:
                raise ValueError(
                    f"Empty sequence reached the profile group for {uid!r}; "
                    "the sequence group should have raised earlier."
                )

            consensus, plddt_regions, seg_regions, curated = cls._mobidb_disorder(
                uid, len(seq)
            )
            iupred = cls._iupred_disorder(uid, seq)

            if consensus is None and iupred is None:
                raise RuntimeError(
                    f"Both disorder sources are unavailable for {uid} (MobiDB "
                    "and IUPred3). Refusing to draw a disorder panel from "
                    "nothing; rerun when at least one is reachable."
                )

            # Separate passes: the two profiles no longer share a window.
            entropy_arr = []
            for window in sliding_windows(seq, entropy_window):
                counts = Counter(window)
                entropy = 0.0
                for count in counts.values():
                    p = count / len(window)
                    entropy -= p * math.log2(p)
                entropy_arr.append(entropy / math.log2(20))  # Normalize over 20 AAs

            # NCPR and FCR are the same two counts combined differently, so
            # one pass over one window serves both:
            #   NCPR = (pos - neg)/w  -> net charge, cancels out
            #   FCR  = (pos + neg)/w  -> total charge, never cancels
            # A stretch with NCPR ~ 0 is either uncharged or charge-balanced;
            # only FCR tells those apart.
            ncpr_arr, fcr_arr = [], []
            for window in sliding_windows(seq, ncpr_window):
                counts = Counter(window)
                pos = counts['R'] + counts['K']  # His excluded (Das-Pappu convention)
                neg = counts['D'] + counts['E']
                ncpr_arr.append((pos - neg) / len(window))
                fcr_arr.append((pos + neg) / len(window))

            results["idr_profile"].append(consensus)
            results["idr_profile_iupred"].append(iupred)
            results["entropy_profile"].append(entropy_arr)
            results["ncpr_profile"].append(ncpr_arr)
            results["fcr_profile"].append(fcr_arr)
            results["plddt_folded_regions"].append(plddt_regions)
            results["seg_regions"].append(seg_regions)
            results["phase_separation_curated"].append(curated)

        for name, values in results.items():
            data[name] = values
        return data

    @staticmethod
    def _mobidb_disorder(accession, n_residues):
        """Return (consensus_scores, plddt_regions, seg_regions, curated_dbs)."""
        try:
            mobidb = fetch_mobidb(accession)
        except FetchError as exc:
            print(f"Warning: MobiDB unavailable for {accession}: {exc}")
            return None, None, None, None

        scores = (mobidb.get("prediction-disorder-mobidb_lite") or {}).get("scores")
        consensus = None
        if scores and len(scores) == n_residues:
            consensus = [float(s) for s in scores]
        elif scores:
            print(
                f"Warning: MobiDB-lite returned {len(scores)} scores for "
                f"{accession} but the sequence has {n_residues} residues; "
                "discarding rather than plotting misaligned data."
            )
        else:
            print(f"Warning: MobiDB has no mobidb_lite prediction for {accession}")

        plddt_regions = (mobidb.get("prediction-plddt-alphafold") or {}).get("regions")
        seg_regions = (mobidb.get("prediction-low_complexity-seg") or {}).get("regions")
        curated = sorted(
            key.rsplit("-", 1)[-1]
            for key in mobidb
            if key.startswith("curated-phase_separation")
            and key.rsplit("-", 1)[-1] not in AGGREGATE_SUFFIXES
        ) or None

        return consensus, plddt_regions, seg_regions, curated

    @staticmethod
    def _iupred_disorder(accession, sequence):
        """Return IUPred3-long scores, or None (never a synthetic curve)."""
        try:
            payload = cached_get_json(
                "iupred3", accession, IUPRED_URL.format(accession=accession)
            )
        except FetchError as exc:
            print(f"Warning: IUPred3 unavailable for {accession}: {exc}")
            return None

        # IUPred3 echoes the sequence it scored: a free alignment check.
        echoed = payload.get("sequence")
        if echoed and echoed != sequence:
            print(
                f"Warning: IUPred3 scored a different sequence for {accession} "
                f"({len(echoed)} aa vs UniProt's {len(sequence)} aa); discarding."
            )
            return None

        scores = payload.get("iupred2") or []
        if len(scores) != len(sequence):
            print(
                f"Warning: IUPred3 returned {len(scores)} scores for "
                f"{accession} against {len(sequence)} residues; discarding."
            )
            return None
        return [float(s) for s in scores]
