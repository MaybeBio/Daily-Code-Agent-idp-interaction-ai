#!/usr/bin/env python3
"""Fast sequence-module & block-grammar screening for 1 to 1,000+ proteins.

Separates folded domains from continuous IDRs (when --modules is provided) so
folded globular cores never dilute IDR charge/sticker statistics, then computes
per-IDR analytical polymer-physics descriptors (FCR, NCPR, SCD, kappa, omega,
aromatic density/spacing, R/(R+K), Q/N/G/S fraction) plus vectorized
NARDINI-style 8-group blockiness z-scores against composition-matched sequence
scrambles.

Outputs descriptive physical architecture tags (never an uncalibrated LLPS
pass/fail cutoff). Runs in seconds for hundreds of proteins on CPU.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "phaseagent-mplconfig"))


def _get_sequence_parameters_cls():
    try:
        from localcider.sequenceParameters import SequenceParameters
        return SequenceParameters
    except ImportError:
        return None

_VALID_AA = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_IDX = {aa: i for i, aa in enumerate(_VALID_AA)}

_GROUPS: dict[str, str] = {
    "pol": "STNQCH",
    "hyd": "ILMV",
    "pos": "RK",
    "neg": "DE",
    "aro": "FWY",
    "ala": "A",
    "pro": "P",
    "gly": "G",
}

_HOMO_KEYS = ("pol", "hyd", "pos", "neg", "aro", "ala", "pro", "gly")
_HETERO_PAIRS = (
    ("pos", "neg"),
    ("pol", "aro"),
    ("pos", "aro"),
    ("neg", "aro"),
    ("pol", "hyd"),
    ("pos", "pol"),
    ("neg", "pol"),
    ("aro", "gly"),
)


def _emit_error(code: str, message: str) -> int:
    sys.stdout.write(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False) + "\n")
    return 1


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id = ""
    cur_seq: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith(">"):
            if cur_id:
                records.append((cur_id, "".join(cur_seq)))
            token = line[1:].split()[0]
            # Handle UniProt >sp|P35637|FUS_HUMAN gracefully while keeping exact ID map
            parts = token.split("|")
            cur_id = parts[1] if len(parts) >= 2 and parts[0] in {"sp", "tr"} else token
            cur_seq = []
        elif line:
            cur_seq.append(line)
    if cur_id:
        records.append((cur_id, "".join(cur_seq)))
    return records


def _load_modules(path: Path) -> dict[str, list[dict]]:
    text = path.read_text(encoding="utf-8").strip()
    if not text:
        return {}
    lines = [ln for ln in text.splitlines() if ln.strip()]
    delim = "\t" if "\t" in lines[0] else ","
    reader = csv.DictReader(lines, delimiter=delim)
    out: dict[str, list[dict]] = {}
    for row in reader:
        acc = (row.get("accession") or row.get("uniprot") or row.get("id") or "").strip()
        mtype = (row.get("module_type") or row.get("type") or "").strip()
        if not acc or not mtype:
            continue
        start = int(row["start"])
        end = int(row["end"])
        if start < 1 or end < start:
            raise ValueError(f"{acc}: invalid 1-based module coordinates {start}-{end}")
        out.setdefault(acc, []).append(
            {
                "module_type": mtype,
                "start": start,
                "end": end,
                "label": (row.get("label") or row.get("name") or mtype).strip(),
                "source": (row.get("source") or "provided_modules").strip(),
            }
        )
    return out


def _compute_scd(seq: str) -> float:
    n = len(seq)
    if n < 2:
        return 0.0
    q = np.zeros(n, dtype=np.float64)
    for i, ch in enumerate(seq):
        if ch in ("R", "K"):
            q[i] = 1.0
        elif ch in ("D", "E"):
            q[i] = -1.0
    nz = np.flatnonzero(q)
    if len(nz) < 2:
        return 0.0
    qv = q[nz]
    diff = np.abs(nz[:, None] - nz[None, :])
    upper = np.triu_indices(len(nz), k=1)
    vals = qv[upper[0]] * qv[upper[1]] * np.sqrt(diff[upper])
    return float(vals.sum() / n)


def _aromatic_spacing_stats(seq: str) -> tuple[int, float | None]:
    pos = [i for i, ch in enumerate(seq) if ch in ("F", "W", "Y")]
    if len(pos) < 3:
        return len(pos), None
    gaps = np.diff(pos).astype(np.float64)
    mean_gap = float(gaps.mean())
    if mean_gap <= 0:
        return len(pos), None
    return len(pos), float(gaps.std(ddof=0) / mean_gap)


def _rg_motif_count(seq: str) -> int:
    cnt = 0
    for i in range(len(seq) - 1):
        pair = seq[i : i + 2]
        if pair in ("RG", "GR"):
            cnt += 1
    return cnt


def _vectorized_block_zscores(
    seq: str,
    *,
    n_scrambles: int,
    window: int,
    rng: np.random.Generator,
) -> dict[str, float | None]:
    L = len(seq)
    all_keys = [f"{g}-{g}" for g in _HOMO_KEYS] + [f"{a}-{b}" for a, b in _HETERO_PAIRS]
    if n_scrambles < 20 or L < max(20, window + 2):
        return {k: None for k in all_keys}

    arr = np.fromiter((_AA_TO_IDX[ch] for ch in seq), dtype=np.uint8, count=L)
    # Generate (n_scrambles, L) permutations via argsort of uniform random matrix
    perms = np.argsort(rng.random((n_scrambles, L)), axis=1)
    null_arr = arr[perms]  # shape (n_scrambles, L)
    stacked = np.vstack([arr[None, :], null_arr])  # shape (1 + n_scrambles, L)

    kernel = np.ones(window, dtype=np.float64) / float(window)
    n_win = L - window + 1

    # Compute smoothed window fractions for eligible groups: shape (1 + n_scrambles, n_win)
    win_fracs: dict[str, np.ndarray] = {}
    counts: dict[str, int] = {}
    for gname, chars in _GROUPS.items():
        idxs = [_AA_TO_IDX[c] for c in chars]
        mask = np.isin(stacked, idxs).astype(np.float64)
        cnt = int(mask[0].sum())
        counts[gname] = cnt
        if cnt >= 3:
            # 1D valid convolution along sequence axis via cumulative sum
            csum = np.pad(np.cumsum(mask, axis=1), ((0, 0), (1, 0)))
            win_fracs[gname] = (csum[:, window:] - csum[:, :-window]) / float(window)
            assert win_fracs[gname].shape == (1 + n_scrambles, n_win)

    z_out: dict[str, float | None] = {}
    for g in _HOMO_KEYS:
        key = f"{g}-{g}"
        if counts[g] < max(4, int(math.ceil(0.08 * L))) or g not in win_fracs:
            z_out[key] = None
            continue
        wf = win_fracs[g]
        f_mean = counts[g] / float(L)
        stat = np.mean((wf - f_mean) ** 2, axis=1)
        mu = float(stat[1:].mean())
        sd = float(stat[1:].std(ddof=1))
        z_out[key] = round(float((stat[0] - mu) / sd), 4) if sd > 1e-12 else None

    for a, b in _HETERO_PAIRS:
        key = f"{a}-{b}"
        if counts[a] < 3 or counts[b] < 3 or a not in win_fracs or b not in win_fracs:
            z_out[key] = None
            continue
        # Local segregation asymmetry between group a and group b
        diff = win_fracs[a] - win_fracs[b]
        mean_diff = (counts[a] - counts[b]) / float(L)
        stat = np.mean((diff - mean_diff) ** 2, axis=1)
        mu = float(stat[1:].mean())
        sd = float(stat[1:].std(ddof=1))
        z_out[key] = round(float((stat[0] - mu) / sd), 4) if sd > 1e-12 else None

    return z_out


def _analyze_idr(
    seq: str,
    *,
    n_scrambles: int,
    window: int,
    rng: np.random.Generator,
    use_localcider: bool = True,
) -> dict:
    L = len(seq)
    cnt_r = seq.count("R")
    cnt_k = seq.count("K")
    cnt_d = seq.count("D")
    cnt_e = seq.count("E")
    pos_frac = (cnt_r + cnt_k) / L
    neg_frac = (cnt_d + cnt_e) / L
    fcr = pos_frac + neg_frac
    ncpr = pos_frac - neg_frac
    aro_cnt, aro_cv = _aromatic_spacing_stats(seq)
    aro_frac = aro_cnt / L
    qn_gs_frac = sum(seq.count(c) for c in "QNGS") / L
    pro_gly_frac = (seq.count("P") + seq.count("G")) / L
    rk_ratio = round(cnt_r / (cnt_r + cnt_k), 4) if (cnt_r + cnt_k) > 0 else None
    scd = _compute_scd(seq)
    rg_count = _rg_motif_count(seq)

    kappa = None
    omega = None
    das_pappu_region = None
    if use_localcider:
        sp_cls = _get_sequence_parameters_cls()
        if sp_cls is not None:
            sp = sp_cls(seq)
            kv = float(sp.get_kappa())
            kappa = None if kv < 0 else round(kv, 4)
            ov = float(sp.get_Omega())
            omega = None if ov < 0 else round(ov, 4)
            das_pappu_region = int(sp.get_phasePlotRegion())

    zmap = _vectorized_block_zscores(seq, n_scrambles=n_scrambles, window=window, rng=rng)
    valid_z = [(k, v) for k, v in zmap.items() if v is not None]
    valid_z.sort(key=lambda kv: abs(kv[1]), reverse=True)

    return {
        "length": L,
        "fcr": round(fcr, 4),
        "ncpr": round(ncpr, 4),
        "fraction_positive": round(pos_frac, 4),
        "fraction_negative": round(neg_frac, 4),
        "kappa": kappa,
        "scd": round(scd, 4),
        "omega": omega,
        "das_pappu_region": das_pappu_region,
        "aromatic_fraction": round(aro_frac, 4),
        "aromatic_count": aro_cnt,
        "aromatic_spacing_cv": None if aro_cv is None else round(aro_cv, 4),
        "arg_lys_ratio": rk_ratio,
        "qn_gs_fraction": round(qn_gs_frac, 4),
        "pro_gly_fraction": round(pro_gly_frac, 4),
        "rg_gr_dipeptide_count": rg_count,
        "block_zscores": zmap,
        "top_block_features": [{"feature": k, "z": v} for k, v in valid_z[:5]],
        "max_abs_block_z": valid_z[0][1] if valid_z else None,
    }


def _classify_protein_architecture(idr_entries: list[dict], folded_entries: list[dict]) -> tuple[list[str], str]:
    tags: list[str] = []
    notes: list[str] = []

    filament_tokens = ("intermediate_filament", "if_rod", "keratin", "pf00038", "collagen")
    filament_hits = [
        f
        for f in folded_entries
        if any(tok in f"{f.get('label', '')} {f.get('source', '')}".lower() for tok in filament_tokens)
    ]
    if filament_hits:
        tags.append("cytoskeletal_or_structural_filament_reference")
        notes.append(
            "structural_filament="
            + ",".join(f"{f['label']}({f['start']}-{f['end']})" for f in filament_hits[:3])
        )

    has_folded = len(folded_entries) > 0
    has_idr = len(idr_entries) > 0

    for entry in idr_entries:
        m = entry["metrics"]
        coord = f"{entry['start']}-{entry['end']}"
        z = m["block_zscores"]
        z_pn = z.get("pos-neg")
        z_aa = z.get("aro-aro")
        z_pp = z.get("pol-pol")

        if m["fcr"] >= 0.25 and abs(m["ncpr"]) <= 0.12 and (
            (z_pn is not None and z_pn >= 2.0) or (m["kappa"] is not None and m["kappa"] >= 0.30) or m["scd"] <= -1.0
        ):
            if "charge_block_polyampholyte" not in tags:
                tags.append("charge_block_polyampholyte")
            notes.append(f"IDR({coord}):fcr={m['fcr']:.2f},scd={m['scd']:.2f},z_pos_neg={z_pn}")

        if abs(m["ncpr"]) >= 0.15 and m["fcr"] >= 0.25:
            if "polyelectrolyte_heterotypic_candidate" not in tags:
                tags.append("polyelectrolyte_heterotypic_candidate")
            notes.append(f"IDR({coord}):ncpr={m['ncpr']:+.2f},fcr={m['fcr']:.2f}")

        if m["aromatic_fraction"] >= 0.07 and m["aromatic_count"] >= 5:
            # Signed direction matters (Martin et al. Science 2020; NARDINI+ Cell 2025):
            # negative z(aro-aro) / low CV = uniformly dispersed stickers promoting LLPS;
            # positive z(aro-aro) >= 1.5 = aromatic clustering biased toward solid aggregation.
            if z_aa is not None and z_aa >= 1.5:
                if "aromatic_clustered_aggregation_prone_idr" not in tags:
                    tags.append("aromatic_clustered_aggregation_prone_idr")
                notes.append(f"IDR({coord}):aro={m['aromatic_fraction']:.2f}(clustered,z_aro_aro={z_aa})")
            else:
                dispersion = (
                    "uniformly_dispersed"
                    if (z_aa is not None and z_aa <= -0.5)
                    or (m["aromatic_spacing_cv"] is not None and m["aromatic_spacing_cv"] <= 0.85)
                    else "neutral_spacing"
                )
                if "aromatic_sticker_spacer_idr" not in tags:
                    tags.append("aromatic_sticker_spacer_idr")
                notes.append(f"IDR({coord}):aro={m['aromatic_fraction']:.2f}({dispersion},z_aro_aro={z_aa})")

        if m["rg_gr_dipeptide_count"] >= 4 and m["aromatic_fraction"] >= 0.04:
            if "rg_aromatic_idr" not in tags:
                tags.append("rg_aromatic_idr")
            notes.append(f"IDR({coord}):RG/GR={m['rg_gr_dipeptide_count']}")

        if m["qn_gs_fraction"] >= 0.35 and m["fcr"] < 0.15:
            if "polar_low_complexity_idr" not in tags:
                tags.append("polar_low_complexity_idr")
            notes.append(f"IDR({coord}):QNGS={m['qn_gs_fraction']:.2f},z_pol_pol={z_pp}")

    if has_folded and has_idr and not filament_hits:
        tags.insert(0, "folded_domain_plus_idr_modular")
        notes.insert(0, f"folded_domains={len(folded_entries)},idrs={len(idr_entries)}")
    elif has_folded and not has_idr and not filament_hits:
        tags.append("folded_domain_without_long_idr")
        notes.append(f"folded_domains={len(folded_entries)}(evaluate oligomerization/multivalency)")
    elif has_idr and not tags:
        tags.append("idr_present_no_dominant_canonical_grammar")

    if not tags:
        tags.append("unannotated_module_check_domains")

    return tags, "; ".join(notes[:5])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", help="FASTA file (1 to 1,000+ protein sequences)")
    parser.add_argument("--seq", help="Single inline sequence")
    parser.add_argument("--modules", help="Optional TSV/CSV of 1-based module boundaries (accession,module_type,start,end,label,source)")
    parser.add_argument("--min-idr-len", type=int, default=30, help="Minimum continuous IDR length to analyze when --modules is given (default: 30)")
    parser.add_argument("--n-scrambles", type=int, default=500, help="Number of composition-matched random scrambles per IDR (default: 500)")
    parser.add_argument("--window", type=int, default=5, help="Blob window size for NARDINI-style blockiness z-scores (default: 5)")
    parser.add_argument(
        "--localcider",
        choices=["auto", "always", "never"],
        default="auto",
        help="Compute localCIDER kappa/omega: auto enables for <=120 records (fast seconds-scale for 500+ pools), always forces for all",
    )
    parser.add_argument("--seed", type=int, default=42, help="Deterministic RNG seed")
    parser.add_argument("--out", help="Output path (.tsv or .json)")
    args = parser.parse_args()

    if not args.fasta and not args.seq:
        return _emit_error("missing_input", "Provide --fasta or --seq.")
    if args.window < 3:
        return _emit_error("invalid_input", "--window must be >= 3.")

    if args.seq:
        records = [("query", args.seq)]
    else:
        fpath = Path(args.fasta)
        if not fpath.exists():
            return _emit_error("file_not_found", f"FASTA not found: {fpath}")
        records = _parse_fasta(fpath.read_text(encoding="utf-8"))
        if not records:
            return _emit_error("invalid_sequence", "No FASTA records found.")

    module_map: dict[str, list[dict]] = {}
    if args.modules:
        mpath = Path(args.modules)
        if not mpath.exists():
            return _emit_error("file_not_found", f"Modules file not found: {mpath}")
        try:
            module_map = _load_modules(mpath)
        except (ValueError, KeyError) as exc:
            return _emit_error("invalid_modules", str(exc))

    rng = np.random.default_rng(args.seed)
    want_lc = args.localcider == "always" or (args.localcider == "auto" and len(records) <= 120)
    sp_cls = _get_sequence_parameters_cls() if want_lc else None
    use_lc = want_lc and (sp_cls is not None)
    protein_results: list[dict] = []

    for acc, raw_seq in records:
        clean = "".join(raw_seq.upper().split())
        bad = sorted({c for c in clean if c not in _VALID_AA})
        if bad or not clean:
            return _emit_error("invalid_sequence", f"{acc}: invalid or empty sequence (bad={bad})")

        mods = module_map.get(acc)
        idr_entries: list[dict] = []
        folded_entries: list[dict] = []

        if mods is not None:
            input_scope = "explicit_modules"
            for mod in mods:
                s, e = mod["start"], mod["end"]
                if e > len(clean):
                    return _emit_error("coordinate_mismatch", f"{acc}: module {s}-{e} exceeds sequence length {len(clean)}")
                subseq = clean[s - 1 : e]
                mtype_low = mod["module_type"].lower()
                if "idr" in mtype_low or "disord" in mtype_low:
                    if len(subseq) >= args.min_idr_len:
                        idr_entries.append(
                            {
                                "label": mod["label"],
                                "source": mod["source"],
                                "start": s,
                                "end": e,
                                "metrics": _analyze_idr(
                                    subseq,
                                    n_scrambles=args.n_scrambles,
                                    window=args.window,
                                    rng=rng,
                                    use_localcider=use_lc,
                                ),
                            }
                        )
                else:
                    folded_entries.append(
                        {"label": mod["label"], "source": mod["source"], "start": s, "end": e, "length": len(subseq)}
                    )
        else:
            input_scope = "whole_record_treated_as_single_region"
            idr_entries.append(
                {
                    "label": "input_record",
                    "source": "fasta_record_unsplit",
                    "start": 1,
                    "end": len(clean),
                    "metrics": _analyze_idr(
                        clean,
                        n_scrambles=args.n_scrambles,
                        window=args.window,
                        rng=rng,
                        use_localcider=use_lc,
                    ),
                }
            )

        arch_tags, evidence_summary = _classify_protein_architecture(idr_entries, folded_entries)
        best_scd = min((x["metrics"]["scd"] for x in idr_entries), default=None)
        best_kappa = max((x["metrics"]["kappa"] for x in idr_entries if x["metrics"]["kappa"] is not None), default=None)
        best_z_pn = max(
            (x["metrics"]["block_zscores"].get("pos-neg") for x in idr_entries if x["metrics"]["block_zscores"].get("pos-neg") is not None),
            default=None,
        )
        max_aro = max((x["metrics"]["aromatic_fraction"] for x in idr_entries), default=None)

        protein_results.append(
            {
                "accession": acc,
                "sequence_length": len(clean),
                "input_scope": input_scope,
                "idr_count": len(idr_entries),
                "folded_domain_count": len(folded_entries),
                "architecture_tags": ";".join(arch_tags),
                "evidence_summary": evidence_summary,
                "min_idr_scd": best_scd,
                "max_idr_kappa": best_kappa,
                "max_idr_z_pos_neg": best_z_pn,
                "max_idr_aromatic_fraction": max_aro,
                "folded_domains": folded_entries,
                "idrs": idr_entries,
            }
        )

    payload = {
        "ok": True,
        "protein_count": len(protein_results),
        "localcider_used": use_lc,
        "settings": {
            "min_idr_len": args.min_idr_len,
            "n_scrambles": args.n_scrambles,
            "window": args.window,
            "seed": args.seed,
            "modules_provided": bool(args.modules),
        },
        "note": "architecture_tags 描述候选物理相互作用架构模式，不作为独立相分离真值阈值；传入全长蛋白时须提供 --modules 将折叠域与连续 IDR 分离。",
        "results": protein_results,
    }

    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        if out_path.suffix.lower() == ".json":
            out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        else:
            cols = [
                "accession",
                "sequence_length",
                "input_scope",
                "idr_count",
                "folded_domain_count",
                "architecture_tags",
                "min_idr_scd",
                "max_idr_kappa",
                "max_idr_z_pos_neg",
                "max_idr_aromatic_fraction",
                "evidence_summary",
            ]
            with out_path.open("w", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
                writer.writeheader()
                for row in protein_results:
                    writer.writerow({k: ("" if row.get(k) is None else row.get(k)) for k in cols})
        sys.stdout.write(
            json.dumps(
                {
                    "ok": True,
                    "protein_count": len(protein_results),
                    "localcider_used": use_lc,
                    "out": str(out_path),
                },
                ensure_ascii=False,
            )
            + "\n"
        )
    else:
        sys.stdout.write(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
