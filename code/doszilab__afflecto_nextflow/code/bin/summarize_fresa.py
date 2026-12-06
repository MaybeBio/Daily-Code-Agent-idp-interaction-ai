#!/usr/bin/env python3
"""Finalize a current-run batch summary before returning the batch exit status."""
import csv
import json
import sys
import tempfile
from pathlib import Path


def main():
    manifest, directory, session, run_name = sys.argv[1:]
    with open(manifest) as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    active = {r["accession"] for r in rows}
    reports = {r["accession"]: dict(accession=r["accession"], status="input_rejected",
                                    clean=False, reason=r["reason"])
               for r in rows if r["status"] not in {"usable_auto", "usable_tsv"}}
    for path in Path("reports").glob("*.json"):
        meta = json.loads(path.read_text())
        acc = meta["accession"]
        rejected = meta["status"] == "input_rejected"
        suffix = ".rejected.json" if rejected else ".fresa_meta.json"
        if acc in reports or acc not in active or path.name != acc + suffix:
            raise ValueError(f"Unexpected report {path}")
        if rejected:
            reports[acc] = {k: meta[k] for k in ("accession", "status", "clean", "reason")}
            continue
        reports[acc] = {k: meta[k] for k in ("accession", "status", "clean", "execution_outcome",
                                             "child_returncode", "requested_conformers", "generated_conformers",
                                             "invalid_conformers", "candidate_count")}
    missing = sorted(active - reports.keys())
    adverse = sum(not report["clean"] for report in reports.values())
    status = "incomplete_reporting" if missing else ("completed_with_adverse_results" if adverse else "complete")
    summary = dict(status=status, session=session, run_name=run_name, active_count=len(active),
                   rejected_count=sum(r["status"] == "input_rejected" for r in reports.values()),
                   adverse_count=adverse, missing_accessions=missing, proteins=[reports[a] for a in sorted(reports)])
    dest = Path(directory) / "batch_summary.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=dest.parent, delete=False) as stream:
        json.dump(summary, stream, indent=2)
        stream.write("\n")
    Path(stream.name).replace(dest)
    print(f"{status}: {len(reports)}/{len(active)} reports, {adverse} adverse. Summary: {dest}", flush=True)
    return 1 if missing else (42 if adverse else 0)


if __name__ == "__main__":
    sys.exit(main())
