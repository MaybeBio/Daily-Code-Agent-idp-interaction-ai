#!/usr/bin/env python3
"""
Run DSSP on every structure file in the three result folders and put all DSSP files
together in one folder.

Folders read (inside --results):
  perfect_match_pdbs/   near_match_pdbs/   PDB75-95/pdb_files/
Output (inside --results):
  dssp_files/<PDBID>.dssp        classic DSSP format
  dssp_files/<PDBID>.dssp.cif    only for entries the classic format cannot hold
                                 (e.g. chain IDs longer than one character)
  dssp_files/dssp_failed.tsv     entries that failed or timed out, written as they happen

Safe to run again:
  * finished DSSP files are skipped (incomplete ones left by a crash are redone);
  * entries listed in dssp_failed.tsv are skipped unless --retry-failed is given;
  * a structure that takes longer than --timeout seconds is logged as a timeout and the
    run continues; small structures are processed first, the largest last.

Usage:  python run_dssp_all.py --results pdb_match_results [--timeout 600] [--retry-failed]
"""
import argparse, os, subprocess, threading
from concurrent.futures import ThreadPoolExecutor

FOLDERS = ["perfect_match_pdbs", "near_match_pdbs", os.path.join("PDB75-95", "pdb_files")]
EXTS = (".pdb", ".cif", ".ent")
_lock = threading.Lock()


def classic_ok(path):
    """A classic DSSP file is complete if it has the residue table header and residue lines."""
    try:
        with open(path, errors="replace") as f:
            seen_header = False
            for line in f:
                if line.startswith("  #  RESIDUE"):
                    seen_header = True
                elif seen_header and line.strip():
                    return True
    except OSError:
        pass
    return False


def cif_ok(path):
    try:
        return os.path.getsize(path) > 0 and "data_" in open(path, errors="replace").read(2000)
    except OSError:
        return False


def run_mkdssp(mkdssp, fmt, src, dst, timeout):
    """Run mkdssp into a temporary file; rename only on success. Returns (ok, message)."""
    tmp = dst + ".tmp"
    if os.path.exists(tmp):
        os.remove(tmp)
    try:
        r = subprocess.run([mkdssp, "--output-format", fmt, src, tmp],
                           capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        if os.path.exists(tmp):
            os.remove(tmp)
        return False, f"timeout after {timeout} s"
    good = r.returncode == 0 and os.path.exists(tmp) and (
        classic_ok(tmp) if fmt == "dssp" else cif_ok(tmp))
    if good:
        os.replace(tmp, dst)
        return True, ""
    if os.path.exists(tmp):
        os.remove(tmp)
    return False, ((r.stderr or r.stdout).strip().splitlines() or ["mkdssp failed"])[-1]


def process(mkdssp, src, out_dir, timeout, failed_log):
    pid = os.path.splitext(os.path.basename(src))[0].upper()
    classic = os.path.join(out_dir, pid + ".dssp")
    cif = classic + ".cif"
    if classic_ok(classic) or cif_ok(cif):
        return pid, "exists"
    for stale in (classic, cif):
        if os.path.exists(stale):
            os.remove(stale)
    ok, err = run_mkdssp(mkdssp, "dssp", src, classic, timeout)
    if ok:
        return pid, "dssp"
    if not err.startswith("timeout"):
        # classic format failed (e.g. long chain IDs): try mmCIF output
        ok, err2 = run_mkdssp(mkdssp, "mmcif", src, cif, timeout)
        if ok:
            return pid, "dssp.cif"
        err = err2 or err
    with _lock, open(failed_log, "a") as f:
        f.write(f"{pid}\t{os.path.getsize(src)}\t{err}\n")
    return pid, "timeout" if err.startswith("timeout") else "failed"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="pdb_match_results")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--timeout", type=int, default=600, help="seconds per structure")
    ap.add_argument("--retry-failed", action="store_true")
    ap.add_argument("--mkdssp", default="mkdssp")
    a = ap.parse_args()

    files = {}
    for sub in FOLDERS:
        d = os.path.join(a.results, sub)
        if not os.path.isdir(d):
            print(f"(folder not found, skipped: {d})")
            continue
        n = 0
        for f in sorted(os.listdir(d)):
            if f.lower().endswith(EXTS):
                pid = os.path.splitext(f)[0].upper()
                if pid not in files or f.lower().endswith(".pdb"):   # prefer .pdb if both exist
                    files[pid] = os.path.join(d, f)
                n += 1
        print(f"{d}: {n} structure files")

    out_dir = os.path.join(a.results, "dssp_files")
    os.makedirs(out_dir, exist_ok=True)
    failed_log = os.path.join(out_dir, "dssp_failed.tsv")
    previous_fail = set()
    if os.path.exists(failed_log) and not a.retry_failed:
        with open(failed_log) as f:
            previous_fail = {line.split("\t")[0] for line in f if line.strip() and not line.startswith("pdb_id")}
    if not os.path.exists(failed_log) or a.retry_failed:
        with open(failed_log, "w") as f:
            f.write("pdb_id\tfile_size_bytes\terror\n")

    todo = [p for pid, p in files.items() if pid not in previous_fail]
    todo.sort(key=os.path.getsize)                   # small structures first
    print(f"{len(files)} distinct entries; {len(previous_fail)} skipped as previously failed; "
          f"{len(todo)} to check (largest last)")

    counts = {}
    with ThreadPoolExecutor(max_workers=a.threads) as ex:
        futures = [ex.submit(process, a.mkdssp, p, out_dir, a.timeout, failed_log) for p in todo]
        for k, fut in enumerate(futures, 1):
            try:
                pid, status = fut.result()
            except Exception as e:  # noqa: BLE001  (never stop the whole run)
                status = "failed"
                with _lock, open(failed_log, "a") as f:
                    f.write(f"{os.path.basename(todo[k - 1])}\t\t{e}\n")
            counts[status] = counts.get(status, 0) + 1
            if k % 100 == 0 or k == len(todo):
                print(f"  {k}/{len(todo)} checked: new {counts.get('dssp', 0) + counts.get('dssp.cif', 0)}, "
                      f"already done {counts.get('exists', 0)}, timeout {counts.get('timeout', 0)}, "
                      f"failed {counts.get('failed', 0)}", flush=True)

    print(f"Done. DSSP files are in {out_dir}; problems are listed in {failed_log}")


if __name__ == "__main__":
    main()
