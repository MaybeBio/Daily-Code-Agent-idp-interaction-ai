#!/usr/bin/env python3
"""
Make a classic <PDBID>.dssp file for every PDB entry that still lacks one, showing the
status of each entry. Replaces retry_dssp_failed.py and convert_cif_to_dssp.py.

Entries handled (both by default):
  * every <PDBID>.dssp.cif in dssp_files/  (converted to classic .dssp)
  * every ID given with --ids / --ids-file that has no classic .dssp yet
Any entry that fails or runs out of time is logged and SKIPPED; the run always continues.

Attempts per entry (stops at the first success):
  1. full structure, existing file              (needs one-character chain IDs)
  2. full structure, fresh mmCIF from RCSB       (needs one-character chain IDs)
  3. reduced copy: first model, only the chains your matched regions use, no H/waters,
     chain IDs longer than one character renamed to free single letters
     (fallback for huge complexes and long chain IDs; recorded as method 'reduced')
Note: DSSP sees only the kept chains in attempt 3, so beta bridges formed with other
chains are not detected for those entries. The method of every entry is in the status file.

Hard time limit per entry (--entry-limit, default 900 s) and per DSSP run (--timeout,
default 300 s). Finished entries and entries that failed before are skipped on a rerun
(use --retry-failed to try failed ones again).

Outputs in <results>/dssp_files/:
  <PDBID>.dssp            new classic files
  _replaced_cif/          the .dssp.cif files that were converted (moved, not deleted)
  chain_map.tsv           renamed chains: pdb_id, original_chain, dssp_chain
  fix_dssp_status.tsv     pdb_id, status, method, chains_renamed, seconds, message

Usage:
  apt-get -qq install -y dssp
  pip -q install gemmi
  python fix_dssp.py --results pdb_match_results --ids-file pdb_match_results/dssp_files/dssp_failed_ids.txt
"""
import argparse, gzip, multiprocessing as mp, os, shutil, signal, string, subprocess, \
    tempfile, time, urllib.request

FOLDERS = ["perfect_match_pdbs", "near_match_pdbs", os.path.join("PDB75-95", "pdb_files")]
MATCH_FILES = ["perfect_matches.txt", "near_matches.txt", os.path.join("PDB75-95", "matches_75_95.txt")]
LETTERS = string.ascii_uppercase + string.ascii_lowercase + string.digits


# ---------------------------------------------------------------- helpers
def classic_chains(path):
    chains = set()
    try:
        with open(path, errors="replace") as f:
            seen = False
            for line in f:
                if line.startswith("  #  RESIDUE"):
                    seen = True
                elif seen and len(line) > 13 and line[13] != "!":
                    chains.add(line[11])
    except OSError:
        pass
    return chains


def run_classic(src, dst, timeout):
    tmp = dst + ".tmp"
    try:
        r = subprocess.run(["mkdssp", "--output-format", "dssp", src, tmp],
                           capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        if os.path.exists(tmp):
            os.remove(tmp)
        return None, f"DSSP timeout after {timeout} s"
    if r.returncode == 0 and os.path.exists(tmp) and classic_chains(tmp):
        return tmp, ""
    if os.path.exists(tmp):
        os.remove(tmp)
    return None, ((r.stderr or r.stdout).strip().splitlines() or ["no residues in DSSP output"])[-1]


def download_cif(pid, folder):
    gz = os.path.join(folder, f"{pid}.cif.gz")
    req = urllib.request.Request(f"https://files.rcsb.org/download/{pid}.cif.gz",
                                 headers={"User-Agent": "fix-dssp/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r, open(gz, "wb") as f:
        shutil.copyfileobj(r, f)
    out = os.path.join(folder, f"{pid}.cif")
    with gzip.open(gz, "rb") as fi, open(out, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    return out


def reduced_copy(src, folder, pid, keep):
    import gemmi
    st = gemmi.read_structure(src)
    while len(st) > 1:
        del st[1]
    st.remove_hydrogens()
    st.remove_waters()
    model = st[0]
    if keep:
        for i in reversed(range(len(model))):
            if model[i].name not in keep:
                del model[i]
    st.remove_empty_chains()
    if len(model) == 0:
        raise RuntimeError("needed chain(s) not found in the structure")
    used = {ch.name for ch in model if len(ch.name) == 1}
    free = [c for c in LETTERS if c not in used]
    mapping = {}
    for ch in model:
        if len(ch.name) != 1:
            if not free:
                raise RuntimeError("more chains than one-character IDs")
            mapping[ch.name] = free.pop(0)
            ch.name = mapping[ch.name]
    st.setup_entities()
    if not st.cell.is_crystal():
        st.cell = gemmi.UnitCell(1, 1, 1, 90, 90, 90)
        st.spacegroup_hm = "P 1"
    lines = st.make_pdb_string().splitlines()
    if not any(l.startswith("HEADER") for l in lines):
        lines.insert(0, f"HEADER    PROTEIN                                 01-JAN-00   {pid[:4]:4s}")
    if not any(l.startswith("CRYST1") for l in lines):
        lines.insert(1, "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1")
    out = os.path.join(folder, f"{pid}_reduced.pdb")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    return out, mapping


# ---------------------------------------------------------------- one entry (child process)
def work(pid, local_file, keep, out_dir, timeout, q):
    os.setpgrp()                       # own process group, so the parent can kill mkdssp too
    dst = os.path.join(out_dir, pid + ".dssp")
    msgs = []
    try:
        with tempfile.TemporaryDirectory() as tmp:
            fresh = {}

            def get_fresh():
                if "f" not in fresh:
                    fresh["f"] = download_cif(pid, tmp)
                return fresh["f"]

            single = all(len(c) == 1 for c in keep)
            attempts = []
            if single and local_file:
                attempts.append(("full, existing file", lambda: (local_file, {})))
            if single:
                attempts.append(("full, fresh mmCIF", lambda: (get_fresh(), {})))
            attempts.append(("reduced", lambda: reduced_copy(local_file or get_fresh(), tmp, pid, keep)))
            skip_full = False
            for label, make in attempts:
                if skip_full and label != "reduced":
                    continue
                q.put(("progress", f"trying {label}"))
                try:
                    src, mapping = make()
                except Exception as e:  # noqa: BLE001
                    msgs.append(f"{label}: {str(e)[:150]}")
                    continue
                tmpout, msg = run_classic(src, dst, timeout)
                if tmpout:
                    wanted = {mapping.get(c, c) for c in keep}
                    missing = wanted - classic_chains(tmpout)
                    if not missing:
                        os.replace(tmpout, dst)
                        q.put(("ok", label, mapping, ""))
                        return
                    os.remove(tmpout)
                    msg = f"chain(s) {','.join(sorted(missing))} missing in DSSP output"
                msgs.append(f"{label}: {msg}")
                # a timeout on the full structure: go straight to the reduced copy
                if msg.startswith("DSSP timeout") and label != "reduced":
                    skip_full = True
        q.put(("failed", "", {}, " | ".join(msgs) or "unknown error"))
    except Exception as e:  # noqa: BLE001
        q.put(("failed", "", {}, " | ".join(msgs + [str(e)[:150]])))


# ---------------------------------------------------------------- main
def needed_chains(results):
    need = {}
    for mf in MATCH_FILES:
        path = os.path.join(results, mf)
        if os.path.exists(path):
            for line in open(path, errors="replace"):
                head = line.split(" | ")[0].strip()
                if " | " in line and "_" in head and len(head.split("_")[0]) == 4:
                    pid, ch = head.split("_", 1)
                    need.setdefault(pid.upper(), set()).add(ch)
    return need


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="pdb_match_results")
    ap.add_argument("--ids", default="")
    ap.add_argument("--ids-file", default="")
    ap.add_argument("--no-cif", action="store_true", help="do not convert existing .dssp.cif files")
    ap.add_argument("--timeout", type=int, default=300, help="seconds per DSSP run")
    ap.add_argument("--entry-limit", type=int, default=900, help="seconds per entry in total")
    ap.add_argument("--retry-failed", action="store_true")
    a = ap.parse_args()

    out_dir = os.path.join(a.results, "dssp_files")
    backup = os.path.join(out_dir, "_replaced_cif")
    os.makedirs(backup, exist_ok=True)
    need = needed_chains(a.results)

    text = a.ids + ("," + open(a.ids_file).read() if a.ids_file else "")
    targets = {x.strip().upper() for x in text.replace("\n", ",").split(",") if x.strip()}
    if not a.no_cif:
        targets |= {f[: -len(".dssp.cif")].upper() for f in os.listdir(out_dir) if f.endswith(".dssp.cif")}

    local = {}
    for sub in FOLDERS:
        d = os.path.join(a.results, sub)
        if os.path.isdir(d):
            for f in os.listdir(d):
                pid = os.path.splitext(f)[0].upper()
                if pid in targets and (pid not in local or f.lower().endswith(".pdb")):
                    local[pid] = os.path.join(d, f)

    status_path = os.path.join(out_dir, "fix_dssp_status.tsv")
    failed_before = set()
    if os.path.exists(status_path):
        for line in open(status_path):
            p = line.split("\t")
            if len(p) > 1 and p[1] == "failed":
                failed_before.add(p[0])
    else:
        with open(status_path, "w") as f:
            f.write("pdb_id\tstatus\tmethod\tchains_renamed\tseconds\tmessage\n")
    map_path = os.path.join(out_dir, "chain_map.tsv")
    if not os.path.exists(map_path):
        with open(map_path, "w") as f:
            f.write("pdb_id\toriginal_chain\tdssp_chain\n")

    ids = sorted(targets, key=lambda p: os.path.getsize(local[p]) if p in local else 0)  # small first
    print(f"{len(ids)} entries; per DSSP run {a.timeout} s, per entry {a.entry_limit} s\n", flush=True)
    counts = {"ok": 0, "skipped": 0, "failed": 0}

    for n, pid in enumerate(ids, 1):
        tag = f"[{n}/{len(ids)}] {pid}"
        cif_file = os.path.join(out_dir, pid + ".dssp.cif")
        keep = need.get(pid, set())
        if classic_chains(os.path.join(out_dir, pid + ".dssp")):
            if os.path.exists(cif_file):
                shutil.move(cif_file, os.path.join(backup, pid + ".dssp.cif"))
            print(f"{tag}: already has a classic .dssp - skipped", flush=True)
            counts["skipped"] += 1
            continue
        if pid in failed_before and not a.retry_failed:
            print(f"{tag}: failed in an earlier run - skipped (use --retry-failed)", flush=True)
            counts["skipped"] += 1
            continue

        print(f"{tag}: working ...", flush=True)
        t0 = time.time()
        q = mp.Queue()
        p = mp.Process(target=work, args=(pid, local.get(pid), keep, out_dir, a.timeout, q))
        p.start()
        result = None
        while True:
            left = a.entry_limit - (time.time() - t0)
            if left <= 0:
                break
            try:
                msg = q.get(timeout=min(5, left))
            except Exception:  # noqa: BLE001  (queue empty)
                if not p.is_alive() and q.empty():
                    break
                continue
            if msg[0] == "progress":
                print(f"{tag}:   {msg[1]}", flush=True)
            else:
                result = msg
                break
        if p.is_alive():
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except OSError:
                p.kill()
        p.join(5)
        for f in os.listdir(out_dir):                     # remove any half-written file
            if f.startswith(pid + ".") and f.endswith(".tmp"):
                os.remove(os.path.join(out_dir, f))
        took = time.time() - t0
        if result is None:
            result = ("failed", "", {}, f"entry time limit of {a.entry_limit} s reached")

        status, method, mapping, message = result
        ren = ", ".join(f"{o}->{w}" for o, w in mapping.items())
        if status == "ok":
            counts["ok"] += 1
            if os.path.exists(cif_file):
                shutil.move(cif_file, os.path.join(backup, pid + ".dssp.cif"))
            if mapping:
                with open(map_path, "a") as f:
                    for o, w in mapping.items():
                        f.write(f"{pid}\t{o}\t{w}\n")
            print(f"{tag}: OK ({method}) -> {pid}.dssp in {took:.0f} s"
                  + (f"; chains renamed {ren}" if ren else ""), flush=True)
        else:
            counts["failed"] += 1
            print(f"{tag}: FAILED in {took:.0f} s - skipped ({message[:120]})", flush=True)
        with open(status_path, "a") as f:
            f.write(f"{pid}\t{status}\t{method}\t{ren}\t{took:.0f}\t{message}\n")

    print(f"\nDone: {counts['ok']} new .dssp files, {counts['skipped']} skipped, "
          f"{counts['failed']} failed. Status: {status_path}", flush=True)


if __name__ == "__main__":
    main()
