"""Explicit GPU/HTTP smoke test; reduced sampling is NOT an accuracy benchmark."""
import argparse
import io
import json
import sys
import tempfile
import threading
import time
import urllib.request
import zipfile
from http.server import ThreadingHTTPServer
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from webapp.core import Settings, TERMINAL
from webapp.jobs import JobManager
from webapp.server import handler_for


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cp4", action="store_true", help="also test native four-GPU Fold-CP")
    parser.add_argument("--only-cp4", action="store_true", help="test only four-GPU prediction and reuse")
    args = parser.parse_args()
    output = Path(tempfile.mkdtemp(prefix="esmfold2-web-smoke-"))
    manager = JobManager(Settings(output=output, num_loops=1, sampling_steps=2, idle_timeout=300, job_timeout=900))
    server = ThreadingHTTPServer(("127.0.0.1", 0), handler_for(manager))
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    base = f"http://127.0.0.1:{server.server_port}"

    def api(path, value=None):
        data = json.dumps(value).encode() if value is not None else None
        req = urllib.request.Request(base + path, data=data, headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=60) as response:
            return json.load(response)

    def predict(mode, reuse=False):
        fasta = ">smoke_a\nGAVLSTKDE\n>smoke_b\nACDEFGHIK\n"
        job = api("/api/jobs", {"username": "smoke", "mode": mode, "fasta": fasta})
        print(f"START {mode}: {job['output_dir']}", flush=True)
        deadline = time.monotonic() + 920
        while time.monotonic() < deadline:
            time.sleep(2)
            job = manager.get(job["id"])
            if job["status"] in TERMINAL:
                break
        if job["status"] != "completed":
            print(api(f"/api/jobs/{job['id']}/log")["text"], flush=True)
            raise AssertionError(job)
        assert job["reused_model"] == reuse, job
        for result in job["results"]:
            path = Path(job["output_dir"]) / "pdb" / result["file"]
            atoms = [line for line in path.read_text().splitlines() if line.startswith("ATOM")]
            assert len(atoms) > 9
            assert len({line[22:26] for line in atoms}) == 9
        with zipfile.ZipFile(Path(job["output_dir"]) / "results.zip") as archive:
            assert len([name for name in archive.namelist() if name.endswith(".pdb")]) == 2
        with urllib.request.urlopen(base + f"/api/jobs/{job['id']}/download") as response:
            with zipfile.ZipFile(io.BytesIO(response.read())) as archive:
                assert archive.testzip() is None
        filename = job["results"][0]["file"]
        with urllib.request.urlopen(base + f"/api/jobs/{job['id']}/pdb/{filename}") as response:
            assert b"ATOM" in response.read()
        print(f"PASS {mode}: 2 PDB files; reuse={reuse}; peaks={[r['peak_allocated_mib'] for r in job['results']]} MiB", flush=True)
        return job

    try:
        with urllib.request.urlopen(base) as response:
            assert response.status == 200 and "结构预测" in response.read().decode()
        assert not manager.active and not manager.warm
        print(f"PASS HTTP/lazy start. Artifacts: {output}", flush=True)
        if not args.only_cp4:
            predict("single")
            predict("single", reuse=True)
            assert api("/api/models/unload", {})["released_gpus"] == 1
            assert not manager.warm
            print("PASS manual unload", flush=True)
            predict("parallel")
            # Same idle timer, shortened only after real prediction to avoid a five-minute wait.
            manager.settings.idle_timeout = 3
            deadline = time.monotonic() + 20
            while manager.warm and time.monotonic() < deadline:
                time.sleep(1)
            assert not manager.warm
            print("PASS automatic idle unload (3-second test setting; production default 300)", flush=True)
            manager.settings.idle_timeout = 300
        if args.cp4 or args.only_cp4:
            predict("cp4")
            predict("cp4", reuse=True)
            assert api("/api/models/unload", {})["released_gpus"] == 4
            print("PASS Fold-CP reuse and unload", flush=True)
    finally:
        server.shutdown()
        server.server_close()
        thread.join()
        manager.close()


if __name__ == "__main__":
    main()
