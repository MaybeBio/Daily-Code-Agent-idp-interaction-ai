from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def _run_phaseagent(cwd: Path, *args: str, timeout: int = 300) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    pythonpath = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{REPO_ROOT}:{pythonpath}" if pythonpath else str(REPO_ROOT)
    return subprocess.run(
        [sys.executable, "-m", "phaseagent.cli.main", *args],
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def _init_project(name: str) -> Path:
    proj_dir = Path("/tmp") / f"pa-e2e-{name}"
    if proj_dir.exists():
        shutil.rmtree(proj_dir)
    proj_dir.mkdir(parents=True, exist_ok=True)
    res = _run_phaseagent(proj_dir, "init", timeout=60)
    assert res.returncode == 0, f"init failed in {proj_dir}: {res.stdout}\n{res.stderr}"
    assert (proj_dir / ".phaseagent" / "project.json").is_file()
    return proj_dir


def _run_e2e_prompt(proj_dir: Path, faculty: str, prompt: str, timeout: int = 300) -> dict:
    model = os.environ.get("PHASEAGENT_E2E_MODEL", "").strip()
    cmd = [
        "run",
        "--isolated",
        "--full-auto",
        "--json",
        "--no-proxy",
        "--faculty",
        faculty,
        "--timeout",
        str(timeout),
    ]
    if model:
        cmd.extend(["--model", model])
    cmd.append(prompt)
    res = _run_phaseagent(proj_dir, *cmd, timeout=timeout + 30)
    assert res.returncode == 0, (
        f"phaseagent run failed (rc={res.returncode}) in {proj_dir}\n"
        f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    )
    stdout = res.stdout
    json_idx = stdout.rfind("\n{\n")
    if json_idx != -1:
        json_text = stdout[json_idx + 1 :]
    elif stdout.lstrip().startswith("{"):
        json_text = stdout.lstrip()
    else:
        raise AssertionError(f"Could not locate JSON payload in stdout:\n{stdout}")
    payload = json.loads(json_text)
    print(
        f"  session={payload.get('sessionID')} toolCalls={len(payload.get('toolCalls', []))} "
        f"toolErrors={payload.get('toolErrors')} envs={sorted(_used_envs(payload))}",
        flush=True,
    )
    assert payload["status"] == "completed", f"Unexpected status: {payload}"
    assert payload.get("assistantText", "").strip(), f"Empty assistantText: {payload}"

    session_id = payload["sessionID"]
    trace_dir = proj_dir / ".phaseagent" / "traces" / session_id
    events_file = trace_dir / "events.jsonl"
    snapshot_file = trace_dir / "snapshot.json"
    assert events_file.is_file(), f"Missing trace events.jsonl at {events_file}"
    assert snapshot_file.is_file(), f"Missing trace snapshot.json at {snapshot_file}"
    payload["_trace_snapshot"] = json.loads(snapshot_file.read_text(encoding="utf-8"))
    payload["_trace_events_count"] = sum(1 for _ in events_file.read_text(encoding="utf-8").splitlines() if _.strip())
    assert payload["_trace_events_count"] > 0
    for tc in payload["_trace_snapshot"].get("toolCalls", []):
        exit_code = tc.get("exitCode")
        err = tc.get("error")
        if (exit_code is not None and exit_code != 0) or err:
            print(
                f"  [trace-warn] tool={tc.get('tool')} exit={exit_code} error={err!r} input={tc.get('input')}",
                flush=True,
            )
    return payload


def _used_envs(payload: dict) -> set[str]:
    return {tc["env"] for tc in payload.get("toolCalls", []) if tc.get("name") == "bash" and tc.get("env")}


def _used_tools(payload: dict) -> set[str]:
    return {tc.get("name", "") for tc in payload.get("toolCalls", [])}


def test_e2e_llps_cpu_condensate_research():
    proj = _init_project("llps-cpu")
    try:
        (proj / "inputs").mkdir(exist_ok=True)
        (proj / "inputs" / "peptide.fasta").write_text(
            ">FUS_PLD_60\n"
            "MASNDYTQQATQSYGAYPTQPGQGYSQQSSQPYGQQSYSGYSQSTDTSGYGQSSYSSYGQ\n"
            ">FUS_RGG_60\n"
            "RGGFGGGGRGGFGGRGGFGGRGGRGGFGGRGGFRGGRGGGGGGDRGGFGGRGGFRGGRGG\n",
            encoding="utf-8",
        )
        prompt = (
            "Compute sequence length, FCR, NCPR, kappa, and mean hydropathy for both sequences in "
            "inputs/peptide.fasta using localcider in the llps-cpu environment, and save a tab-separated "
            "table with header to results/seq_props.tsv. Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "condensate-research", prompt, timeout=240)
        assert "llps-cpu" in _used_envs(payload), f"Expected llps-cpu in toolCalls: {payload['toolCalls']}"

        out = proj / "results" / "seq_props.tsv"
        assert out.is_file(), f"Missing {out}"
        lines = [ln for ln in out.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(lines) >= 3, f"Expected header + 2 rows, got:\n{lines}"
        text_lower = "\n".join(lines).lower()
        assert "nan" not in text_lower, f"NaN found in output:\n{text_lower}"
        assert "fus_pld_60" in text_lower and "fus_rgg_60" in text_lower
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_llps_motif_and_gpu_condensate_research():
    proj = _init_project("llps-motif-gpu")
    try:
        prompt = (
            "Run two environment checks without asking clarifying questions:\n"
            "1) In env 'llps-motif', verify PyTorch version and run a 1D motif convolution tensor test.\n"
            "2) In env 'llps-gpu', verify OpenMM version, list available platforms (including CUDA if present), "
            "and compute a 2-atom harmonic bond potential energy in kJ/mol.\n"
            "Save a combined JSON summary to results/motif_gpu_check.json."
        )
        payload = _run_e2e_prompt(proj, "condensate-research", prompt, timeout=240)
        envs = _used_envs(payload)
        assert "llps-motif" in envs, f"Expected llps-motif in {payload['toolCalls']}"
        assert "llps-gpu" in envs, f"Expected llps-gpu in {payload['toolCalls']}"

        out = proj / "results" / "motif_gpu_check.json"
        assert out.is_file(), f"Missing {out}"
        data = json.loads(out.read_text(encoding="utf-8"))
        assert data, f"Empty JSON output: {data}"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_bio_scrna_single_cell():
    proj = _init_project("bio-scrna")
    try:
        (proj / "inputs").mkdir(exist_ok=True)
        # Deterministic 60-cell x 30-gene count matrix with 2 distinct clusters and realistic variation
        genes = [f"G{g:02d}" for g in range(1, 31)]
        rows = ["cell_id," + ",".join(genes)]
        for c in range(1, 61):
            cluster_a = c <= 30
            vals = []
            for g in range(1, 31):
                if cluster_a and g <= 10:
                    base = 25 + ((c * 3 + g * 5) % 15)
                elif (not cluster_a) and 11 <= g <= 20:
                    base = 25 + ((c * 5 + g * 3) % 15)
                else:
                    base = 2 + ((c + g) % 5)
                vals.append(str(base))
            rows.append(f"CELL_{c:02d}," + ",".join(vals))
        (proj / "inputs" / "counts.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")

        prompt = (
            "Load inputs/counts.csv (index_col=0, rows=cells, cols=genes) into Scanpy AnnData in the bio-scrna "
            "environment, run normalize_total, log1p, PCA (n_comps=10), neighbors (n_neighbors=10), UMAP, and "
            "Leiden clustering, then save results/umap_coords.csv (60 cell rows) and results/umap.png. "
            "Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "single-cell", prompt, timeout=300)
        assert "bio-scrna" in _used_envs(payload), f"Expected bio-scrna in {payload['toolCalls']}"

        csv_out = proj / "results" / "umap_coords.csv"
        png_out = proj / "results" / "umap.png"
        assert csv_out.is_file(), f"Missing {csv_out}"
        assert png_out.is_file() and png_out.stat().st_size > 1024, f"Missing or tiny PNG {png_out}"
        out_rows = [ln for ln in csv_out.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(out_rows) >= 61, f"Expected header + 60 rows, got {len(out_rows)}"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_bio_bulk_r_transcriptomics():
    proj = _init_project("bio-bulk-r")
    try:
        (proj / "inputs").mkdir(exist_ok=True)
        # Deterministic 40 genes x 6 samples (3 ctrl, 3 treated) with 6 strongly DE genes
        rows = ["gene,ctrl_1,ctrl_2,ctrl_3,trt_1,trt_2,trt_3"]
        for i in range(1, 41):
            if i <= 3:
                vals = [20, 22, 18, 220, 240, 210]
            elif i <= 6:
                vals = [240, 230, 250, 22, 19, 25]
            else:
                base = 80 + (i * 7) % 50
                vals = [base, base + 3, base - 2, base + 1, base - 1, base + 2]
            rows.append(f"GENE{i:02d}," + ",".join(str(v) for v in vals))
        (proj / "inputs" / "counts.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")
        (proj / "inputs" / "coldata.csv").write_text(
            "sample,condition\n"
            "ctrl_1,control\nctrl_2,control\nctrl_3,control\n"
            "trt_1,treated\ntrt_2,treated\ntrt_3,treated\n",
            encoding="utf-8",
        )
        prompt = (
            "Using inputs/counts.csv and inputs/coldata.csv, run DESeq2 differential expression analysis "
            "(treated vs control) in the bio-bulk-r R environment, write results/deseq2_results.csv, and save "
            "a volcano or MA plot to results/plot.png (use Cairo/png). Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "transcriptomics", prompt, timeout=300)
        assert "bio-bulk-r" in _used_envs(payload), f"Expected bio-bulk-r in {payload['toolCalls']}"

        csv_out = proj / "results" / "deseq2_results.csv"
        png_out = proj / "results" / "plot.png"
        assert csv_out.is_file(), f"Missing {csv_out}"
        assert png_out.is_file() and png_out.stat().st_size > 1024, f"Missing or tiny PNG {png_out}"
        csv_text = csv_out.read_text(encoding="utf-8")
        assert "GENE01" in csv_text and "GENE04" in csv_text
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_bio_gwas_seq_genomics():
    proj = _init_project("bio-gwas-seq")
    try:
        (proj / "inputs").mkdir(exist_ok=True)
        (proj / "inputs" / "ref.fa").write_text(">chr1\n" + ("ACGTACGTAC" * 100) + "\n", encoding="utf-8")
        vcf_lines = [
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=1000>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5\tS6",
        ]
        for idx in range(1, 11):
            pos = idx * 50
            vcf_lines.append(
                f"chr1\t{pos}\trs{idx}\tA\tG\t99\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/1\t0/0\t0/1"
            )
        (proj / "inputs" / "variants.vcf").write_text("\n".join(vcf_lines) + "\n", encoding="utf-8")

        prompt = (
            "In the bio-gwas-seq environment, run samtools faidx on inputs/ref.fa, bcftools stats on "
            "inputs/variants.vcf, and plink2 --vcf inputs/variants.vcf --freq, then save allele frequencies "
            "to results/afreq.tsv and summary QC stats to results/qc_summary.txt. "
            "Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "genomics", prompt, timeout=240)
        assert "bio-gwas-seq" in _used_envs(payload), f"Expected bio-gwas-seq in {payload['toolCalls']}"

        assert (proj / "results" / "afreq.tsv").is_file(), "Missing results/afreq.tsv"
        assert (proj / "results" / "qc_summary.txt").is_file(), "Missing results/qc_summary.txt"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_deep_research_websearch_and_bio_core():
    proj = _init_project("deep-research")
    try:
        prompt = (
            "Use websearch to verify which nuclear import receptor binds the FUS PY-NLS where the ALS-linked "
            "P525L mutation occurs. Record your findings and URLs in evidence-notes.md, and write a concise "
            "summary to results/fus_p525l_import.md. Do not spawn subagents or ask clarifying questions."
        )
        payload = _run_e2e_prompt(proj, "deep-research", prompt, timeout=240)
        tools = _used_tools(payload)
        assert "websearch" in tools or "webfetch" in tools, f"Expected websearch/webfetch in {tools}"

        notes = proj / "evidence-notes.md"
        summary = proj / "results" / "fus_p525l_import.md"
        assert notes.is_file() and notes.stat().st_size > 50, f"Missing or empty {notes}"
        assert summary.is_file() and summary.stat().st_size > 50, f"Missing or empty {summary}"
        combined = (notes.read_text(encoding="utf-8") + "\n" + summary.read_text(encoding="utf-8")).lower()
        assert any(tok in combined for tok in ("tnpo1", "transportin-1", "transportin 1", "karyopherin")), (
            f"Expected Transportin-1 / TNPO1 in output:\n{combined[:500]}"
        )
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_bio_chem_molecular_design():
    proj = _init_project("bio-chem")
    try:
        prompt = (
            "In the bio-chem environment, use RDKit to compute molecular weight, cLogP, TPSA, and generate a "
            "3D conformer for aspirin (CC(=O)OC1=CC=CC=C1C(=O)O), verify AutoDock Vina and Meeko are importable, "
            "and solve a 2-reaction toy FBA model with cobrapy. Save a combined JSON summary to "
            "results/chem_fba_summary.json. Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "molecular-design", prompt, timeout=240)
        assert "bio-chem" in _used_envs(payload), f"Expected bio-chem in {payload['toolCalls']}"

        out = proj / "results" / "chem_fba_summary.json"
        assert out.is_file(), f"Missing {out}"
        data = json.loads(out.read_text(encoding="utf-8"))
        assert data, f"Empty JSON output: {data}"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_bio_spatial_multi_omics():
    proj = _init_project("bio-spatial")
    try:
        prompt = (
            "In the bio-spatial environment, create a synthetic 40-cell x 20-gene AnnData with 2D spatial "
            "coordinates, run Scanpy normalize_total/log1p/PCA/neighbors, compute Squidpy spatial_neighbors "
            "and Moran's I spatial autocorrelation for the first 3 genes, and also verify MuData .h5mu "
            "roundtrip. Save results/moran_i.csv with header and 3 gene rows. "
            "Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "multi-omics", prompt, timeout=240)
        assert "bio-spatial" in _used_envs(payload), f"Expected bio-spatial in {payload['toolCalls']}"

        out = proj / "results" / "moran_i.csv"
        assert out.is_file(), f"Missing {out}"
        rows = [ln for ln in out.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(rows) >= 4, f"Expected header + 3 rows, got:\n{rows}"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_bio_phylo_micro_ecology():
    proj = _init_project("bio-phylo-micro")
    try:
        (proj / "inputs").mkdir(exist_ok=True)
        # Deterministic 5-taxon 200-bp alignment for fast ML tree + SNP distance check
        import random

        rng = random.Random(429)
        base = "".join(rng.choice("ACGT") for _ in range(200))
        seqs = []
        for i in range(5):
            s = list(base)
            for j in range(i, 200, 11 + i):
                s[j] = rng.choice("ACGT")
            seqs.append(f">taxon{i}\n{''.join(s)}\n")
        (proj / "inputs" / "alignment.fasta").write_text("".join(seqs), encoding="utf-8")

        prompt = (
            "In the bio-phylo-micro environment: (1) use biom and scikit-bio to compute Shannon alpha diversity "
            "for a 2-sample x 3-OTU count table and save results/diversity.tsv; (2) infer a maximum-likelihood "
            "tree from inputs/alignment.fasta with iqtree/iqtree2 plus snp-dists, saving the Newick tree to "
            "results/tree.nwk. Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "microbial-ecology", prompt, timeout=300)
        assert "bio-phylo-micro" in _used_envs(payload), f"Expected bio-phylo-micro in {payload['toolCalls']}"

        assert (proj / "results" / "diversity.tsv").is_file(), "Missing results/diversity.tsv"
        tree_file = proj / "results" / "tree.nwk"
        assert tree_file.is_file() and ";" in tree_file.read_text(encoding="utf-8"), "Missing/invalid tree.nwk"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_datalake_local_query():
    proj = _init_project("datalake")
    try:
        prompt = (
            "Using ONLY local files under $PHASEAGENT_DATALAKE_ROOT (do NOT call websearch or remote APIs): "
            "first inspect $PHASEAGENT_DATALAKE_ROOT/README.md for exact Parquet column names, then run one "
            "DuckDB Python script in bio-core to profile FUS, TARDBP, HNRNPA1, and G3BP1 across "
            "id_mapping/hgnc_complete_set.parquet, interactions_expression/hpa_subcellular_location.parquet, "
            "interactions_expression/string_human_physical_ppi.parquet, variants_genetics/gnomad_gene_constraint.parquet, "
            "and pathways/msigdb_human_genesets.parquet. Save a combined TSV summary to "
            "results/llps_datalake_profile.tsv. Do not ask clarifying questions; run directly."
        )
        payload = _run_e2e_prompt(proj, "condensate-research", prompt, timeout=300)
        assert "bio-core" in _used_envs(payload), f"Expected bio-core in {payload['toolCalls']}"
        tools = _used_tools(payload)
        assert "websearch" not in tools and "webfetch" not in tools, f"Should query local datalake offline, used {tools}"

        out = proj / "results" / "llps_datalake_profile.tsv"
        assert out.is_file(), f"Missing {out}"
        text = out.read_text(encoding="utf-8").upper()
        for gene in ("FUS", "TARDBP", "HNRNPA1", "G3BP1"):
            assert gene in text, f"Missing {gene} in {out}"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_full_auto_unattended_coordinator():
    proj = _init_project("full-auto")
    try:
        prompt = (
            "用本地 $PHASEAGENT_DATALAKE_ROOT/id_mapping/hgnc_complete_set.parquet 查询人源 FUS 基因的 "
            "hgnc_id、symbol 与 ensembl_gene_id，写入 results/fus_id.tsv。"
        )
        payload = _run_e2e_prompt(proj, "research-coordinator", prompt, timeout=240)
        snap = payload["_trace_snapshot"]
        stats = snap.get("stats", {})
        assert stats.get("permissionAsks", 0) == 0, f"Unexpected permissionAsks in full-auto: {snap.get('permissions')}"
        assert "question" not in _used_tools(payload), f"question tool must not be called in full-auto: {payload['toolCalls']}"

        out = proj / "results" / "fus_id.tsv"
        assert out.is_file() and "FUS" in out.read_text(encoding="utf-8").upper(), f"Coordinator did not finish autonomously; missing {out}"
    finally:
        shutil.rmtree(proj, ignore_errors=True)


def test_e2e_scenario_a_clarify_plan_then_full_auto():
    import base64
    import socket
    import time
    import urllib.error
    import urllib.parse
    import urllib.request
    from phaseagent.cli import main as cli_main

    cli_main._load_dotenv(cli_main.get_app_dir() / ".env")
    proj = _init_project("scenario-a")
    bun_bin = shutil.which("bun")
    assert bun_bin, "bun binary is required in PATH"

    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]

    env = cli_main._build_runtime_env(no_proxy=True)
    env["PHASEAGENT_CWD"] = str(proj)
    cli_dir = REPO_ROOT / "polymath" / "packages" / "cli"
    proc = subprocess.Popen(
        [bun_bin, "run", "src/index.ts", "serve", "--hostname", "127.0.0.1", "--port", str(port)],
        cwd=str(cli_dir),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    base_url = f"http://127.0.0.1:{port}"
    state_dir = Path.home() / ".local" / "state" / "polymath"

    def _auth_headers() -> dict[str, str]:
        pw_file = state_dir / "password"
        pw = pw_file.read_text(encoding="utf-8").strip() if pw_file.is_file() else ""
        headers: dict[str, str] = {"x-polymath-directory": str(proj)}
        if pw:
            token = base64.b64encode(f"polymath:{pw}".encode("utf-8")).decode("ascii")
            headers["Authorization"] = f"Basic {token}"
        return headers

    def _api(method: str, path: str, body: dict | None = None) -> dict:
        headers = _auth_headers()
        data = None
        if body is not None:
            data = json.dumps(body).encode("utf-8")
            headers["Content-Type"] = "application/json"
        req = urllib.request.Request(f"{base_url}{path}", data=data, headers=headers, method=method)
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read().decode("utf-8")
            return json.loads(raw) if raw.strip() else {}

    def _recent_model() -> dict | None:
        raw_model = os.environ.get("PHASEAGENT_E2E_MODEL", "").strip()
        if "/" in raw_model:
            p, m = raw_model.split("/", 1)
            return {"providerID": p, "id": m}
        model_file = state_dir / "model.json"
        if model_file.is_file():
            try:
                parsed = json.loads(model_file.read_text(encoding="utf-8"))
                first = (parsed.get("recent") or [None])[0]
                if isinstance(first, dict) and first.get("providerID") and first.get("modelID"):
                    return {"providerID": first["providerID"], "id": first["modelID"]}
            except Exception:
                pass
        return None

    def _wait_turn(sid: str, allow_questions: bool, timeout_sec: int = 240) -> tuple[int, int]:
        deadline = time.time() + timeout_sec
        q_count = 0
        p_count = 0
        dir_q = urllib.parse.quote(str(proj), safe="")
        while time.time() < deadline:
            if proc.poll() is not None:
                out = proc.stdout.read() if proc.stdout else ""
                raise RuntimeError(f"serve exited prematurely ({proc.returncode}):\n{out}")

            for req in _api("GET", f"/api/permission/request?directory={dir_q}").get("data", []):
                p_count += 1
                _api(
                    "POST",
                    f"/api/session/{req['sessionID']}/permission/{req['id']}/reply",
                    {"reply": "once"},
                )

            for q in _api("GET", f"/api/question/request?directory={dir_q}").get("data", []):
                q_count += 1
                if not allow_questions:
                    _api("POST", f"/api/session/{q['sessionID']}/question/{q['id']}/reject")
                    raise AssertionError(f"Unexpected question in auto-full turn: {q}")
                answers = []
                for item in q.get("questions", []):
                    opts = item.get("options") or []
                    assert opts and all(isinstance(o.get("description"), str) and o["description"].strip() for o in opts), (
                        f"Question options should include rationale description: {item}"
                    )
                    answers.append([opts[0]["label"]])
                _api("POST", f"/api/session/{q['sessionID']}/question/{q['id']}/reply", {"answers": answers})

            active = set((_api("GET", "/api/session/active").get("data") or {}).keys())
            if sid not in active:
                sessions = _api("GET", f"/api/session?directory={dir_q}").get("data", [])
                child_running = any(s.get("parentID") == sid and s.get("id") in active for s in sessions)
                if not child_running:
                    return q_count, p_count
            time.sleep(1.0)
        pending_p = _api("GET", f"/api/permission/request?directory={dir_q}").get("data", [])
        pending_q = _api("GET", f"/api/question/request?directory={dir_q}").get("data", [])
        active_now = _api("GET", "/api/session/active").get("data", {})
        msgs_now = sorted(
            _api("GET", f"/api/session/{sid}/message").get("data", []),
            key=lambda m: (m.get("time") or {}).get("created", 0),
        )
        raise TimeoutError(
            f"Session {sid} timed out after {timeout_sec}s; active={list(active_now.keys())} "
            f"pending_perms={pending_p} pending_questions={pending_q} msg_count={len(msgs_now)} "
            f"last_msg={msgs_now[-1] if msgs_now else None}"
        )

    def _latest_assistant_text(sid: str) -> str:
        msgs = sorted(
            _api("GET", f"/api/session/{sid}/message").get("data", []),
            key=lambda m: (m.get("time") or {}).get("created", 0),
        )
        for msg in reversed(msgs):
            if msg.get("type") == "assistant":
                parts = [p.get("text", "") for p in (msg.get("content") or []) if p.get("type") == "text"]
                text = "\n".join(t for t in parts if t).strip()
                if text:
                    return text
        return ""

    try:
        ready = False
        for _ in range(40):
            if proc.poll() is not None:
                out = proc.stdout.read() if proc.stdout else ""
                raise RuntimeError(f"serve failed to start ({proc.returncode}):\n{out}")
            try:
                _api("GET", "/api/session/active")
                ready = True
                break
            except (urllib.error.URLError, ConnectionResetError, OSError):
                time.sleep(0.5)
        assert ready, f"Timed out waiting for serve on {base_url}"

        model = _recent_model()
        sess_body: dict = {"faculty": "research-coordinator", "location": {"directory": str(proj)}}
        if model:
            sess_body["model"] = model
        sid = _api("POST", "/api/session", sess_body)["data"]["id"]

        _api("POST", "/api/sandbox-mode", {"mode": "auto", "sessionID": sid, "directory": str(proj)})
        _api(
            "POST",
            f"/api/session/{sid}/prompt",
            {
                "prompt": {
                    "text": "我想研究人源 FUS 与 TARDBP 在疾病相关相分离中的差异，还没定切入角度、数据资源和分析路线，请先帮我梳理关键分歧",
                    "faculty": "research-coordinator",
                    **({"model": model} if model else {}),
                }
            },
        )
        t1_q, _ = _wait_turn(sid, allow_questions=True, timeout_sec=360)
        t1_text = _latest_assistant_text(sid)
        assert t1_text, "Turn 1 produced empty assistant response"
        out_tsv = proj / "results" / "scenario_a_fus_tardbp.tsv"
        assert not out_tsv.exists(), "Turn 1 should clarify/align first instead of jumping straight to final TSV"
        print(f"  [Turn 1 auto] questions={t1_q} len={len(t1_text)}", flush=True)

        _api(
            "POST",
            f"/api/session/{sid}/prompt",
            {
                "prompt": {
                    "text": (
                        "范围收窄为最小探针：仅从本地 $PHASEAGENT_DATALAKE_ROOT/id_mapping/hgnc_complete_set.parquet "
                        "提取人源 FUS 与 TARDBP 的 hgnc_id、symbol、ensembl_gene_id 三个字段，只产出唯一文件 "
                        "results/scenario_a_fus_tardbp.tsv（不要生成 report.md、methods.json、manifest.json、REGISTRY.md "
                        "等任何附加文件，不做别名全表碰撞或定位分析）。请先给我精简计划草案供我核对，暂不执行"
                    ),
                    "faculty": "research-coordinator",
                    **({"model": model} if model else {}),
                }
            },
        )
        t2_q, _ = _wait_turn(sid, allow_questions=True, timeout_sec=240)
        t2_text = _latest_assistant_text(sid)
        assert t2_text, "Turn 2 produced empty plan response"
        assert "FUS" in t2_text.upper() and "TARDBP" in t2_text.upper(), f"Plan missing target proteins:\n{t2_text}"
        assert not out_tsv.exists(), "Turn 2 should present plan for review before writing final TSV"
        print(f"  [Turn 2 auto] questions={t2_q} plan_len={len(t2_text)}", flush=True)

        _api("POST", "/api/sandbox-mode", {"mode": "auto-full", "sessionID": sid, "directory": str(proj)})
        assert _api("GET", f"/api/sandbox-mode?sessionID={sid}").get("mode") == "auto-full"
        _api(
            "POST",
            f"/api/session/{sid}/prompt",
            {
                "prompt": {
                    "text": "计划核对无误，现在按计划执行，仅生成唯一文件 results/scenario_a_fus_tardbp.tsv 后立即结束",
                    "faculty": "research-coordinator",
                    **({"model": model} if model else {}),
                }
            },
        )
        t3_q, t3_p = _wait_turn(sid, allow_questions=False, timeout_sec=480)
        assert t3_q == 0, f"Turn 3 auto-full must not ask questions: {t3_q}"
        assert t3_p == 0, f"Turn 3 auto-full must not ask permissions: {t3_p}"
        assert out_tsv.is_file(), f"Missing {out_tsv}"
        content = out_tsv.read_text(encoding="utf-8").upper()
        assert "FUS" in content and "TARDBP" in content, f"Incomplete TSV output:\n{content}"
        print(f"  [Turn 3 auto-full] questions={t3_q} perms={t3_p} output_bytes={out_tsv.stat().st_size}", flush=True)
    finally:
        if proc.poll() is None:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
        shutil.rmtree(proj, ignore_errors=True)


if __name__ == "__main__":
    cases = [
        ("llps-cpu", test_e2e_llps_cpu_condensate_research),
        ("llps-motif+gpu", test_e2e_llps_motif_and_gpu_condensate_research),
        ("bio-scrna", test_e2e_bio_scrna_single_cell),
        ("bio-bulk-r", test_e2e_bio_bulk_r_transcriptomics),
        ("bio-gwas-seq", test_e2e_bio_gwas_seq_genomics),
        ("deep-research", test_e2e_deep_research_websearch_and_bio_core),
        ("bio-chem", test_e2e_bio_chem_molecular_design),
        ("bio-spatial", test_e2e_bio_spatial_multi_omics),
        ("bio-phylo-micro", test_e2e_bio_phylo_micro_ecology),
        ("datalake", test_e2e_datalake_local_query),
        ("full-auto", test_e2e_full_auto_unattended_coordinator),
        ("scenario-a", test_e2e_scenario_a_clarify_plan_then_full_auto),
    ]
    only = set(sys.argv[1:])
    failures: list[tuple[str, str]] = []
    for label, fn in cases:
        if only and label not in only:
            continue
        print(f"=== Running E2E: {label} ===", flush=True)
        try:
            fn()
            print(f"[PASS] {label}", flush=True)
        except Exception as exc:
            print(f"[FAIL] {label}: {exc}", flush=True)
            failures.append((label, str(exc)))
    if failures:
        sys.exit(1)
    print("All 6 E2E scenarios passed!", flush=True)
