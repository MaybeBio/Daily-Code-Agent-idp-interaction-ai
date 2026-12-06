#!/usr/bin/env python3
"""
Prediction Block — Local Tool Runner
======================================
Runs locally installed amyloidogenicity prediction tools on extracted
sequences. Where possible, tools are imported directly as Python modules
rather than shelling out, allowing proper parsing of internal data
structures.

Supported tools:

  crossbeta_predictor (Gonay et al., Alzheimers Dement 2025)
    ExtraTrees model trained on naturally occurring cross-beta amyloids.
    Internally uses IUPred3 disorder scores + AA compositional features.
    Returns per-residue mean_confidence (amyloid probability) computed
    from overlapping sliding windows. We import Cross_Beta_RF_pred()
    directly and parse the AA_list result.
    Requires: IUPred3 in <tool_dir>/utils/iupred3/
    Install: git clone https://github.com/Valentin-Gonay/cross-beta-predictor
    Set: $CROSSBETA_PATH or config crossbeta_predictor.path

  path_tool (Wojciechowski & Kotulska, Sci Rep 2020)
    Structural threading: fragments protein into hexapeptides, models each
    against 7 beta-sheet structural templates using Modeller, extracts
    DOPE + PyRosetta energy features, classifies with logistic regression.
    Output is per-hexapeptide binary (amyloid/non-amyloid); we map back
    to per-residue scores as the fraction of overlapping hexapeptides
    classified as amyloidogenic.
    Requires: PyRosetta, Modeller (mod9.19+), Python3
    WARNING: ~1-5 min per hexapeptide × (seqlen - 5) fragments.
    Install: git clone https://github.com/KubaWojciechowski/PATH
    Set: $PATH_TOOL_DIR

  archcandy (Ahmed et al., Alzheimers Dement 2015)
    Beta-arch structure prediction. Standalone binary.

  appnn (Família et al., 2015)
    R-based neural network. Requires R + appnn + Biostrings packages.
"""

import logging
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# CrossBeta Predictor — direct Python import
# ---------------------------------------------------------------------------
def run_crossbeta_predictor(fasta_path: str, seq_id: str) -> pd.DataFrame:
    """Run CrossBeta Predictor by importing its core function directly.

    The internal API of CB_RF_pred.py exposes:
        Cross_Beta_RF_pred(source, source_type='fasta', ...) -> list[dict]

    Each result dict contains:
        'prot_name':         str — sequence label
        'All_sequence_pred': float — global amyloid probability
        'AA_list':           list[dict] — per-residue data:
            'index':            int — 0-based position
            'amino_acid':       str — single-letter AA
            'mean_confidence':  float — amyloid probability (0-1)
        'AR_list':           list — identified amyloid regions

    mean_confidence is the mean ExtraTrees amyloid-class probability
    across all overlapping sliding windows covering that position.
    This is the natural per-residue continuous score for consensus.
    """
    crossbeta_dir = os.environ.get(
        snakemake.params.crossbeta_path,
        os.path.expanduser("~/tools/cross-beta-predictor"),
    )

    script_path = os.path.join(crossbeta_dir, "CB_RF_pred.py")
    if not os.path.isfile(script_path):
        logger.error(
            f"CrossBeta Predictor not found at {crossbeta_dir}. "
            f"Clone https://github.com/Valentin-Gonay/cross-beta-predictor "
            f"and set $CROSSBETA_PATH."
        )
        return pd.DataFrame()

    # Import the module directly
    if crossbeta_dir not in sys.path:
        sys.path.insert(0, crossbeta_dir)

    try:
        # Import must happen inside the function since the path is dynamic
        from CB_RF_pred import Cross_Beta_RF_pred

        result_list = Cross_Beta_RF_pred(
            source=fasta_path,
            source_type="fasta",
            classification_method="mode_3",
            threshold=0.54,
        )

        rows = []
        for result in result_list:
            prot_name = result.get("prot_name", seq_id)
            aa_list = result.get("AA_list", [])

            for aa_entry in aa_list:
                rows.append({
                    "seq_id": seq_id,
                    "position": aa_entry["index"] + 1,  # convert 0-based to 1-based
                    "residue": aa_entry["amino_acid"],
                    "score": round(float(aa_entry["mean_confidence"]), 6),
                })

        if not rows:
            logger.warning(
                f"CrossBeta returned no per-residue scores for {seq_id}. "
                f"Sequence may have failed the ^[ARNDCQEGHILKMFPSTWYV]*$ "
                f"regex filter (non-standard AA characters present)."
            )

        return pd.DataFrame(rows)

    except ImportError as e:
        logger.error(
            f"Failed to import CrossBeta Predictor: {e}. "
            f"Check dependencies: numpy, pandas, scipy, scikit-learn==1.3.1, "
            f"matplotlib, IUPred3 in utils/iupred3/"
        )
        return pd.DataFrame()
    except Exception as e:
        logger.warning(f"CrossBeta Predictor failed for {seq_id}: {e}")
        return pd.DataFrame()
    finally:
        # Clean sys.path to avoid pollution across calls
        if crossbeta_dir in sys.path:
            sys.path.remove(crossbeta_dir)


# ---------------------------------------------------------------------------
# PATH — subprocess + structured output parsing
# ---------------------------------------------------------------------------
def run_path_tool(fasta_path: str, seq_id: str) -> pd.DataFrame:
    """Run PATH and map per-hexapeptide classifications to per-residue scores.

    PATH's internal pipeline:
    1. Fragments protein into hexapeptides (6-mer sliding window)
    2. For each hexapeptide: Modeller threading against 7 beta-sheet
       structural templates → DOPE energy features
    3. PyRosetta scoring → energy features
    4. Pre-trained logistic regression classifies each hexapeptide as
       amyloidogenic (1) or non-amyloidogenic (0)
    5. Output: hexapeptides.csv with columns [seq, path]

    Per-residue mapping:
    Each residue at position i is covered by up to 6 hexapeptides
    (starting at positions i-5 through i). The per-residue score is
    the fraction of overlapping hexapeptides classified as amyloidogenic:
        score(i) = n_amyloid_hexapeptides_covering_i / n_total_covering_i

    This gives a continuous [0, 1] score interpretable as the fraction
    of local structural contexts predicting amyloid-like beta-sheet
    packing at that position.

    NOTE: PATH requires Modeller (hardcoded as mod9.19; update line 81
    of path1.1.py if using a different version) and PyRosetta.
    Computational cost is substantial: ~hours per full-length protein.
    """
    path_dir = os.environ.get(
        snakemake.params.path_tool,
        os.path.expanduser("~/tools/PATH"),
    )

    script_path = os.path.join(path_dir, "path1.1.py")
    if not os.path.isfile(script_path):
        logger.error(
            f"PATH not found at {path_dir}. "
            f"Clone https://github.com/KubaWojciechowski/PATH "
            f"and set $PATH_TOOL_DIR. Requires PyRosetta + Modeller."
        )
        return pd.DataFrame()

    # Read the input sequence to know length and content
    record = next(SeqIO.parse(fasta_path, "fasta"))
    sequence = str(record.seq).replace("-", "").replace(".", "")
    seq_len = len(sequence)

    if seq_len < 6:
        logger.warning(f"PATH: sequence {seq_id} too short ({seq_len} < 6)")
        return pd.DataFrame()

    with tempfile.TemporaryDirectory() as tmpdir:
        try:
            result = subprocess.run(
                ["python3", script_path, "-f", fasta_path, "-o", tmpdir],
                capture_output=True, text=True,
                timeout=7200,  # 2 hours
                cwd=path_dir,
            )
            if result.returncode != 0:
                logger.warning(
                    f"PATH exited {result.returncode} for {seq_id}. "
                    f"stderr: {result.stderr[:500]}"
                )
        except subprocess.TimeoutExpired:
            logger.warning(f"PATH timed out (2h) for {seq_id}")
            return pd.DataFrame()
        except FileNotFoundError as e:
            logger.error(f"PATH subprocess failed: {e}")
            return pd.DataFrame()

        # Parse hexapeptides.csv — the final output
        hex_csv = os.path.join(tmpdir, "hexapeptides.csv")
        if not os.path.isfile(hex_csv):
            logger.warning(
                f"PATH: hexapeptides.csv not found for {seq_id}. "
                f"Modeller/PyRosetta may have failed."
            )
            return pd.DataFrame()

        try:
            hex_df = pd.read_csv(hex_csv)
        except Exception as e:
            logger.warning(f"PATH: failed to parse hexapeptides.csv: {e}")
            return pd.DataFrame()

        if hex_df.empty or "seq" not in hex_df.columns or "path" not in hex_df.columns:
            logger.warning(f"PATH: unexpected CSV format for {seq_id}")
            return pd.DataFrame()

        # Build hexapeptide → classification lookup
        hex_pred = dict(zip(hex_df["seq"], hex_df["path"]))

        # Generate the expected hexapeptide sliding window
        hexapeptides = [sequence[i:i+6] for i in range(seq_len - 5)]

        # Map classifications to residue positions
        # residue_hits[i] = list of binary predictions from hexapeptides covering position i
        residue_hits = [[] for _ in range(seq_len)]

        for start_idx, hexapeptide in enumerate(hexapeptides):
            pred = hex_pred.get(hexapeptide)
            if pred is None:
                continue  # hexapeptide wasn't scored (non-standard AA, etc.)
            for offset in range(6):
                pos = start_idx + offset
                if pos < seq_len:
                    residue_hits[pos].append(int(pred))

        # Compute per-residue score as fraction of amyloidogenic hexapeptides
        rows = []
        for pos in range(seq_len):
            hits = residue_hits[pos]
            if hits:
                score = sum(hits) / len(hits)
            else:
                score = 0.0  # no hexapeptide coverage (shouldn't happen for pos 5..N-6)

            rows.append({
                "seq_id": seq_id,
                "position": pos + 1,  # 1-based
                "residue": sequence[pos],
                "score": round(score, 6),
            })

        n_amyloid = sum(1 for h, p in hex_pred.items() if p == 1)
        logger.info(
            f"PATH: {seq_id} — {n_amyloid}/{len(hex_pred)} hexapeptides "
            f"classified as amyloidogenic"
        )

        return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# ArchCandy — remote web server with local JAR fallback
# ---------------------------------------------------------------------------

# ArchCandy web server endpoints (CRBM BiSMM, Montpellier)
ARCHCANDY_WEB_URLS = [
    "http://bioinfo.montp.cnrs.fr/archCandy-input",
    "https://bioinfo.crbm.cnrs.fr/index.php?route=tools&tool=7",
]


def _archcandy_try_remote(seq_id: str, sequence: str) -> pd.DataFrame | None:
    """Attempt to submit sequence to the ArchCandy 2.0 web server.

    The BiSMM ArchCandy web server (bioinfo.montp.cnrs.fr) accepts FASTA
    sequences and returns per-residue Cumulative Scores — the sum of
    β-arch scores at each position. Score interpretation from the
    developers' benchmark (Ahmed et al., 2015):
        < 0.40: non-significant
        0.40–0.57: ambiguous
        > 0.57: significant amyloidogenic prediction

    The server is a JavaScript SPA (PHP/Django backend), so simple
    requests.post may not suffice. This function attempts a basic
    form submission; if it fails to parse results, it returns None
    to trigger the local JAR fallback.

    For production reliability, replace this with a Selenium-based
    scraper or integrate with AmyloidBench's ArchCandy wrapper.
    """
    import re
    import time
    try:
        import requests
    except ImportError:
        return None

    fasta_payload = f">{seq_id}\n{sequence}"

    for url in ARCHCANDY_WEB_URLS:
        try:
            session = requests.Session()
            session.headers.update({
                "User-Agent": "FXR1-Pipeline/1.0 (academic research)",
            })

            # Attempt form submission
            resp = session.post(
                url,
                data={
                    "sequence": fasta_payload,
                    "threshold": "0.40",
                    "tm_filter": "off",
                },
                timeout=120,
                allow_redirects=True,
            )
            time.sleep(2)

            if resp.status_code != 200:
                continue

            # Attempt to parse per-residue scores from response
            rows = []

            # Strategy 1: look for JSON data in response (some SPA servers
            # return structured data alongside HTML)
            try:
                import json
                # Search for JSON-like blocks in the response
                json_matches = re.findall(
                    r'\{[^{}]*"score"[^{}]*\}', resp.text
                )
                for jm in json_matches:
                    try:
                        data = json.loads(jm)
                        if "score" in data and "position" in data:
                            rows.append({
                                "seq_id": seq_id,
                                "position": int(data["position"]),
                                "residue": data.get("residue", "X"),
                                "score": float(data["score"]),
                            })
                    except (json.JSONDecodeError, KeyError, ValueError):
                        continue
            except Exception:
                pass

            # Strategy 2: tabular data in HTML (pre blocks, tables)
            if not rows:
                try:
                    from bs4 import BeautifulSoup
                    soup = BeautifulSoup(resp.text, "html.parser")
                    for pre in soup.find_all(["pre", "code"]):
                        for line in pre.get_text().split("\n"):
                            parts = line.strip().split()
                            if len(parts) >= 3:
                                try:
                                    rows.append({
                                        "seq_id": seq_id,
                                        "position": int(parts[0]),
                                        "residue": parts[1] if parts[1].isalpha() and len(parts[1]) == 1 else "X",
                                        "score": float(parts[2]),
                                    })
                                except ValueError:
                                    continue
                except ImportError:
                    pass

            # Strategy 3: regex on raw text
            if not rows:
                for match in re.finditer(
                    r"(\d+)\s+([A-Z])\s+([\d.]+)", resp.text
                ):
                    pos, res, score = match.groups()
                    if 1 <= int(pos) <= len(sequence) + 10:
                        rows.append({
                            "seq_id": seq_id,
                            "position": int(pos),
                            "residue": res,
                            "score": float(score),
                        })

            if rows:
                logger.info(
                    f"ArchCandy web ({url}): parsed {len(rows)} residue "
                    f"scores for {seq_id}"
                )
                return pd.DataFrame(rows)

        except Exception as e:
            logger.info(f"ArchCandy web ({url}) failed: {e}")
            continue

    # All web attempts failed
    return None


def _archcandy_run_local_jar(fasta_path: str, seq_id: str) -> pd.DataFrame:
    """Run ArchCandy locally via java -jar ArchCandyV2_CLI.jar.

    Fallback when the web server is unreachable or returns unparseable
    results. Requires:
    - Java Runtime Environment (JRE) 8+
    - ArchCandyV2_CLI.jar (set $ARCHCANDY_JAR)
    """
    jar_path = os.environ.get(
        snakemake.params.archcandy_jar,
        os.path.expanduser("~/tools/ArchCandyV2_CLI.jar"),
    )

    if not os.path.isfile(jar_path):
        logger.error(
            f"ArchCandy JAR not found at {jar_path} and web server "
            f"unavailable. Set $ARCHCANDY_JAR or ensure network access."
        )
        return pd.DataFrame()

    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                ["java", "-jar", jar_path, fasta_path, "0.5"],
                capture_output=True, text=True,
                timeout=600,
                cwd=tmpdir,
            )

            rows = []

            # Parse output files in working directory
            for ofile in Path(tmpdir).rglob("*"):
                if not ofile.is_file() or ofile.stat().st_size == 0:
                    continue
                try:
                    with open(ofile) as f:
                        for line in f:
                            parts = line.strip().split()
                            if len(parts) >= 3:
                                try:
                                    rows.append({
                                        "seq_id": seq_id,
                                        "position": int(parts[0]),
                                        "residue": parts[1],
                                        "score": float(parts[2]),
                                    })
                                except ValueError:
                                    continue
                except Exception:
                    continue

            # Parse stdout
            if not rows and result.stdout.strip():
                import re
                for line in result.stdout.strip().split("\n"):
                    if line.startswith("#") or not line.strip():
                        continue
                    parts = line.split()
                    if len(parts) >= 2:
                        try:
                            if len(parts) >= 3 and parts[1].isalpha() and len(parts[1]) == 1:
                                rows.append({
                                    "seq_id": seq_id,
                                    "position": int(parts[0]),
                                    "residue": parts[1],
                                    "score": float(parts[2]),
                                })
                            else:
                                rows.append({
                                    "seq_id": seq_id,
                                    "position": int(parts[0]),
                                    "residue": "X",
                                    "score": float(parts[-1]),
                                })
                        except ValueError:
                            continue

            if rows:
                logger.info(
                    f"ArchCandy local JAR: {len(rows)} scores for {seq_id}"
                )
            else:
                logger.warning(
                    f"ArchCandy local JAR: no output for {seq_id}. "
                    f"stderr: {result.stderr[:200]}"
                )

            return pd.DataFrame(rows)

    except FileNotFoundError:
        logger.error("Java not found. Install JRE 8+: apt install default-jre")
        return pd.DataFrame()
    except subprocess.TimeoutExpired:
        logger.warning(f"ArchCandy local JAR timed out for {seq_id}")
        return pd.DataFrame()


def run_archcandy(fasta_path: str, seq_id: str) -> pd.DataFrame:
    """Run ArchCandy 2.0 with remote-first, local-fallback strategy.

    ArchCandy (Ahmed et al., Alzheimers Dement 2015) predicts the
    propensity of protein sequences to form β-arch structures — the
    repeating cross-β motif in amyloid fibrils.

    Execution strategy:
    1. Try the CRBM BiSMM web server (http://bioinfo.montp.cnrs.fr)
       - No local installation needed
       - Rate-limited by server capacity
    2. On failure (server down, parse error), fall back to local JAR
       - Requires java + ArchCandyV2_CLI.jar
       - Set $ARCHCANDY_JAR to JAR path

    Score semantics:
    - Per-residue Cumulative Score (sum of β-arch scores at each position)
    - <0.40 non-significant, 0.40–0.57 ambiguous, >0.57 significant
    """
    # Read sequence for remote submission
    record = next(SeqIO.parse(fasta_path, "fasta"))
    sequence = str(record.seq).replace("-", "").replace(".", "")

    # Strategy 1: web server
    logger.info(f"ArchCandy: trying web server for {seq_id}...")
    remote_result = _archcandy_try_remote(seq_id, sequence)
    if remote_result is not None and not remote_result.empty:
        return remote_result

    # Strategy 2: local JAR fallback
    logger.info(
        f"ArchCandy: web server failed for {seq_id}, "
        f"falling back to local JAR..."
    )
    return _archcandy_run_local_jar(fasta_path, seq_id)


# ---------------------------------------------------------------------------
# APPNN — Rscript (R package)
# ---------------------------------------------------------------------------
def run_appnn(fasta_path: str, seq_id: str) -> pd.DataFrame:
    """Run APPNN via Rscript.

    APPNN (Família et al., 2015) uses neural networks trained on patterns
    from experimentally validated amyloidogenic hexapeptides. The R package
    returns per-residue amyloid propensity scores.
    """
    r_code = r"""
    suppressPackageStartupMessages({
        library(appnn)
        library(Biostrings)
    })
    args <- commandArgs(trailingOnly=TRUE)
    seqs <- readAAStringSet(args[1])
    for (i in seq_along(seqs)) {
        seq_str <- as.character(seqs[[i]])
        res <- tryCatch(appnn(seq_str), error=function(e) NULL)
        if (!is.null(res) && length(res$score) > 0) {
            aas <- strsplit(seq_str, "")[[1]]
            for (j in seq_along(res$score)) {
                cat(j, "\t", aas[j], "\t", res$score[j], "\n", sep="")
            }
        }
    }
    """
    with tempfile.NamedTemporaryFile(mode="w", suffix=".R", delete=False) as f:
        f.write(r_code)
        r_path = f.name
    try:
        result = subprocess.run(
            ["Rscript", "--vanilla", r_path, fasta_path],
            capture_output=True, text=True, timeout=600,
        )
        rows = []
        for line in result.stdout.strip().split("\n"):
            parts = line.split("\t")
            if len(parts) >= 3:
                try:
                    rows.append({
                        "seq_id": seq_id,
                        "position": int(parts[0].strip()),
                        "residue": parts[1].strip(),
                        "score": float(parts[2].strip()),
                    })
                except ValueError:
                    continue
        if not rows and result.returncode != 0:
            logger.warning(f"APPNN failed for {seq_id}: {result.stderr[:300]}")
        return pd.DataFrame(rows)
    except FileNotFoundError:
        logger.error("Rscript not found — R required for APPNN")
        return pd.DataFrame()
    except subprocess.TimeoutExpired:
        logger.warning(f"APPNN timed out for {seq_id}")
        return pd.DataFrame()
    finally:
        os.unlink(r_path)


# ---------------------------------------------------------------------------
# Dispatcher
# ---------------------------------------------------------------------------
TOOL_RUNNERS = {
    "crossbeta_predictor": run_crossbeta_predictor,
    "path_tool": run_path_tool,
    "archcandy": run_archcandy,
    "appnn": run_appnn,
}


def main():
    tool = snakemake.params.tool
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")

    runner = TOOL_RUNNERS.get(tool)
    if runner is None:
        logger.error(
            f"Unknown local tool: '{tool}'. "
            f"Available: {list(TOOL_RUNNERS.keys())}"
        )
        pd.DataFrame(
            columns=["seq_id", "position", "residue", "score"]
        ).to_csv(snakemake.output.scores, sep="\t", index=False)
        return

    all_results = []
    for _, row in manifest.iterrows():
        fasta_path = row["file_path"]
        seq_id = row["seq_id"]
        logger.info(f"Running {tool} on {seq_id} ({row['length']} aa)")
        try:
            df = runner(fasta_path, seq_id)
            if not df.empty:
                all_results.append(df)
            else:
                logger.warning(f"{tool} returned no scores for {seq_id}")
        except Exception as e:
            logger.warning(f"Unhandled error running {tool} on {seq_id}: {e}")

    if all_results:
        combined = pd.concat(all_results, ignore_index=True)
    else:
        combined = pd.DataFrame(columns=["seq_id", "position", "residue", "score"])

    combined.to_csv(snakemake.output.scores, sep="\t", index=False)
    logger.info(
        f"{tool}: {len(all_results)}/{len(manifest)} sequences yielded scores, "
        f"{len(combined)} total residue-level entries"
    )


if __name__ == "__main__":
    main()
