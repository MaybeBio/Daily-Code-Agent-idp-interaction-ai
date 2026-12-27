import gzip
import http.client
import io
import json
import os
import pathlib
import ssl
import subprocess
import sys
import tempfile
import unittest
import urllib.error
import urllib.request
import urllib.response
from unittest import mock

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))
import fetch_structure
from fetch_structure import fetch_alphafold_data, load_mock_prediction, make_request


class TestFetchStructure(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.output_dir = pathlib.Path(self._tmp.name)

    def test_load_mock_prediction_synth01(self):
        meta, files = load_mock_prediction("SYNTH01")
        self.assertIsInstance(meta, list)
        self.assertEqual(meta[0]["uniprotAccession"], "SYNTH01")
        self.assertIn("pdb", files)
        self.assertIn("cif", files)
        self.assertIn("pae", files)

    def test_fetch_alphafold_data_mock(self):
        summary = fetch_alphafold_data("SYNTH01", output_dir=self.output_dir, mock=True)
        self.assertEqual(summary["entry_id"], "AF-SYNTH01-F1")
        self.assertEqual(summary["sequence_length"], 180)
        self.assertIn("metadata", summary["files"])
        self.assertTrue(pathlib.Path(summary["files"]["metadata"]).exists())

    def test_fetch_nonexistent_mock(self):
        with self.assertRaises(FileNotFoundError):
            load_mock_prediction("NONEXISTENT_999")

    def test_rejects_invalid_uniprot_id_and_glob_injection(self):
        for bad_id in ("", "*", "../../evil", "P00520?x=1#y", "a/b/c", "AB"):
            with self.subTest(bad_id=bad_id):
                with self.assertRaises(ValueError):
                    load_mock_prediction(bad_id)
                with self.assertRaises(ValueError):
                    fetch_alphafold_data(bad_id, output_dir=self.output_dir, mock=True)

    def test_make_request_rejects_non_https_and_bad_timeout(self):
        for bad_url in ("file:///etc/passwd", "http://alphafold.ebi.ac.uk/api/prediction/P00520", "ftp://example.com/a", ""):
            with self.subTest(bad_url=bad_url):
                with self.assertRaises(ValueError):
                    make_request(bad_url)
        with self.assertRaises(ValueError):
            make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", timeout=0)
        with self.assertRaises(ValueError):
            make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", timeout=-5)

    def test_make_request_retries_timeout_and_incomplete_read(self):
        class _FakeResp:
            def __init__(self, payload):
                self._payload = payload
                self._buf = None if isinstance(payload, Exception) else io.BytesIO(payload)

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

            def read(self, size=-1):
                if isinstance(self._payload, Exception):
                    raise self._payload
                return self._buf.read(size)

        responses = [
            _FakeResp(TimeoutError("read timed out")),
            _FakeResp(http.client.IncompleteRead(b"part")),
            _FakeResp(b'[{"entryId":"AF-P00520-F1"}]'),
        ]
        with mock.patch.object(urllib.request.OpenerDirector, "open", side_effect=responses) as mocked_open, \
             mock.patch("time.sleep") as mocked_sleep:
            data = make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", timeout=5, max_retries=3)
            self.assertEqual(data, b'[{"entryId":"AF-P00520-F1"}]')
            self.assertEqual(mocked_open.call_count, 3)
            self.assertEqual(mocked_sleep.call_count, 2)

    def test_make_request_respects_retry_after_on_429(self):
        headers = http.client.HTTPMessage()
        headers["Retry-After"] = "2.5"
        err_429 = urllib.error.HTTPError(
            "https://alphafold.ebi.ac.uk/api/prediction/P00520",
            429,
            "Too Many Requests",
            headers,
            io.BytesIO(b""),
        )

        class _OkResp:
            def __init__(self):
                self._buf = io.BytesIO(b"ok")

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

            def read(self, size=-1):
                return self._buf.read(size)

        with mock.patch.object(urllib.request.OpenerDirector, "open", side_effect=[err_429, _OkResp()]), \
             mock.patch("time.sleep") as mocked_sleep:
            data = make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=2)
            self.assertEqual(data, b"ok")
            mocked_sleep.assert_called_once_with(2.5)

    def test_entry_id_path_traversal_rejected(self):
        malicious_meta = [{
            "entryId": "../../escaped_pwn",
            "uniprotAccession": "P00520",
            "gene": "ABL1",
        }]
        with mock.patch.object(fetch_structure, "load_mock_prediction", return_value=(malicious_meta, {})):
            with self.assertRaises(ValueError):
                fetch_alphafold_data("P00520", output_dir=self.output_dir, mock=True)

    def test_null_metadata_fields_handled_safely(self):
        null_meta = [{
            "entryId": "AF-NULL01-F1",
            "uniprotAccession": None,
            "gene": None,
            "uniprotDescription": None,
            "organismScientificName": None,
            "uniprotStart": None,
            "uniprotEnd": None,
            "uniprotSequence": None,
            "globalMetricValue": None,
        }]
        with mock.patch.object(fetch_structure, "load_mock_prediction", return_value=(null_meta, {})):
            summary = fetch_alphafold_data("NULL01", output_dir=self.output_dir, mock=True)
            self.assertEqual(summary["entry_id"], "AF-NULL01-F1")
            self.assertEqual(summary["uniprot_accession"], "NULL01")
            self.assertEqual(summary["gene"], "Unknown")
            self.assertEqual(summary["protein_name"], "Unknown protein")
            self.assertEqual(summary["organism"], "Unknown organism")
            self.assertEqual(summary["sequence_length"], 0)

    def test_mock_true_never_falls_through_to_live_network(self):
        meta_with_urls = [{
            "entryId": "AF-SYNTH99-F1",
            "uniprotAccession": "SYNTH99",
            "gene": "MOCKG",
            "cifUrl": "https://alphafold.ebi.ac.uk/files/live.cif",
            "pdbUrl": "https://alphafold.ebi.ac.uk/files/live.pdb",
            "paeDocUrl": "https://alphafold.ebi.ac.uk/files/live_pae.json",
        }]
        # Empty/0-byte pdb mock and missing cif/pae mock must NOT trigger make_request
        with mock.patch.object(fetch_structure, "load_mock_prediction", return_value=(meta_with_urls, {"pdb": b""})), \
             mock.patch.object(fetch_structure, "make_request", side_effect=AssertionError("Network call in mock mode!")):
            summary = fetch_alphafold_data("SYNTH99", output_dir=self.output_dir, mock=True)
            self.assertIn("pdb", summary["files"])
            self.assertNotIn("cif", summary["files"])
            self.assertNotIn("pae", summary["files"])
            self.assertTrue(any("PAE" in w for w in summary["warnings"]))

    def test_lowercase_synth_uses_mock_without_network(self):
        with mock.patch.object(fetch_structure, "make_request", side_effect=AssertionError("Should use mock!")):
            summary = fetch_alphafold_data("synth01", output_dir=self.output_dir, mock=False)
            self.assertEqual(summary["entry_id"], "AF-SYNTH01-F1")

    def test_cli_fail_closed_flags_and_nested_json_out(self):
        script = str(SCRIPTS_DIR / "fetch_structure.py")
        for bad_args in (
            ["SYNTH01", "-o", "", "--mock"],
            ["SYNTH01", "-o", str(self.output_dir), "--mock", "--timeout", "0"],
            ["SYNTH01", "-o", str(self.output_dir), "--mock", "--timeout", "-5"],
            ["SYNTH01", "-o", str(self.output_dir), "--mock", "--json-out", ""],
        ):
            with self.subTest(bad_args=bad_args):
                proc = subprocess.run([sys.executable, script, *bad_args], capture_output=True, text=True)
                self.assertNotEqual(proc.returncode, 0)

        nested_json = self.output_dir / "nested" / "sub" / "summary.json"
        proc = subprocess.run(
            [sys.executable, script, "SYNTH01", "-o", str(self.output_dir / "out"), "--mock", "--json-out", str(nested_json)],
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(nested_json.is_file())
        parsed = json.loads(nested_json.read_text(encoding="utf-8"))
        self.assertEqual(parsed["entry_id"], "AF-SYNTH01-F1")

    def test_rejects_invalid_file_format_and_non_finite_timeout(self):
        with self.assertRaises(ValueError):
            fetch_alphafold_data("SYNTH01", output_dir=self.output_dir, file_format="invalid", mock=True)
        for bad_timeout in (float("nan"), float("inf"), float("-inf"), True, "30"):
            with self.subTest(bad_timeout=bad_timeout):
                with self.assertRaises(ValueError):
                    make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", timeout=bad_timeout)
                with self.assertRaises(ValueError):
                    fetch_alphafold_data("SYNTH01", output_dir=self.output_dir, mock=True, timeout=bad_timeout)

    def test_make_request_retries_truncated_gzip_payload(self):
        gz_headers = http.client.HTTPMessage()
        gz_headers["Content-Encoding"] = "gzip"
        valid_gz = gzip.compress(b"ok-gzip")
        truncated_gz = valid_gz[:12]

        class _GzResp:
            def __init__(self, payload):
                self._buf = io.BytesIO(payload)
                self.headers = gz_headers

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

            def read(self, size=-1):
                return self._buf.read(size)

        with mock.patch.object(urllib.request.OpenerDirector, "open", side_effect=[_GzResp(truncated_gz), _GzResp(valid_gz)]), \
             mock.patch("time.sleep") as mocked_sleep:
            data = make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=2)
            self.assertEqual(data, b"ok-gzip")
            mocked_sleep.assert_called_once()

    def test_make_request_and_fetch_reject_ssrf_hosts_userinfo_ports_and_control_chars(self):
        bad_urls = (
            "https://evil.example/files/model.cif",
            "https://127.0.0.1/latest/meta-data/",
            "https://169.254.169.254/latest/meta-data/",
            "https://alphafold.ebi.ac.uk@evil.example/model.cif",
            "https://user:pass@alphafold.ebi.ac.uk/model.cif",
            "https://@alphafold.ebi.ac.uk/model.cif",
            "https://alphafold.ebi.ac.uk:8443/files/model.cif",
            "https://alphafold.ebi.ac.uk:badport/files/model.cif",
            "https://alphafold.ebi.ac.uk/files/model.cif\r\nX-Injected: 1",
        )
        for bad_url in bad_urls:
            with self.subTest(bad_url=bad_url):
                with self.assertRaises(ValueError):
                    make_request(bad_url)

        tampered_meta = [{
            "entryId": "AF-SSRF01-F1",
            "uniprotAccession": "SSRF01",
            "gene": "SSRFG",
            "cifUrl": "https://evil.example/files/evil.cif",
            "pdbUrl": None,
            "paeDocUrl": None,
        }]
        with mock.patch.object(fetch_structure, "_fetch_metadata_list", return_value=(tampered_meta, {})), \
             mock.patch.object(fetch_structure, "make_request", side_effect=AssertionError("Must fail before network!")):
            with self.assertRaises(ValueError):
                fetch_alphafold_data("SSRF01", output_dir=self.output_dir, file_format="cif", mock=False)
            self.assertEqual(list(self.output_dir.iterdir()), [])

    def test_redirect_handler_blocks_downgrade_and_off_origin_but_allows_same_host_https(self):
        def _make_redirect(location: str, orig_url: str = "https://alphafold.ebi.ac.uk/api/prediction/P00520"):
            headers = http.client.HTTPMessage()
            headers["Location"] = location
            resp = urllib.response.addinfourl(io.BytesIO(b""), headers, orig_url, code=302)
            resp.msg = "Found"
            return resp

        blocked_locations = (
            "http://alphafold.ebi.ac.uk/api/prediction/P00520",
            "ftp://alphafold.ebi.ac.uk/files/model.cif",
            "https://evil.example/steal",
            "//evil.example/steal",
            "https://alphafold.ebi.ac.uk:8443/files/model.cif",
            "https://alphafold.ebi.ac.uk@evil.example/files/model.cif",
        )
        for loc in blocked_locations:
            with self.subTest(location=loc):
                with mock.patch.object(urllib.request.HTTPSHandler, "https_open", return_value=_make_redirect(loc)):
                    with self.assertRaises(ValueError):
                        make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=2)

        with mock.patch.object(
            urllib.request.HTTPSHandler,
            "https_open",
            return_value=_make_redirect("file:///etc/passwd"),
        ):
            with self.assertRaises(RuntimeError):
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=2)

        ok_headers = http.client.HTTPMessage()
        ok_resp = urllib.response.addinfourl(
            io.BytesIO(b"redirected-ok"),
            ok_headers,
            "https://alphafold.ebi.ac.uk/files/v4/model.cif",
            code=200,
        )
        ok_resp.msg = "OK"

        class _NoReadStream:
            def __init__(self):
                self.closed = False

            def read(self, *args, **kwargs):
                raise AssertionError("Redirect response body must not be read!")

            def close(self):
                self.closed = True

        no_read_body = _NoReadStream()
        redir_headers = http.client.HTTPMessage()
        redir_headers["Location"] = "/files/v4/model.cif"
        redir_resp = urllib.response.addinfourl(
            no_read_body,
            redir_headers,
            "https://alphafold.ebi.ac.uk/api/prediction/P00520",
            code=302,
        )
        redir_resp.msg = "Found"

        with mock.patch.object(
            urllib.request.HTTPSHandler,
            "https_open",
            side_effect=[redir_resp, ok_resp],
        ) as mocked_https:
            data = make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=1)
            self.assertEqual(data, b"redirected-ok")
            self.assertTrue(no_read_body.closed)
            self.assertEqual(mocked_https.call_count, 2)

        # Redirect loop detection must abort instead of looping indefinitely
        with mock.patch.object(
            urllib.request.HTTPSHandler,
            "https_open",
            side_effect=lambda req: _make_redirect("/api/prediction/P00520"),
        ):
            with self.assertRaises(RuntimeError):
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=1)

    def test_build_afdb_opener_enforces_hardened_tls_context_and_https_only_handlers(self):
        opener = fetch_structure._build_afdb_opener()
        https_handlers = [h for h in opener.handlers if isinstance(h, urllib.request.HTTPSHandler)]
        self.assertEqual(len(https_handlers), 1)
        ctx = https_handlers[0]._context
        self.assertIsInstance(ctx, ssl.SSLContext)
        self.assertGreaterEqual(ctx.minimum_version, ssl.TLSVersion.TLSv1_2)
        self.assertEqual(ctx.verify_mode, ssl.CERT_REQUIRED)
        self.assertTrue(ctx.check_hostname)
        for forbidden_cls in (
            urllib.request.HTTPHandler,
            urllib.request.FTPHandler,
            urllib.request.FileHandler,
            urllib.request.DataHandler,
        ):
            self.assertFalse(any(isinstance(h, forbidden_cls) for h in opener.handlers))

    def test_make_request_enforces_response_size_cap_and_blocks_gzip_bomb(self):
        class _StreamResp:
            def __init__(self, payload: bytes, content_encoding: str = "", max_chunk_size=None):
                self._buf = io.BytesIO(payload)
                self._max_chunk_size = max_chunk_size
                self.headers = http.client.HTTPMessage()
                if content_encoding:
                    self.headers["Content-Encoding"] = content_encoding

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

            def read(self, size=-1):
                if self._max_chunk_size is not None and (size < 0 or size > self._max_chunk_size):
                    size = self._max_chunk_size
                return self._buf.read(size)

        # Invalid max_bytes rejected immediately
        for bad_cap in (0, -10, True):
            with self.assertRaises(ValueError):
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_bytes=bad_cap)

        # Uncompressed response: exact limit allowed, +1 byte rejected without retries
        with mock.patch.object(urllib.request.OpenerDirector, "open", return_value=_StreamResp(b"x" * 128)):
            self.assertEqual(
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_bytes=128),
                b"x" * 128,
            )
        with mock.patch.object(urllib.request.OpenerDirector, "open", return_value=_StreamResp(b"x" * 129)) as mocked_open:
            with self.assertRaises(ValueError):
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=3, max_bytes=128)
            self.assertEqual(mocked_open.call_count, 1)

        # Raw compressed payload exceeding max_bytes is rejected without retries
        oversized_raw_gz = gzip.compress(os.urandom(256))
        with mock.patch.object(
            urllib.request.OpenerDirector,
            "open",
            return_value=_StreamResp(oversized_raw_gz, "gzip"),
        ) as mocked_open:
            with self.assertRaises(ValueError):
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=3, max_bytes=128)
            self.assertEqual(mocked_open.call_count, 1)

        # Gzip bomb: small compressed payload (< max_bytes) expanding far past max_bytes is aborted
        bomb = gzip.compress(b"\x00" * (2 * 1024 * 1024))
        self.assertLess(len(bomb), 16_384)
        with mock.patch.object(urllib.request.OpenerDirector, "open", return_value=_StreamResp(bomb, "gzip")) as mocked_open:
            with self.assertRaises(ValueError):
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=3, max_bytes=16_384)
            self.assertEqual(mocked_open.call_count, 1)

        # Exact gzip boundary succeeds
        exact_gz = gzip.compress(b"A" * 1024)
        with mock.patch.object(urllib.request.OpenerDirector, "open", return_value=_StreamResp(exact_gz, "gzip")):
            self.assertEqual(
                make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_bytes=1024),
                b"A" * 1024,
            )

        # Concatenated multi-member gzip succeeds within max_bytes (both single read and across chunk boundaries)
        multi_gz = gzip.compress(b"part1-") + gzip.compress(b"part2")
        for chunk_sz in (None, 7):
            with self.subTest(multi_member_chunk_sz=chunk_sz):
                with mock.patch.object(
                    urllib.request.OpenerDirector,
                    "open",
                    return_value=_StreamResp(multi_gz, "gzip", max_chunk_size=chunk_sz),
                ):
                    self.assertEqual(
                        make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_bytes=256),
                        b"part1-part2",
                    )

        # Concatenated multi-member gzip fails closed without retrying when a later member exceeds max_bytes
        multi_over_gz = gzip.compress(b"A" * 512) + gzip.compress(b"B" * 513)
        self.assertLess(len(multi_over_gz), 1024)
        for chunk_sz in (None, 11):
            with self.subTest(multi_over_chunk_sz=chunk_sz):
                with mock.patch.object(
                    urllib.request.OpenerDirector,
                    "open",
                    return_value=_StreamResp(multi_over_gz, "gzip", max_chunk_size=chunk_sz),
                ) as mocked_open:
                    with self.assertRaises(ValueError):
                        make_request("https://alphafold.ebi.ac.uk/api/prediction/P00520", max_retries=3, max_bytes=1024)
                    self.assertEqual(mocked_open.call_count, 1)

    def test_parallel_live_download_leaves_no_partial_model_files_on_failure(self):
        live_meta = [{
            "entryId": "AF-LIVE01-F1",
            "uniprotAccession": "LIVE01",
            "gene": "LIVEG",
            "cifUrl": "https://alphafold.ebi.ac.uk/files/live.cif",
            "pdbUrl": "https://alphafold.ebi.ac.uk/files/live.pdb",
            "paeDocUrl": None,
        }]

        def fake_request(url, timeout=30, max_retries=3):
            if url.endswith(".cif"):
                return b"data_LIVE01\n"
            raise RuntimeError("simulated pdb download failure")

        with mock.patch.object(fetch_structure, "_fetch_metadata_list", return_value=(live_meta, {})), \
             mock.patch.object(fetch_structure, "make_request", side_effect=fake_request):
            with self.assertRaises(RuntimeError):
                fetch_alphafold_data("LIVE01", output_dir=self.output_dir, file_format="both", mock=False)
            self.assertFalse((self.output_dir / "AF-LIVE01-F1-metadata.json").exists())
            self.assertFalse((self.output_dir / "AF-LIVE01-F1-model.cif").exists())
            self.assertFalse((self.output_dir / "AF-LIVE01-F1-model.pdb").exists())
            self.assertEqual(list(self.output_dir.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
