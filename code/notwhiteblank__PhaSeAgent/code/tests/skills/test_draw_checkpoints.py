import importlib.util
import json
import multiprocessing
from pathlib import Path
import random
import tempfile
import unittest


MODULE = Path(__file__).resolve().parents[2] / "skills/idr-pair-interactions/scripts/draw_checkpoints.py"
spec = importlib.util.spec_from_file_location("draw_checkpoints", MODULE)
checkpoint = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checkpoint)


def worker(root, identity, unit):
    store = checkpoint.Checkpoints(root, identity)
    def calculate():
        # Appending identifies duplicate computation as well as duplicate writes.
        with (Path(root) / "computed.txt").open("a") as handle:
            handle.write(unit + "\n")
        return {"value": int(unit.split(":")[1])}
    try:
        store.compute(unit, calculate)
        return "completed"
    except checkpoint.CheckpointBusy:
        return "busy"


def held_worker(root, identity, started, release):
    def calculate():
        started.set()
        if not release.wait(10):
            raise TimeoutError("test release missing")
        return 42
    checkpoint.Checkpoints(root, identity).compute("held", calculate)


class CheckpointTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.identity = {"seq1": "SYGQ" * 8, "seq2": "RSGN" * 9,
                         "model": "synthetic-test", "version": "1", "metric": "test", "seed": 17}

    def tearDown(self):
        self.temp.cleanup()

    def test_concurrent_workers_never_overwrite_or_duplicate_a_unit(self):
        units = [f"null:{i}" for i in range(12)]
        ctx = multiprocessing.get_context("spawn")
        with ctx.Pool(4) as pool:
            pool.starmap(worker, [(str(self.root), self.identity, unit) for unit in units * 2])
        store = checkpoint.Checkpoints(self.root, self.identity)
        result = store.collect(units, self.root / "summary.json")
        self.assertEqual(len(result["entries"]), 12)
        self.assertCountEqual((self.root / "computed.txt").read_text().splitlines(), units)
        self.assertEqual(result, json.loads((self.root / "summary.json").read_text()))

    def test_resume_generates_the_same_draws_without_resetting_the_stream(self):
        def score(draw):
            return checkpoint.shuffled_pair(self.identity["seq1"], self.identity["seq2"],
                identity=self.identity, seed=17, draw=draw)
        expected = [score(i) for i in range(8)]
        store = checkpoint.Checkpoints(self.root, self.identity)
        for i in [0, 1, 2]:
            store.compute(f"null:{i}", lambda i=i: score(i))
        resumed = checkpoint.Checkpoints(self.root, self.identity)
        for i in random.Random(42).sample(range(8), 8):
            resumed.compute(f"null:{i}", lambda i=i: score(i))
        actual = [tuple(resumed.read(f"null:{i}")) for i in range(8)]
        self.assertEqual(actual, expected)
        self.assertEqual(len(set(actual)), 8)  # Distinct for this fixture, not a general statistical guarantee.

    def test_busy_notifies_immediately_and_allows_other_work(self):
        ctx = multiprocessing.get_context("spawn")
        started, release = ctx.Event(), ctx.Event()
        process = ctx.Process(target=held_worker, args=(str(self.root), self.identity, started, release))
        process.start()
        try:
            self.assertTrue(started.wait(5))
            store = checkpoint.Checkpoints(self.root, self.identity)
            with self.assertRaises(checkpoint.CheckpointBusy) as caught:
                store.compute("held", lambda: self.fail("duplicate computation"))
            note = caught.exception.as_dict()
            self.assertEqual(note["status"], "busy")
            self.assertEqual(note["owner"]["pid"], process.pid)
            self.assertEqual(note["owner"]["unit"], "held")
            self.assertEqual(store.compute("other", lambda: 7), 7)
            self.assertTrue(process.is_alive())
        finally:
            release.set()
            process.join(5)
            if process.is_alive():
                process.terminate()
                process.join()
        self.assertEqual(process.exitcode, 0)
        self.assertEqual(store.compute("held", lambda: self.fail("completed unit recomputed")), 42)

    def test_failed_or_missing_draw_cannot_be_reported_as_complete(self):
        store = checkpoint.Checkpoints(self.root, self.identity)
        def fail():
            raise RuntimeError("simulated computation failure")
        with self.assertRaises(RuntimeError):
            store.compute("null:0", fail)
        self.assertFalse(store.filename("null:0").exists())
        with self.assertRaises(FileNotFoundError):
            store.collect(["null:0"], self.root / "summary.json")
        self.assertFalse((self.root / "summary.json").exists())
        self.assertEqual(store.compute("null:0", lambda: 42), 42)

    def test_identity_changes_isolate_results_and_nonfinite_output_is_rejected(self):
        old = checkpoint.Checkpoints(self.root, self.identity)
        old.compute("observed", lambda: {"value": 1})
        for change in [{"seed": 18}, {"version": "2"}, {"seq1": "AAAA"}, {"metric": "different"}]:
            other = checkpoint.Checkpoints(self.root, {**self.identity, **change})
            self.assertNotEqual(other.key, old.key)
            with self.assertRaises(FileNotFoundError):
                other.read("observed")
        with self.assertRaises(ValueError):
            old.compute("null:0", lambda: float("nan"))
        self.assertFalse(old.filename("null:0").exists())


if __name__ == "__main__":
    unittest.main()
