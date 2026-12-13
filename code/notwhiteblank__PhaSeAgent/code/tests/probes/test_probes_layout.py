"""Verify all official environment pools have matching recipes and syntax-valid probes."""

from __future__ import annotations

import json
import py_compile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
ENV_DIR = REPO_ROOT / "phaseagent" / "environments"


class ProbesLayoutTests(unittest.TestCase):
    def test_all_official_pools_have_recipe_and_probe(self) -> None:
        catalog = json.loads((ENV_DIR / "catalog.json").read_text(encoding="utf-8"))
        pools = catalog.get("environments", {})
        self.assertGreaterEqual(len(pools), 7)
        for pool_name, entry in pools.items():
            recipe_rel = entry.get("recipe")
            probe_rel = entry.get("probe")
            self.assertTrue(recipe_rel, f"{pool_name} missing recipe")
            self.assertTrue(probe_rel, f"{pool_name} missing probe")
            recipe_path = ENV_DIR / recipe_rel
            probe_path = ENV_DIR / probe_rel
            self.assertTrue(recipe_path.is_file(), f"Missing recipe: {recipe_path}")
            self.assertTrue(probe_path.is_file(), f"Missing probe: {probe_path}")
            py_compile.compile(str(probe_path), doraise=True)


if __name__ == "__main__":
    unittest.main()
