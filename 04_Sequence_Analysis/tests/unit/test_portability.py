# -*- coding: utf-8 -*-
"""The package must not depend on the build machine."""
from __future__ import annotations

import os
import unittest
from pathlib import Path

PKG = Path(__file__).resolve().parents[2]


class TestPortability(unittest.TestCase):
    def test_no_absolute_or_personal_paths_in_src(self):
        bad = []
        needles = ("C:////", "D:/", "D:////", "Desktop", "Users/", "phd/Ph.D")
        for p in (PKG / "src").rglob("*.py"):
            text = p.read_text(encoding="utf-8")
            for needle in needles:
                if needle in text:
                    bad.append((p.name, needle))
        self.assertEqual(bad, [])

    def test_data_root_has_no_default(self):
        saved = os.environ.pop("RESULT4_DATA_ROOT", None)
        try:
            from r4config import data_root
            with self.assertRaises(RuntimeError):
                data_root()
        finally:
            if saved is not None:
                os.environ["RESULT4_DATA_ROOT"] = saved

    def test_missing_shap_archive_explains_itself(self):
        saved = os.environ.pop("RESULT4_SHAP_ARCHIVE", None)
        try:
            from r4config import shap_source_dir
            with self.assertRaises(RuntimeError) as ctx:
                shap_source_dir(required=True)
            self.assertIn("RESULT4_SHAP_ARCHIVE", str(ctx.exception))
        finally:
            if saved is not None:
                os.environ["RESULT4_SHAP_ARCHIVE"] = saved

    def test_config_is_yaml_and_hashed(self):
        from r4config import load_config
        cfg = load_config("canonical")
        self.assertEqual(cfg["config_version"].startswith("R4-CANON"), True)
        self.assertEqual(len(cfg["_config_sha256"]), 64)
        self.assertIn("motif", cfg)
        self.assertIn("class_motif", cfg)
        self.assertIn("position", cfg)

    def test_demo_and_canonical_share_the_same_keys(self):
        from r4config import load_config
        a, b = load_config("canonical"), load_config("demo")
        for key in ("outcome", "block", "cluster", "motif", "class_motif", "position", "shap"):
            self.assertIn(key, b, key)
        self.assertEqual(set(a["motif"]), set(b["motif"]))
        self.assertEqual(set(a["position"]), set(b["position"]))


if __name__ == "__main__":
    unittest.main()
