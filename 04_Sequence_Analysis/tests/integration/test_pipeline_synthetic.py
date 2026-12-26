# -*- coding: utf-8 -*-
"""End-to-end s1-s8 on synthetic data. No research data is read."""
from __future__ import annotations

import os
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from r4config import load_config
from stages import (s1_dataset, s2_global, s3_permutation, s4_local,
                    s5_motif, s6_position, s8_figure_data)

PKG = Path(__file__).resolve().parents[2]
DEMO = PKG / "demo" / "data"


def _ensure_demo():
    if not (DEMO / "demo_round1.csv").exists():
        import subprocess, sys
        subprocess.run([sys.executable, str(PKG / "demo" / "make_demo_data.py")],
                       check=True, cwd=str(PKG))


class TestSyntheticPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _ensure_demo()
        os.environ["RESULT4_DATA_ROOT"] = str(DEMO)
        cls.cfg = load_config("demo")
        cls.tmp = PKG / "outputs" / "test_synthetic"
        cls.tmp.mkdir(parents=True, exist_ok=True)
        (cls.tmp / "s1").mkdir(exist_ok=True)
        cls.ds, cls.checks = s1_dataset.run(cls.cfg, cls.tmp / "s1", expect_n=None)
        cls.assoc = s2_global.run(cls.ds, cls.cfg)

    def test_dataset_built_and_valid(self):
        self.assertGreater(len(self.ds), 50)
        self.assertTrue((self.checks["Verdict"] == "PASS").all())

    def test_feature_universe_is_32_and_31_estimable(self):
        u = pd.read_csv(self.tmp / "s1" / "feature_testing_universe.csv", encoding="utf-8-sig")
        self.assertEqual(int((u.In_32 == "YES").sum()), 32)
        self.assertEqual(int((u.In_Global_BH == "YES").sum()),
                         int((u.Estimable == "YES").sum()))

    def test_association_has_three_views(self):
        for col in ("q_family", "q_global_parametric"):
            self.assertIn(col, self.assoc.columns)
        self.assertEqual(len(self.assoc), 32)

    def test_local_models(self):
        t, lobo = s4_local.run(self.ds, self.cfg)
        self.assertEqual(len(t), 13)
        self.assertEqual(len(lobo), 13)
        self.assertTrue({"beta_a", "beta_b", "attenuation_pct"} <= set(t.columns))

    def test_motif_scans_produce_the_four_views(self):
        res = s5_motif.run(self.ds, self.cfg)
        prefixes = {"exact": "GLOBAL_MOTIF", "class": "GLOBAL_CLASS"}
        for key, prefix in prefixes.items():
            t = res[key]
            for col in ("BH_q_family", "BH_q_family_perm", prefix + "_BH_q",
                        prefix + "_BH_q_perm"):
                self.assertIn(col, t.columns, (key, col))
            self.assertGreater(len(t), 0)

    def test_position_analyses(self):
        res = s6_position.run(self.ds, self.cfg)
        self.assertEqual(len(res["omnibus"]), len(self.cfg["position"]["omnibus_positions"]))
        self.assertEqual(len(res["pairs"]), len(self.cfg["position"]["pair_list"]))
        self.assertTrue({"design_position", "residue", "class_final"}
                        <= set(res["residues"].columns))

    def test_figure_tables_are_derived_not_typed(self):
        t, lobo = s4_local.run(self.ds, self.cfg)
        out = self.tmp / "s8"
        info = s8_figure_data.run(self.ds, self.assoc, t, out, self.cfg)
        self.assertGreater(info["fig4a_response_rows"], 0)
        eff = pd.read_csv(out / "fig4a_effect_sizes.csv", encoding="utf-8-sig")
        self.assertTrue(eff["fc_per_iqr"].notna().any() or not eff["estimable"].any())

    def test_permutation_runs(self):
        merged = s3_permutation.run(self.assoc, self.ds, self.cfg)
        for col in ("q_global_permutation", "sig_global_permutation"):
            self.assertIn(col, merged.columns)


if __name__ == "__main__":
    unittest.main()
