# -*- coding: utf-8 -*-
"""Regression anchors. SKIPPED unless both a data root and a run directory exist."""
from __future__ import annotations

import json
import os
import unittest
from pathlib import Path

import pandas as pd

PKG = Path(__file__).resolve().parents[2]
ANCHORS = json.loads((PKG / "expected_results" / "anchors.json").read_text(encoding="utf-8"))
RUN = os.environ.get("RESULT4_RUN_DIR", "")
HAVE = bool(RUN) and Path(RUN).is_dir() and bool(os.environ.get("RESULT4_DATA_ROOT"))


@unittest.skipUnless(HAVE, "needs RESULT4_DATA_ROOT and RESULT4_RUN_DIR")
class TestAnchors(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.run_dir = Path(RUN)   # not `run`: that shadows unittest.TestCase.run
        cls.assoc = pd.read_csv(cls.run_dir / "s3_permutation/association_with_permutation.csv",
                                encoding="utf-8-sig")

    def test_counts(self):
        ds = pd.read_csv(self.run_dir / "s1_dataset/analysis_dataset.csv", encoding="utf-8-sig")
        self.assertEqual(len(ds), ANCHORS["counts"]["n_total"])
        self.assertEqual(ds["selection_block_fine"].nunique(),
                         ANCHORS["counts"]["n_selection_blocks"])
        self.assertEqual(ds["seq_aware_group"].nunique(),
                         ANCHORS["counts"]["n_sequence_groups"])

    def test_headline_associations(self):
        for feat in ("global_polarity_ratio", "seg5_7_polarity_ratio", "global_mean_hydro"):
            a = ANCHORS[feat]
            row = self.assoc[self.assoc.feature == feat].iloc[0]
            self.assertAlmostEqual(float(row.beta), a["beta"], delta=a["tolerance_beta"])

    def test_multiplicity_counts(self):
        m = ANCHORS["multiplicity_counts"]
        self.assertEqual(int(self.assoc["sig_family"].sum()), m["family_q_lt_0.05"])
        self.assertEqual(int(self.assoc["sig_global_parametric"].sum()),
                         m["global_parametric_q_lt_0.05"])
        self.assertEqual(int(self.assoc["sig_global_permutation"].sum()),
                         m["global_permutation_q_lt_0.05"])

    def test_kxxd_not_estimable(self):
        row = self.assoc[self.assoc.feature == "KxxD"].iloc[0]
        self.assertFalse(bool(row.estimable))
        self.assertTrue(pd.isna(row.beta))

    def test_local_counts(self):
        t = pd.read_csv(self.run_dir / "s4_local/local_models_A_B.csv", encoding="utf-8-sig")
        self.assertEqual(len(t), 13)
        self.assertEqual(int(t["sig_family_a"].sum()), ANCHORS["local_descriptors"]["sig_family_before"])
        self.assertEqual(int(t["sig_family_b"].sum()), ANCHORS["local_descriptors"]["sig_family_after"])

    def test_position_omnibus_p2(self):
        o = pd.read_csv(self.run_dir / "s6_position/position_omnibus.csv", encoding="utf-8-sig")
        p2 = o[o.design_position == "P2"].iloc[0]
        self.assertAlmostEqual(float(p2.F), ANCHORS["position_omnibus"]["p2_F"], delta=1e-3)
        self.assertEqual(int(p2.n), ANCHORS["position_omnibus"]["n"])

    def test_motif_counts(self):
        m = pd.read_csv(self.run_dir / "s5_motif/exact_motifs_preferred.csv", encoding="utf-8-sig")
        self.assertEqual(len(m), ANCHORS["motif_exact"]["n_preferred"])

    def test_class_motif_counts(self):
        c = pd.read_csv(self.run_dir / "s5_motif/class_motifs_all_tiers.csv", encoding="utf-8-sig")
        ref = ANCHORS["motif_class"]
        self.assertEqual(len(c), ref["rows"])
        self.assertEqual(int((c.support_tier == "PREFERRED").sum()), ref["preferred"])
        self.assertEqual(int(c["sig_family_q05"].sum()), ref["family_q05_all_rows"])

    def test_residue_counts(self):
        r = pd.read_csv(self.run_dir / "s6_position/position_residue.csv", encoding="utf-8-sig")
        ref = ANCHORS["position_residue"]
        self.assertEqual(len(r), ref["rows"])
        self.assertEqual(int((r["direction"] == "NON_ESTIMABLE").sum()), ref["non_estimable"])

    def test_pair_count(self):
        p = pd.read_csv(self.run_dir / "s6_position/position_pairs.csv", encoding="utf-8-sig")
        self.assertEqual(len(p), 8)


if __name__ == "__main__":
    unittest.main()
