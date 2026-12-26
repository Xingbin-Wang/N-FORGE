# -*- coding: utf-8 -*-
"""Unit tests for the statistical core."""
from __future__ import annotations

import unittest

import numpy as np
import pandas as pd

from common import stats


class TestBH(unittest.TestCase):
    def test_monotone_and_bounded(self):
        p = np.array([0.001, 0.01, 0.04, 0.049])
        q = stats.bh_fdr(p)
        self.assertTrue(np.all(q >= p - 1e-12))
        self.assertTrue(np.all(q <= 1.0))

    def test_nan_is_skipped_not_zeroed(self):
        q = stats.bh_fdr([0.01, np.nan, 0.04])
        self.assertTrue(np.isnan(q[1]))
        self.assertAlmostEqual(q[0], 0.02, places=10)


class TestInformativeBlocks(unittest.TestCase):
    def test_constant_block_excluded(self):
        d = pd.DataFrame({
            "f": [0, 0, 0, 0, 0, 1, 0, 0, 0, 0] + [0, 1, 0, 1, 0, 1, 0, 1, 0, 1],
            "b": ["A"] * 10 + ["B"] * 10,
            "log2FC": list(range(20)),
        })
        info, dead, _ = stats.informative_blocks(d, "f", "b")
        self.assertIn("B", info)
        self.assertIn("A", dead)

    def test_eighty_percent_share_is_not_an_exclusion_rule(self):
        """The 0.80 share flags leverage; it must not remove a block."""
        rng = np.random.default_rng(0)
        n = 105
        blocks = ["big"] * 90 + ["s1"] * 5 + ["s2"] * 5 + ["s3"] * 5
        d = pd.DataFrame({"f": rng.normal(size=n), "b": blocks,
                          "log2FC": rng.normal(size=n),
                          "g": np.arange(n)})
        info, dead, _ = stats.informative_blocks(d, "f", "b")
        self.assertEqual(len(info) + len(dead), 4)
        fit = stats.fit_block_adjusted(d, "f", block="b", cluster="g")
        self.assertTrue(fit["estimable"])
        self.assertGreater(fit["dominant_block_share"], 0.80)
        self.assertTrue(fit["leverage_suspected"])


class TestPermutation(unittest.TestCase):
    def test_permutation_actually_permutes(self):
        """Guards the defect where the permuted outcome was silently overwritten,
        which produced p = 1.0 for every feature."""
        rng = np.random.default_rng(0)
        n = 60
        d = pd.DataFrame({
            "x": np.tile([0.0, 1.0], n // 2),
            "log2FC": np.tile([0.0, 1.0], n // 2) * 2 + rng.normal(scale=0.01, size=n),
            "selection_block_fine": np.repeat(["a", "b"], n // 2),
            "seq_aware_group": np.arange(n),
        })
        p, used = stats.blocked_permutation(d, "x", 200, 7)
        self.assertGreater(used, 0)
        self.assertLess(p, 0.2)

    def test_null_feature_is_not_significant(self):
        rng = np.random.default_rng(5)
        n = 80
        d = pd.DataFrame({"x": rng.normal(size=n), "log2FC": rng.normal(size=n),
                          "selection_block_fine": np.repeat(["a", "b"], n // 2),
                          "seq_aware_group": np.arange(n)})
        p, _ = stats.blocked_permutation(d, "x", 200, 11)
        self.assertGreater(p, 0.05)


class TestModelDefinitions(unittest.TestCase):
    def _frame(self, n=80):
        rng = np.random.default_rng(3)
        return pd.DataFrame({
            "loc": rng.integers(0, 4, n).astype(float),
            "global_polarity_ratio": rng.random(n),
            "global_mean_hydro": rng.random(n),
            "log2FC": rng.normal(size=n),
            "selection_block_fine": np.repeat(["b%d" % i for i in range(8)], n // 8),
            "seq_aware_group": np.arange(n),
        })

    def test_model_b_uses_the_full_sample(self):
        r = stats.fit_model_b(self._frame(), "loc")
        self.assertTrue(r["estimable"])
        self.assertEqual(r["n_model"], 80)

    def test_lobo_is_model_a_only(self):
        r = stats.lobo_model_a(self._frame(), "loc")
        self.assertIn("classification", r)
        self.assertEqual(r["n_lobo_total"], 8)


class TestSupportTier(unittest.TestCase):
    def test_adequate_requires_two_rounds_and_three_blocks(self):
        tier = stats.support_tier({"Round1": 5, "Round2": 4}, {"b1": 4, "b2": 4, "b3": 3}, 3)
        self.assertEqual(tier, "ADEQUATE")

    def test_low_when_nothing_repeats(self):
        tier = stats.support_tier({"Round1": 2}, {"b1": 2}, 1)
        self.assertEqual(tier, "LOW")


class TestPairInteraction(unittest.TestCase):
    def test_insufficient_cells_is_reported_not_dropped(self):
        rng = np.random.default_rng(1)
        n = 40
        peptides = ["M" + "A" * 9] * n          # single cell
        d = pd.DataFrame({"peptide_10aa": peptides, "log2FC": rng.normal(size=n),
                          "selection_block_fine": np.repeat(["a", "b"], n // 2)})
        out = stats.pair_interaction(d, "P2", "P7", n_perm=10)
        self.assertIn("INSUFFICIENT_CELLS", out["note"])


if __name__ == "__main__":
    unittest.main()
