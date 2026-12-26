# -*- coding: utf-8 -*-
"""Unit tests for the sequence definitions."""
from __future__ import annotations

import unittest

import numpy as np

from common import sequence as S


class TestLocalDescriptors(unittest.TestCase):
    def test_exactly_thirteen(self):
        self.assertEqual(len(S.local_features("MSTNQSAAAL")), 13)

    def test_hand_computed_values(self):
        r = S.local_features("MSTNQSAAAL")
        self.assertEqual(r["local_polar_all_count"], 5)
        self.assertEqual(r["local_max_hydro_run"], 4)
        self.assertEqual(r["local_adjacent_hydro_pairs"], 3)
        self.assertEqual(r["p24_polar_count"] + r["p57_polar_count"]
                         + r["p810_polar_count"], 5)

    def test_initiator_is_excluded(self):
        self.assertEqual(S.local_features("MKAAAAAAAA")["local_polar_all_count"], 1)


class TestClassPartition(unittest.TestCase):
    def test_eight_classes_cover_all_twenty_residues(self):
        self.assertEqual(len(S.AA_CLASSES), 8)
        self.assertEqual(sorted(S.AA2CLASS), sorted(S.AA20))

    def test_class_codes_are_unique(self):
        self.assertEqual(len(set(S.CLASS_CODE.values())), 8)

    def test_two_polarity_notions_differ(self):
        """The 11-residue set and the eight-class partition must not be merged."""
        self.assertIn("C", S.POLAR_SET_11)
        self.assertNotIn("C", S.ALL_POLAR_CHARGED)
        self.assertIn("A", S.HYDROPHOBIC)
        self.assertNotIn("A", S.POLAR_SET_11)

    def test_class_sequence_window(self):
        self.assertEqual(len(S.class_sequence("MSTNQSAAAL")), 9)


class TestMotifIndicators(unittest.TestCase):
    def test_position_specific_and_agnostic_both_present(self):
        labels, matrix = S.exact_motif_indicators(["MSTNQSAAAL", "MASTNQSAAA"], 2)
        defs = {d for _e, _p, d in labels}
        self.assertEqual(defs, {"POSITION_SPECIFIC", "POSITION_AGNOSTIC"})
        self.assertEqual(matrix.shape[0], 2)
        self.assertTrue(np.issubdtype(matrix.dtype, np.bool_))

    def test_class_indicators_use_codes(self):
        labels, matrix = S.class_motif_indicators(["MSTNQSAAAL"], 2)
        codes = {e for e, _p, _d in labels}
        self.assertTrue(all(set(c) <= set(S.CLASS_CODE.values()) for c in codes))


if __name__ == "__main__":
    unittest.main()
