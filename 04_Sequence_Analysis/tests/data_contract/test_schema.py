# -*- coding: utf-8 -*-
"""Data contract: what the loader accepts and what it refuses."""
from __future__ import annotations

import unittest

import numpy as np
import pandas as pd

from common import validation
from stages.s1_dataset import CONT, FEATURES


def _row(**kw):
    base = dict(construct_id="X1", round="Round1", peptide_10aa="MSTNQSAAAL",
                mRNA_30nt="ATG" + "TCT" + "ACT" + "AAT" + "CAA" + "TCT"
                          + "GCT" + "GCT" + "GCT" + "TTG",
                Mean_FC=2.0, log2FC=1.0)
    base.update(kw)
    return base


class TestTranslation(unittest.TestCase):
    def test_standard_code(self):
        self.assertEqual(validation.translate("ATGGCTTAA"), "MA*")

    def test_u_is_treated_as_t(self):
        self.assertEqual(validation.translate("AUGGCU"), "MA")


class TestMasterContract(unittest.TestCase):
    def test_good_row_passes(self):
        d = pd.DataFrame([_row()])
        table = validation.check_master(d, [], strict=True)
        self.assertTrue((table["Verdict"] == "PASS").all())

    def test_wrong_length_is_rejected(self):
        d = pd.DataFrame([_row(peptide_10aa="MSTNQSAAA")])
        with self.assertRaises(ValueError):
            validation.check_master(d, [], strict=True)

    def test_non_atg_start_is_rejected(self):
        d = pd.DataFrame([_row(mRNA_30nt="TTT" + "GCT" * 9)])
        with self.assertRaises(ValueError):
            validation.check_master(d, [], strict=True)

    def test_translation_mismatch_is_rejected(self):
        d = pd.DataFrame([_row(peptide_10aa="MAAAAAAAAA")])
        with self.assertRaises(ValueError):
            validation.check_master(d, [], strict=True)

    def test_log2fc_must_match_mean_fc(self):
        d = pd.DataFrame([_row(log2FC=3.0)])
        with self.assertRaises(ValueError):
            validation.check_master(d, [], strict=True)


class TestFeatureUniverse(unittest.TestCase):
    def test_35_total_and_32_numeric(self):
        self.assertEqual(len(FEATURES), 35)
        self.assertEqual(len(CONT), 32)

    def test_three_nominal_categories(self):
        self.assertEqual(sorted(set(FEATURES) - set(CONT)),
                         ["pos1_category", "pos2_category", "pos3_category"])

    def test_feature_order_is_frozen(self):
        self.assertEqual(FEATURES[0], "MFE_15nt")
        self.assertEqual(FEATURES[25], "global_polarity_ratio")
        self.assertEqual(FEATURES[-1], "std_codon_freq")


if __name__ == "__main__":
    unittest.main()
