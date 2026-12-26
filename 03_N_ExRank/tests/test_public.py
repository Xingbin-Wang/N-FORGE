# -*- coding: utf-8 -*-
"""Public test suite. Runs in seconds and needs no research data.

Every test imports the *production* modules under ``src/``; none of them re-implements a
formula in order to check itself.
"""
from __future__ import annotations

import math
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

import config as CFG  # noqa: E402
from common import aa_tables as AA  # noqa: E402
from common import grouping, paths, stats, validation  # noqa: E402
from stages import s02_features as F  # noqa: E402
from stages import s03_models as M  # noqa: E402
from stages import s04_score as S  # noqa: E402
from stages import s05_library as LIB  # noqa: E402
from stages import s06_codon as C  # noqa: E402
from stages import s07_select as SEL  # noqa: E402
from stages import s09_prospective as P9  # noqa: E402
from stages import s01_data as D  # noqa: E402


# --------------------------------------------------------------------------- fixtures
_CODON = None


def codon_bundle():
    global _CODON
    if _CODON is None:
        frame, freq, high, q25 = AA.load_codon_table(ROOT / "reference" / "pichia_codon_usage.xlsx")
        _CODON = (frame, freq, high, q25, C.codon_options(frame))
    return _CODON


def demo_mfe(dna: str):
    gc = (dna.count("G") + dna.count("C")) / len(dna)
    return -1.0 - 8.0 * gc, -1.0 - 8.0 * gc


def synthetic_frame(n: int = 40, seed: int = 7) -> pd.DataFrame:
    """Small deterministic synthetic construct table with all four phenotype bins."""
    frame, freq, high, q25, options = codon_bundle()
    rng = np.random.default_rng(seed)
    rows, seen = [], set()
    fcs = np.linspace(0.45, 3.6, n)
    rng.shuffle(fcs)
    while len(rows) < n:
        body = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=9))
        pep = "M" + body
        if pep in seen or sum(1 for a in body if a in "PCWM") > 1:
            continue
        seen.add(pep)
        dna = AA.standard_dna(pep, high)
        m15, m30 = demo_mfe(dna)
        row = F.feature_row(pep, dna, freq, q25, m15, m30)
        row.update({"construct_id": "T-%03d" % (len(rows) + 1), "peptide": pep, "dna": dna,
                    "Mean_FC": float(fcs[len(rows)])})
        row["log2FC"] = math.log2(row["Mean_FC"])
        row["Strong"] = int(row["Mean_FC"] > CFG.STRONG_FC)
        rows.append(row)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- 1. features
class TestFeatures(unittest.TestCase):
    def test_feature_count_and_order(self):
        self.assertEqual(len(CFG.FEATURES), 35)
        self.assertEqual(len(set(CFG.FEATURES)), 35)
        self.assertEqual(len(CFG.AA_FEATURES), 27)
        self.assertEqual(len(CFG.DNA_FEATURES), 8)

    def test_position_semantics(self):
        """pos1/2/3 describe residues 2/3/4, not residue 1."""
        pep = "MKDEFGHIKL"          # p[0]=M p[1]=K p[2]=D p[3]=E
        f = F.peptide_features(pep)
        self.assertEqual(f["pos1_category"], AA.AA_CATEGORY["K"])
        self.assertEqual(f["pos2_category"], AA.AA_CATEGORY["D"])
        self.assertEqual(f["pos3_category"], AA.AA_CATEGORY["E"])
        # pos1 must not be the initiator methionine's category
        self.assertNotEqual(f["pos1_category"], AA.AA_CATEGORY["M"])
        self.assertEqual(f["pos1_charge"], 1)

    def test_m_cleavage_reads_second_residue(self):
        self.assertEqual(F.peptide_features("MGAAAAAAAA")["M_cleavage"], 1)
        self.assertEqual(F.peptide_features("MKAAAAAAAA")["M_cleavage"], 0)

    def test_segment_windows(self):
        pep = "MADEFGHIKL"
        f = F.peptide_features(pep)
        seg = pep[4:7]
        self.assertEqual(f["seg5_7_total_charge"], sum(AA.AA_CHARGE[a] for a in seg))
        self.assertAlmostEqual(f["seg5_7_mean_hydro"],
                               float(np.mean([AA.AA_HYDRO[a] for a in seg])), places=12)

    def test_gc_windows(self):
        _, freq, high, q25, _ = codon_bundle()
        pep = "MQFVEWLVGE"
        dna = AA.standard_dna(pep, high)
        d = F.dna_features(dna, freq, q25, -1.0, -2.0)
        self.assertAlmostEqual(d["GC_15"], (dna[:15].count("G") + dna[:15].count("C")) / 15.0, places=12)
        self.assertAlmostEqual(d["GC_30"], (dna.count("G") + dna.count("C")) / 30.0, places=12)

    def test_codon_features_strict_threshold(self):
        _, freq, high, q25, _ = codon_bundle()
        self.assertAlmostEqual(q25, 7.6, places=9)
        dna = AA.standard_dna("MQFVEWLVGE", high)
        d = F.dna_features(dna, freq, q25, 0.0, 0.0)
        arr = np.array([freq[dna[i:i + 3]] for i in range(0, 30, 3)])
        self.assertAlmostEqual(d["low_freq_ratio_q25"], float(np.mean(arr < 7.6)), places=12)
        self.assertAlmostEqual(d["std_codon_freq"], float(np.std(arr, ddof=0)), places=12)

    def test_hydro_stretch_definition(self):
        self.assertEqual(F.peptide_features("MAILMVWAAA")["Hydro_stretch"], 1)
        # A is hydrophobic and belongs to the historical set, so a long A run DOES trigger it
        self.assertEqual(F.peptide_features("MAAAAAKAAA")["Hydro_stretch"], 1)
        # G is not in {A,F,I,L,M,V,W}
        self.assertEqual(F.peptide_features("MGGGGGKGGG")["Hydro_stretch"], 0)

    def test_motif_indicators(self):
        self.assertEqual(F.peptide_features("MKKKAAAAAA")["KR_rich"], 1)
        self.assertEqual(F.peptide_features("MDDEAAAAAA")["DE_rich"], 1)
        self.assertEqual(F.peptide_features("MKAADAAAAA")["KxxD"], 1)   # K at 1, D at 4
        self.assertEqual(F.peptide_features("MKAAGAAAAA")["KxxD"], 0)
        self.assertEqual(F.peptide_features("MAPPAAAAAA")["P_rich"], 1)

    def test_feature_row_is_complete(self):
        _, freq, high, q25, _ = codon_bundle()
        row = F.feature_row("MQFVEWLVGE", AA.standard_dna("MQFVEWLVGE", high), freq, q25, -1.0, -2.0)
        self.assertEqual(list(row.keys()), list(CFG.FEATURES))
        self.assertTrue(all(np.isfinite(list(row.values()))))

    def test_translation_consistency(self):
        _, _, high, _, _ = codon_bundle()
        for pep in ("MQFVEWLVGE", "MAILMVWAAA", "MGGGGGGGGG"):
            self.assertEqual(AA.translate(AA.standard_dna(pep, high)), pep)

    def test_invalid_inputs_rejected(self):
        with self.assertRaises(ValueError):
            F.peptide_features("MSTQRR")                 # too short
        with self.assertRaises(ValueError):
            F.peptide_features("ASTQRRNAII")             # does not start with M
        _, freq, _, q25, _ = codon_bundle()
        with self.assertRaises(ValueError):
            F.dna_features("ATG" * 9, freq, q25, 0, 0)              # length 27
        with self.assertRaises(ValueError):
            F.dna_features("CTG" + "ATG" * 9, freq, q25, 0, 0)      # does not start with ATG
        with self.assertRaises(ValueError):
            F.dna_features("ATG" + "N" * 27, freq, q25, 0, 0)       # illegal base

    def test_feature_frame_order_enforced(self):
        _, freq, high, q25, _ = codon_bundle()
        row = F.feature_row("MQFVEWLVGE", AA.standard_dna("MQFVEWLVGE", high), freq, q25, -1, -2)
        df = pd.DataFrame([row])
        validation.check_feature_frame(df)                       # ok
        with self.assertRaises(validation.ValidationError):
            validation.check_feature_frame(df[list(reversed(CFG.FEATURES))])


# --------------------------------------------------------------------------- 2. labels / weights
class TestLabelsAndWeights(unittest.TestCase):
    def test_log2fc(self):
        self.assertAlmostEqual(float(validation.mean_fc_to_log2([2.0])[0]), 1.0, places=12)
        with self.assertRaises(validation.ValidationError):
            validation.mean_fc_to_log2([0.0, 1.0])

    def test_phenotype_boundaries(self):
        cuts = CFG.PHENOTYPE_CUTS_FC
        vals = [cuts[0] - 0.01, cuts[0] + 0.01, cuts[1] + 0.01, cuts[2] + 0.01]
        got = validation.phenotype_class(np.log2(np.array(vals)))
        self.assertEqual(list(got), ["Low", "Neutral", "Moderate", "Strong"])

    def test_strong_threshold_is_strict(self):
        self.assertEqual(int(validation.strong_from_fc([1.90])[0]), 0)
        self.assertEqual(int(validation.strong_from_fc([1.9000001])[0]), 1)

    def test_catboost_weight_formula_and_bounds(self):
        y = np.log2(np.array([0.1, 0.5, 1.0, 2.0, 5.0, 50.0]))
        w = M.catboost_weights(y)
        self.assertTrue(np.all(w >= CFG.CAT_WEIGHT_CLIP[0]))
        self.assertTrue(np.all(w <= CFG.CAT_WEIGHT_CLIP[1]))
        np.testing.assert_allclose(w, np.clip(2.0 ** y, 0.5, 3.0), rtol=0, atol=1e-12)

    def test_rf_is_unweighted_by_default(self):
        df = synthetic_frame(30)
        a = M.train_rf(df, seed=11)
        b = M.train_rf(df, seed=11, sample_weight=None)
        pa = a.predict(M.prep_rf(df))
        pb = b.predict(M.prep_rf(df))
        np.testing.assert_allclose(pa, pb, rtol=0, atol=0)
        # a non-uniform weight vector must change the fit, proving weights are honoured when given
        w = np.where(df["Mean_FC"].to_numpy() > 1.9, 5.0, 0.1)
        c = M.train_rf(df, seed=11, sample_weight=w)
        self.assertGreater(float(np.max(np.abs(c.predict(M.prep_rf(df)) - pa))), 0.0)

    def test_pair_dataset_structure(self):
        df = synthetic_frame(40)
        x, y, qid, audit = M.build_pair_dataset(df, seed=5)
        self.assertEqual(len(x), len(y))
        self.assertEqual(len(y), len(qid))
        self.assertEqual(len(y) % 2, 0)
        # every query group has exactly two rows, labels 1 then 0
        for q in np.unique(qid):
            idx = np.flatnonzero(qid == q)
            self.assertEqual(len(idx), 2)
            self.assertEqual(list(y[idx]), [1.0, 0.0])
        self.assertEqual(int(audit.target.sum()), len(np.unique(qid)))

    def test_pair_direction_respects_phenotype_bins(self):
        """Check on the (high, low) index pairs themselves, where df indices are explicit."""
        df = synthetic_frame(40)
        rng = np.random.default_rng(5)
        pairs, _audit = M.sample_pairs(df, CFG.PAIR_TARGETS, rng)
        bins = validation.phenotype_class(df["log2FC"].to_numpy())
        order = ["Low", "Neutral", "Moderate", "Strong"]
        for hi_i, lo_i, key in pairs[:200]:
            self.assertGreater(order.index(bins[hi_i]), order.index(bins[lo_i]), key)
            self.assertEqual(key, "%s>%s" % (bins[hi_i], bins[lo_i]))

    def test_pair_quotas_reported(self):
        df = synthetic_frame(40)
        _, _, _, audit = M.build_pair_dataset(df, seed=5)
        self.assertEqual(audit.pair_type.tolist(),
                         ["Strong>Low", "Strong>Neutral", "Strong>Moderate",
                          "Moderate>Low", "Neutral>Low"])
        self.assertEqual(audit.target.tolist(), [1200, 900, 450, 300, 150])


# --------------------------------------------------------------------------- 3. ranking / metrics
class TestRankingAndMetrics(unittest.TestCase):
    def test_average_rank_percentile_ties(self):
        p = stats.average_rank_percentile([10, 20, 20, 30], ascending=True)
        # ranks 1, 2.5, 2.5, 4 over n=4
        np.testing.assert_allclose(p, [0.25, 0.625, 0.625, 1.0], rtol=0, atol=1e-12)

    def test_consensus_is_equal_mean(self):
        a = np.array([0.1, 0.5, 0.9])
        b = np.array([0.2, 0.5, 0.8])
        c = np.array([0.3, 0.5, 0.7])
        np.testing.assert_allclose(stats.consensus([a, b, c]), (a + b + c) / 3, atol=1e-15)

    def test_consensus_rejects_bad_weights(self):
        with self.assertRaises(ValueError):
            stats.consensus([np.zeros(2), np.zeros(2), np.zeros(2)], weights=[0.5, 0.5, 0.5])

    def test_within_peptide_vs_global_scope_differ(self):
        raw = pd.DataFrame({"pred_RF_log2FC": [0.9, 0.8, 0.7, 0.95],
                            "pred_CatBoost_log2FC": [0.9, 0.8, 0.7, 0.95],
                            "pred_XGB_raw": [4.0, 3.0, 2.0, 5.0]})
        pooled = S.consensus_from_raw(raw, scope=None)
        split = S.consensus_from_raw(raw, scope=["a", "a", "b", "b"])
        self.assertGreater(float(np.max(np.abs(pooled.Consensus - split.Consensus))), 1e-6)

    def test_global_reference_percentile(self):
        ref = np.array([0.0, 1.0, 2.0, 3.0])
        got = stats.empirical_percentile_from_reference([-1.0, 1.5, 5.0], ref)
        np.testing.assert_allclose(got, [0.0, 0.5, 1.0])

    def test_k_uses_ceil(self):
        self.assertEqual(stats.k_for(177, 0.20), 36)     # 35.4 -> 36
        self.assertEqual(stats.k_for(267, 0.20), 54)     # 53.4 -> 54
        self.assertEqual(stats.k_for(318, 0.20), 64)     # 63.6 -> 64
        self.assertEqual(stats.k_for(51, 0.05), 3)       # 2.55 -> 3

    def test_topk_tie_break_by_id(self):
        score = [1.0, 1.0, 1.0, 0.0]
        ids = ["c", "a", "b", "d"]
        idx = stats.topk_order(score, ids, 0.5)          # k=2
        self.assertEqual([ids[i] for i in idx], ["a", "b"])

    def test_ndcg_uses_linear_gain(self):
        """Hand-computed DCG with gain = relevance (not 2**rel - 1)."""
        rel = np.array([3.0, 2.0, 0.0])
        good = np.array([3.0, 2.0, 1.0])          # perfect order
        bad = np.array([1.0, 2.0, 3.0])           # reversed
        dcg_ideal = 3.0 / math.log2(2) + 2.0 / math.log2(3) + 0.0 / math.log2(4)
        dcg_bad = 0.0 / math.log2(2) + 2.0 / math.log2(3) + 3.0 / math.log2(4)
        self.assertAlmostEqual(stats.ndcg_at_q(good, rel, 1.0)[0], 1.0, places=10)
        self.assertAlmostEqual(stats.ndcg_at_q(bad, rel, 1.0)[0], dcg_bad / dcg_ideal, places=10)
        # and it is NOT the exponential-gain value
        exp_bad = (0.0 / math.log2(2) + 3.0 / math.log2(3) + 7.0 / math.log2(4)) / \
                  (7.0 / math.log2(2) + 3.0 / math.log2(3) + 0.0 / math.log2(4))
        self.assertGreater(abs(dcg_bad / dcg_ideal - exp_bad), 1e-3)

    def test_ndcg_equals_sklearn_reference(self):
        from sklearn.metrics import ndcg_score
        rng = np.random.default_rng(3)
        score = rng.random(40)
        fc = rng.uniform(0.1, 3.0, 40)
        for q in (0.1, 0.2, 0.3):
            mine, k = stats.ndcg_at_q(score, fc, q)
            ref = ndcg_score(np.clip(fc, 0, None).reshape(1, -1), score.reshape(1, -1), k=k)
            self.assertAlmostEqual(mine, ref, places=12)

    def test_hr_and_ef(self):
        fc = np.array([2.5, 2.2, 1.0, 0.9, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0])
        score = np.array([10, 9, 8, 7, 6, 5, 4, 3, 2, 1], dtype=float)
        ids = ["c%d" % i for i in range(10)]
        hr, k, hits, _ = stats.hit_rate_at_q(score, fc, ids, 0.20)   # k=2
        self.assertEqual(k, 2)
        self.assertEqual(hits, 2)
        self.assertAlmostEqual(hr, 1.0)
        ef, hr2, _, _ = stats.enrichment_factor_at_q(score, fc, ids, 0.20)
        self.assertAlmostEqual(ef, 1.0 / 0.3, places=12)             # prevalence = 3/10

    def test_permutation_p_has_plus_one(self):
        null = np.zeros(99)
        self.assertAlmostEqual(stats.permutation_p_two_sided(1.0, null), 1.0 / 100.0)
        self.assertAlmostEqual(stats.permutation_p_one_sided(1.0, null), 1.0 / 100.0)

    def test_bh_adjustment(self):
        q = stats.benjamini_hochberg([0.01, 0.04, 0.03, 0.20])
        self.assertTrue(np.all(q >= np.array([0.01, 0.04, 0.03, 0.20]) - 1e-12))
        self.assertTrue(np.all(q <= 1.0))


# --------------------------------------------------------------------------- 4. grouping
class TestGrouping(unittest.TestCase):
    def test_identical_peptide_merges(self):
        g = grouping.build_groups(["MAAAAAAAAC", "MAAAAAAAAC"], ["a", "b"], hd=1)
        self.assertEqual(g[0], g[1])

    def test_hamming_one_merges(self):
        g = grouping.build_groups(["MAAAAAAAAC", "MAAAAAAAAD"], ["a", "b"], hd=1)
        self.assertEqual(g[0], g[1])

    def test_hamming_two_does_not_merge_at_hd1(self):
        g = grouping.build_groups(["MAAAAAAAAC", "MAAAAAAADD"], ["a", "b"], hd=1)
        self.assertNotEqual(g[0], g[1])

    def test_evolution_parent_merges(self):
        g = grouping.build_groups(["MAAAAAAAAA", "MCCCCCCCCC"], ["H84-1", "H84-2"], hd=1)
        self.assertEqual(g[0], g[1])

    def test_transitive_connectivity(self):
        peps = ["MAAAAAAAAA", "MAAAAAAAAC", "MAAAAAAACC"]
        g = grouping.build_groups(peps, ["a", "b", "c"], hd=1)
        self.assertEqual(len(set(g)), 1)

    def test_leak_guard(self):
        g = grouping.build_groups(["MAAAAAAAAA", "MAAAAAAAAA", "MCCCCCCCCC"], ["a", "b", "c"])
        with self.assertRaises(AssertionError):
            grouping.assert_no_group_leak([0], [1], g)


# --------------------------------------------------------------------------- 5. codon design
class TestCodonDesign(unittest.TestCase):
    def setUp(self):
        _, self.freq, self.high, self.q25, self.options = codon_bundle()

    def test_standard_dna_starts_with_atg(self):
        self.assertTrue(AA.standard_dna("MQFVEWLVGE", self.high).startswith("ATG"))

    def test_highest_frequency_unique(self):
        for aa in AA.AA:
            opts = self.options[aa]
            top = sorted(opts, key=lambda x: (-x[1], x[0]))[0][0]
            self.assertEqual(self.high[aa], top)

    def test_full_enumeration_small_space(self):
        pep = "MMMMMMMMMM"        # Met has a single codon -> space = 1
        cands, info = C.generate_round2_candidates(pep, self.options)
        self.assertEqual(info["theoretical_space"], 1)
        self.assertEqual(info["generation_mode"], "full_enumeration")
        self.assertEqual(len(cands), 1)
        self.assertEqual(cands[0], AA.standard_dna(pep, self.high))

    def test_enumeration_respects_constraints(self):
        pep = "MQFVEWLVGE"
        cands, info = C.generate_round2_candidates(pep, self.options)
        for dna in cands:
            ok, why = C.constraint_ok(dna, pep, CFG.HOMOPOLYMER_MAX)
            if dna != info["baseline"]:
                self.assertTrue(ok, "%s -> %s" % (dna, why))
            self.assertEqual(AA.translate(dna), pep)

    def test_baseline_always_retained(self):
        pep = "MQFVEWLVGE"
        cands, info = C.generate_round2_candidates(pep, self.options)
        self.assertIn(info["baseline"], cands)

    def test_homopolymer_rule(self):
        self.assertFalse(C.homopolymer_ok("A" * 6 + "CGTACGTACGTACGTACGTACGT", 5))
        self.assertFalse(C.homopolymer_ok("A" * 4 + "C" * 26, 5))
        self.assertTrue(C.homopolymer_ok("A" * 5 + "CGTACGTACGTACGTACGTACGT", 5))

    def test_round3_target_and_cap(self):
        small = C.Round3Settings()
        self.assertEqual(C.round3_target(1000, small), 1000)          # <= 50k -> all
        self.assertEqual(C.round3_target(100000, small), 80000)       # 80 %
        self.assertEqual(C.round3_target(10_000_000, small), 1_500_000)  # cap

    def test_round3_no_homopolymer_constraint(self):
        pep = "MAAAAAAAAA"       # all-GCT-ish; A has 4 codons
        cands, info = C.generate_round3_candidates(pep, self.options, candidate_id="X")
        self.assertGreater(len(cands), 0)
        for dna in cands:
            self.assertEqual(AA.translate(dna), pep)

    def test_round3_is_deterministic(self):
        pep = "MQFVEWLVGE"
        a, _ = C.generate_round3_candidates(pep, self.options, candidate_id="CID")
        b, _ = C.generate_round3_candidates(pep, self.options, candidate_id="CID")
        self.assertEqual(a, b)

    def test_local_neighbours_are_single_swaps(self):
        pep = "MQFVEWLVGE"
        base = AA.standard_dna(pep, self.high)
        neigh = C.generate_round2_neighbours(pep, [base], self.options, {base})
        self.assertGreater(len(neigh), 0)
        for dna in neigh[:50]:
            diffs = [i for i in range(10) if dna[3 * i:3 * i + 3] != base[3 * i:3 * i + 3]]
            self.assertEqual(len(diffs), 1)

    def test_round2_selection_prefers_higher_consensus(self):
        df = pd.DataFrame({
            "dna": ["A", "B", "C", "D"],
            "Consensus": [0.5, 0.9, 0.9, 0.8],
            "pct_min": [0.4, 0.8, 0.7, 0.7],
            "rank_disagreement_sd": [0.1, 0.2, 0.05, 0.1],
            "pred_CatBoost_log2FC": [0.1, 0.5, 0.4, 0.3],
            "constraint_pass": [True, True, True, True],
            "is_baseline": [False, False, False, False],
        })
        out = C.select_round2(df, top_n=4)
        self.assertEqual(out["primary_dna"], "B")     # tie on consensus -> higher pct_min

    def test_round3_alternative_within_gap_and_topn(self):
        df = pd.DataFrame({
            "dna": ["A", "B", "C"],
            "Consensus": [0.999, 0.997, 0.900],
            "rank_disagreement_sd": [0.30, 0.01, 0.001],
        })
        out = C.select_round3(df, keep_n=30, gap=0.005)
        self.assertEqual(out["primary_dna"], "A")
        self.assertEqual(out["alternative_dna"], "B")   # within 0.005, lowest disagreement
        out2 = C.select_round3(df, keep_n=1, gap=0.005)
        self.assertEqual(out2["alternative_dna"], "A")  # outside the retained top-1

    def test_index_roundtrip(self):
        pep = "MQFVEWLVGE"
        total, _ = C.theoretical_space(pep, self.options)
        idx = [0, 1, max(0, total - 1)]
        seqs = C.decode_indices(idx, pep, self.options)
        for i, s in zip(idx, seqs):
            self.assertEqual(C._dna_to_index(s, pep, self.options), i)


# --------------------------------------------------------------------------- 6. library
class TestLibrary(unittest.TestCase):
    def test_design_constraints(self):
        self.assertTrue(LIB.validate_design("MAAAAAAAAA")[0])
        self.assertFalse(LIB.validate_design("MAAAAAAAA")[0])      # 9 aa
        self.assertFalse(LIB.validate_design("AAAAAAAAAA")[0])     # no M
        self.assertFalse(LIB.validate_design("MPCPAAAAAA")[0])     # two internal specials

    def test_evolution_mutants(self):
        rng = __import__("random").Random(1)
        muts = LIB.evolution_library(["MAAAAAAAAA"], 10, rng=rng)
        self.assertEqual(len(muts), 10)
        for m in muts:
            self.assertTrue(LIB.validate_design(m)[0])
            self.assertNotEqual(m, "MAAAAAAAAA")

    def test_dedupe(self):
        self.assertEqual(LIB.dedupe(["a", "b", "a"]), ["a", "b"])

    def test_denovo_from_distribution(self):
        pf = {p: {"A": 2.0, "G": 1.0, "S": 1.0} for p in range(2, 11)}
        rng = __import__("random").Random(2)
        seqs = LIB.denovo_library(pf, 10, rng=rng)
        self.assertEqual(len(seqs), 10)
        for s in seqs:
            self.assertTrue(LIB.validate_design(s)[0])


# --------------------------------------------------------------------------- 7. selection utils
class TestSelectionUtils(unittest.TestCase):
    def test_nearest_hamming(self):
        d = SEL.nearest_hamming(["MAAAAAAAAA", "MAAAAAAAAC"], ["MAAAAAAAAA"])
        self.assertEqual(list(d), [0, 1])

    def test_novelty_summary_keys(self):
        df = pd.DataFrame({"nearest_hd": [1, 2, 3, 4]})
        s = SEL.novelty_summary(df)
        self.assertEqual(s["n"], 4)
        self.assertAlmostEqual(s["median"], 2.5)

    def test_round1_reference_distance_definition(self):
        df = SEL.round1_reference_distance(["MAAAAAAAAA", "MAAAAAAAAC"], ["MAAAAAAAAA"])
        self.assertEqual(df.iloc[1]["definition"], "distance_to_round1")
        self.assertEqual(df.iloc[1]["distance"], 1)

    def test_diversity_select_enforces_spacing(self):
        cands = pd.DataFrame({"construct_id": list("abcd"), "peptide": ["MAAAAAAAAA", "MAAAAAAAAC",
                                                                       "MCCCCCCCCC", "MCCCCCCCCD"]})
        out = SEL.diversity_select(cands, 2, min_hd=5)
        self.assertEqual(len(out), 2)

    def test_diversity_select_raises_when_impossible(self):
        cands = pd.DataFrame({"construct_id": list("ab"), "peptide": ["MAAAAAAAAA", "MAAAAAAAAC"]})
        with self.assertRaises(SEL.SelectionError):
            SEL.diversity_select(cands, 2, min_hd=9)

    def test_human_review_sheet_has_empty_decision(self):
        cands = pd.DataFrame({"construct_id": ["a"], "peptide": ["MAAAAAAAAA"], "Consensus": [0.5]})
        sheet = SEL.human_review_placeholder(cands, 5)
        self.assertTrue((sheet["review_decision"] == "").all())


# --------------------------------------------------------------------------- 8. prospective guards
class TestProspectiveGuards(unittest.TestCase):
    def test_v3_has_no_prospective(self):
        self.assertEqual(P9.v3_status()["prospective_status"], "NOT_AVAILABLE")
        with self.assertRaises(P9.ProspectiveError):
            P9.assert_no_v3_prospective("V3")

    def test_panel_size_guard(self):
        df = pd.DataFrame({"construct_id": ["a", "b"], "Mean_FC": [1.0, 2.0], "score": [0.1, 0.9]})
        with self.assertRaises(P9.ProspectiveError):
            P9.validate_panel(df, "score", expected_n=51)

    def test_compare_cycles_has_no_difference_column(self):
        a = {"cycle": "c1", "n": 90, "Spearman": 0.2, "EF": 1.9}
        b = {"cycle": "c2", "n": 51, "Spearman": 0.1, "EF": 1.3}
        df = P9.compare_cycles(a, b)
        self.assertEqual(len(df), 2)
        self.assertNotIn("delta", " ".join(df.columns).lower())
        self.assertIn("PARALLEL", df.attrs["caveat"])


# --------------------------------------------------------------------------- 9. project hygiene
class TestHygiene(unittest.TestCase):
    BANNED = [r"C:\\", r"D:/", r"D:\\\\", r"Desktop", r"Users[\\/]"]
    #: ``rnafold_utils`` legitimately lists standard ViennaRNA install directories when it
    #: discovers the executable. That is program discovery, not a data path, and the list
    #: contains no personal directory. The exemption is explicit and tested separately.
    ALLOWED = {"src/common/rnafold_utils.py"}

    def test_no_absolute_paths_in_source(self):
        offenders = []
        for base, _dirs, files in os.walk(SRC):
            for f in files:
                if not f.endswith(".py"):
                    continue
                p = Path(base) / f
                rel = str(p.relative_to(ROOT)).replace("\\", "/")
                if rel in self.ALLOWED:
                    continue
                text = p.read_text(encoding="utf-8")
                for pat in self.BANNED:
                    if re.search(pat, text):
                        offenders.append((rel, pat))
        self.assertEqual(offenders, [], "absolute/personal paths found: %s" % offenders)

    def test_rnafold_discovery_has_no_personal_path(self):
        text = (SRC / "common" / "rnafold_utils.py").read_text(encoding="utf-8")
        self.assertNotIn("17168", text)
        self.assertNotIn("Desktop", text)

    def test_config_uses_pathlib(self):
        text = (SRC / "config.py").read_text(encoding="utf-8")
        self.assertIn("pathlib", text)
        self.assertIn("Path(__file__)", text)

    def test_output_isolation(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "occupied"
            d.mkdir()
            (d / "x.txt").write_text("x")
            with self.assertRaises(SystemExit):
                paths.require_output_isolation(d)

    def test_missing_input_message_is_actionable(self):
        with self.assertRaises(paths.MissingInput) as ctx:
            paths.locate("this_file_does_not_exist_12345.csv")
        msg = str(ctx.exception)
        self.assertIn("RESULT3_DATA_ROOT", msg)
        self.assertIn("Searched", msg)

    def test_reference_codon_table_present(self):
        p = ROOT / "reference" / "pichia_codon_usage.xlsx"
        self.assertTrue(p.is_file())
        _, _, _, q25 = AA.load_codon_table(p)
        self.assertAlmostEqual(q25, 7.6, places=9)

    def test_only_allowlisted_peptides_in_shipped_data(self):
        """No un-allowlisted 10-aa peptide may appear in shipped data/documentation.

        The allow-list is the set of synthetic peptides this package uses. If a real
        designed sequence is ever added to a shipped CSV/JSON/MD file, this test fails.
        The allow-list itself is stored in ``expected_results/anchors.json`` so the check
        has a single source of truth.
        """
        import json
        allow = set(json.loads(
            (ROOT / "expected_results" / "anchors.json").read_text(encoding="utf-8")
        )["synthetic_peptide_allowlist"])
        pattern = re.compile(r"\bM[A-Z]{9}\b")
        offenders = []
        for base, _dirs, files in os.walk(ROOT):
            parts = Path(base).parts
            if "outputs" in parts or "data_big" in parts:
                continue
            for f in files:
                if not f.endswith((".csv", ".txt", ".md", ".json")):
                    continue
                p = Path(base) / f
                if p.stat().st_size > 2_000_000:
                    continue
                try:
                    text = p.read_text(encoding="utf-8", errors="ignore")
                except OSError:
                    continue
                for m in set(pattern.findall(text)):
                    if m not in allow:
                        offenders.append((str(p.relative_to(ROOT)), m))
        self.assertEqual(offenders, [], "un-allowlisted peptide-like token shipped: %s" % offenders)


# --------------------------------------------------------------------------- 10. anchors
class TestAnchors(unittest.TestCase):
    """Check the code against hand-computed reference values in expected_results/anchors.json.

    The anchors are derived analytically, so this is an independent check rather than the
    code validating itself.
    """

    @classmethod
    def setUpClass(cls):
        import json
        cls.anchors = json.loads((ROOT / "expected_results" / "anchors.json").read_text(encoding="utf-8"))

    def test_feature_anchors(self):
        for case in self.anchors["feature_anchors"]:
            got = F.peptide_features(case["peptide"])
            for k, want in case["expected"].items():
                self.assertAlmostEqual(float(got[k]), float(want), places=12,
                                       msg="%s.%s" % (case["peptide"], k))

    def test_standard_dna_anchors(self):
        _, _, high, _, _ = codon_bundle()
        for case in self.anchors["standard_dna_anchors"]:
            self.assertEqual(AA.standard_dna(case["peptide"], high), case["expected_dna"])

    def test_ndcg_anchors(self):
        for case in self.anchors["ndcg_anchors"]:
            got, _k = stats.ndcg_at_q(case["score"], case["relevance"], case["k_fraction"])
            self.assertAlmostEqual(got, case["expected"], places=12, msg=case["name"])

    def test_budget_anchors(self):
        for case in self.anchors["budget_anchors"]:
            self.assertEqual(stats.k_for(case["n"], case["q"]), case["k"],
                             "n=%d q=%.2f" % (case["n"], case["q"]))

    def test_weight_anchors(self):
        for case in self.anchors["weight_anchors"]:
            got = float(M.catboost_weights([case["log2fc"]])[0])
            self.assertAlmostEqual(got, case["expected_weight"], places=12)

    def test_phenotype_anchors(self):
        for case in self.anchors["phenotype_anchors"]:
            got = validation.phenotype_class(np.log2([case["mean_fc"]]))[0]
            self.assertEqual(str(got), case["expected"], "FC=%.2f" % case["mean_fc"])


# --------------------------------------------------------------------------- runner
def main() -> int:
    loader = unittest.TestLoader()
    suite = loader.loadTestsFromModule(sys.modules[__name__])
    runner = unittest.TextTestRunner(verbosity=2)
    result = runner.run(suite)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())
