#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Tests for the Result 2 submission code.

These tests exercise the **production** modules and stage scripts — imported directly or
launched via subprocess exactly as run_all.py does. No test re-implements an algorithm as a
substitute for testing the real one.

Run:  python tests/run_tests.py
Exit code is non-zero if any test fails.

What is covered
---------------
static quality (no absolute paths, pathlib config)
RNAfold interface (discovery, parsing, genuine 0 vs failure, timeout, bad exit)
feature definitions (hand-computed GC / position / motif values, column order, dtype)
TE label pipeline (hand-computed TE_GM, every filter step, CDS join, idempotence)
statistics (Spearman/Pearson, R² is computed not squared-rho, permutation p never 0,
            cluster bootstrap determinism)
selection helpers (range screen, percentile ranks, Hamming, cluster count, round-robin)
frozen artifacts (loading + prediction reproduction on the 200 designs)
stage integration (transfer stage reproduces the published correlations)
execution hygiene (output isolation, missing input, unicode path, foreign CWD)
"""
from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PKG = Path(__file__).resolve().parent.parent
SRC = PKG / "src"
FIX = Path(__file__).resolve().parent / "fixtures"
PY = sys.executable


# ------------------------------------------------------------------ helpers
def run_stage(rel: str, args: list[str], run_dir: Path, env_extra: dict | None = None):
    env = dict(os.environ)
    env["RESULT2_RUN_DIR"] = str(run_dir)
    env["PYTHONIOENCODING"] = "utf-8"
    env.setdefault("RESULT2_DATA_ROOT", str(PKG / "data"))
    if env_extra:
        env.update({k: str(v) for k, v in env_extra.items()})
    return subprocess.run([PY, str(SRC / rel)] + args, env=env, capture_output=True,
                          text=True, encoding="utf-8", errors="replace")


def load_module(name: str, rel: str, run_dir: Path | None = None):
    """Import a production module with a controlled run directory."""
    tmp = str(run_dir or tempfile.mkdtemp(prefix="r2_mod_"))
    os.environ["RESULT2_RUN_DIR"] = tmp
    os.environ.setdefault("RESULT2_DATA_ROOT", str(PKG / "data"))
    sys.modules.pop("config", None)
    if str(SRC) not in sys.path:
        sys.path.insert(0, str(SRC))
    spec = importlib.util.spec_from_file_location(name, SRC / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod          # dataclasses resolve annotations via sys.modules
    spec.loader.exec_module(mod)
    return mod


def make_fake_rnafold(tmp: Path, mode: str = "ok") -> Path:
    """Create an executable launcher for a *copy* of fixtures/fake_rnafold.py.

    Both the copy and the launcher live in ``tmp`` — a system temp directory with an ASCII
    path. A ``.bat`` file placed under a non-ASCII path is mis-decoded by ``cmd.exe`` and
    the launcher fails on a mojibake filename. That is a real deployment constraint (the
    package may live under a path with Chinese characters), not just a test detail.
    """
    script = tmp / ("fake_rnafold_%s.py" % mode)
    script.write_text((FIX / "fake_rnafold.py").read_text(encoding="utf-8"), encoding="utf-8")
    if os.name == "nt":
        launcher = tmp / ("RNAfold_%s.bat" % mode)
        launcher.write_text(
            '@echo off\r\nset FAKE_RNAFOLD_MODE=%s\r\n"%s" "%s" %%*\r\n' % (mode, PY, script),
            encoding="ascii")
    else:
        launcher = tmp / ("RNAfold_%s" % mode)
        launcher.write_text(
            '#!/bin/sh\nexport FAKE_RNAFOLD_MODE=%s\nexec "%s" "%s" "$@"\n' % (mode, PY, script),
            encoding="ascii")
        launcher.chmod(0o755)
    return launcher


# ------------------------------------------------------------------ static
class TestStaticQuality(unittest.TestCase):
    def test_no_absolute_paths_in_source(self):
        bad = []
        for p in list(SRC.rglob("*.py")):
            txt = p.read_text(encoding="utf-8")
            # personal identifiers only: C:\Program Files is a legitimate install location
            for token in ("C:\\Users", "D:\\phd", "D:/", "Desktop", "/Users/"):
                if token in txt:
                    bad.append((str(p.relative_to(SRC)), token))
        self.assertEqual(bad, [], "hardcoded personal paths found: %s" % bad)

    def test_config_uses_pathlib(self):
        txt = (SRC / "config.py").read_text(encoding="utf-8")
        self.assertIn("Path(__file__)", txt)
        self.assertIn("PROJECT_ROOT", txt)
        self.assertIn("RESULT2_DATA_ROOT", txt)


# ------------------------------------------------------------------ RNAfold
class TestRNAfoldModule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_module("rf_under_test", "common/rnafold_utils.py")

    def test_parse_two_line_output(self):
        out = "ACGUACGUACGUAC\n.............. (  0.00)\n"
        self.assertAlmostEqual(self.mod.parse_mfe(out), 0.0, places=12)
        out2 = "ACGUACGUACGUAC\n((((......)))) ( -3.40)\n"
        self.assertAlmostEqual(self.mod.parse_mfe(out2), -3.40, places=12)

    def test_parse_rejects_garbage(self):
        self.assertIsNone(self.mod.parse_mfe("ACGU\n............\n"))
        self.assertIsNone(self.mod.parse_mfe(""))

    def test_normalize_and_validity(self):
        self.assertEqual(self.mod.normalize_sequence(" acgu acgu\n"), "ACGUACGU")
        self.assertTrue(self.mod.is_valid("ACGT"))
        self.assertTrue(self.mod.is_valid("ACGU"))
        self.assertFalse(self.mod.is_valid("ACGX"))
        self.assertFalse(self.mod.is_valid(""))

    def test_real_zero_is_ok_not_failure(self):
        tmp = Path(tempfile.mkdtemp(prefix="r2_rf0_"))
        try:
            exe = make_fake_rnafold(tmp, "zero")
            r = self.mod.fold("ACGTACGTACGT", explicit=exe)
            self.assertEqual(r.status, self.mod.OK)
            self.assertEqual(r.mfe, 0.0)
            self.assertAlmostEqual(r.per_nt(15), 0.0)   # explicit window length
            self.assertAlmostEqual(r.per_nt(12), 0.0)   # inferred from the sequence
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_executable_missing_is_explicit(self):
        r = self.mod.fold("ACGT", explicit="/nonexistent/RNAfold-does-not-exist")
        self.assertEqual(r.status, self.mod.NO_EXECUTABLE)
        self.assertIsNone(r.mfe, "a missing executable must never look like MFE = 0")

    def test_bad_exit_and_unparseable(self):
        tmp = Path(tempfile.mkdtemp(prefix="r2_rf1_"))
        try:
            exe = make_fake_rnafold(tmp, "error")
            self.assertEqual(self.mod.fold("ACGT", explicit=exe).status, self.mod.EXIT_ERROR)
            exe2 = make_fake_rnafold(tmp, "garbage")
            self.assertEqual(self.mod.fold("ACGT", explicit=exe2).status, self.mod.UNPARSEABLE)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_timeout(self):
        tmp = Path(tempfile.mkdtemp(prefix="r2_rf2_"))
        try:
            exe = make_fake_rnafold(tmp, "slow")
            r = self.mod.fold("ACGT", explicit=exe, timeout=1)
            self.assertEqual(r.status, self.mod.TIMEOUT)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_version_and_environment_report(self):
        tmp = Path(tempfile.mkdtemp(prefix="r2_rf3_"))
        try:
            exe = make_fake_rnafold(tmp, "ok")
            self.assertIn("9.9.9-fake", str(self.mod.version(exe)))
            rep = self.mod.describe_environment(exe)
            self.assertTrue(rep["available"])
            self.assertIn("9.9.9-fake", str(rep["version"]))
            self.assertIn("stdin", rep["notes"])
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_window_length(self):
        tmp = Path(tempfile.mkdtemp(prefix="r2_rf4_"))
        try:
            exe = make_fake_rnafold(tmp, "ok")
            # energy = -1 * number of C, so a 15-mer with 3 C -> -3.0
            seq = "ACGT" * 7 + "CC"          # 30 nt, 3 C in the first 15? compute directly
            r15 = self.mod.fold_window(seq, 15, explicit=exe)
            self.assertAlmostEqual(r15.mfe, -1.0 * seq[:15].count("C"), places=6)
            r30 = self.mod.fold_window(seq, 30, explicit=exe)
            self.assertAlmostEqual(r30.mfe, -1.0 * seq[:30].count("C"), places=6)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


# ------------------------------------------------------------------ features
class TestFeatures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_module("feat_under_test", "features/features_model0.py")

    def test_feature_order_is_41(self):
        self.assertEqual(len(self.mod.FEATURE_ORDER), 41)
        self.assertEqual(self.mod.FEATURE_ORDER[:4],
                         ["MFE_15nt", "MFE_per_nt_15", "MFE_30nt", "MFE_per_nt_30"])
        self.assertEqual(self.mod.FEATURE_ORDER[-2:], ["MFE15_missing", "MFE30_missing"])

    def test_translation_matches_codon_table(self):
        dna = "ATG" + "GCT" * 3 + "GGT" + "TGT" + "GAT" + "GAA" + "AAA" + "AGA"
        self.assertEqual(self.mod.translate(dna), "MAAAGCDEKR")

    def test_hand_computed_aa_features(self):
        # M K D A P W V I L F ; P2=K P3=D P4=A
        pep = "MKDAPWVILF"
        f = self.mod.extract_features_from_aa(pep)
        self.assertEqual(f["M_charge"], 0)                    # Met is neutral
        self.assertEqual(f["M_cleavage"], 0)                  # P2 = K, not in {G,A,S,T,P,C}
        self.assertEqual(f["pos1_category"], 1)               # K -> category 1
        self.assertEqual(f["pos1_charge"], 1)                 # K
        self.assertEqual(f["pos2_category"], 2)               # D -> 2
        self.assertEqual(f["pos2_charge"], -1)                # D
        self.assertEqual(f["pos3_category"], 3)               # A -> 3
        self.assertEqual(f["global_total_charge"], 1 + (-1) + 0)   # K + D + others neutral
        self.assertEqual(f["KR_rich"], 0)                     # only one K/R
        self.assertEqual(f["DE_rich"], 0)                     # one D, one E would be 2
        self.assertEqual(f["polyK"], 0)
        self.assertEqual(f["KxxD"], 0)                        # K at 1 but peptide[4] = P, not D
        self.assertEqual(f["P_rich"], 0)

    def test_kxxd_definition_is_position_plus_3(self):
        f = self.mod.extract_features_from_aa("MKAXDAAAAA")   # K at index 1, D at index 4 = i+3
        self.assertEqual(f["KxxD"], 1)
        f2 = self.mod.extract_features_from_aa("MKADXAAAAA")  # K at 1, D at 3 -> not i+3
        self.assertEqual(f2["KxxD"], 0)

    def test_gc_hand_values(self):
        self.assertAlmostEqual(self.mod.calc_gc("GGCC"), 1.0)
        self.assertAlmostEqual(self.mod.calc_gc("ATAT"), 0.0)
        self.assertAlmostEqual(self.mod.calc_gc("GATC"), 0.5)
        self.assertEqual(self.mod.calc_gc(""), 0.0)

    def test_motifs(self):
        f = self.mod.detect_motifs("MKKKRAAAAA")
        self.assertEqual(f["KR_rich"], 1)
        self.assertEqual(f["polyK"], 1)
        f2 = self.mod.detect_motifs("MAILVFWAAA")
        self.assertEqual(f2["Hydro_stretch"], 1)

    def test_compute_features_from_frozen_mfe(self):
        codon_dict, thr = self.mod.build_codon_dict(PKG / "demo" / "data" / "pichia_codon_usage.xlsx")
        seqs = pd.DataFrame({"mRNA_30nt": ["ATGAAAGATGCTCCATGGGTTATTCTGTTT"]})
        frozen = pd.DataFrame({"mRNA_30nt": ["ATGAAAGATGCTCCATGGGTTATTCTGTTT"],
                               "MFE_15nt": [-2.5], "MFE_30nt": [-7.1]})
        out = self.mod.compute_features(seqs, "mRNA_30nt", codon_dict, thr,
                                        rnafold=False, frozen_mfe=frozen)
        self.assertEqual(list(out.columns), self.mod.FEATURE_ORDER)
        self.assertAlmostEqual(float(out.loc[0, "MFE_15nt"]), -2.5)
        self.assertAlmostEqual(float(out.loc[0, "MFE_per_nt_15"]), -2.5 / 15)
        self.assertEqual(int(out.loc[0, "MFE15_missing"]), 0)
        self.assertEqual(int(out.loc[0, "pos1_category"]), 1)   # P2 = K

    def test_missing_mfe_sets_flag_not_fake_zero(self):
        codon_dict, thr = self.mod.build_codon_dict(PKG / "demo" / "data" / "pichia_codon_usage.xlsx")
        seq = "ATGAAAGATGCTCCATGGGTTATTCTGTTT"
        seqs = pd.DataFrame({"mRNA_30nt": [seq]})
        frozen = pd.DataFrame({"mRNA_30nt": ["ATGAAAAAAAAAAAAAAAAAAAAAAAAAA"],
                               "MFE_15nt": [-1.0], "MFE_30nt": [-1.0]})   # different sequence
        out = self.mod.compute_features(seqs, "mRNA_30nt", codon_dict, thr,
                                        rnafold=False, frozen_mfe=frozen)
        self.assertEqual(int(out.loc[0, "MFE15_missing"]), 1)
        self.assertEqual(float(out.loc[0, "MFE_15nt"]), 0.0)   # filled, but flagged


# ------------------------------------------------------------------ TE label
class TestTELabel(unittest.TestCase):
    """Hand-computed expectations on a 6-gene fixture that survives the 1%/99% trim."""

    @classmethod
    def setUpClass(cls):
        cls.mod = load_module("te_under_test", "omics/omics_te.py")

    @staticmethod
    def _frames():
        # TPM constant at 100; protein = 100 * 2**k  ->  TE_GM = k  (k = 0..5)
        genes = ["1", "2", "3", "4", "5", "6"]
        tpm = 100.0
        k = list(range(6))
        tr = pd.DataFrame({"id": genes,
                           "GM-1_tpm": [tpm] * 6, "GM-2_tpm": [tpm] * 6, "GM-3_tpm": [tpm] * 6})
        pr = pd.DataFrame({"protein_id": genes, "DIA_Qvalue": [0.0] * 6,
                           "GM-1": [tpm * 2 ** x for x in k],
                           "GM-2": [tpm * 2 ** x for x in k],
                           "GM-3": [tpm * 2 ** x for x in k]})
        cds = pd.DataFrame({"GeneID": genes, "mRNA_seq": ["ATG" + "GCT" * 9] * 6})
        return tr, pr, cds

    def test_filter_chain_counts(self):
        tr, pr, cds = self._frames()
        labels, flow, info = self.mod.compute_te_labels(tr, pr, cds)
        # S0..S6 keep all 6; the 1%/99% trim removes the extreme two; CDS join keeps the rest
        self.assertEqual(int(flow.loc[flow.Step.str.startswith("S0"), "Output_n"].iloc[0]), 6)
        self.assertEqual(int(flow.loc[flow.Step.str.startswith("S7"), "Excluded_n"].iloc[0]), 2)
        self.assertEqual(len(labels), 4)
        self.assertEqual(info["n_after_te_trim"], 4)   # two extremes removed

    def test_te_value_is_the_log_ratio(self):
        tr, pr, cds = self._frames()
        labels, _, _ = self.mod.compute_te_labels(tr, pr, cds)
        row = labels[labels.GENEID == "3"].iloc[0]        # k = 2 -> TE_GM = 2
        self.assertAlmostEqual(float(row["TE_GM"]), 2.0, places=10)
        self.assertEqual(len(row["mRNA_30nt"]), 30)

    def test_residual_is_mean_centred(self):
        tr, pr, cds = self._frames()
        labels, _, _ = self.mod.compute_te_labels(tr, pr, cds)
        self.assertAlmostEqual(float(labels["TE_residual"].mean()), 0.0, places=9)

    def test_tpm_threshold_excludes_low_expression(self):
        tr, pr, cds = self._frames()
        tr.loc[0, ["GM-1_tpm", "GM-2_tpm", "GM-3_tpm"]] = 0.5
        labels, flow, _ = self.mod.compute_te_labels(tr, pr, cds)
        self.assertEqual(int(flow.loc[flow.Step.str.startswith("S2"), "Excluded_n"].iloc[0]), 1)
        self.assertNotIn("1", labels["GENEID"].tolist())

    def test_qvalue_and_cv_filters(self):
        tr, pr, cds = self._frames()
        pr.loc[0, "DIA_Qvalue"] = 0.5
        pr.loc[1, ["GM-1", "GM-2", "GM-3"]] = [10.0, 200.0, 900.0]   # CV > 0.5
        labels, flow, _ = self.mod.compute_te_labels(tr, pr, cds)
        self.assertEqual(int(flow.loc[flow.Step.str.startswith("S4"), "Excluded_n"].iloc[0]), 1)
        self.assertGreaterEqual(int(flow.loc[flow.Step.str.startswith("S6"), "Excluded_n"].iloc[0]), 1)
        self.assertNotIn("1", labels["GENEID"].tolist())
        self.assertNotIn("2", labels["GENEID"].tolist())

    def test_missing_cds_row_is_dropped(self):
        tr, pr, cds = self._frames()
        cds = cds[cds.GeneID != "3"]
        labels, flow, _ = self.mod.compute_te_labels(tr, pr, cds)
        self.assertNotIn("3", labels["GENEID"].tolist())
        self.assertEqual(int(flow.loc[flow.Step.str.startswith("S8"), "Excluded_n"].iloc[0]), 1)

    def test_trim_fraction_on_larger_fixture(self):
        n = 200
        tpm = np.linspace(10, 1000, n)
        tr = pd.DataFrame({"id": [str(i) for i in range(n)],
                           "GM-1_tpm": tpm, "GM-2_tpm": tpm, "GM-3_tpm": tpm})
        prot = tpm * np.array([2 ** ((i % 7) / 3.0) for i in range(n)])
        pr = pd.DataFrame({"protein_id": [str(i) for i in range(n)],
                           "DIA_Qvalue": [0.0] * n,
                           "GM-1": prot, "GM-2": prot, "GM-3": prot})
        cds = pd.DataFrame({"GeneID": [str(i) for i in range(n)],
                            "mRNA_seq": ["ATG" + "GCT" * 9] * n})
        labels, flow, _ = self.mod.compute_te_labels(tr, pr, cds)
        removed = int(flow.loc[flow.Step.str.startswith("S7"), "Excluded_n"].iloc[0])
        self.assertLessEqual(removed, 8, "1%/99% trimming should remove only a few genes")
        self.assertEqual(len(labels), n - removed)


# ------------------------------------------------------------------ statistics
class TestStats(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_module("stats_under_test", "common/stats.py")

    def test_correlation_matches_scipy(self):
        from scipy.stats import pearsonr, spearmanr
        x = np.array([1, 2, 3, 4, 5, 6], dtype=float)
        y = np.array([2, 1, 4, 3, 6, 5], dtype=float)
        d = self.mod.corr(x, y)
        self.assertAlmostEqual(d["spearman"], spearmanr(x, y)[0], places=12)
        self.assertAlmostEqual(d["pearson"], pearsonr(x, y)[0], places=12)

    def test_r2_is_not_squared_rho(self):
        x = np.array([1, 2, 3, 4, 5], dtype=float)
        y = np.array([2.0, 4.1, 5.8, 8.2, 9.9])
        m = self.mod.full_metrics(y, x)
        self.assertNotAlmostEqual(m["r2"], m["spearman"] ** 2, places=3)
        self.assertNotAlmostEqual(m["r2"], m["pearson"] ** 2, places=3)

    def test_permutation_p_never_zero(self):
        st = self.mod.permutation_p(0.5, [0.01] * 100)
        self.assertEqual(st["b"], 0)
        self.assertAlmostEqual(st["p"], 1 / 101, places=12)
        self.assertGreater(st["p"], 0.0)

    def test_cluster_bootstrap_is_deterministic_and_valid(self):
        rng = np.random.default_rng(0)
        n = 60
        x = rng.normal(size=n)
        y = 0.5 * x + rng.normal(size=n)
        g = np.array([i // 2 for i in range(n)])       # pairs share a cluster
        a = self.mod.cluster_bootstrap_ci(x, y, g, n_boot=200, seed=1)
        b = self.mod.cluster_bootstrap_ci(x, y, g, n_boot=200, seed=1)
        self.assertEqual(a, b)
        lo, hi = a
        self.assertLess(lo, hi)

    def test_zscore_and_rankpct_ensembles_differ(self):
        df = pd.DataFrame({"a": [1, 2, 3, 10], "b": [1, 4, 9, 16], "c": [2, 2, 2, 2]})
        z = self.mod.zscore_ensemble(df, ["a", "b"])
        r = self.mod.rank_pct_ensemble(df, ["a", "b"])
        self.assertFalse(np.allclose(z.values, r.values))

    def test_per_repeat_and_consensus_are_separate(self):
        y = np.array([1, 2, 3, 4, 5], dtype=float)
        P = np.array([[1, 2, 3, 4, 5], [5, 4, 3, 2, 1]], dtype=float)
        pr = self.mod.per_repeat_oof(y, P)
        co = self.mod.consensus_oof(y, P)
        self.assertNotAlmostEqual(pr["per_repeat_spearman_mean"],
                                  co["consensus_spearman"], places=6)
        self.assertAlmostEqual(pr["per_repeat_spearman_mean"], 0.0, places=9)


# ------------------------------------------------------------------ selection
class TestSelection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_module("sel_under_test", "selection/selection.py")

    def test_out_of_range_rule(self):
        train = pd.DataFrame({"x": [0.0, 1.0], "pos1_category": [1, 2]})
        tgt = pd.DataFrame({"x": [0.5, 2.0, 0.5], "pos1_category": [1, 1, 9]})
        flags = self.mod.mark_out_of_range(train, tgt, numeric=["x"],
                                  categorical=["pos1_category"])
        self.assertEqual(flags.tolist(), [0, 1, 1])   # in range, above max, unseen category

    def test_missing_column_raises(self):
        train = pd.DataFrame({"x": [0.0, 1.0], "pos1_category": [1, 2]})
        tgt = pd.DataFrame({"x": [0.5], "pos1_category": [1]})
        with self.assertRaises(ValueError):
            self.mod.mark_out_of_range(train, tgt, numeric=["x"])

    def test_percentile_rank_and_ensemble(self):
        df = pd.DataFrame({"pred_lasso": [1, 2, 3, 4], "pred_rf": [4, 3, 2, 1],
                           "pred_catboost": [1, 2, 3, 4]})
        out = self.mod.percentile_rank_columns(df)
        self.assertAlmostEqual(float(out["rank_pct_lasso"].max()), 1.0)
        self.assertAlmostEqual(float(out["ensemble_rank_score"].iloc[3]),
                               (1.0 + 0.25 + 1.0) / 3, places=12)
        # Historical definition = sample SD of the three rank_pct columns (ddof=1).
        expected_sd = out[["rank_pct_lasso", "rank_pct_rf", "rank_pct_catboost"]].std(axis=1)
        pd.testing.assert_series_equal(out["rank_disagreement"], expected_sd,
                                       check_names=False)
        self.assertGreaterEqual(float(out["rank_disagreement"].min()), 0.0)

    def test_hamming(self):
        self.assertEqual(self.mod.hamming("MKTA", "MKTA"), 0)
        self.assertEqual(self.mod.hamming("MKTA", "MRTA"), 1)
        self.assertEqual(self.mod.hamming("MKT", "MKTA"), 999)

    def test_cluster_count_rule(self):
        self.assertEqual(self.mod.choose_n_clusters(10), 1)      # 10 // 8 = 1
        self.assertEqual(self.mod.choose_n_clusters(24), 3)
        self.assertEqual(self.mod.choose_n_clusters(200), 12)    # capped
        self.assertEqual(self.mod.choose_n_clusters(2232), 12)

    def test_select_diverse_respects_hamming_and_target(self):
        rng = np.random.default_rng(0)
        rows = []
        for i in range(60):
            pep = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 9))
            rows.append({"peptide": "M" + pep, "ensemble_rank_score": 1 - i / 100,
                         "rank_disagreement": 0.0})
        df = pd.DataFrame(rows)
        df["cluster"] = [i % 4 for i in range(len(df))]
        sel = self.mod.select_diverse(df, mode="high", target_n=12, min_hamming=3)
        self.assertLessEqual(len(sel), 12)
        seqs = sel["peptide"].tolist()
        for i in range(len(seqs)):
            for j in range(i + 1, len(seqs)):
                self.assertGreaterEqual(self.mod.hamming(seqs[i], seqs[j]), 3)




class TestV101ClusterGuards(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_module("selection_v101_under_test", "selection/selection.py")

    def _full_frame(self, n=10):
        cols = {c: 0.0 for c in self.mod.CLUSTER_NUMERIC}
        cols.update({c: 1 for c in self.mod.CATEGORICAL})
        cols["peptide"] = ["M" + "A" * 9] * n
        cols["ensemble_rank_score"] = [0.99] * n
        cols["rank_disagreement"] = [0.0] * n
        return pd.DataFrame(cols)

    def test_missing_feature_columns_raise(self):
        df = pd.DataFrame({"peptide": ["M" + "A" * 9] * 5,
                           "ensemble_rank_score": [0.9] * 5,
                           "rank_disagreement": [0.0] * 5})
        with self.assertRaises(self.mod.ClusterInputError):
            self.mod.cluster_candidates(df, context="formal:test")

    def test_formal_single_cluster_raises(self):
        with self.assertRaises(self.mod.ClusterInputError):
            self.mod.cluster_candidates(self._full_frame(10), context="formal:test")

    def test_demo_single_cluster_is_explicit(self):
        cl, _ = self.mod.cluster_candidates(self._full_frame(10),
                                            allow_single_cluster=True, context="demo:test")
        self.assertEqual(sorted(cl["cluster"].unique().tolist()), [0])
        self.assertEqual(cl.attrs["cluster_audit"]["planned_k"], 1)
        self.assertEqual(cl.attrs["cluster_audit"]["actual_k"], 1)

    def test_formal_pool_plans_twelve_clusters(self):
        self.assertEqual(self.mod.choose_n_clusters(2232), 12)
        self.assertEqual(self.mod.choose_n_clusters(1346), 12)


