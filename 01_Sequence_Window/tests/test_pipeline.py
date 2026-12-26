#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""End-to-end tests for the Result 1 submission code.

These tests exercise the REAL production scripts (via subprocess, exactly as run_all.py
does) and the REAL scoring module (imported directly). They do not re-implement the
algorithms as a substitute for testing the production code.

Run:  python tests/run_tests.py
Exit code is non-zero if any test fails.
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

PKG = Path(__file__).resolve().parent.parent
SRC = PKG / "src"
FIX = Path(__file__).resolve().parent / "fixtures"
MINI = FIX / "mini_proteome.faa"
EXPECTED = json.load(open(FIX / "expected_mini.json", encoding="utf-8"))
AA = "ACDEFGHIKLMNPQRSTVWY"


def run(script: str, run_dir: Path, inp: Path | None = None, extra_env: dict | None = None):
    env = dict(os.environ)
    env["RESULT1_RUN_DIR"] = str(run_dir)
    if inp is not None:
        env["RESULT1_INPUT"] = str(inp)
    env["PYTHONIOENCODING"] = "utf-8"
    if extra_env:
        env.update({k: str(v) for k, v in extra_env.items()})
    return subprocess.run([sys.executable, str(SRC / script)], env=env,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")


def load_common(run_dir: Path, inp: Path):
    """Import the production 00_common.py with an explicit run environment."""
    os.environ["RESULT1_RUN_DIR"] = str(run_dir)
    os.environ["RESULT1_INPUT"] = str(inp)
    for mod in ("config",):
        sys.modules.pop(mod, None)
    sys.path.insert(0, str(SRC))
    spec = importlib.util.spec_from_file_location("common_under_test", SRC / "00_common.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


class TestStaticQuality(unittest.TestCase):
    def test_no_windows_absolute_paths_in_source(self):
        bad = []
        for p in SRC.glob("*.py"):
            txt = p.read_text(encoding="utf-8")
            for token in ("D:\\", "C:\\", "D:/", "C:/"):
                if token in txt:
                    bad.append((p.name, token))
        self.assertEqual(bad, [], "hardcoded absolute paths found: %s" % bad)

    def test_config_uses_pathlib(self):
        txt = (SRC / "config.py").read_text(encoding="utf-8")
        self.assertIn("Path(__file__)", txt)
        self.assertIn("PROJECT_ROOT", txt)


class TestFastaAndMetrics(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="r1_unit_"))
        self.common = load_common(self.tmp, MINI)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_read_fasta(self):
        raw = self.common.read_fasta(str(MINI))
        self.assertEqual(len(raw), EXPECTED["N_raw"])
        self.assertEqual(len(raw["mini_A"]), 50)
        self.assertEqual(raw["mini_A"][0], "M")

    def test_tv_distance_hand_distribution(self):
        p = [0.5, 0.5] + [0.0] * 18
        q = [0.1] * 10 + [0.0] * 10
        self.assertAlmostEqual(self.common.tv_distance(p, q), 0.8, places=12)

    def test_js_divergence_identity_and_bounds(self):
        p = [1 / 20] * 20
        self.assertAlmostEqual(self.common.js_divergence(p, p), 0.0, places=12)
        q = [1.0] + [0.0] * 19
        self.assertGreater(self.common.js_divergence(q, p), 0.0)


class TestMiniPipeline(unittest.TestCase):
    """Runs 01->04 on the synthetic proteome and checks hand-derived expectations."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="r1_mini_"))
        cls.run_dir = cls.tmp / "run"
        for s in ["01_load_and_qc.py", "02_frequency.py", "03_enrichment.py", "04_tv_distance.py"]:
            r = run(s, cls.run_dir, MINI)
            if r.returncode != 0:
                raise AssertionError("%s failed: %s" % (s, r.stderr[-1500:]))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_qc_counts(self):
        qc = json.load(open(self.run_dir / "_cache" / "qc.json", encoding="utf-8"))
        self.assertEqual(qc["n_raw"], EXPECTED["N_raw"])
        self.assertEqual(qc["n_primary"], EXPECTED["N_primary"])
        self.assertEqual(len(qc["excluded"]), EXPECTED["N_excluded"])
        self.assertEqual(qc["n_startM"], EXPECTED["N_raw"])

    def test_background_and_frequencies(self):
        import numpy as np
        z = np.load(self.run_dir / "_cache" / "freq.npz")
        self.assertEqual(int(z["bg_count"].sum()), EXPECTED["background_standard_residues"])
        for aa, cnt in EXPECTED["P2_counts"].items():
            self.assertEqual(int(z["pos_count"][1, AA.index(aa)]), cnt)
        self.assertAlmostEqual(float(z["pos_freq"][1, AA.index("S")]), 0.25, places=12)

    def test_tv_values(self):
        import numpy as np
        z = np.load(self.run_dir / "_cache" / "tv.npz")
        self.assertAlmostEqual(float(z["tv"][1]), EXPECTED["P2_TV_fraction"], places=12)
        self.assertAlmostEqual(float(z["tv"][49]), EXPECTED["P50_TV_fraction"], places=12)

    def test_zero_counts_become_nan_not_inf(self):
        import numpy as np
        z = np.load(self.run_dir / "_cache" / "enrich.npz")
        lg = z["log2"]
        self.assertEqual(int(np.isnan(lg[1, :]).sum()), EXPECTED["P2_zero_count_amino_acids"])
        self.assertFalse(np.isinf(lg).any(), "log2 must not contain +/-Inf")

    def test_blocks_start_at_p2(self):
        import numpy as np
        z = np.load(self.run_dir / "_cache" / "tv.npz")
        b1 = float(z["tv"][1:10].mean() * 100)
        b1_with_p1 = float(z["tv"][0:10].mean() * 100)
        self.assertNotAlmostEqual(b1, b1_with_p1, places=6)


class TestTetrapeptideScoring(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.environ.setdefault("RESULT1_RUN_DIR", tempfile.mkdtemp(prefix="r1_tp_"))
        sys.path.insert(0, str(SRC))
        spec = importlib.util.spec_from_file_location("lc_under_test", SRC / "letter_combination_py3.py")
        cls.mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.mod)

    def test_space_size_and_uniqueness(self):
        df = self.mod.generate_4letter_combinations()
        self.assertEqual(len(df), 160000)
        self.assertEqual(df["Tetrapeptide"].nunique(), 160000)

    def test_ssls_score_and_rank(self):
        df = self.mod.generate_4letter_combinations()
        row = df[df["Tetrapeptide"] == "SSLS"].iloc[0]
        self.assertEqual(int(row["Rank"]), 1)
        self.assertAlmostEqual(float(row["Total_score"]), 34703.07, places=2)

    def test_hand_product_matches_program(self):
        df = self.mod.generate_4letter_combinations()
        expected = round(25.89 * 11.59 * 10.89 * 10.62, 2)
        row = df[df["Tetrapeptide"] == "SSLS"].iloc[0]
        self.assertAlmostEqual(float(row["Total_score"]), expected, places=9)

    def test_rounding_happens_before_sorting(self):
        df = self.mod.generate_4letter_combinations()
        scores = df["Total_score"].tolist()
        self.assertEqual(scores, sorted(scores, reverse=True))
        # every stored score has at most 2 decimals
        for s in scores[:1000]:
            self.assertAlmostEqual(s, round(s, 2), places=9)

    def test_deterministic_for_ties(self):
        a = self.mod.generate_4letter_combinations()["Tetrapeptide"].tolist()[:500]
        b = self.mod.generate_4letter_combinations()["Tetrapeptide"].tolist()[:500]
        self.assertEqual(a, b)


class TestBootstrap(unittest.TestCase):
    def test_seed_determinism_and_iteration_count(self):
        tmp = Path(tempfile.mkdtemp(prefix="r1_boot_"))
        try:
            outs = []
            for i in range(2):
                d = tmp / ("run%d" % i)
                for s in ["01_load_and_qc.py", "02_frequency.py", "04_tv_distance.py"]:
                    r = run(s, d, MINI)
                    self.assertEqual(r.returncode, 0, r.stderr[-800:])
                r = run("05_bootstrap.py", d, MINI, {"RESULT1_N_BOOT": 30, "RESULT1_SEED": 12345})
                self.assertEqual(r.returncode, 0, r.stderr[-1500:])
                outs.append(json.load(open(d / "_cache" / "boot_summary.json", encoding="utf-8")))
            self.assertEqual(outs[0], outs[1], "same seed must give identical bootstrap output")
            self.assertEqual(outs[0]["n_boot"], 30)
            self.assertEqual(outs[0]["seed"], 12345)
            import numpy as np
            z = np.load(d / "_cache" / "boot.npz", allow_pickle=True)
            self.assertEqual(z["boot_means"].shape[0], 30)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class TestExecutionAndIsolation(unittest.TestCase):
    def test_missing_input_fails_with_nonzero_exit(self):
        tmp = Path(tempfile.mkdtemp(prefix="r1_missing_"))
        try:
            r = run("01_load_and_qc.py", tmp / "run", tmp / "does_not_exist.faa")
            self.assertNotEqual(r.returncode, 0)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_output_isolation_refuses_nonempty_dir(self):
        tmp = Path(tempfile.mkdtemp(prefix="r1_iso_"))
        try:
            existing = tmp / "run"
            existing.mkdir()
            (existing / "sentinel.txt").write_text("x", encoding="utf-8")
            r = subprocess.run([sys.executable, str(PKG / "run_all.py"), "--output", str(existing),
                                "--core-only", "--input", str(MINI)],
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            self.assertEqual(r.returncode, 2)
            self.assertIn("REFUSED", r.stdout + r.stderr)
            self.assertTrue((existing / "sentinel.txt").is_file())
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_unicode_and_space_paths(self):
        tmp = Path(tempfile.mkdtemp(prefix="r1_unicode_"))
        weird = tmp / "中文 路径 with spaces"
        weird.mkdir()
        try:
            run_dir = weird / "输出 run"
            for s in ["01_load_and_qc.py", "02_frequency.py"]:
                r = run(s, run_dir, MINI)
                self.assertEqual(r.returncode, 0, r.stderr[-800:])
            self.assertTrue((run_dir / "02_Frequency" / "P1_P50_AA_Frequency_Wide.xlsx").is_file())
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_runs_from_outside_project_directory(self):
        tmp = Path(tempfile.mkdtemp(prefix="r1_cwd_"))
        try:
            r = subprocess.run([sys.executable, str(SRC / "01_load_and_qc.py")],
                               cwd=str(tmp),
                               env={**os.environ, "RESULT1_RUN_DIR": str(tmp / "run"),
                                    "RESULT1_INPUT": str(MINI), "PYTHONIOENCODING": "utf-8"},
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            self.assertEqual(r.returncode, 0, r.stderr[-800:])
            self.assertTrue((tmp / "run" / "_cache" / "qc.json").is_file())
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
