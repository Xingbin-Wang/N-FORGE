#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Public tests: no real artificial design, no frozen million library, no 177 table.

Run:  python tests/run_tests.py --scope public
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

PKG = Path(__file__).resolve().parent.parent
PY = sys.executable
sys.path.insert(0, str(Path(__file__).resolve().parent))

from public_cases import (TestFeatures, TestRNAfoldModule, TestSelection,  # noqa: E402
                          TestStaticQuality, TestStats, TestTELabel,
                          TestV101ClusterGuards)

sys.path.insert(0, str(PKG / "src"))
try:
    from common import rnafold_utils as RF  # noqa: E402
    HAS_RNAFOLD = RF.is_available()
    RNAFOLD_NOTE = RF.version() or "available"
except Exception:  # noqa: BLE001
    HAS_RNAFOLD, RNAFOLD_NOTE = False, "import failed"


def _clean_env() -> dict:
    env = dict(os.environ)
    for k in ("RESULT2_DATA_ROOT", "RESULT2_DATA_ROOT_BIG", "RESULT2_MODEL_DIR"):
        env.pop(k, None)
    return env


class TestPublicIntegration(unittest.TestCase):
    @unittest.skipUnless(HAS_RNAFOLD, "RNAfold dependency not available: %s" % RNAFOLD_NOTE)
    def test_demo_end_to_end_without_internal_data(self):
        tmp = Path(tempfile.mkdtemp(prefix="r2_pub_demo_"))
        try:
            out = tmp / "demo run"
            r = subprocess.run([PY, str(PKG / "run_all.py"), "--mode", "demo",
                                "--output", str(out)], env=_clean_env(), cwd=str(tmp),
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-2500:])
            rep = (out / "acceptance_report.json").read_text(encoding="utf-8")
            self.assertIn('"status": "PASS"', rep)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    @unittest.skipUnless(HAS_RNAFOLD, "RNAfold dependency not available: %s" % RNAFOLD_NOTE)
    def test_batch_feature_entry_on_synthetic_dna(self):
        tmp = Path(tempfile.mkdtemp(prefix="r2_pub_batch_"))
        try:
            out = tmp / "features.csv"
            r = subprocess.run([PY, str(PKG / "src/features/batch_features.py"),
                                "--input", str(PKG / "demo/data/demo_candidates.csv"),
                                "--output", str(out),
                                "--codon-table", str(PKG / "demo/data/pichia_codon_usage.xlsx"),
                                "--batch-size", "40", "--score"],
                               env=_clean_env(), cwd=str(tmp), capture_output=True, text=True,
                               encoding="utf-8", errors="replace")
            self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-2000:])
            import pandas as pd
            d = pd.read_csv(out)
            self.assertEqual(len(d), 120)
            for c in ("MFE_15nt", "pred_lasso", "pred_rf", "pred_catboost"):
                self.assertIn(c, d.columns)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
