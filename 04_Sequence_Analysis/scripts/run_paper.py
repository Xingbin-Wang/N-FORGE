#!/usr/bin/env python
"""Paper mode: real inputs from RESULT4_DATA_ROOT.

Fails loudly when the root is missing; there is no silent fallback to demo data.
"""
import argparse
import subprocess
import sys
from pathlib import Path

PKG = Path(__file__).resolve().parent.parent
ap = argparse.ArgumentParser()
ap.add_argument("--data-root", default=None)
ap.add_argument("--shap-dir", default=None)
ap.add_argument("--skip-shap", action="store_true")
a = ap.parse_args()
cmd = [sys.executable, str(PKG / "run_all.py"), "--mode", "paper"]
if a.data_root:
    cmd += ["--data-root", a.data_root]
if a.shap_dir:
    cmd += ["--shap-dir", a.shap_dir]
if a.skip_shap:
    cmd += ["--skip-shap"]
sys.exit(subprocess.call(cmd))
