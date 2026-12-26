#!/usr/bin/env python
"""Demo mode: full pipeline on synthetic data (no research data touched)."""
import subprocess
import sys
from pathlib import Path

PKG = Path(__file__).resolve().parent.parent
sys.exit(subprocess.call([sys.executable, str(PKG / "run_all.py"), "--mode", "demo"]))
