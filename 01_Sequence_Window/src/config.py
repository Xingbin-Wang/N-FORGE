# -*- coding: utf-8 -*-
"""Central, platform-independent configuration for the Result 1 pipeline.

All paths are derived from this file's location, so the package runs from any
directory, drive, or operating system without editing source code.

Environment overrides (used by run_all.py and the test-suite):
  RESULT1_RUN_DIR   : output directory for this run (default: outputs/run_<timestamp>)
  RESULT1_INPUT     : input FASTA (default: data/genome_proteins.faa)
  RESULT1_N_BOOT    : bootstrap iterations (default: 5000 = paper value)
  RESULT1_SEED      : bootstrap seed for the primary analysis (default: 20260920)
  RESULT1_SEED_SENS : bootstrap seed for the sensitivity analysis (default: 20260921)
"""
from __future__ import annotations

import os
from datetime import datetime
from pathlib import Path

# src/config.py -> src/ -> package root
SRC_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SRC_DIR.parent
DATA_DIR = PROJECT_ROOT / "data"
TESTS_DIR = PROJECT_ROOT / "tests"
EXPECTED_DIR = PROJECT_ROOT / "expected_results"

DEFAULT_INPUT = DATA_DIR / "genome_proteins.faa"
INPUT_FASTA = Path(os.environ.get("RESULT1_INPUT", DEFAULT_INPUT)).expanduser().resolve()

_run_env = os.environ.get("RESULT1_RUN_DIR")
if _run_env:
    RUN_DIR = Path(_run_env).expanduser().resolve()
else:
    RUN_DIR = PROJECT_ROOT / "outputs" / ("run_" + datetime.now().strftime("%Y%m%d_%H%M%S"))

CACHE_DIR = RUN_DIR / "_cache"

N_BOOT = int(os.environ.get("RESULT1_N_BOOT", "5000"))
SEED_PRIMARY = int(os.environ.get("RESULT1_SEED", "20260920"))
SEED_SENSITIVITY = int(os.environ.get("RESULT1_SEED_SENS", "20260921"))

# Historical tetrapeptide frequency table (GS115-specific; see data/data_provenance.md)
HISTORICAL_TETRAPEPTIDE_FREQ = DATA_DIR / "historical_tetrapeptide_frequencies.csv"


def ensure_run_dirs() -> None:
    """Create the per-run output skeleton exactly once."""
    for sub in (
        "01_QC",
        "02_Frequency",
        "03_Enrichment",
        "04_TV",
        "05_Bootstrap",
        "06_Sensitivity",
        "07_Supplementary_Data",
        "08_Early_Protein_AA_Stat",
        "09_Tetrapeptide",
        "_cache",
    ):
        (RUN_DIR / sub).mkdir(parents=True, exist_ok=True)


def is_default_input() -> bool:
    try:
        return INPUT_FASTA.resolve() == DEFAULT_INPUT.resolve()
    except OSError:
        return False
