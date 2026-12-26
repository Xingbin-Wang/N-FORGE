# -*- coding: utf-8 -*-
"""Central, platform-independent configuration for the Result 2 pipeline.

All paths are derived from this file's location, so the package runs from any
directory, drive, or operating system without editing source code.

Two data roots are supported, because the frozen million-candidate libraries and
their feature tables are large and are distributed as a separate data package:

  RESULT2_DATA_ROOT      small/medium inputs (default: <package>/data)
  RESULT2_DATA_ROOT_BIG  frozen million-library inputs (default: <package>/data_big)

`common.paths.locate()` searches DATA_ROOT first, then DATA_ROOT_BIG, so a single
directory works if the user merges the two packages.

Environment overrides (used by run_all.py and the test-suite)
-------------------------------------------------------------
  RESULT2_RUN_DIR        output directory for this run (default outputs/run_<ts>)
  RESULT2_DATA_ROOT      small/medium input directory
  RESULT2_DATA_ROOT_BIG  large frozen-library directory
  RESULT2_MODEL_DIR      frozen model directory (default <package>/models)
  RESULT2_SEED           master seed for CV / bootstrap (default 20261126)
  RESULT2_N_PERM         label-permutation count (default 100 = paper value)
  RESULT2_N_BOOT         bootstrap resamples (default 5000 = paper value)
  RESULT2_RNAFOLD        explicit path to the RNAfold executable
  RESULT2_ALLOW_TRAIN    "1" to allow the historical retraining stage (default off)
"""
from __future__ import annotations

import os
from datetime import datetime
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SRC_DIR.parent

DATA_DIR = Path(os.environ.get("RESULT2_DATA_ROOT", PROJECT_ROOT / "data")).expanduser().resolve()
DATA_DIR_BIG = Path(os.environ.get("RESULT2_DATA_ROOT_BIG", PROJECT_ROOT / "data_big")).expanduser().resolve()
MODEL_DIR = Path(os.environ.get("RESULT2_MODEL_DIR", PROJECT_ROOT / "models")).expanduser().resolve()
TESTS_DIR = PROJECT_ROOT / "tests"
EXPECTED_DIR = PROJECT_ROOT / "expected_results"

_run_env = os.environ.get("RESULT2_RUN_DIR")
if _run_env:
    RUN_DIR = Path(_run_env).expanduser().resolve()
else:
    RUN_DIR = PROJECT_ROOT / "outputs" / ("run_" + datetime.now().strftime("%Y%m%d_%H%M%S"))

CACHE_DIR = RUN_DIR / "_cache"

SEED = int(os.environ.get("RESULT2_SEED", "20261126"))
N_PERM = int(os.environ.get("RESULT2_N_PERM", "100"))
N_BOOT = int(os.environ.get("RESULT2_N_BOOT", "5000"))
RNAFOLD_PATH = os.environ.get("RESULT2_RNAFOLD") or None
ALLOW_TRAIN = os.environ.get("RESULT2_ALLOW_TRAIN", "0") == "1"

# ---------------------------------------------------------------- fixed analysis constants
# Historical protocol constants. Documented in Methods.md; do not change silently.
CV_FOLDS = 5
CV_REPEATS = 5
CV_SEEDS = (101, 202, 303, 404, 505)          # historical strict-CV seeds
CAT_FEATURES = ("pos1_category", "pos2_category", "pos3_category")
TARGET = "TE_residual"
INTERSECTION_Q = 0.01                          # 1% high / low intersections
CLUSTER_SEED = 42                              # historical KMeans seed
# CatBoost worker threads. A runtime setting only: it changes floating-point summation order
# in histogram construction, so predictions may differ in the last ~1e-6, but no conclusion.
# Default 1: with more threads the CatBoost thread pool stalled inside nested subprocesses on
# the verification machine (43 threads, 1 runnable). Single-threaded is slower per fit but stable.
CAT_THREADS = int(os.environ.get("RESULT2_CAT_THREADS", "1"))
# Random-forest workers. Fixed rather than -1: spawning one worker per core for 25 fits leaves
# stale loky workers on some Windows setups and can stall the following stage.
RF_JOBS = int(os.environ.get("RESULT2_RF_JOBS", "4"))
HAMMING_MIN = 3                                # historical diversity constraint

STAGE_DIRS = (
    "01_TE",
    "02_Features",
    "03_Model0",
    "04_StrictCV",
    "05_Permutation",
    "06_Deciles",
    "07_Library",
    "08_Selection",
    "09_Transfer",
    "10_Round1",
    "11_Provenance",
    "12_Tables",
    "_cache",
)


def ensure_run_dirs() -> None:
    """Create the per-run output skeleton exactly once."""
    for sub in STAGE_DIRS:
        (RUN_DIR / sub).mkdir(parents=True, exist_ok=True)


def stage_dir(name: str) -> Path:
    p = RUN_DIR / name
    p.mkdir(parents=True, exist_ok=True)
    return p
