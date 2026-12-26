# -*- coding: utf-8 -*-
"""Central, platform-independent configuration for the Result 3 pipeline.

All paths are derived from this file's location, so the package runs from any
directory, drive, or operating system without editing source code.

Two data roots are supported because the frozen candidate libraries and their
feature tables are large and are distributed as a separate data package:

  RESULT3_DATA_ROOT      small/medium inputs (default: <package>/data)
  RESULT3_DATA_ROOT_BIG  frozen candidate-library inputs (default: <package>/data_big)

`common.paths.locate()` searches DATA_ROOT first, then DATA_ROOT_BIG, so a single
directory works if the user merges the two packages.

Environment overrides
---------------------
  RESULT3_RUN_DIR        output directory for this run (default outputs/run_<ts>)
  RESULT3_DATA_ROOT      small/medium input directory
  RESULT3_DATA_ROOT_BIG  large frozen-library directory
  RESULT3_MODEL_DIR      frozen model directory (default <package>/models)
  RESULT3_SEED           master seed for CV / bootstrap (default 30042 = historical base seed)
  RESULT3_N_BOOT         bootstrap resamples (default 10000 = paper value)
  RESULT3_N_PERM         label-permutation count (default 10000 = paper value)
  RESULT3_RNAFOLD        explicit path to the RNAfold executable
  RESULT3_ALLOW_TRAIN    "1" to allow retraining stages (default off)
  RESULT3_THREADS        worker threads for RF / CatBoost / XGBoost (default 1)

STATUS: release candidate. Scientific definitions are frozen; see docs/.
"""
from __future__ import annotations

import os
from datetime import datetime
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SRC_DIR.parent

DATA_DIR = Path(os.environ.get("RESULT3_DATA_ROOT", PROJECT_ROOT / "data")).expanduser().resolve()
DATA_DIR_BIG = Path(
    os.environ.get("RESULT3_DATA_ROOT_BIG", PROJECT_ROOT / "data_big")
).expanduser().resolve()
MODEL_DIR = Path(os.environ.get("RESULT3_MODEL_DIR", PROJECT_ROOT / "models")).expanduser().resolve()
REFERENCE_DIR = PROJECT_ROOT / "reference"
CONFIG_DIR = PROJECT_ROOT / "configs"
TESTS_DIR = PROJECT_ROOT / "tests"
EXPECTED_DIR = PROJECT_ROOT / "expected_results"
DEMO_DIR = PROJECT_ROOT / "demo"

_run_env = os.environ.get("RESULT3_RUN_DIR")
if _run_env:
    RUN_DIR = Path(_run_env).expanduser().resolve()
else:
    RUN_DIR = PROJECT_ROOT / "outputs" / ("run_" + datetime.now().strftime("%Y%m%d_%H%M%S"))

CACHE_DIR = RUN_DIR / "_cache"

SEED = int(os.environ.get("RESULT3_SEED", "30042"))
N_BOOT = int(os.environ.get("RESULT3_N_BOOT", "10000"))
N_PERM = int(os.environ.get("RESULT3_N_PERM", "10000"))
RNAFOLD_PATH = os.environ.get("RESULT3_RNAFOLD") or None
ALLOW_TRAIN = os.environ.get("RESULT3_ALLOW_TRAIN", "0") == "1"
THREADS = int(os.environ.get("RESULT3_THREADS", "1"))

# ---------------------------------------------------------------------------
# Frozen scientific definitions. Documented in docs/COMPUTATIONAL_METHODS_FACTS.md.
# These are historical protocol constants and must not change silently.
# ---------------------------------------------------------------------------

#: The 35 canonical features, in the frozen model order.
FEATURES = (
    "MFE_15nt",
    "MFE_30nt",
    "GC_15",
    "GC_30",
    "M_cleavage",
    "pos1_category",
    "pos1_charge",
    "pos1_hydro",
    "pos1_polarity",
    "pos2_category",
    "pos2_charge",
    "pos2_hydro",
    "pos2_polarity",
    "pos3_category",
    "pos3_charge",
    "pos3_hydro",
    "pos3_polarity",
    "seg5_7_total_charge",
    "seg5_7_mean_hydro",
    "seg5_7_polarity_ratio",
    "seg8_10_total_charge",
    "seg8_10_mean_hydro",
    "seg8_10_polarity_ratio",
    "global_total_charge",
    "global_mean_hydro",
    "global_polarity_ratio",
    "KR_rich",
    "DE_rich",
    "KxxD",
    "P_rich",
    "Hydro_stretch",
    "mean_codon_freq",
    "min_codon_freq",
    "low_freq_ratio_q25",
    "std_codon_freq",
)

#: The 8 features that depend on the nucleotide sequence. The other 27 depend on
#: the peptide only. This split is what makes the second-stage codon search cheap:
#: the 27 peptide features are invariant within a synonymous family.
DNA_FEATURES = (
    "MFE_15nt",
    "MFE_30nt",
    "GC_15",
    "GC_30",
    "mean_codon_freq",
    "min_codon_freq",
    "low_freq_ratio_q25",
    "std_codon_freq",
)
AA_FEATURES = tuple(f for f in FEATURES if f not in DNA_FEATURES)

CAT_FEATURES = ("pos1_category", "pos2_category", "pos3_category")
#: Legal category universe (1=positive, 2=negative, 3=hydrophobic, 4=polar, 5=special).
CATEGORY_VALUES = {"pos1_category": [1, 2, 3, 4, 5],
                   "pos2_category": [1, 2, 3, 4, 5],
                   "pos3_category": [1, 2, 3, 4, 5]}

TARGET = "log2FC"
BASE_COL = "Mean_FC"
STRONG_FC = 1.90                 # Strong = FC > 1.90 (strict)
PHENOTYPE_CUTS_FC = (0.80, 1.35, 1.90)   # Low / Neutral / Moderate / Strong bins
PHENOTYPE_LABELS = ("Low", "Neutral", "Moderate", "Strong")

PRIMARY_BUDGET = 0.20            # top 20% is the primary operating point
BUDGETS = (0.05, 0.10, 0.20, 0.30)

CV_FOLDS = 5
CV_REPEATS = 20
CV_BASE_SEED = 30042
CV_SEED_STEP = 97                # seed = CV_BASE_SEED + CV_SEED_STEP * (repeat + 1)
GROUP_HD = 1                     # Hamming-distance threshold for group merging

CONSENSUS_WEIGHTS = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)   # RF : CatBoost : XGBRanker, equal, not optimised
MODEL_COMPONENTS = ("RF", "CatBoost", "XGBRanker")

RF_PARAMS = {
    "bootstrap": True,
    "max_depth": None,
    "max_features": "sqrt",
    "max_samples": 0.7,
    "min_samples_leaf": 5,
    "min_samples_split": 4,
    "n_estimators": 1000,
}

CAT_PARAMS = {
    "loss_function": "RMSE",
    "eval_metric": "RMSE",
    "iterations": 770,
    "learning_rate": 0.03,
    "depth": 3,
    "l2_leaf_reg": 20.0,
    "random_strength": 8.0,
    "rsm": 0.6,
    "grow_policy": "SymmetricTree",
    "verbose": False,
    "allow_writing_files": False,
}

#: CatBoost continuous sample weight = clip(2 ** log2FC, 0.5, 3.0) = clip(Mean_FC, 0.5, 3.0).
CAT_WEIGHT_CLIP = (0.5, 3.0)
#: Random forest is UNWEIGHTED in the historical production model (weight_name = Weight_NoWeight).
RF_SAMPLE_WEIGHT = "none"

XGB_PARAMS = {
    "max_depth": 3,
    "learning_rate": 0.05552167404287532,
    "n_estimators": 459,
    "min_child_weight": 2.9406401971419327,
    "subsample": 0.9968095560515421,
    "colsample_bytree": 0.8466506091194232,
    "reg_lambda": 0.24602194368459523,
    "reg_alpha": 0.9948565886769862,
    "gamma": 0.2290376895797026,
    "objective": "rank:pairwise",
}
#: Ordered (high_bin, low_bin, n_pairs). One query group per pair, high label 1, low label 0.
PAIR_TARGETS = (
    ("Strong", "Low", 1200),
    ("Strong", "Neutral", 900),
    ("Strong", "Moderate", 450),
    ("Moderate", "Low", 300),
    ("Neutral", "Low", 150),
)

CODON_Q25 = 7.6                  # pichia codon-usage 25th percentile over all 64 codons
HOMOPOLYMER_MAX = 5              # Round 2 synthesis constraint (Round 3 does not apply it)

STAGE_DIRS = (
    "01_Data",
    "02_Features",
    "03_Models",
    "04_Score",
    "05_Library",
    "06_Codon",
    "07_Select",
    "08_InternalEval",
    "09_Prospective",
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


def cv_seed(repeat: int) -> int:
    """Historical CV seed rule: 30042 + 97 * (repeat + 1)."""
    return CV_BASE_SEED + CV_SEED_STEP * (int(repeat) + 1)
