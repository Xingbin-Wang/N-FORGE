# -*- coding: utf-8 -*-
"""Single configuration entry point for Result 4 formal code.

Two external roots, both supplied by the user and never defaulted:

  RESULT4_DATA_ROOT    protected construct-level inputs  (required for --mode paper)
  RESULT4_V3_ARCHIVE   frozen V3 model package           (required for the SHAP stage)
  RESULT4_SHAP_ARCHIVE archived three-model SHAP tables   (optional, for verification)

Paths are resolved with pathlib only. Nothing under src/ contains an absolute
path or a user name; tests/unit/test_portability.py enforces that.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import yaml

PKG_ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = PKG_ROOT / "config"
REFERENCE_DIR = PKG_ROOT / "reference"
MODELS_DIR = PKG_ROOT / "models"
OUTPUTS_DIR = PKG_ROOT / "outputs"
EXPECTED_DIR = PKG_ROOT / "expected_results"
SCRIPTS_DIR = PKG_ROOT / "scripts"


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def data_root() -> Path:
    """Root of the protected research data. Deliberately has no default: a silent
    fallback to a bundled copy would mix public code with protected assets."""
    env = os.environ.get("RESULT4_DATA_ROOT")
    if not env:
        raise RuntimeError(
            "RESULT4_DATA_ROOT is not set.\n"
            "Set it to the directory holding the protected Result 4 inputs:\n"
            "  Round1_final_measured.csv, Round2_final_measured.csv,\n"
            "  Round3_final_51_measured.csv, V3_FEATURE_MATRIX_318.csv,\n"
            "  GROUP_ASSIGNMENTS_318.csv, V3_MASTER_TABLE_318.csv\n"
            "This package ships no research data: see data/README.md."
        )
    p = Path(env).expanduser().resolve()
    if not p.is_dir():
        raise RuntimeError("RESULT4_DATA_ROOT does not exist: %s" % p)
    return p


def v3_archive(required: bool = True):
    env = os.environ.get("RESULT4_V3_ARCHIVE")
    if not env:
        if required:
            raise RuntimeError(
                "RESULT4_V3_ARCHIVE is not set.\n"
                "The SHAP stage needs the frozen V3 model package (canonical trainer,\n"
                "frozen config, stored CV splits, archived OOF predictions).\n"
                "Set RESULT4_V3_ARCHIVE to that directory, or pass --skip-shap.\n"
                "An approximate retrain is never substituted: it would not be the\n"
                "canonical out-of-fold SHAP and must not be reported as such."
            )
        return None
    p = Path(env).expanduser().resolve()
    if not p.is_dir():
        raise RuntimeError("RESULT4_V3_ARCHIVE does not exist: %s" % p)
    return p


def shap_source_dir(required: bool = False):
    """Archive of the three-model SHAP tables, used for cross-checking."""
    env = os.environ.get("RESULT4_SHAP_ARCHIVE")
    if not env:
        if required:
            raise RuntimeError(
                "RESULT4_SHAP_ARCHIVE is not set. It must point at the directory "
                "holding the archived OOF SHAP tables:\n"
                "  RF_OOF_SHAP_RANKING_FINAL.csv, CatBoost_OOF_SHAP_RANKING_FINAL.csv,\n"
                "  XGBRanker_OOF_SHAP_RANKING_FINAL.csv,\n"
                "  Fig4C_RF_OOF_SHAP_LONG.csv, Fig4C_CATBOOST_OOF_SHAP_LONG.csv,\n"
                "  Fig4C_XGB_FINAL_SHAP_LONG.csv")
        return None
    p = Path(env).expanduser().resolve()
    if not p.is_dir():
        raise RuntimeError("RESULT4_SHAP_ARCHIVE does not exist: %s" % p)
    return p


def load_config(name: str = "canonical") -> dict:
    """Load config/<name>.yaml; a .json sibling is still accepted for old runs."""
    for ext in ("yaml", "yml", "json"):
        path = CONFIG_DIR / ("%s.%s" % (name, ext))
        if path.exists():
            with open(path, encoding="utf-8") as f:
                cfg = yaml.safe_load(f) if ext != "json" else json.load(f)
            cfg["_config_path"] = str(path)
            cfg["_config_name"] = name
            cfg["_config_sha256"] = sha256(path)
            return cfg
    raise FileNotFoundError("no configuration named %r in %s" % (name, CONFIG_DIR))


def make_run_dir(mode: str, run_id: str) -> Path:
    d = OUTPUTS_DIR / ("%s_%s" % (mode, run_id))
    d.mkdir(parents=True, exist_ok=False)   # refuse to reuse a run directory
    return d
