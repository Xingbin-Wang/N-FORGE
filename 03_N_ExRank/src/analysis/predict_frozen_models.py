#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Score a 35-feature table with the frozen N-ExRank V1 / V2 / V3 models.

This is an inference-only helper for Code IDs 03_03 (Model_Training: frozen-model loading)
and 03_04 (Consensus_Scoring). It loads the frozen artefacts shipped in ``models/`` and
delegates every computation to the package's own code:

* model input preparation: ``stages.s03_models`` (``prep_rf``, ``prep_cat``, ``prep_xgb``)
* raw predictions: ``stages.s04_score.predict_raw``
* percentiles / consensus: ``stages.s04_score.consensus_from_raw`` (within-batch) or
  ``stages.s04_score.consensus_from_reference`` (explicit reference population)

No feature formula, model parameter or scoring formula is re-implemented here and no
model is retrained.

Scoring scopes (they are not interchangeable)
---------------------------------------------
``--percentile-scope none`` (default)
    Raw predictions only: ``pred_RF_log2FC``, ``pred_CatBoost_log2FC``, ``pred_XGB_raw``.
    ``pred_XGB_raw`` is an unbounded ranking margin, not a log2FC prediction.
``--percentile-scope current-batch``
    Average-rank percentile inside the rows of the input table only. This is a
    within-batch percentile for this run; it is **not** a historical whole-library
    percentile and must not be reported as one.
``--percentile-scope reference-population``
    Percentile against an explicit ranking reference population supplied with
    ``--reference-features`` and scored by the same frozen models (empirical CDF). This is
    the only mode whose percentile has a stated reference population.

Usage
-----
    python src/analysis/predict_frozen_models.py --model-version v3 \
        --features features.csv --out predictions.csv

    python src/analysis/predict_frozen_models.py --model-version v2 \
        --features features.csv --percentile-scope reference-population \
        --reference-features reference_features.csv --out predictions.csv

    python src/analysis/predict_frozen_models.py --model-version v1 \
        --features features.csv --percentile-scope current-batch --out predictions.csv

Input contract
--------------
CSV with the 35 canonical features (names exactly as in ``src/config.py::FEATURES``).
Extra columns such as ``construct_id`` or ``peptide`` are kept in the output. Columns may
arrive in any order: they are checked by name and then reordered to the frozen feature
order before scoring. The three category columns are coerced to numeric (the package's
own preparation then codes them for each learner).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Optional

import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from xgboost import XGBRanker

_SRC = Path(__file__).resolve().parents[1]
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

import config as CFG  # noqa: E402
from stages import s03_models as M  # noqa: E402
from stages import s04_score as S  # noqa: E402

MODEL_SPECS = {
    "v1": {
        "label": "V1",
        "training_n": 177,
        "rounds": "Round 1",
        "files": {
            "RF": "v1/V1_RF.joblib",
            "CatBoost": "v1/V1_CatBoost.cbm",
            "XGBRanker": "v1/V1_XGBRanker.json",
        },
        "consensus_spec": None,
    },
    "v2": {
        "label": "V2",
        "training_n": 267,
        "rounds": "Round 1 + Round 2",
        "files": {
            "RF": "v2/V2_RF.joblib",
            "CatBoost": "v2/V2_CatBoost.cbm",
            "XGBRanker": "v2/V2_XGBRanker.json",
        },
        "consensus_spec": "v2/V2_Consensus_weights.json",
    },
    "v3": {
        "label": "V3",
        "training_n": 318,
        "rounds": "Round 1 + Round 2 + Round 3",
        "files": {
            "RF": "v3/V3_RF.joblib",
            "CatBoost": "v3/V3_CatBoost.cbm",
            "XGBRanker": "v3/V3_XGBRanker.json",
        },
        "consensus_spec": "v3/V3_Consensus.json",
        "feature_schema": "v3/V3_feature_schema.json",
    },
}

RAW_COLUMNS = ("pred_RF_log2FC", "pred_CatBoost_log2FC", "pred_XGB_raw")
PERCENTILE_COLUMNS = ("pct_RF", "pct_CatBoost", "pct_XGBRanker")
CONSENSUS_COLUMNS = ("Consensus", "rank_disagreement_sd")

SCOPE_NOTES = {
    "none": "raw predictions only; no percentile or consensus was computed",
    "current-batch": (
        "average-rank percentile inside the rows supplied on this run only. This is a "
        "within-batch percentile, NOT a historical whole-library percentile."
    ),
    "reference-population": (
        "percentile against the ranking reference population supplied with "
        "--reference-features and scored by the same frozen models (empirical CDF)."
    ),
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _as_estimator(obj):
    """Return the fitted RF estimator from the frozen container shapes.

    V1 and V2 store a dict with key ``pipeline``; V3 stores the fitted Pipeline itself;
    ``s03_models.load_bundle`` unwraps a ``{"model": ...}`` bundle if one is present.
    """
    if isinstance(obj, dict):
        for key in ("pipeline", "model"):
            if key in obj:
                return obj[key]
        raise ValueError("unrecognised RF container keys: %s" % sorted(obj))
    return obj


def _feature_names(model) -> Optional[list]:
    """Stored feature names of one fitted model (None if the object does not expose them)."""
    for attr in ("feature_names_in_", "feature_names_", "feature_name_"):
        val = getattr(model, attr, None)
        if val is not None:
            names = [str(x) for x in list(val)]
            if names:
                return names
    if hasattr(model, "get_booster"):
        try:
            names = [str(x) for x in list(model.get_booster().feature_names or [])]
            if names:
                return names
        except Exception:  # noqa: BLE001 - a model without a readable booster
            return None
    return None


def load_models(version: str, models_dir: Path) -> tuple:
    """Load the three frozen learners for one generation and verify their feature order."""
    spec = MODEL_SPECS[version]
    files = {k: models_dir / rel for k, rel in spec["files"].items()}
    missing = [str(p) for p in files.values() if not p.is_file()]
    if missing:
        raise SystemExit("frozen model file(s) missing:\n  " + "\n  ".join(missing))

    rf = _as_estimator(M.load_bundle(files["RF"])["model"])
    cat = CatBoostRegressor()
    cat.load_model(str(files["CatBoost"]))
    xgb = XGBRanker()
    xgb.load_model(str(files["XGBRanker"]))
    models = {"RF": rf, "CatBoost": cat, "XGBRanker": xgb}

    expected = list(CFG.FEATURES)
    for name, model in models.items():
        names = _feature_names(model)
        if names is None:
            raise SystemExit(
                "%s: the stored feature names could not be read; refusing to score blind" % name)
        if names != expected:
            missing_f = [c for c in expected if c not in names]
            extra_f = [c for c in names if c not in expected]
            raise SystemExit(
                "%s: stored feature order differs from the canonical 35 (missing=%s, extra=%s)"
                % (name, missing_f, extra_f))
        M.assert_feature_order(model, expected)

    extra_files = {}
    if spec.get("consensus_spec"):
        p = models_dir / spec["consensus_spec"]
        if p.is_file():
            extra_files[spec["consensus_spec"]] = _sha256(p)
    if spec.get("feature_schema"):
        p = models_dir / spec["feature_schema"]
        if p.is_file():
            extra_files[spec["feature_schema"]] = _sha256(p)

    meta = {
        "label": spec["label"],
        "training_n": spec["training_n"],
        "rounds": spec["rounds"],
        "model_files": {k: {"path": str(p), "sha256": _sha256(p)} for k, p in files.items()},
        "record_files": extra_files,
        "consensus_spec": spec.get("consensus_spec"),
    }
    return models, meta


def read_feature_table(path: Path) -> tuple:
    """Read and validate a 35-feature table; returns (frame, order_ok, extra_columns)."""
    if not path.is_file():
        raise SystemExit("feature table not found: %s" % path)
    df = pd.read_csv(path, encoding="utf-8-sig")
    if df.empty:
        raise SystemExit("feature table is empty: %s" % path)
    missing = [c for c in CFG.FEATURES if c not in df.columns]
    if missing:
        raise SystemExit(
            "feature table %s is missing %d canonical feature column(s): %s"
            % (path, len(missing), missing))
    present_order = [c for c in df.columns if c in CFG.FEATURES]
    order_ok = present_order == list(CFG.FEATURES)
    extra = [c for c in df.columns if c not in CFG.FEATURES]
    for c in CFG.CAT_FEATURES:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df, order_ok, extra


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Score a 35-feature table with the frozen N-ExRank V1/V2/V3 models")
    ap.add_argument("--model-version", required=True, choices=sorted(MODEL_SPECS))
    ap.add_argument("--features", required=True, help="CSV with the 35 canonical features")
    ap.add_argument("--out", required=True, help="output CSV (input columns + predictions)")
    ap.add_argument("--models-dir", default=str(CFG.MODEL_DIR),
                    help="directory holding v1/, v2/, v3/ (default: <package>/models)")
    ap.add_argument("--percentile-scope", default="none",
                    choices=["none", "current-batch", "reference-population"])
    ap.add_argument("--reference-features", default=None,
                    help="feature CSV of the ranking reference population "
                         "(required for --percentile-scope reference-population)")
    ap.add_argument("--meta-out", default=None,
                    help="metadata JSON (default: <out stem>.meta.json)")
    args = ap.parse_args()

    if args.percentile_scope == "reference-population" and not args.reference_features:
        ap.error("--percentile-scope reference-population requires --reference-features")
    if args.percentile_scope != "reference-population" and args.reference_features:
        ap.error("--reference-features is only valid with --percentile-scope reference-population")

    models_dir = Path(args.models_dir).expanduser().resolve()
    models, models_meta = load_models(args.model_version, models_dir)

    df, order_ok, extra = read_feature_table(Path(args.features))
    raw = S.predict_raw(models, df)

    out = df.copy()
    for col in RAW_COLUMNS:
        out[col] = raw[col].to_numpy()

    n_reference = 0
    reference_order_ok = None
    if args.percentile_scope == "current-batch":
        scored = S.consensus_from_raw(raw, scope=None)
        for col in PERCENTILE_COLUMNS + CONSENSUS_COLUMNS:
            out[col] = scored[col].to_numpy()
    elif args.percentile_scope == "reference-population":
        ref_df, reference_order_ok, _ref_extra = read_feature_table(
            Path(args.reference_features))
        n_reference = int(len(ref_df))
        ref_raw = S.predict_raw(models, ref_df)
        reference = {
            "RF": np.sort(ref_raw["pred_RF_log2FC"].to_numpy(dtype=float)),
            "CatBoost": np.sort(ref_raw["pred_CatBoost_log2FC"].to_numpy(dtype=float)),
            "XGBRanker": np.sort(ref_raw["pred_XGB_raw"].to_numpy(dtype=float)),
        }
        scored = S.consensus_from_reference(raw, reference)
        for col in PERCENTILE_COLUMNS + CONSENSUS_COLUMNS:
            out[col] = scored[col].to_numpy()

    out_path = Path(args.out).expanduser().resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_path, index=False, encoding="utf-8-sig")

    meta = {
        "package": "N-FORGE Supplementary Code v1.0",
        "model_version": models_meta["label"],
        "training_n": models_meta["training_n"],
        "training_rounds": models_meta["rounds"],
        "models_dir": str(models_dir),
        "model_files": models_meta["model_files"],
        "record_files": models_meta["record_files"],
        "consensus_spec_file": models_meta["consensus_spec"],
        "stored_feature_order": ("verified: the 35 stored names of RF, CatBoost and XGBRanker "
                                 "equal src/config.py::FEATURES"),
        "input_features": str(Path(args.features).expanduser().resolve()),
        "n_rows": int(len(df)),
        "input_column_order_matches_canonical": bool(order_ok),
        "extra_columns_kept": extra,
        "percentile_scope": args.percentile_scope,
        "scope_note": SCOPE_NOTES[args.percentile_scope],
        "reference_rows": n_reference,
        "reference_column_order_matches_canonical": reference_order_ok,
        "consensus_weights": {"RF": 1.0 / 3.0, "CatBoost": 1.0 / 3.0, "XGBRanker": 1.0 / 3.0},
        "output_columns_added": list(RAW_COLUMNS) + (
            list(PERCENTILE_COLUMNS + CONSENSUS_COLUMNS)
            if args.percentile_scope != "none" else []),
        "notes": [
            "pred_RF_log2FC and pred_CatBoost_log2FC are predicted log2FC values.",
            "pred_XGB_raw is an unbounded ranking margin, not a log2FC prediction.",
            "Percentile ranks are not comparable across scopes; see scope_note.",
        ],
        "retrained": False,
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    meta_path = (Path(args.meta_out).expanduser().resolve() if args.meta_out
                 else out_path.with_suffix(".meta.json"))
    meta_path.parent.mkdir(parents=True, exist_ok=True)
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    print("model version : %s (training n = %d; %s)"
          % (models_meta["label"], models_meta["training_n"], models_meta["rounds"]))
    print("rows scored   : %d" % len(df))
    print("percentile    : %s - %s" % (args.percentile_scope, SCOPE_NOTES[args.percentile_scope]))
    if args.percentile_scope == "reference-population":
        print("reference rows: %d" % n_reference)
    if not order_ok:
        print("note: input columns were reordered to the canonical 35-feature order")
    print("predictions   : %s" % out_path)
    print("metadata      : %s" % meta_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
