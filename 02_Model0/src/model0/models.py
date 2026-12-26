# -*- coding: utf-8 -*-
"""Model-0: frozen artifacts, historical hyper-parameters, and fold-level fitting.

Three distinct things live here and must never be conflated in text or code:

1. ``load_frozen()``         – load the artifacts that scored the Round 1 candidates
2. ``make_model()``          – the historical training recipe (needed to retrain from scratch;
                               the retrained model is NOT the frozen one and must not replace it)
3. ``run_strict_cv()``       – post-hoc, leak-free evaluation of the modelling *framework*

Frozen artifact facts (verified in Phase 1)
------------------------------------------
scaler : 38 columns (41 features - 3 categorical), fitted on all 3,084 natural genes
lasso  : LassoCV(cv=5, max_iter=5000); fitted alpha_ = 0.0265737; 17 of 41 coefficients non-zero
rf     : 300 trees, max_depth 8, min_samples_leaf 5, max_features 'sqrt', random_state 42
catboost: depth 6, lr 0.03, l2 5, 2000 iteration ceiling, od_wait 50; tree_count_ = 222
Loading these and re-predicting the 200 Round 1 designs reproduces the stored predictions to
5.0e-10 (scikit-learn 1.8.0 -> 1.9.0 drift included).
"""
from __future__ import annotations

import joblib
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor, Pool
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LassoCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

import config as CFG
from common.paths import locate_model
from features.features_model0 import CATEGORICAL, FEATURE_ORDER

FROZEN_FILES = {
    "scaler": "scaler_features.pkl",
    "lasso": "lasso_model-GM.pkl",
    "rf": "rf_model-GM.pkl",
    "catboost": "catboost_model-v2-GM.cbm",
}
MODELS = ("lasso", "rf", "catboost")


class ModelIntegrationError(RuntimeError):
    pass


# ------------------------------------------------------------------ frozen artifacts
def load_frozen(validate: bool = True) -> dict:
    """Load the four frozen artifacts and check feature-order compatibility."""
    scaler = joblib.load(locate_model(FROZEN_FILES["scaler"]))
    lasso = joblib.load(locate_model(FROZEN_FILES["lasso"]))
    rf = joblib.load(locate_model(FROZEN_FILES["rf"]))
    cat = CatBoostRegressor()
    cat.load_model(str(locate_model(FROZEN_FILES["catboost"])))

    if validate:
        sc_cols = list(getattr(scaler, "feature_names_in_", []))
        mdl_cols = list(getattr(lasso, "feature_names_in_", []))
        missing = [c for c in FEATURE_ORDER if c not in mdl_cols]
        if missing:
            raise ModelIntegrationError(
                "Frozen Lasso expects %d features but the feature module produces 41; "
                "missing: %s" % (len(mdl_cols), missing))
        if sorted(mdl_cols) != sorted(FEATURE_ORDER):
            raise ModelIntegrationError("Frozen model feature set does not match FEATURE_ORDER")
        if sc_cols and sorted(sc_cols) != sorted([c for c in FEATURE_ORDER if c not in CATEGORICAL]):
            raise ModelIntegrationError("Frozen scaler columns do not match the 38 numeric features")
    return {"scaler": scaler, "lasso": lasso, "rf": rf, "catboost": cat,
            "feature_order": list(lasso.feature_names_in_),
            "scaler_columns": list(getattr(scaler, "feature_names_in_", []))}


def predict_frozen(features: pd.DataFrame, bundle: dict | None = None) -> pd.DataFrame:
    """Predict with the frozen artifacts. ``features`` must contain the 41 columns."""
    b = bundle or load_frozen()
    order = b["feature_order"]
    missing = [c for c in order if c not in features.columns]
    if missing:
        raise ModelIntegrationError("input is missing model features: %s" % missing)

    X = features[order].copy()
    sc_cols = b["scaler_columns"]
    X[sc_cols] = b["scaler"].transform(X[sc_cols])

    cat_idx = [order.index(c) for c in CATEGORICAL]
    out = pd.DataFrame(index=features.index)
    out["pred_lasso"] = b["lasso"].predict(X)
    out["pred_rf"] = b["rf"].predict(X)
    out["pred_catboost"] = b["catboost"].predict(Pool(X, cat_features=cat_idx))
    return out


def frozen_artifact_report(bundle: dict) -> list[dict]:
    """Per-artifact identity and fitted parameters (for the Methods sheet / manifest)."""
    from common.paths import sha256
    b = bundle
    rows = []
    for name, fname in FROZEN_FILES.items():
        p = locate_model(fname)
        rows.append({"artifact": name, "file": fname, "size_bytes": p.stat().st_size,
                     "sha256": sha256(p)})
    lasso = b["lasso"]
    rows.append({"artifact": "lasso.alpha_", "file": "-", "size_bytes": None,
                 "sha256": None, "value": float(getattr(lasso, "alpha_", np.nan))})
    rows.append({"artifact": "lasso.n_nonzero", "file": "-", "size_bytes": None, "sha256": None,
                 "value": int(np.sum(np.abs(lasso.coef_) > 0))})
    rows.append({"artifact": "rf.n_estimators", "file": "-", "size_bytes": None, "sha256": None,
                 "value": int(b["rf"].n_estimators)})
    try:
        rows.append({"artifact": "catboost.tree_count_", "file": "-", "size_bytes": None,
                     "sha256": None, "value": int(b["catboost"].tree_count_)})
    except Exception:
        pass
    return rows


# ------------------------------------------------------------------ historical recipe
def make_model(name: str, seed: int):
    """The historical training recipe. NOT the frozen artifact."""
    if name == "lasso":
        return LassoCV(cv=CFG.CV_FOLDS, random_state=seed, max_iter=5000)
    if name == "rf":
        return RandomForestRegressor(n_estimators=300, max_depth=8, min_samples_leaf=5,
                                     max_features="sqrt", random_state=seed, n_jobs=CFG.RF_JOBS)
    if name == "catboost":
        return CatBoostRegressor(iterations=2000, depth=6, learning_rate=0.03, l2_leaf_reg=5,
                                 random_seed=seed, verbose=0, od_type="Iter", od_wait=50,
                                 thread_count=CFG.CAT_THREADS, allow_writing_files=False)
    raise ValueError(name)


def make_pipeline(name: str, seed: int):
    """Lasso with the scaler *inside* the CV loop (A2 check).

    Put the scaler in a Pipeline so that every internal alpha-selection fold scales using
    only its own training part. For rf / catboost the scaler is applied outside (their
    internal splitting does not use distances, so scaling placement is immaterial), and
    this function returns the bare estimator to keep the comparison honest.
    """
    if name == "lasso":
        return Pipeline([("scaler", StandardScaler()),
                         ("lasso", LassoCV(cv=CFG.CV_FOLDS, random_state=seed, max_iter=5000))])
    return make_model(name, seed)
