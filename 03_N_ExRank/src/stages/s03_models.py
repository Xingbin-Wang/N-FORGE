# -*- coding: utf-8 -*-
"""Module 3 — the three task-specific learners and their supervision signals.

The three learners share the 35 features and the ``log2FC`` outcome but **not** the
supervision mechanism. This is the single most misread part of the pipeline, so the
differences are stated once here and enforced by separate constructors:

===========  ==========================  ==========================================
learner      supervision                 output
===========  ==========================  ==========================================
RF           continuous log2FC regression  predicted log2FC
             **UNWEIGHTED** (production
             weight mode = Weight_NoWeight)
CatBoost     continuous log2FC regression  predicted log2FC
             sample weight
             ``clip(2**log2FC, 0.5, 3.0)``
XGBRanker    pairwise preference           unbounded ranking score
             4-tier phenotype bins,       (must be converted to a percentile before
             quota-sampled pairs,          it can be pooled into the consensus; it is
             ``rank:pairwise``             NOT a log2FC prediction)
===========  ==========================  ==========================================

History note (do not repeat the earlier mistake): the RF *selection* stage did compare
four weight modes (NoWeight / FCContinuous / RankPercentile / TopEnriched) on n = 177.
The mode that won and was frozen into the production artifact is **NoWeight**; all 21
byte-identical copies of the production bundle record ``weight_name = Weight_NoWeight``.
Only CatBoost carries continuous weights. A third, unrelated "weight" is the equal
1:1:1 consensus fusion, which has nothing to do with training weights.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import joblib
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OrdinalEncoder
from xgboost import XGBRanker

import config as CFG
from common import validation


# --------------------------------------------------------------------------- factories
def rf_model(params: Optional[dict] = None, seed: int = CFG.SEED) -> Pipeline:
    """RF pipeline: median impute + ordinal-encode categories + forest. No scaler, no one-hot."""
    p = dict(params or CFG.RF_PARAMS)
    num_cols = [c for c in CFG.FEATURES if c not in CFG.CAT_FEATURES]
    pre = ColumnTransformer(
        [
            ("num", SimpleImputer(strategy="median"), num_cols),
            ("cat", Pipeline([
                ("imp", SimpleImputer(strategy="most_frequent")),
                ("enc", OrdinalEncoder(handle_unknown="use_encoded_value", unknown_value=-1)),
            ]), list(CFG.CAT_FEATURES)),
        ],
        remainder="drop",
    )
    p["random_state"] = seed
    p["n_jobs"] = CFG.THREADS if CFG.THREADS > 1 else 1
    return Pipeline([("pre", pre), ("model", RandomForestRegressor(**p))])


def cat_model(params: Optional[dict] = None, seed: int = CFG.SEED) -> CatBoostRegressor:
    p = {k: v for k, v in dict(params or CFG.CAT_PARAMS).items() if k != "sample_weight_mode"}
    p["random_seed"] = seed
    p["thread_count"] = CFG.THREADS
    return CatBoostRegressor(**p)


def prep_cat(df: pd.DataFrame) -> pd.DataFrame:
    """CatBoost input: 35 columns in order, the three category columns as strings."""
    x = df.loc[:, list(CFG.FEATURES)].copy()
    for c in CFG.CAT_FEATURES:
        x[c] = pd.to_numeric(x[c], errors="coerce").fillna(-1).astype(int).astype(str)
    return x


def prep_xgb(df: pd.DataFrame) -> pd.DataFrame:
    """XGBoost input: category columns as pandas ``categorical`` with the frozen universe."""
    x = df.loc[:, list(CFG.FEATURES)].copy()
    for c in CFG.CAT_FEATURES:
        vals = pd.to_numeric(x[c], errors="coerce")
        x[c] = pd.Categorical(vals.astype("Int64"), categories=CFG.CATEGORY_VALUES[c])
    return x


def prep_rf(df: pd.DataFrame) -> pd.DataFrame:
    """RF input: numeric columns numeric, category columns numeric-coded (pipeline encodes)."""
    x = df.loc[:, list(CFG.FEATURES)].copy()
    for c in CFG.CAT_FEATURES:
        x[c] = pd.to_numeric(x[c], errors="coerce")
    return x


# --------------------------------------------------------------------------- weights
def catboost_weights(log2fc: Sequence[float]) -> np.ndarray:
    """``clip(2**log2FC, 0.5, 3.0)`` == ``clip(Mean_FC, 0.5, 3.0)``.

    Computed from the **training-fold** labels only; the validation fold never
    contributes a weight, so no label information leaks across the split.
    """
    w = np.power(2.0, np.asarray(log2fc, dtype=float))
    lo, hi = CFG.CAT_WEIGHT_CLIP
    return np.clip(w, lo, hi).astype(float)


# --------------------------------------------------------------------------- XGB pairing
def sample_pairs(df: pd.DataFrame, targets: Sequence[Tuple[str, str, int]],
                 rng: np.random.Generator, log2fc_col: str = CFG.TARGET) -> Tuple[List[Tuple[int, int, str]], pd.DataFrame]:
    """Quota-sampled (high, low) index pairs, one pair per phenotype contrast.

    Each pair becomes one query group of two rows with labels 1 and 0. Sampling is
    without replacement when enough unique pairs exist, with replacement otherwise;
    the audit frame records which happened so the reader can see the effective sample.
    """
    cats = validation.phenotype_class(df[log2fc_col].to_numpy()).astype(str)
    pairs: List[Tuple[int, int, str]] = []
    audit: List[dict] = []
    for hi, lo, target in targets:
        hi_idx = np.flatnonzero(cats == hi)
        lo_idx = np.flatnonzero(cats == lo)
        possible = [(int(a), int(b)) for a in hi_idx for b in lo_idx]
        uniq = len(possible)
        key = "%s>%s" % (hi, lo)
        if uniq == 0:
            raise validation.ValidationError(
                "no candidate pairs for %s: the training fold has no %s or no %s construct. "
                "Pair quotas require all four phenotype bins in every training fold." % (key, hi, lo))
        if uniq >= target:
            sel = rng.choice(uniq, size=target, replace=False)
            chosen = [possible[int(i)] for i in sel]
            repeats = 0
        else:
            chosen = list(possible)
            extra = target - uniq
            chosen += [possible[int(i)] for i in rng.choice(uniq, size=extra, replace=True)]
            repeats = extra
        pairs.extend([(a, b, key) for a, b in chosen])
        audit.append({"pair_type": key, "target": target, "available_unique": uniq,
                      "used_unique": min(uniq, target), "repeat_fill": repeats})
    rng.shuffle(pairs)
    return pairs, pd.DataFrame(audit)


def build_pair_dataset(df: pd.DataFrame, targets: Sequence[Tuple[str, str, int]] = CFG.PAIR_TARGETS,
                       seed: int = CFG.SEED) -> Tuple[pd.DataFrame, np.ndarray, np.ndarray, pd.DataFrame]:
    """Return (X_pair, y_pair, qid, audit). Two rows per query group; labels 1 then 0."""
    rng = np.random.default_rng(seed)
    pairs, audit = sample_pairs(df, targets, rng)
    idx: List[int] = []
    labels: List[float] = []
    qid: List[int] = []
    for qi, (a, b, _key) in enumerate(pairs):
        idx.extend([a, b])
        labels.extend([1.0, 0.0])
        qid.extend([qi, qi])
    x = prep_xgb(df.iloc[idx].reset_index(drop=True))
    return x, np.asarray(labels, dtype=float), np.asarray(qid, dtype=int), audit


# --------------------------------------------------------------------------- training
def train_rf(train_df: pd.DataFrame, seed: int = CFG.SEED,
             sample_weight: Optional[Sequence[float]] = None) -> Pipeline:
    """Fit the production RF.

    ``sample_weight`` defaults to None. Passing weights is allowed for experiments but
    is NOT the historical production configuration and must be labelled as a variant.
    """
    model = rf_model(CFG.RF_PARAMS, seed)
    x = prep_rf(train_df)
    y = train_df[CFG.TARGET].to_numpy(dtype=float)
    if sample_weight is None:
        model.fit(x, y)
    else:
        model.fit(x, y, model__sample_weight=np.asarray(sample_weight, dtype=float))
    return model


def train_catboost(train_df: pd.DataFrame, seed: int = CFG.SEED,
                   weighted: bool = True,
                   params: Optional[dict] = None) -> CatBoostRegressor:
    """Fit CatBoost. ``weighted=True`` is the historical production configuration.

    ``params`` exists only so a caller can reduce ``iterations`` for a fast demo; it must
    be logged by that caller. Production code leaves it as ``None`` (frozen parameters).
    """
    model = cat_model(params or CFG.CAT_PARAMS, seed)
    x = prep_cat(train_df)
    y = train_df[CFG.TARGET].to_numpy(dtype=float)
    w = catboost_weights(y) if weighted else None
    model.fit(x, y, cat_features=list(CFG.CAT_FEATURES), sample_weight=w, verbose=False)
    return model


def train_xgbr(train_df: pd.DataFrame, seed: int = CFG.SEED,
               targets: Sequence[Tuple[str, str, int]] = CFG.PAIR_TARGETS) -> Tuple[XGBRanker, pd.DataFrame]:
    """Fit the production XGBRanker on D_strong_biased pairs."""
    x_pair, y_pair, qid, audit = build_pair_dataset(train_df, targets, seed)
    params = dict(CFG.XGB_PARAMS)
    params.pop("pair_targets", None)
    params.update({"random_state": seed, "enable_categorical": True,
                   "max_cat_to_onehot": 1, "tree_method": "hist", "n_jobs": CFG.THREADS})
    model = XGBRanker(**params)
    model.fit(x_pair, y_pair, qid=qid, verbose=False)
    return model, audit


# --------------------------------------------------------------------------- persistence
def save_bundle(path: Path, model, meta: dict) -> Path:
    """Save a model plus its metadata as one joblib bundle (RF) or native format."""
    path.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump({"model": model, "meta": meta}, path)
    return path


def load_bundle(path: Path) -> dict:
    obj = joblib.load(path)
    if isinstance(obj, dict) and "model" in obj:
        return obj
    return {"model": obj, "meta": {}}


def assert_feature_order(model, expected: Sequence[str] = CFG.FEATURES) -> None:
    """Refuse a frozen model whose feature order differs from this package's order."""
    names = None
    for attr in ("feature_names_in_", "feature_name_"):
        if hasattr(model, attr):
            names = list(getattr(model, attr))
            break
    if names is None and hasattr(model, "get_booster"):
        try:
            names = list(model.get_booster().feature_names or [])
        except Exception:
            names = None
    if names and list(names) != list(expected):
        missing = [c for c in expected if c not in names]
        extra = [c for c in names if c not in expected]
        raise validation.ValidationError(
            "frozen model feature order differs from the package: missing=%s extra=%s" % (missing, extra))
