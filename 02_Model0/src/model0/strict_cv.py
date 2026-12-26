# -*- coding: utf-8 -*-
"""Leak-free cross-validation of the Model-0 framework (post-hoc evaluation).

Protocol (fixed before any number was computed)
-----------------------------------------------
outer      : KFold(5, shuffle=True), 5 repeats, seeds 101/202/303/404/505
all models : share the outer folds
inner      : StandardScaler fitted on the outer training fold only
             LassoCV(5) alpha selected on the outer training fold only.
             IMPORTANT: the StandardScaler is fitted before LassoCV selects alpha; it is
             NOT inside LassoCV's own internal CV loop. This is an outer-fold-only
             implementation, not a fully nested inner-preprocessing pipeline. The outer
             test fold never participates in scaling or alpha selection.
             CatBoost early stopping on a 20% split *inside* the outer training fold
             (train 80% / early-stop 20%); the outer test fold is never used for fitting
test fold  : prediction and scoring only

Reported correlation units are deliberately separate (see ``common.stats``):
  fold_correlation    – mean of the 25 per-fold correlations (legacy/traceability)
  per_repeat_oof      – primary paper unit: one correlation per repeat on the full OOF vector
  consensus_oof       – average predictions across repeats, then one correlation
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd
from catboost import Pool
from sklearn.model_selection import GroupKFold, KFold, train_test_split
from sklearn.preprocessing import StandardScaler

import config as CFG
from common import stats as S
from common.stats import full_metrics
from features.features_model0 import CATEGORICAL
from model0.models import make_model, make_pipeline


def _scale(Xtr: pd.DataFrame, Xva: pd.DataFrame, ref: pd.DataFrame | None):
    num = [c for c in Xtr.columns if c not in CATEGORICAL]
    sc = StandardScaler().fit(ref[num] if ref is not None else Xtr[num])
    Xtr = Xtr.copy()
    Xva = Xva.copy()
    Xtr[num] = sc.transform(Xtr[num])
    Xva[num] = sc.transform(Xva[num])
    return Xtr, Xva


def evaluate(df: pd.DataFrame, features: list[str], target: str, name: str,
             n_repeats: int = CFG.CV_REPEATS, seeds=CFG.CV_SEEDS, cfg: str = "strict",
             groups=None, pipeline_lasso: bool = False, log=print) -> dict:
    """Run n_repeats × 5-fold CV. Returns summary, per-fold table and prediction matrix."""
    y = df[target].values.astype(float)
    preds = np.full((n_repeats, len(df)), np.nan)
    rows, t0 = [], time.time()

    for r in range(n_repeats):
        seed = seeds[r % len(seeds)]
        splitter = KFold(CFG.CV_FOLDS, shuffle=True, random_state=seed) if groups is None \
            else GroupKFold(CFG.CV_FOLDS)
        for f, (tr, va) in enumerate(splitter.split(df, y, groups)):
            Xtr_raw = df.iloc[tr][features]
            Xva_raw = df.iloc[va][features]

            if pipeline_lasso and name == "lasso":
                # Limited implementation comparison only: sklearn's Pipeline fits the
                # scaler once on Xtr_raw, then LassoCV runs its internal alpha CV on the
                # already-scaled matrix. It also scales all 38 numeric columns, whereas
                # the frozen historical scaler covers 35 varying numeric columns (3
                # constant columns are excluded). Therefore this is NOT a clean
                # 'inner preprocessing placement' control and must not be described as
                # such. The primary OOF numbers come from the else-branch (LassoCV on an
                # outer-fold-fitted scaler, unchanged from the frozen release).
                mdl = make_pipeline("lasso", seed)
                mdl.fit(Xtr_raw, y[tr])
                p = mdl.predict(Xva_raw)
                best_iter = None
            else:
                ref = df[features] if cfg == "global" else None
                Xtr, Xva = _scale(Xtr_raw, Xva_raw, ref)
                if name == "catboost":
                    ci = [features.index(c) for c in CATEGORICAL]
                    if cfg == "valstop":
                        fit_pool = Pool(Xtr, y[tr], cat_features=ci)
                        ev = Pool(Xva, y[va], cat_features=ci)
                        early = True
                    elif cfg == "noearly":
                        fit_pool = Pool(Xtr, y[tr], cat_features=ci)
                        ev, early = None, False
                    else:
                        Xa, Xb, ya, yb = train_test_split(Xtr, y[tr], test_size=0.2,
                                                          random_state=seed)
                        fit_pool = Pool(Xa, ya, cat_features=ci)
                        ev, early = Pool(Xb, yb, cat_features=ci), True
                    mdl = make_model("catboost", seed)
                    if not early:
                        mdl.set_params(od_type="IncToDec")
                    mdl.fit(fit_pool, eval_set=ev)
                    p = mdl.predict(Pool(Xva, cat_features=ci))
                    best_iter = int(mdl.get_best_iteration() or 0)
                else:
                    mdl = make_model(name, seed)
                    mdl.fit(Xtr, y[tr])
                    p = mdl.predict(Xva)
                    best_iter = None

            preds[r, va] = p
            m = full_metrics(y[va], p)
            m.update({"model": name, "repeat": r + 1, "seed": seed, "fold": f,
                      "n_val": int(len(va)), "best_iter": best_iter, "cfg": cfg})
            rows.append(m)
            log("      %-8s rep%d fold%d (%.0fs)" % (name, r + 1, f, time.time() - t0))

    fold_df = pd.DataFrame(rows)
    summary = {"model": name, "cfg": cfg, "n_repeats": n_repeats, "n_folds": CFG.CV_FOLDS,
               "seconds": round(time.time() - t0, 1)}
    summary.update(S.per_repeat_oof(y, preds))
    summary.pop("consensus_prediction", None)
    summary.update(S.consensus_oof(y, preds))
    summary.update({"fold_spearman_mean": float(fold_df.spearman.mean()),
                    "fold_spearman_sd": float(fold_df.spearman.std(ddof=1)),
                    "fold_r2_mean": float(fold_df.r2.mean())})
    summary["spearman"] = summary["per_repeat_spearman_mean"]
    summary["pearson"] = summary["per_repeat_pearson_mean"]
    summary["rmse"] = float(fold_df.rmse.mean())
    summary["mae"] = float(fold_df.mae.mean())
    summary["best_iter_median"] = (float(fold_df.best_iter.median())
                                   if fold_df.best_iter.notna().any() else None)
    return {"summary": summary, "folds": fold_df, "preds": preds}
