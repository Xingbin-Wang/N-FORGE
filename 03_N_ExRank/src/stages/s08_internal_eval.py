# -*- coding: utf-8 -*-
"""Module 8 — internal model evaluation by repeated sequence-aware grouped CV.

Protocol (frozen)
-----------------
* ``StratifiedGroupKFold``, **5 folds x 20 repeats**.
* ``seed = 30042 + 97 * (repeat + 1)``; per-fold model seed = ``seed + fold``.
* Groups come from :func:`common.grouping.build_groups` with ``hd = 1``
  (identical peptide OR shared Evolution parent OR Hamming <= 1).
* All preprocessing, sample weights and pair construction are fitted **inside the
  training fold only**. The validation fold supplies nothing but the prediction slot.
* Metrics are computed on the **complete out-of-fold population of one repeat**, then
  summarised across the 20 repeats. They are never averaged per fold first — the
  historical implementation pooled the fold predictions and then scored.

What the numbers mean
---------------------
These are internal, non-nested estimates. Hyper-parameters and weight modes were chosen
on the same Round-1 observations that the evaluation scores, so the values carry an
unquantified optimistic bias. They support the statement "the framework retains ranking
utility at each accumulated-data state"; they do **not** support "V3 > V2 > V1" or any
monotone-improvement claim, because the training populations, phenotype distributions and
Strong prevalences all differ.
"""
from __future__ import annotations

from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

import config as CFG
from common import grouping, stats, validation
from stages import s03_models as M


def pooled_percentile(pred: np.ndarray, repeat_ids: np.ndarray) -> np.ndarray:
    """Within-repeat average-rank percentile of a raw prediction.

    Pooling the folds of one repeat before ranking is what makes the four model outputs
    comparable inside that repeat; it is the convention the frozen evaluation used.
    """
    out = np.full(len(pred), np.nan, dtype=float)
    for r in np.unique(repeat_ids):
        mask = repeat_ids == r
        out[mask] = stats.average_rank_percentile(pred[mask], ascending=True)
    return out


def run_grouped_cv(df: pd.DataFrame, model_names: Sequence[str] = CFG.MODEL_COMPONENTS,
                   n_splits: int = CFG.CV_FOLDS, n_repeats: int = CFG.CV_REPEATS,
                   budget: float = CFG.PRIMARY_BUDGET,
                   components: Sequence[str] = CFG.MODEL_COMPONENTS,
                   verbose: bool = True,
                   cat_params: Optional[dict] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Run the frozen grouped CV and return (repeat-level metrics, OOF predictions).

    ``df`` must contain ``construct_id``, ``peptide``, ``log2FC``, ``Mean_FC`` and the
    35 feature columns.

    ``cat_params`` exists only for the interactive demo (fewer boosting iterations). A
    paper/full run leaves it as ``None`` so the frozen 770 iterations are used.
    """
    validation.require_columns(df, ["construct_id", "peptide", "log2FC", "Mean_FC"] + list(CFG.FEATURES))
    d = df.reset_index(drop=True).copy()
    groups = grouping.build_groups(d["peptide"].tolist(), d["construct_id"].tolist(), hd=CFG.GROUP_HD)
    d["_group"] = groups
    # Stratification label: the four-tier phenotype class, never the continuous outcome.
    # StratifiedGroupKFold needs a discrete y; the frozen protocol used `Category`.
    strata = validation.phenotype_class(d["log2FC"].to_numpy()).astype(str)

    counts = pd.Series(strata).value_counts()
    if len(counts) < 2 or int(counts.min()) < n_splits:
        raise ValueError(
            "stratification impossible: the four phenotype bins have counts %s and %d folds are "
            "requested. Every bin needs at least `n_splits` constructs (historically the V1 table "
            "has 18 Strong / 49 Neutral / 43 Moderate / 67 Low). Reduce n_splits or fix the table."
            % (counts.to_dict(), n_splits))

    oof_frames: List[pd.DataFrame] = []
    repeat_rows: List[dict] = []

    for rep in range(n_repeats):
        seed = CFG.cv_seed(rep)
        skf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        preds = {name: np.full(len(d), np.nan) for name in components}

        for fold, (tr, te) in enumerate(skf.split(d, strata, groups)):
            grouping.assert_no_group_leak(tr, te, groups)
            tr_df = d.iloc[tr]
            te_df = d.iloc[te]
            fseed = seed + fold

            if "RF" in components:
                rf = M.train_rf(tr_df, fseed)                       # unweighted by contract
                preds["RF"][te] = rf.predict(M.prep_rf(te_df))
            if "CatBoost" in components:
                cb = M.train_catboost(tr_df, fseed, weighted=True,           # FCContinuous weights
                                      params=cat_params)
                preds["CatBoost"][te] = cb.predict(M.prep_cat(te_df))
            if "XGBRanker" in components:
                xgb, _audit = M.train_xgbr(tr_df, fseed)
                preds["XGBRanker"][te] = xgb.predict(M.prep_xgb(te_df))

        if np.isnan(preds.get("RF", np.array([0.0]))).any() and "RF" in components:
            raise RuntimeError("RF OOF has unfilled rows: the fold loop did not cover all rows")

        frame = pd.DataFrame({"construct_id": d["construct_id"], "repeat": rep,
                              "log2FC": d["log2FC"], "Mean_FC": d["Mean_FC"]})
        for name in components:
            frame["pred_%s" % name] = preds[name]
            frame["pct_%s" % name] = pooled_percentile(preds[name], np.full(len(d), rep))
        if set(components) >= set(CFG.MODEL_COMPONENTS):
            frame["Consensus"] = stats.consensus(
                [frame["pct_RF"], frame["pct_CatBoost"], frame["pct_XGBRanker"]])
            frame["rank_disagreement_sd"] = stats.rank_disagreement(
                [frame["pct_RF"], frame["pct_CatBoost"], frame["pct_XGBRanker"]])
        oof_frames.append(frame)

        for comp in list(components) + (["Consensus"] if "Consensus" in frame.columns else []):
            col = "Consensus" if comp == "Consensus" else "pred_%s" % comp
            row = stats.metrics_row(frame[col].to_numpy(), frame["Mean_FC"].to_numpy(),
                                    frame["construct_id"].astype(str).to_numpy(), budget)
            row.update({"repeat": rep, "model_component": comp, "seed": seed})
            repeat_rows.append(row)

        if verbose:
            rho = [r for r in repeat_rows if r["repeat"] == rep and r["model_component"] == "Consensus"]
            if rho:
                print("  repeat %2d/%d  Consensus rho=%.4f" % (rep + 1, n_repeats, rho[0]["Spearman"]),
                      flush=True)

    return pd.DataFrame(repeat_rows), pd.concat(oof_frames, ignore_index=True)


def summarise_repeats(repeat_df: pd.DataFrame, metrics: Sequence[str] = ("Spearman", "NDCG", "HR", "EF")) -> pd.DataFrame:
    """mean / SD / median / IQR / repeat-distribution 2.5-97.5 percentiles.

    The 2.5–97.5 % interval is the **across-repeat distribution**, not an iid confidence
    interval: the 20 repeats reuse the same 177/267/318 observations.
    """
    rows = []
    for (comp), g in repeat_df.groupby("model_component", sort=False):
        for m in metrics:
            v = np.asarray(g[m], dtype=float)
            v = v[np.isfinite(v)]
            n = int(v.size)
            rows.append({
                "model_component": comp, "metric": m, "n_repeats": n,
                "mean": float(np.mean(v)) if n else float("nan"),
                "sd": float(np.std(v, ddof=1)) if n > 1 else float("nan"),
                "median": float(np.median(v)) if n else float("nan"),
                "q25": float(np.percentile(v, 25)) if n else float("nan"),
                "q75": float(np.percentile(v, 75)) if n else float("nan"),
                "p2_5": float(np.percentile(v, 2.5)) if n else float("nan"),
                "p97_5": float(np.percentile(v, 97.5)) if n else float("nan"),
                "min": float(np.min(v)) if n else float("nan"),
                "max": float(np.max(v)) if n else float("nan"),
            })
    return pd.DataFrame(rows)


def budget_sensitivity(oof: pd.DataFrame, budgets: Sequence[float] = CFG.BUDGETS,
                       components: Sequence[str] = CFG.MODEL_COMPONENTS) -> pd.DataFrame:
    """EF / HR / NDCG at each budget, per repeat, per component (plus Consensus)."""
    rows = []
    for rep, g in oof.groupby("repeat"):
        for comp in list(components) + (["Consensus"] if "Consensus" in g.columns else []):
            col = "Consensus" if comp == "Consensus" else "pred_%s" % comp
            for q in budgets:
                r = stats.metrics_row(g[col].to_numpy(), g["Mean_FC"].to_numpy(),
                                      g["construct_id"].astype(str).to_numpy(), q)
                r.update({"repeat": int(rep), "model_component": comp, "budget_q": float(q)})
                rows.append(r)
    return pd.DataFrame(rows)
