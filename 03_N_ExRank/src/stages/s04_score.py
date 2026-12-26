# -*- coding: utf-8 -*-
"""Module 4 — inference, percentile conversion and the equal-weight consensus.

Why percentiles are mandatory
-----------------------------
The three learners produce quantities on incompatible scales: RF and CatBoost emit
predicted log2FC (roughly 0.5–1.0 here), XGBRanker emits an unbounded ranking score
(roughly 3–5). Averaging the raw values would let XGBRanker dominate purely because of
its scale. The frozen rule is therefore:

    Consensus = (pct_RF + pct_CatBoost + pct_XGBRanker) / 3

with each ``pct`` an average-rank percentile inside a declared ranking scope, and equal
1:1:1 weights that were never optimised.

Three scoring scopes exist and must never be mixed
--------------------------------------------------
``within_batch``   percentile inside the batch being scored (Round 2 codon search, and
                   the within-90 re-ranking used by one prospective sensitivity column).
``within_library`` percentile inside one candidate library (Evolution / Motif / De Novo).
``global``         percentile against a *frozen external reference distribution*
                   (Round 3 codon search against the 1.5 M compact ranking).

A percentile is only comparable inside its own scope. Two columns that both happen to be
called "percentile" but use different scopes are not on the same axis.
"""
from __future__ import annotations

from typing import Dict, Iterable, Optional, Sequence

import numpy as np
import pandas as pd

import config as CFG
from common import stats


class ScoreScopeError(ValueError):
    """Raised when a percentile is requested without a well-defined ranking population."""


def predict_raw(models: Dict[str, object], df: pd.DataFrame) -> pd.DataFrame:
    """Run the three learners and return their raw outputs in separate columns."""
    from stages import s03_models as M

    out = pd.DataFrame(index=df.index)
    rf = models["RF"]
    cat = models["CatBoost"]
    xgb = models["XGBRanker"]

    out["pred_RF_log2FC"] = np.asarray(rf.predict(M.prep_rf(df)), dtype=float)
    out["pred_CatBoost_log2FC"] = np.asarray(
        cat.predict(M.prep_cat(df)), dtype=float)
    out["pred_XGB_raw"] = np.asarray(xgb.predict(M.prep_xgb(df)), dtype=float)
    return out


def percentile_within_scope(values: Sequence[float], scope: Optional[Sequence] = None) -> np.ndarray:
    """Average-rank percentile, optionally computed separately inside each scope label."""
    v = np.asarray(values, dtype=float)
    if scope is None:
        return stats.average_rank_percentile(v, ascending=True)
    labels = np.asarray([str(s) for s in scope])
    if len(labels) != len(v):
        raise ScoreScopeError("scope labels must match the number of scores")
    out = np.full(len(v), np.nan, dtype=float)
    for lab in pd.unique(labels):
        mask = labels == lab
        out[mask] = stats.average_rank_percentile(v[mask], ascending=True)
    if np.isnan(out).any():
        raise ScoreScopeError("some rows were assigned to no scope")
    return out


def consensus_from_raw(raw: pd.DataFrame, scope: Optional[Sequence] = None) -> pd.DataFrame:
    """Add the three percentile columns, the consensus and the disagreement.

    ``scope`` selects the ranking population. ``None`` means "the whole frame is one
    pool", which is the correct choice only when the frame really is a single
    comparable population (e.g. one library's synonymous variants).
    """
    out = raw.copy()
    for name in ("RF", "CatBoost", "XGBRanker"):
        col = {"RF": "pred_RF_log2FC", "CatBoost": "pred_CatBoost_log2FC",
               "XGBRanker": "pred_XGB_raw"}[name]
        out["pct_%s" % name] = percentile_within_scope(out[col].to_numpy(), scope)
    out["Consensus"] = stats.consensus(
        [out["pct_RF"], out["pct_CatBoost"], out["pct_XGBRanker"]])
    out["rank_disagreement_sd"] = stats.rank_disagreement(
        [out["pct_RF"], out["pct_CatBoost"], out["pct_XGBRanker"]])
    return out


def consensus_from_reference(raw: pd.DataFrame,
                             reference: Dict[str, np.ndarray]) -> pd.DataFrame:
    """Global percentile against frozen reference distributions, then consensus.

    ``reference`` maps model name -> *sorted* array of that model's historical scores
    over the whole candidate universe. This is the Round 3 convention.
    """
    out = raw.copy()
    mapping = {"RF": "pred_RF_log2FC", "CatBoost": "pred_CatBoost_log2FC",
               "XGBRanker": "pred_XGB_raw"}
    for name, col in mapping.items():
        if name not in reference:
            raise ScoreScopeError("reference distribution missing for %s" % name)
        out["pct_%s" % name] = stats.empirical_percentile_from_reference(
            out[col].to_numpy(), reference[name])
    out["Consensus"] = stats.consensus(
        [out["pct_RF"], out["pct_CatBoost"], out["pct_XGBRanker"]])
    out["rank_disagreement_sd"] = stats.rank_disagreement(
        [out["pct_RF"], out["pct_CatBoost"], out["pct_XGBRanker"]])
    return out


def load_reference_distributions(path) -> Dict[str, np.ndarray]:
    """Read the frozen compact ranking table and return sorted per-model score arrays."""
    usecols = ["pred_RF_log2FC", "pred_CatBoost_log2FC", "pred_XGB_raw"]
    df = pd.read_csv(path, usecols=lambda c: c in usecols)
    missing = [c for c in usecols if c not in df.columns]
    if missing:
        raise ScoreScopeError("%s is missing columns %s" % (path, missing))
    return {c.replace("pred_", "").replace("_log2FC", "").replace("_raw", ""):
            np.sort(pd.to_numeric(df[c], errors="coerce").dropna().to_numpy())
            for c in usecols}


def select_by_consensus(scored: pd.DataFrame, top_n: int = 1,
                        robust_gap: float = 0.005, tie_break_sd: bool = True) -> Dict[str, object]:
    """Pick the primary encoding and, optionally, a low-disagreement alternative.

    The alternative is chosen **only among the retained top-N** (historically top-30) and
    must lie within ``robust_gap`` of the best consensus. The name
    ``ROBUST_ALTERNATIVE`` is a code label: it means "the models agree most inside the
    near-optimal window", not that experimental robustness has been demonstrated.
    """
    if len(scored) == 0:
        raise ScoreScopeError("cannot select from an empty table")
    ordered = scored.sort_values(
        ["Consensus", "rank_disagreement_sd"], ascending=[False, True]).head(top_n)
    best = ordered.iloc[0]
    window = ordered[ordered["Consensus"] >= float(best["Consensus"]) - float(robust_gap)]
    if len(window):
        alt = window.sort_values(["rank_disagreement_sd", "Consensus"],
                                 ascending=[True, False]).iloc[0]
    else:
        alt = best
    return {
        "primary_index": ordered.index[0],
        "primary_consensus": float(best["Consensus"]),
        "primary_disagreement": float(best["rank_disagreement_sd"]),
        "alternative_index": alt.name,
        "alternative_consensus": float(alt["Consensus"]),
        "alternative_disagreement": float(alt["rank_disagreement_sd"]),
        "alternative_equals_primary": bool(alt.name == ordered.index[0]),
    }


def summarise_selection(scored: pd.DataFrame, label: Optional[str] = None) -> dict:
    """Descriptive summary of one codon-search outcome (used for QC tables)."""
    return {
        "label": label,
        "n_candidates": int(len(scored)),
        "consensus_max": float(scored["Consensus"].max()),
        "consensus_min": float(scored["Consensus"].min()),
        "n_consensus_ties_at_max": int((scored["Consensus"] == scored["Consensus"].max()).sum()),
        "mean_disagreement_at_max": float(
            scored.loc[scored["Consensus"].idxmax(), "rank_disagreement_sd"]),
    }
