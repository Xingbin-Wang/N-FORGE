# -*- coding: utf-8 -*-
"""Statistics shared by the Result 2 stages.

Everything here is deliberately small and explicit. Definitions that are easy to confuse
are given separate function names and are documented at the call site:

* ``fold_correlation``      – mean of per-fold correlations (legacy reporting unit)
* ``per_repeat_oof``        – one correlation per repeat, computed on the full OOF vector,
                              then averaged (primary paper unit)
* ``consensus_oof``         – average the predictions across repeats first, then one correlation
* ``zscore_ensemble``       – transfer-analysis ensemble (mean of z-scores)
* ``rank_pct_ensemble``     – candidate-selection ensemble (mean of percentile ranks)

Spearman rho is a rank correlation and MUST NOT be squared and reported as a regression R².
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


# ------------------------------------------------------------------ metrics
def corr(y, p) -> dict:
    y = np.asarray(y, dtype=float)
    p = np.asarray(p, dtype=float)
    rho = float(spearmanr(y, p)[0])
    r = float(pearsonr(y, p)[0])
    return {"spearman": rho, "pearson": r}


def regression_metrics(y, p) -> dict:
    """RMSE / MAE / R² for a regression prediction (R² is computed, never derived by squaring rho)."""
    y = np.asarray(y, dtype=float)
    p = np.asarray(p, dtype=float)
    resid = y - p
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return {
        "rmse": float(np.sqrt(np.mean(resid ** 2))),
        "mae": float(np.mean(np.abs(resid))),
        "r2": float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan"),
    }


def full_metrics(y, p) -> dict:
    d = corr(y, p)
    d.update(regression_metrics(y, p))
    return d


# ------------------------------------------------------------------ correlation units
def fold_correlation(fold_spearman: list[float]) -> dict:
    """Legacy unit: mean of per-fold correlations. Reported for traceability only."""
    a = np.asarray(fold_spearman, dtype=float)
    return {"mean": float(a.mean()), "sd": float(a.std(ddof=1)) if len(a) > 1 else float("nan"),
            "n_folds": int(len(a))}


def per_repeat_oof(y, pred_matrix) -> dict:
    """Primary paper unit: correlation on the complete OOF vector of each repeat, then mean/SD.

    ``pred_matrix`` has shape (n_repeats, n_samples).
    """
    y = np.asarray(y, dtype=float)
    P = np.asarray(pred_matrix, dtype=float)
    rhos = [float(spearmanr(y, P[i])[0]) for i in range(P.shape[0])]
    rs = [float(pearsonr(y, P[i])[0]) for i in range(P.shape[0])]
    out = {
        "per_repeat_spearman_mean": float(np.mean(rhos)),
        "per_repeat_spearman_sd": float(np.std(rhos, ddof=1)) if len(rhos) > 1 else float("nan"),
        "per_repeat_pearson_mean": float(np.mean(rs)),
        "per_repeat_pearson_sd": float(np.std(rs, ddof=1)) if len(rs) > 1 else float("nan"),
        "spearman_values": ";".join("%.6f" % v for v in rhos),
    }
    # RMSE/MAE/R2 of the averaged prediction are reported separately and labelled as such
    out.update({"consensus_prediction": np.nanmean(P, axis=0)})
    return out


def consensus_oof(y, pred_matrix) -> dict:
    """Average predictions across repeats first, then compute one correlation."""
    y = np.asarray(y, dtype=float)
    P = np.asarray(pred_matrix, dtype=float)
    cons = np.nanmean(P, axis=0)
    d = full_metrics(y, cons)
    return {"consensus_spearman": d["spearman"], "consensus_pearson": d["pearson"],
            "consensus_rmse": d["rmse"], "consensus_mae": d["mae"], "consensus_r2": d["r2"]}


# ------------------------------------------------------------------ ensembles
def zscore_ensemble(df: pd.DataFrame, cols: list[str], ddof: int = 0) -> pd.Series:
    """Transfer-analysis ensemble: mean of per-model z-scores.

    The historical record reproduces only when z-scoring is done **within the analysed
    population** (163 measured artificial designs). Callers must state the scope.
    """
    z = (df[cols] - df[cols].mean()) / df[cols].std(ddof=ddof)
    return z.mean(axis=1)


def rank_pct_ensemble(df: pd.DataFrame, cols: list[str]) -> pd.Series:
    """Candidate-selection ensemble: mean of percentile ranks (ties averaged)."""
    return df[cols].rank(pct=True).mean(axis=1)


# ------------------------------------------------------------------ resampling
def bootstrap_ci(x, y, n_boot: int = 5000, seed: int = 20261126, method: str = "spearman"):
    """Percentile bootstrap CI for a correlation (i.i.d. resampling of rows)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    rng = np.random.default_rng(seed)
    n = len(x)
    vals = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        xx, yy = x[idx], y[idx]
        if np.std(xx) == 0 or np.std(yy) == 0:
            vals[i] = np.nan
            continue
        vals[i] = spearmanr(xx, yy)[0] if method == "spearman" else pearsonr(xx, yy)[0]
    return float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))


def cluster_bootstrap_ci(x, y, groups, n_boot: int = 5000, seed: int = 20261126,
                         method: str = "spearman"):
    """Cluster bootstrap CI: resample *clusters* (identical DNA sequences), not rows.

    Needed because 9 artificial designs share a DNA sequence with another construct;
    resampling rows would treat those as independent observations.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    g = np.asarray(groups)
    uniq = pd.unique(g)
    idx_by_group = {k: np.where(g == k)[0] for k in uniq}
    rng = np.random.default_rng(seed)
    vals = np.empty(n_boot)
    for i in range(n_boot):
        pick = rng.choice(uniq, len(uniq), replace=True)
        idx = np.concatenate([idx_by_group[k] for k in pick])
        xx, yy = x[idx], y[idx]
        if np.std(xx) == 0 or np.std(yy) == 0:
            vals[i] = np.nan
            continue
        vals[i] = spearmanr(xx, yy)[0] if method == "spearman" else pearsonr(xx, yy)[0]
    return float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))


def permutation_p(observed: float, null, tail: str = "greater") -> dict:
    """Finite-permutation corrected p-value, p = (b + 1) / (B + 1). Never returns 0."""
    null = np.asarray(null, dtype=float)
    b = int(np.sum(null >= observed)) if tail == "greater" else int(np.sum(np.abs(null) >= abs(observed)))
    B = len(null)
    return {"b": b, "B": B, "p": (b + 1) / (B + 1), "resolution": 1.0 / (B + 1)}
