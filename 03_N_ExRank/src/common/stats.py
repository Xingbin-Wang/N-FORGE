# -*- coding: utf-8 -*-
"""Ranking metrics, uncertainty, and the canonical tie-break rule.

Definition freeze (v1.2 canonical, verified 2026-11-27)
-------------------------------------------------------
Spearman
    ``scipy.stats.spearmanr(y_log2FC, score).statistic``. Spearman is invariant
    under any strictly monotone transform of either argument, so scoring on
    ``log2FC`` or on ``Mean_FC`` gives the same rho.

NDCG@q
    ``sklearn.metrics.ndcg_score(relevance, score, k=k)`` with
    ``relevance = clip(Mean_FC, 0, None)`` and ``k = ceil(n * q)``.

    **Gain is LINEAR**: scikit-learn uses the supplied relevance value directly
    as the gain and applies a logarithmic position discount ``1/log2(rank+1)``.
    It does *not* apply ``2**rel - 1``. The earlier report that described an
    exponential gain was wrong; see docs/NDCG_DEFINITION.md.

    Ties in ``score`` are averaged over the tied block because the default
    ``ignore_ties=False`` is kept. This makes NDCG sensitive to the last bits of
    the score (two bit-identical orderings can differ by ~1e-12 through CSV
    re-parsing), which is an implementation detail, not a definition.

HR@q / EF@q
    ``Strong = Mean_FC > 1.90`` (strict). ``k = ceil(n * q)``.
    ``HR = (#Strong in top-k) / k``; ``EF = HR / prevalence`` with
    ``prevalence = (#Strong in the whole population) / n``.
    EF is therefore *prevalence dependent* and is only meaningful within one
    population; never use EF to compare populations with different Strong rates.

Top-k tie handling (ED-4)
    Rank scores descending; break ties by construct ID ascending. This is applied
    to HR/EF only. NDCG uses scikit-learn's own tie averaging and does not use
    this rule.
"""
from __future__ import annotations

import math
from typing import Iterable, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import ndcg_score

import config as CFG


# --------------------------------------------------------------------------- helpers
def k_for(n: int, q: float) -> int:
    """Top-k count. Historical canonical rule: ``ceil(n * q)``, never ``round``."""
    if n <= 0:
        raise ValueError("n must be positive")
    if not 0 < q <= 1:
        raise ValueError("q must be in (0, 1]")
    return int(math.ceil(n * q))


def topk_order(score: Sequence[float], ids: Sequence[str], q: float) -> np.ndarray:
    """Indices of the top-k, descending score then ascending construct ID.

    The ID tie-break is what ED-4 fixed; without it the selection of the k-th
    element among tied scores depends on the input row order.
    """
    s = np.asarray(score, dtype=float)
    ident = np.asarray([str(x) for x in ids])
    if len(s) != len(ident):
        raise ValueError("score and ids must have the same length")
    k = k_for(len(s), q)
    order = np.lexsort((ident, -s))
    return order[:k]


def strong_flag(fc: Sequence[float], threshold: float = CFG.STRONG_FC) -> np.ndarray:
    """Strong = FC > threshold (strict, so FC == 1.9 is NOT strong)."""
    return (np.asarray(fc, dtype=float) > float(threshold)).astype(int)


# --------------------------------------------------------------------------- metrics
def spearman_rho(score: Sequence[float], outcome: Sequence[float]) -> float:
    return float(spearmanr(np.asarray(outcome, dtype=float), np.asarray(score, dtype=float)).statistic)


def ndcg_at_q(score: Sequence[float], fc: Sequence[float], q: float, ids: Optional[Sequence[str]] = None) -> Tuple[float, int]:
    """NDCG@q with linear gain (see module docstring). Returns (value, k).

    ``ids`` is accepted for interface symmetry; scikit-learn's NDCG does not use a
    construct-ID tie-break (it averages over tied score blocks instead).
    """
    s = np.asarray(score, dtype=float).reshape(1, -1)
    rel = np.clip(np.asarray(fc, dtype=float), 0, None).reshape(1, -1)
    k = k_for(s.shape[1], q)
    return float(ndcg_score(rel, s, k=k)), k


def hit_rate_at_q(score: Sequence[float], fc: Sequence[float], ids: Sequence[str], q: float) -> Tuple[float, int, int, int]:
    """Returns (HR, k, n_strong_in_topk, k)."""
    s = np.asarray(score, dtype=float)
    st = strong_flag(fc)
    k = k_for(len(s), q)
    idx = topk_order(s, ids, q)
    hits = int(st[idx].sum())
    return hits / k, k, hits, k


def prevalence(fc: Sequence[float]) -> float:
    st = strong_flag(fc)
    return float(st.sum()) / float(len(st)) if len(st) else float("nan")


def enrichment_factor_at_q(score: Sequence[float], fc: Sequence[float], ids: Sequence[str], q: float) -> Tuple[float, float, int, int]:
    """Returns (EF, HR, k, n_strong_in_topk)."""
    hr, k, hits, _ = hit_rate_at_q(score, fc, ids, q)
    base = prevalence(fc)
    ef = float("nan") if base == 0 else hr / base
    return ef, hr, k, hits


def metrics_row(score: Sequence[float], fc: Sequence[float], ids: Sequence[str], q: float = CFG.PRIMARY_BUDGET) -> dict:
    """The four canonical metrics at one budget for one population."""
    ef, hr, k, hits = enrichment_factor_at_q(score, fc, ids, q)
    nd, _ = ndcg_at_q(score, fc, q, ids)
    return {
        "Spearman": spearman_rho(score, fc),
        "NDCG": nd,
        "HR": hr,
        "EF": ef,
        "k": k,
        "n": len(score),
        "n_strong_topk": hits,
        "prevalence": prevalence(fc),
    }


def budget_row(score: Sequence[float], fc: Sequence[float], ids: Sequence[str], q: float) -> dict:
    return metrics_row(score, fc, ids, q)


# --------------------------------------------------------------------------- ranking helpers
def average_rank_percentile(values: Sequence[float], ascending: bool = True) -> np.ndarray:
    """pandas ``rank(method='average', pct=True)`` expressed in numpy.

    Ties receive the average rank, which can be a fraction (x.5, x.333...).
    ``ascending=True`` means larger value -> larger percentile, i.e. higher priority.
    """
    v = np.asarray(values, dtype=float)
    n = len(v)
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(v, kind="mergesort")
    ranks = np.empty(n, dtype=float)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0          # 1-based average rank
        ranks[order[i:j + 1]] = avg
        i = j + 1
    r = ranks / n
    return r if ascending else (1.0 - r + 1.0 / n)


def consensus(percentiles: Iterable[Sequence[float]], weights: Sequence[float] = CFG.CONSENSUS_WEIGHTS) -> np.ndarray:
    """Equal (or given) weighted mean of per-model percentile ranks."""
    arrs = [np.asarray(p, dtype=float) for p in percentiles]
    if not arrs:
        raise ValueError("no percentile arrays given")
    if any(len(a) != len(arrs[0]) for a in arrs):
        raise ValueError("percentile arrays must have equal length")
    w = np.asarray(weights, dtype=float)
    if len(w) != len(arrs):
        raise ValueError("weights length must match number of models")
    if not np.isclose(w.sum(), 1.0):
        raise ValueError("consensus weights must sum to 1")
    return np.sum(np.vstack([a * wi for a, wi in zip(arrs, w)]), axis=0)


def rank_disagreement(percentiles: Iterable[Sequence[float]]) -> np.ndarray:
    """Population SD (ddof=0) across the three percentile ranks, per construct."""
    arrs = [np.asarray(p, dtype=float) for p in percentiles]
    return np.std(np.vstack(arrs), axis=0, ddof=0)


def empirical_percentile_from_reference(values: Sequence[float], reference_sorted: np.ndarray) -> np.ndarray:
    """Map raw scores onto a *fixed external* reference distribution.

    Uses ``searchsorted(reference, value, side='right') / len(reference)``, the
    historical Round-3 convention. Note this is not the same as an in-sample
    ``rank(pct=True)``: it is defined against a frozen population, so scores stay
    comparable across batches.
    """
    ref = np.asarray(reference_sorted, dtype=float)
    if ref.size == 0:
        raise ValueError("reference distribution is empty")
    return np.searchsorted(ref, np.asarray(values, dtype=float), side="right") / float(ref.size)


# --------------------------------------------------------------------------- uncertainty
def bootstrap_spearman(score: Sequence[float], outcome: Sequence[float], n_boot: int = CFG.N_BOOT,
                       seed: Optional[int] = None) -> dict:
    """Percentile bootstrap over rows. Resamples constructs, recomputes rho."""
    s = np.asarray(score, dtype=float)
    y = np.asarray(outcome, dtype=float)
    rng = np.random.default_rng(seed)
    n = len(s)
    vals = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        if np.all(s[idx] == s[idx][0]) or np.all(y[idx] == y[idx][0]):
            vals[b] = np.nan
            continue
        vals[b] = spearmanr(y[idx], s[idx]).statistic
    return _summarise_bootstrap(vals)


def bootstrap_ef(score: Sequence[float], fc: Sequence[float], ids: Sequence[str],
                 q: float = CFG.PRIMARY_BUDGET, n_boot: int = CFG.N_BOOT, seed: Optional[int] = None) -> dict:
    """Percentile bootstrap for EF, re-ranking inside each resample (as specified)."""
    s = np.asarray(score, dtype=float)
    fc_arr = np.asarray(fc, dtype=float)
    ident = np.asarray([str(x) for x in ids])
    rng = np.random.default_rng(seed)
    n = len(s)
    vals = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        sb, fb, ib = s[idx], fc_arr[idx], ident[idx]
        base = prevalence(fb)
        if base == 0:
            vals[b] = np.nan
            continue
        hr, _, _, _ = hit_rate_at_q(sb, fb, ib, q)
        vals[b] = hr / base
    return _summarise_bootstrap(vals)


def _summarise_bootstrap(vals: np.ndarray) -> dict:
    v = vals[np.isfinite(vals)]
    if v.size == 0:
        return {"estimate": float("nan"), "ci_low": float("nan"), "ci_high": float("nan"), "n_valid": 0}
    return {
        "ci_low": float(np.percentile(v, 2.5)),
        "ci_high": float(np.percentile(v, 97.5)),
        "n_valid": int(v.size),
    }


def permutation_p_two_sided(observed: float, null: np.ndarray) -> float:
    """Two-sided permutation p with the +1 correction."""
    nl = np.asarray(null, dtype=float)
    nl = nl[np.isfinite(nl)]
    if nl.size == 0:
        return float("nan")
    ge = int(np.sum(np.abs(nl) >= abs(observed)))
    return (ge + 1) / (nl.size + 1)


def permutation_p_one_sided(observed: float, null: np.ndarray) -> float:
    """One-sided (upper) permutation p with the +1 correction, for EF."""
    nl = np.asarray(null, dtype=float)
    nl = nl[np.isfinite(nl)]
    if nl.size == 0:
        return float("nan")
    ge = int(np.sum(nl >= observed))
    return (ge + 1) / (nl.size + 1)


def benjamini_hochberg(pvals: Sequence[float]) -> np.ndarray:
    """BH-adjusted q-values (monotone from the largest p)."""
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(ranked, 0, 1)
    return out
