# -*- coding: utf-8 -*-
"""Candidate filtering and diversity selection — faithful port of the historical scripts.

Two historical programs are reproduced here:

``ensemble_intersection_3models-GM.py``
    drop ``out_of_range == 1`` first, then take rows that are simultaneously in the top 1%
    of *each* model's percentile rank (high pool) or in the bottom 1% (low pool).

``cluster_diverse_candidates-GM.py``
    median-impute + standardise numeric cluster features, one-hot the three category
    columns, KMeans(random_state=42, n_init=50) with an automatic cluster count, sort
    within cluster by ensemble score (rank disagreement as tie-break), then take candidates
    round-robin across clusters subject to a minimum Hamming distance of 3 between
    peptides. ``rank_disagreement`` is the sample SD of the three percentile ranks, as in
    the two historical ensemble scripts (see percentile_rank_columns).

``out_of_range`` is a **feature-range screen** (any numeric feature outside the training
min/max, or an unseen category). It is not a validated multivariate out-of-distribution
test and must not be described as one.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

import config as CFG
from features.features_model0 import CATEGORICAL


class ClusterInputError(RuntimeError):
    """Raised when formal clustering cannot run on the supplied candidate table."""

CLUSTER_NUMERIC = [
    "MFE_per_nt_15", "MFE_per_nt_30", "GC_15", "GC_30", "M_charge", "M_cleavage",
    "pos1_charge", "pos1_hydro", "pos1_polarity",
    "pos2_charge", "pos2_hydro", "pos2_polarity",
    "pos3_charge", "pos3_hydro", "pos3_polarity",
    "seg5_7_total_charge", "seg5_7_mean_hydro", "seg5_7_polarity_ratio",
    "seg8_10_total_charge", "seg8_10_mean_hydro", "seg8_10_polarity_ratio",
    "global_total_charge", "global_mean_hydro", "global_polarity_ratio",
    "KR_rich", "DE_rich", "polyK", "KxxD", "P_rich", "Hydro_stretch",
    "mean_codon_freq", "min_codon_freq", "low_freq_ratio_q25", "std_codon_freq",
]


# ------------------------------------------------------------------ range screen
def mark_out_of_range(train: pd.DataFrame, target: pd.DataFrame,
                      numeric: list[str] | None = None,
                      categorical: list[str] | None = None) -> pd.Series:
    """Historical rule: 1 if ANY numeric feature is outside the training min/max,
    or if a category value was never seen in training.

    A missing column raises instead of silently flagging every row: blanket-flagging an
    entire library would empty the candidate pools without any visible error.
    """
    numeric = numeric if numeric is not None else [c for c in train.columns if c not in CATEGORICAL]
    categorical = categorical if categorical is not None else list(CATEGORICAL)
    missing = [c for c in list(numeric) + list(categorical) if c not in target.columns]
    if missing:
        raise ValueError("mark_out_of_range: target is missing column(s) %s" % missing)

    flags = pd.Series(0, index=target.index, dtype=int)
    for c in numeric:
        lo = pd.to_numeric(train[c], errors="coerce").min()
        hi = pd.to_numeric(train[c], errors="coerce").max()
        v = pd.to_numeric(target[c], errors="coerce")
        flags[(v < lo) | (v > hi) | v.isna()] = 1
    for c in categorical:
        seen = set(pd.to_numeric(train[c], errors="coerce").dropna().unique().tolist())
        unseen = ~pd.to_numeric(target[c], errors="coerce").isin(seen)
        flags[unseen] = 1
    return flags


# ------------------------------------------------------------------ 1% intersections
def percentile_rank_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for m in ("lasso", "rf", "catboost"):
        out[f"rank_pct_{m}"] = out[f"pred_{m}"].rank(pct=True)
    out["ensemble_rank_score"] = out[[f"rank_pct_{m}" for m in ("lasso", "rf", "catboost")]].mean(axis=1)
    # Historical definition (CONFIRMED from both frozen-library pipelines):
    # ensemble_intersection_3models-GM.py line 169 and 5pct-ensemble_intersection_3models-GM.py
    # line 169 compute ``.std(axis=1)`` on the three rank_pct columns (pandas sample SD,
    # ddof=1). extract_predict_200.py line 183 does the same for the 200-design table.
    # The earlier ``max - min`` implementation was an incorrect substitution; it is
    # corrected here. rank_disagreement is only a secondary sort key, so the frozen
    # high/low intersection counts are unaffected, but per-candidate ordering is restored.
    out["rank_disagreement"] = out[
        [f"rank_pct_{m}" for m in ("lasso", "rf", "catboost")]
    ].std(axis=1)
    return out


def intersection_pools(df: pd.DataFrame, q: float = CFG.INTERSECTION_Q) -> tuple[pd.DataFrame, pd.DataFrame]:
    """High / low 1% intersections on the out_of_range-clean subset."""
    ok = df[df["out_of_range"] == 0]
    rp = ok[[f"rank_pct_{m}" for m in ("lasso", "rf", "catboost")]]
    high = ok[(rp >= 1.0 - q).all(axis=1)].copy()
    low = ok[(rp <= q).all(axis=1)].copy()
    return high, low


# ------------------------------------------------------------------ clustering
def choose_n_clusters(n: int, min_clusters: int = 3, max_clusters: int = 12,
                      min_per_cluster: int = 8) -> int:
    if n < min_clusters * min_per_cluster:
        return max(1, n // min_per_cluster)
    k = max(min_clusters, n // min_per_cluster)
    return max(1, min(max_clusters, k))


def hamming(a, b) -> int:
    a, b = str(a), str(b)
    return 999 if len(a) != len(b) else sum(x != y for x, y in zip(a, b))


def require_cluster_features(df: pd.DataFrame, strict: bool = True) -> dict:
    """Check the 34 numeric + 3 categorical clustering features before KMeans.

    Formal library selection must fail loudly if Stage 07 -> Stage 08 feature transfer
    dropped columns or produced missing values. The old behaviour silently set every
    candidate to cluster 0, which made a broken join look like a successful selection.
    """
    required = list(CLUSTER_NUMERIC) + list(CATEGORICAL)
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ClusterInputError(
            "clustering features missing (%d/%d): %s. "
            "Stage 07 must transfer features by seq_id from the frozen FEATURES table."
            % (len(missing), len(required), missing))
    audit = {"n_required": len(required), "n_numeric": len(CLUSTER_NUMERIC),
             "n_categorical": len(CATEGORICAL), "missing_columns": []}
    if not strict:
        return audit
    bad = {}
    for c in CLUSTER_NUMERIC:
        n_bad = int(pd.to_numeric(df[c], errors="coerce").isna().sum())
        if n_bad:
            bad[c] = n_bad
    for c in CATEGORICAL:
        n_bad = int(pd.to_numeric(df[c], errors="coerce").isna().sum())
        if n_bad:
            bad[c] = n_bad
    if bad:
        raise ClusterInputError("clustering features contain missing/non-numeric values: %s" % bad)
    return audit


def cluster_candidates(df: pd.DataFrame, seed: int = CFG.CLUSTER_SEED,
                       allow_single_cluster: bool = False,
                       context: str = "formal") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Assign clusters and return (labelled frame, cluster summary).

    Formal mode (``allow_single_cluster=False``) raises if features are absent or if the
    planned K collapses to one cluster. Demo/small-table runs must opt in explicitly.
    """
    used_num = [c for c in CLUSTER_NUMERIC if c in df.columns]
    used_cat = [c for c in CATEGORICAL if c in df.columns]
    audit = require_cluster_features(df, strict=not allow_single_cluster)
    df = df.copy()
    k = choose_n_clusters(len(df))
    if k == 1 or not used_num:
        if not allow_single_cluster:
            raise ClusterInputError(
                "formal clustering would collapse to a single cluster "
                "(n=%d, planned_k=%d, numeric_features=%d, context=%s)"
                % (len(df), k, len(used_num), context))
        df["cluster"] = 0
    else:
        pre = ColumnTransformer([
            ("num", Pipeline([("imp", SimpleImputer(strategy="median")),
                              ("sc", StandardScaler())]), used_num),
            ("cat", Pipeline([("imp", SimpleImputer(strategy="most_frequent")),
                              ("oh", OneHotEncoder(handle_unknown="ignore"))]), used_cat),
        ])
        X = pre.fit_transform(df)
        df["cluster"] = KMeans(n_clusters=k, random_state=seed, n_init=50).fit_predict(X)
    actual = int(df["cluster"].nunique())
    if not allow_single_cluster and actual < 2:
        raise ClusterInputError(
            "KMeans produced %d effective cluster(s) although planned_k=%d (n=%d)"
            % (actual, k, len(df)))
    df.attrs["cluster_audit"] = {
        **audit, "planned_k": int(k), "actual_k": actual,
        "n_candidates": int(len(df)), "context": context,
        "single_cluster_allowed": bool(allow_single_cluster),
    }
    summ = (df.groupby("cluster")
              .agg(count=("cluster", "size"),
                   mean_ensemble_rank_score=("ensemble_rank_score", "mean"),
                   mean_rank_disagreement=("rank_disagreement", "mean"))
              .reset_index())
    return df, summ


def select_diverse(df: pd.DataFrame, mode: str = "high", target_n: int = 200,
                   min_hamming: int = CFG.HAMMING_MIN) -> pd.DataFrame:
    """Round-robin selection across clusters with a Hamming floor.

    ``df`` must already contain ``cluster``, ``ensemble_rank_score`` and ``rank_disagreement``.
    """
    if mode not in ("high", "low"):
        raise ValueError("mode must be 'high' or 'low'")
    asc = mode == "low"
    summ = (df.groupby("cluster")
              .agg(mean_ensemble_rank_score=("ensemble_rank_score", "mean"),
                   mean_rank_disagreement=("rank_disagreement", "mean"))
              .reset_index()
              .sort_values(["mean_ensemble_rank_score", "mean_rank_disagreement"],
                           ascending=[asc, True]))
    order = summ["cluster"].tolist()
    tables = {}
    for c in order:
        sub = df[df["cluster"] == c].sort_values(["ensemble_rank_score", "rank_disagreement"],
                                                 ascending=[asc, True])
        tables[c] = sub.reset_index(drop=True)

    ptr = {c: 0 for c in order}
    picked, picked_seq = [], []

    def usable(row) -> bool:
        pep = str(row.get("peptide", ""))
        return all(hamming(pep, q) >= min_hamming for q in picked_seq)

    while len(picked) < target_n:
        added = False
        for c in order:
            if len(picked) >= target_n:
                break
            t = tables[c]
            while ptr[c] < len(t):
                row = t.iloc[ptr[c]]
                ptr[c] += 1
                if usable(row):
                    picked.append(row)
                    picked_seq.append(str(row.get("peptide", "")))
                    added = True
                    break
        if not added:
            break
    out = pd.DataFrame(picked)
    if len(out):
        out["selection_round_robin_rank"] = np.arange(1, len(out) + 1)
    return out


def selection_summary(pool: pd.DataFrame, selected: pd.DataFrame, mode: str,
                      target_n: int = 200) -> dict:
    audit = pool.attrs.get("cluster_audit", {})
    seqs = selected["peptide"].astype(str).tolist() if len(selected) else []
    return {
        "mode": mode,
        "pool_n": int(len(pool)),
        "selected_n": int(len(selected)),
        "n_clusters": int(pool["cluster"].nunique()) if "cluster" in pool else None,
        "planned_k": audit.get("planned_k"),
        "actual_k": audit.get("actual_k"),
        "cluster_feature_count": audit.get("n_required"),
        "cluster_input_check": audit,
        "duplicate_selected_peptides": int(len(seqs) - len(set(seqs))),
        "min_pairwise_hamming_peptide": int(_min_hamming(seqs)),
        "hamming_min": int(CFG.HAMMING_MIN),
        "hamming_constraint_satisfied": bool(len(seqs) < 2 or _min_hamming(seqs) >= CFG.HAMMING_MIN),
        "target_n": int(target_n),
        "target_reached": bool(len(selected) >= target_n),
        "selection_status": "PASS" if (
            len(selected) > 0 and len(seqs) == len(set(seqs))
            and (len(seqs) < 2 or _min_hamming(seqs) >= CFG.HAMMING_MIN)
            and (audit.get("actual_k", 0) >= 2)
        ) else "FAIL",
    }


def _min_hamming(seqs: list[str]) -> int:
    if len(seqs) < 2:
        return 0
    arr = [str(s) for s in seqs]
    best = 10 ** 9
    for i in range(len(arr)):
        for j in range(i + 1, len(arr)):
            best = min(best, hamming(arr[i], arr[j]))
    return int(best) if best < 10 ** 9 else 0
