# -*- coding: utf-8 -*-
"""Module 7 — candidate filtering, novelty, OOD, clustering and diversity selection.

Pipeline position
-----------------
``scored candidates -> threshold/intersection filter -> novelty & OOD annotation ->
clustering -> diversity-aware shortlist -> HUMAN REVIEW -> experiment``

The final step is human. This module produces an annotated, rank-ordered shortlist and a
diversity-aware subset; it does **not** claim to reproduce the actual historical choice,
which involved manual review of the shortlist. Any table it writes is labelled
``*_candidate`` so it cannot be mistaken for the experimental design record.
"""
from __future__ import annotations

from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

import config as CFG
from common import aa_tables as AA
from common import grouping


class SelectionError(ValueError):
    """Raised when a filter would leave an empty candidate set."""


# --------------------------------------------------------------------------- ranking filters
def top_fraction(scored: pd.DataFrame, column: str, fraction: float,
                 descending: bool = True) -> pd.DataFrame:
    """Keep the top ``fraction`` of rows by one score column (ceil, as in the metrics)."""
    if not 0 < fraction <= 1:
        raise ValueError("fraction must be in (0, 1]")
    k = max(1, int(np.ceil(len(scored) * fraction)))
    return scored.sort_values(column, ascending=not descending).head(k)


def intersection_top(scored: pd.DataFrame, columns: Sequence[str], fraction: float) -> pd.DataFrame:
    """Rows that are in the top ``fraction`` of **every** listed score column."""
    if not columns:
        raise SelectionError("no score columns given")
    keep = None
    for c in columns:
        idx = set(top_fraction(scored, c, fraction).index)
        keep = idx if keep is None else (keep & idx)
    if not keep:
        raise SelectionError("intersection of top-%s%% sets is empty" % (100 * fraction))
    return scored.loc[sorted(keep)]


# --------------------------------------------------------------------------- novelty
def nearest_hamming(peptides: Sequence[str], reference: Sequence[str]) -> np.ndarray:
    """For each peptide, the minimum Hamming distance to any reference peptide."""
    ref = [str(r).strip().upper() for r in reference]
    if not ref:
        raise SelectionError("reference peptide set is empty")
    out = np.empty(len(peptides), dtype=int)
    for i, p in enumerate(peptides):
        q = str(p).strip().upper()
        out[i] = min(grouping.hamming(q, r) for r in ref)
    return out


def novelty_table(peptides: Sequence[str], reference: Sequence[str],
                  reference_label: str = "pre-round") -> pd.DataFrame:
    """Per-construct nearest-Hamming distance plus a cumulative coverage summary."""
    d = nearest_hamming(peptides, reference)
    df = pd.DataFrame({"peptide": [str(p).upper() for p in peptides],
                       "nearest_hd": d,
                       "reference": reference_label})
    return df


def novelty_summary(df: pd.DataFrame, column: str = "nearest_hd") -> dict:
    v = np.asarray(df[column], dtype=float)
    return {
        "n": int(v.size),
        "median": float(np.median(v)),
        "q25": float(np.percentile(v, 25)),
        "q75": float(np.percentile(v, 75)),
        "mean": float(v.mean()),
        "min": float(v.min()),
        "max": float(v.max()),
        **{"pct_le_%d" % t: float((v <= t).mean()) for t in (1, 2, 3, 4, 5, 6)},
    }


def round1_reference_distance(peptides: Sequence[str], round1_peptides: Sequence[str]) -> pd.DataFrame:
    """Distance from the *initial* task-specific sequence space.

    For Round 1 members the distance is their own nearest neighbour **excluding self**
    (internal spacing); for later rounds it is the distance to the Round-1 reference set.
    The two quantities answer different questions and must be labelled as such whenever
    they appear on one axis.
    """
    ref = [str(r).strip().upper() for r in round1_peptides]
    ref_set = sorted(set(ref))
    rows = []
    for p in peptides:
        q = str(p).strip().upper()
        if q in ref_set:
            others = [r for r in ref_set if r != q]
            d = min(grouping.hamming(q, r) for r in others) if others else np.nan
            kind = "round1_internal_spacing"
        else:
            d = min(grouping.hamming(q, r) for r in ref_set)
            kind = "distance_to_round1"
        rows.append({"peptide": q, "distance": d, "definition": kind})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- OOD
def feature_ood_percentile(features: pd.DataFrame, reference: pd.DataFrame,
                           columns: Optional[Sequence[str]] = None) -> np.ndarray:
    """Distance-to-reference percentile: 1.0 = as far out as the most extreme reference row.

    Uses a standardised Euclidean distance to the reference centroid, then converts each
    candidate's distance into its percentile inside the reference distribution. This is a
    descriptive novelty score over the feature space, not a probability of failure.
    """
    cols = list(columns or CFG.DNA_FEATURES)
    scaler = StandardScaler().fit(reference[list(cols)].to_numpy(dtype=float))
    ref_z = scaler.transform(reference[list(cols)].to_numpy(dtype=float))
    cand_z = scaler.transform(features[list(cols)].to_numpy(dtype=float))
    ref_d = np.linalg.norm(ref_z, axis=1)
    cand_d = np.linalg.norm(cand_z, axis=1)
    return np.searchsorted(np.sort(ref_d), cand_d, side="right") / float(len(ref_d))


# --------------------------------------------------------------------------- clustering
def cluster_features(features: pd.DataFrame, k: int = 8, seed: int = 42,
                     columns: Optional[Sequence[str]] = None) -> Tuple[np.ndarray, Dict[str, object]]:
    """KMeans on standardised features. The cluster label is a *selection aid*, not a finding.

    Predictions and ranks are deliberately **not** used as clustering input: clusters must
    describe sequence space, not model output, otherwise "cluster coverage" would be
    circular.
    """
    cols = list(columns) if columns else list(CFG.FEATURES)
    x = features[list(cols)].to_numpy(dtype=float)
    z = StandardScaler().fit_transform(x)
    km = KMeans(n_clusters=int(k), random_state=int(seed), n_init=10)
    labels = km.fit_predict(z)
    pca = PCA(n_components=2, random_state=int(seed)).fit(z)
    meta = {"k": int(k), "seed": int(seed), "inertia": float(km.inertia_),
            "explained_variance_first2": float(pca.explained_variance_ratio_.sum()),
            "columns_used": list(cols)}
    return labels, meta


def cluster_coverage(labels: Sequence[int]) -> pd.DataFrame:
    s = pd.Series(list(labels), name="cluster")
    vc = s.value_counts().sort_index()
    return pd.DataFrame({"cluster": vc.index.astype(int), "n": vc.to_numpy()})


# --------------------------------------------------------------------------- diversity
def diversity_select(candidates: pd.DataFrame, n_select: int, id_col: str = "construct_id",
                     peptide_col: str = "peptide", min_hd: int = 3) -> pd.DataFrame:
    """Greedy max-min selection: prefer high rank, but enforce a minimum Hamming separation.

    Ties fall back to the existing row order (which is the model ranking), so the result is
    deterministic. Enforcing ``min_hd`` is a design decision that trades some model score
    for sequence-space coverage; it is reported, not hidden.
    """
    if n_select <= 0:
        raise SelectionError("n_select must be positive")
    chosen: List[int] = []
    chosen_peps: List[str] = []
    for idx, row in candidates.iterrows():
        pep = str(row[peptide_col]).upper()
        if chosen_peps and min(grouping.hamming(pep, q) for q in chosen_peps) < min_hd:
            continue
        chosen.append(idx)
        chosen_peps.append(pep)
        if len(chosen) >= n_select:
            break
    if len(chosen) < n_select:
        raise SelectionError(
            "only %d/%d candidates satisfy min_hd>=%d; relax the constraint explicitly rather "
            "than silently returning fewer rows" % (len(chosen), n_select, min_hd))
    return candidates.loc[chosen].copy()


def human_review_placeholder(candidates: pd.DataFrame, n_shortlist: int,
                             columns: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Produce the review sheet that a human then annotates.

    The ``review_decision`` column is intentionally empty: the historical choice was made by
    a researcher reading this kind of sheet. Automating it here would fabricate a decision
    process that did not happen.
    """
    cols = list(columns or [c for c in ("construct_id", "peptide", "Consensus", "cluster",
                                        "nearest_hd", "feature_ood_percentile")
                            if c in candidates.columns])
    sheet = candidates.head(int(n_shortlist))[cols].copy()
    sheet["review_decision"] = ""
    sheet["review_note"] = ""
    return sheet
