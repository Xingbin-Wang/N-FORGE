# -*- coding: utf-8 -*-
"""Input-table validation. Every stage declares what it needs; nothing is silently fixed.

Guards that exist because they actually failed once in this project:

* an inner join that silently returns zero rows because identifier formats differ
  (``library_id`` vs ``Experiment-ID``) — :func:`guard_join` refuses a loss > 20 %;
* a feature matrix with the right count but the wrong order — :func:`check_feature_frame`
  compares the *order*, not just the set;
* a codon table with a different q25 — checked in :mod:`common.aa_tables`.

Missing-value policy is explicit per column and never an implicit ``fillna`` that changes
scientific meaning.
"""
from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd

import config as CFG


class ValidationError(ValueError):
    """Raised when an input table does not satisfy the declared contract."""


def require_columns(df: pd.DataFrame, columns: Iterable[str], table: str = "table") -> None:
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValidationError("%s is missing required columns: %s (has: %s)"
                              % (table, missing, list(df.columns)[:30]))


def require_no_missing(df: pd.DataFrame, columns: Iterable[str], table: str = "table") -> None:
    for c in columns:
        n = int(df[c].isna().sum())
        if n:
            raise ValidationError("%s column %r has %d missing values" % (table, c, n))


def check_peptides(series: pd.Series, name: str = "peptide_10aa") -> None:
    s = series.astype(str).str.strip().str.upper()
    bad_len = s.str.len() != 10
    bad_start = s.str[0] != "M"
    bad_aa = ~s.str.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{10}")
    if bad_len.any() or bad_start.any() or bad_aa.any():
        i = int(np.where((bad_len | bad_start | bad_aa).to_numpy())[0][0])
        raise ValidationError(
            "%s: %d invalid peptides; first offender %r (len=%d, starts_with_M=%s)"
            % (name, int((bad_len | bad_start | bad_aa).sum()), s.iloc[i], len(s.iloc[i]), s.iloc[i][:1] == "M")
        )


def check_dna(series: pd.Series, name: str = "mRNA_30nt") -> None:
    s = series.astype(str).str.strip().str.upper().str.replace("U", "T", regex=False)
    bad = (s.str.len() != 30) | ~s.str.fullmatch(r"[ACGT]{30}") | (s.str[:3] != "ATG")
    if bad.any():
        i = int(np.where(bad.to_numpy())[0][0])
        raise ValidationError("%s: %d invalid 30 nt DNA; first offender %r" % (name, int(bad.sum()), s.iloc[i]))


def check_unique(df: pd.DataFrame, column: str, table: str = "table") -> None:
    n_dup = int(df[column].duplicated().sum())
    if n_dup:
        raise ValidationError("%s: column %r has %d duplicated values" % (table, column, n_dup))


def check_feature_frame(df: pd.DataFrame, table: str = "feature matrix") -> None:
    """Order matters: the frozen models were fitted on this exact column order."""
    cols = list(df.columns)
    if tuple(cols) != tuple(CFG.FEATURES):
        missing = [c for c in CFG.FEATURES if c not in cols]
        extra = [c for c in cols if c not in CFG.FEATURES]
        raise ValidationError(
            "%s feature order/set mismatch.\n  expected (%d): %s\n  got (%d): %s\n"
            "  missing=%s extra=%s"
            % (table, len(CFG.FEATURES), list(CFG.FEATURES), len(cols), cols, missing, extra)
        )


def check_category_values(df: pd.DataFrame) -> None:
    for c in CFG.CAT_FEATURES:
        vals = set(pd.to_numeric(df[c], errors="coerce").dropna().astype(int).unique())
        illegal = vals - set(CFG.CATEGORY_VALUES[c])
        if illegal:
            raise ValidationError("%s contains illegal category values %s (legal: %s)"
                                  % (c, sorted(illegal), CFG.CATEGORY_VALUES[c]))


def guard_join(before: int, after: int, what: str = "join", max_loss: float = 0.20) -> None:
    """Refuse a join that drops more than ``max_loss`` of the rows."""
    if before == 0:
        raise ValidationError("%s: left table is empty" % what)
    lost = 1.0 - after / float(before)
    if lost > max_loss:
        raise ValidationError(
            "%s dropped %.1f%% of rows (%d -> %d). Identifier formats probably differ; "
            "normalise them explicitly instead of accepting the loss."
            % (what, 100 * lost, before, after)
        )


def phenotype_class(log2fc: Sequence[float]) -> np.ndarray:
    """Four-tier phenotype bin used by the XGBRanker pair quotas.

    Cuts are on the FC scale and converted to log2 so the binning is defined on the
    same quantity regardless of whether the caller passes log2FC.
    """
    y = np.asarray(log2fc, dtype=float)
    cuts = [np.log2(c) for c in CFG.PHENOTYPE_CUTS_FC]
    labels = np.asarray(CFG.PHENOTYPE_LABELS)[np.digitize(y, cuts)]
    return labels


def strong_from_fc(fc: Sequence[float], threshold: float = CFG.STRONG_FC) -> np.ndarray:
    return (np.asarray(fc, dtype=float) > float(threshold)).astype(int)


def mean_fc_to_log2(mean_fc: Sequence[float], eps: float = 0.0) -> np.ndarray:
    """``log2FC = log2(Mean_FC)``.

    No epsilon is added historically: every observed Mean_FC in all three rounds is
    strictly positive (min 0.0156), so the transform is well defined. An explicit
    non-positive guard is raised instead of silently dropping rows.
    """
    v = np.asarray(mean_fc, dtype=float)
    if np.any(v <= 0):
        raise ValidationError("Mean_FC must be strictly positive for log2; found %s"
                              % v[v <= 0][:5].tolist())
    return np.log2(v + eps)
