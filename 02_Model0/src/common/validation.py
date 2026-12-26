# -*- coding: utf-8 -*-
"""Input checks with actionable error messages.

The historical scripts assumed perfectly shaped inputs and failed with opaque pandas
errors (or, worse, silently produced a wrong-shaped merge). These helpers make the
failure mode explicit without changing any numerical rule.
"""
from __future__ import annotations

import pandas as pd

from .paths import MissingInput

VALID_BASES = set("ACGTU")


class InputError(RuntimeError):
    """Raised when an input file exists but does not have the expected structure."""


def require_columns(df: pd.DataFrame, columns, what: str) -> None:
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise InputError(
            "%s is missing required column(s): %s\nFound columns: %s"
            % (what, ", ".join(missing), ", ".join(map(str, df.columns[:20])))
        )


def require_numeric(df: pd.DataFrame, columns, what: str) -> None:
    bad = []
    for c in columns:
        s = pd.to_numeric(df[c], errors="coerce")
        if s.isna().any():
            bad.append("%s (%d non-numeric)" % (c, int(s.isna().sum())))
    if bad:
        raise InputError("%s has non-numeric values in: %s" % (what, "; ".join(bad)))


def require_sequence_column(df: pd.DataFrame, column: str, what: str,
                            length: int | None = None) -> None:
    require_columns(df, [column], what)
    seqs = df[column].astype(str).str.strip().str.upper()
    bad = []
    for i, s in enumerate(seqs):
        if not s or set(s) - VALID_BASES:
            bad.append((i, s[:40]))
            if len(bad) >= 5:
                break
    if bad:
        raise InputError("%s column '%s' contains invalid nucleotide sequences, e.g. %s"
                         % (what, column, bad))
    if length is not None:
        wrong = seqs.str.len() != length
        if wrong.any():
            raise InputError("%s column '%s': %d row(s) are not exactly %d nt (first: %s)"
                             % (what, column, int(wrong.sum()), length,
                                seqs[wrong].iloc[0][:40]))


def require_unique(df: pd.DataFrame, column: str, what: str) -> None:
    n = int(df[column].duplicated().sum())
    if n:
        raise InputError("%s has %d duplicated value(s) in '%s'; expected unique identifiers"
                         % (what, n, column))


def require_no_missing(df: pd.DataFrame, columns, what: str) -> None:
    bad = {c: int(df[c].isna().sum()) for c in columns if df[c].isna().any()}
    if bad:
        raise InputError("%s has missing values in: %s" % (what, bad))


def check_file_exists(path, what: str):
    from pathlib import Path
    p = Path(path)
    if not p.is_file():
        raise MissingInput("%s not found: %s" % (what, p))
    return p
