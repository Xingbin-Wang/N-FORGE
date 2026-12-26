# -*- coding: utf-8 -*-
"""Automatic Round-1 identity / sequence / prediction guards.

External review found 163/163 exact Experiment-ID-to-DNA matches and zero duplicate
IDs. This module turns that check into a hard gate: if any identity, sequence or
frozen-prediction check fails, the transfer analysis raises ``Round1GuardError``
instead of emitting formal statistics.

Nothing here changes the authoritative 177-row fluorescence table.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


class Round1GuardError(RuntimeError):
    """Raised when the Round-1 inputs do not satisfy the frozen identity contract."""


def arm(eid: object) -> str:
    s = str(eid).upper()
    if s.startswith("DIY"):
        return "DIY"
    if s.startswith("G") and not s.startswith("H"):
        return "G"
    return s[0]


def _norm_dna(s: object) -> str:
    return str(s).strip().upper().replace("U", "T")


def assert_round1_match(design: pd.DataFrame, fluorescence: pd.DataFrame,
                        expected_n: int = 163, expected_unique_dna: int = 154,
                        pred_tol: float = 1e-6, check_predictions: bool = True,
                        report_path: Path | None = None) -> dict:
    """Validate the artificial-design subset before any transfer statistic is written."""
    from features.features_model0 import FEATURE_ORDER, translate
    from model0.models import load_frozen, predict_frozen

    d, f = design.copy(), fluorescence.copy()
    for frame in (d, f):
        frame.columns = [str(c).strip().lstrip("\ufeff") for c in frame.columns]

    for col in ("Experiment-ID", "mRNA_30nt"):
        if col not in d or col not in f:
            raise Round1GuardError("missing required column '%s' in design/fluorescence table" % col)

    d["Experiment-ID"] = d["Experiment-ID"].astype(str).str.strip()
    f["Experiment-ID"] = f["Experiment-ID"].astype(str).str.strip()
    d["_dna"] = d["mRNA_30nt"].map(_norm_dna)
    f["_dna"] = f["mRNA_30nt"].map(_norm_dna)

    checks: dict[str, object] = {
        "design_rows": int(len(d)),
        "fluorescence_rows": int(len(f)),
        "design_id_unique": bool(d["Experiment-ID"].is_unique),
        "fluorescence_id_unique": bool(f["Experiment-ID"].is_unique),
        # The authoritative table legitimately contains repeated DNA (different constructs
        # can share a sequence). This is reported, not treated as an identity failure; the
        # aggregation rule is checked on the artificial subset below.
        "fluorescence_duplicate_dna_rows": int(len(f) - f["_dna"].nunique()),
    }
    failures = [k for k in ("design_id_unique", "fluorescence_id_unique") if not checks[k]]

    # Natural references belong to the Model-0 training set: exclude before joining.
    art = f[f["Experiment-ID"].map(arm) != "G"]
    checks["natural_reference_excluded"] = int(len(f) - len(art))
    mg = d[["Experiment-ID", "_dna"] + [c for c in FEATURE_ORDER if c in d.columns]].merge(
        art[["Experiment-ID", "_dna"]], on="Experiment-ID", how="inner",
        suffixes=("_design", "_fluorescence"), validate="one_to_one")
    checks["matched_artificial_designs"] = int(len(mg))
    checks["expected_artificial_designs"] = int(expected_n)
    if len(mg) != expected_n:
        failures.append("matched_artificial_designs")

    dna_bad = int((mg["_dna_design"] != mg["_dna_fluorescence"]).sum())
    checks["experiment_id_dna_mismatches"] = dna_bad
    if dna_bad:
        failures.append("experiment_id_dna_mismatches")

    seq = mg["_dna_design"]
    checks["dna_length_30"] = bool((seq.str.len() == 30).all())
    checks["starts_with_ATG"] = bool(seq.str.startswith("ATG").all())
    peptides = seq.map(translate)
    checks["translates_to_10_aa"] = bool((peptides.str.len() == 10).all())
    checks["translation_starts_with_M"] = bool(peptides.str.startswith("M").all())
    for k in ("dna_length_30", "starts_with_ATG", "translates_to_10_aa",
              "translation_starts_with_M"):
        if not checks[k]:
            failures.append(k)

    checks["unique_dna_n"] = int(seq.nunique())
    checks["duplicate_dna_constructs"] = int(len(seq) - seq.nunique())
    checks["duplicate_dna_aggregation_rule"] = "mean log2FC per unique DNA (equal weight per sequence)"
    if checks["unique_dna_n"] != expected_unique_dna:
        failures.append("unique_dna_n")

    if check_predictions:
        need = [c for c in FEATURE_ORDER if c not in mg.columns]
        pred_cols = [c for c in ("pred_lasso", "pred_rf", "pred_catboost") if c in mg.columns]
        if need or len(pred_cols) != 3:
            failures.append("frozen_prediction_input_columns")
            checks["frozen_prediction_input_missing"] = need
        else:
            recomputed = predict_frozen(mg[FEATURE_ORDER].reset_index(drop=True), load_frozen())
            delta = {c: float(np.abs(recomputed[c].values - mg[c].values.astype(float)).max())
                     for c in pred_cols}
            checks["frozen_prediction_max_abs_delta"] = delta
            checks["frozen_prediction_tolerance"] = float(pred_tol)
            if max(delta.values()) > pred_tol:
                failures.append("frozen_prediction_max_abs_delta")

    checks["status"] = "PASS" if not failures else "FAIL"
    checks["failures"] = failures
    if report_path is not None:
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(
            __import__("json").dumps(checks, ensure_ascii=False, indent=2, default=str),
            encoding="utf-8")
    if failures:
        raise Round1GuardError("Round-1 guard failed: %s (report: %s)" % (failures, report_path))
    return checks
