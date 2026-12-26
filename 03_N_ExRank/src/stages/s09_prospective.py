# -*- coding: utf-8 -*-
"""Module 9 — prospective next-batch evaluation (time-out-of-sample).

Scientific status
-----------------
A prospective evaluation here means: a model frozen **before** a batch was synthesised is
used to score that batch, and the frozen scores are then compared with the phenotypes that
the batch produced. It is a time-out-of-sample check **on the selected experimental panel**.
It is *not* an unbiased estimate of generalisation over the whole unexplored sequence
space, because the panel itself was chosen with the help of the same model (range
restriction) and, in Round 3, with diversity-aware human review.

Two cycles exist:

    Cycle 1   frozen V1  ->  Round 2   (n = 90)
    Cycle 2   frozen V2  ->  Round 3   (n = 51 measured; 53 designed, 2 failed)

V3 has **no** subsequent independent batch and therefore no prospective value. This module
raises rather than inventing one.

Score provenance is part of the input contract
----------------------------------------------
``score_column`` and ``dna_column`` are required arguments: the same batch can be scored on
its standard DNA (selection-time score) or on its final synthesised DNA, and on different
percentile scopes. Those are different quantities. See
``docs/PROSPECTIVE_SCORE_LINEAGE.md`` for the frozen definitions of each column.
"""
from __future__ import annotations

from typing import Dict, Optional, Sequence

import numpy as np
import pandas as pd

import config as CFG
from common import stats, validation


class ProspectiveError(ValueError):
    """Raised when a prospective evaluation is requested on an undefined basis."""


REQUIRED_COLUMNS = ("construct_id", "Mean_FC")


def validate_panel(df: pd.DataFrame, score_column: str, expected_n: Optional[int] = None) -> None:
    validation.require_columns(df, list(REQUIRED_COLUMNS) + [score_column], "prospective panel")
    validation.check_unique(df, "construct_id", "prospective panel")
    if expected_n is not None and len(df) != expected_n:
        raise ProspectiveError(
            "panel has %d constructs, expected %d. Do not silently pad or trim: the panel "
            "size is part of the frozen design." % (len(df), expected_n))
    if df[score_column].isna().any():
        raise ProspectiveError("score column %r has missing values" % score_column)


def evaluate_panel(df: pd.DataFrame, score_column: str, cycle_label: str,
                   n_boot: int = CFG.N_BOOT, n_perm: int = CFG.N_PERM,
                   seed: int = CFG.SEED, n_jobs_note: str = "") -> Dict[str, object]:
    """Point estimates, bootstrap intervals and permutation p-values for one panel."""
    validate_panel(df, score_column)
    score = df[score_column].to_numpy(dtype=float)
    fc = df["Mean_FC"].to_numpy(dtype=float)
    ids = df["construct_id"].astype(str).to_numpy()

    out: Dict[str, object] = {
        "cycle": cycle_label,
        "score_column": score_column,
        "n": int(len(df)),
        "k_at_primary": stats.k_for(len(df), CFG.PRIMARY_BUDGET),
        "n_strong": int(validation.strong_from_fc(fc).sum()),
        "strong_prevalence": float(validation.strong_from_fc(fc).mean()),
    }

    point = stats.metrics_row(score, fc, ids, CFG.PRIMARY_BUDGET)
    out.update({k: point[k] for k in ("Spearman", "NDCG", "HR", "EF")})

    # --- Spearman: bootstrap CI + two-sided permutation null
    bs = stats.bootstrap_spearman(score, df["log2FC"].to_numpy(dtype=float), n_boot=n_boot, seed=seed)
    out["Spearman_ci_low"] = bs["ci_low"]
    out["Spearman_ci_high"] = bs["ci_high"]

    rng = np.random.default_rng(seed + 1)
    null = np.empty(n_perm, dtype=float)
    y = df["log2FC"].to_numpy(dtype=float)
    for i in range(n_perm):
        null[i] = stats.spearman_rho(score, rng.permutation(y))
    out["Spearman_p_perm"] = stats.permutation_p_two_sided(point["Spearman"], null)

    # --- EF: bootstrap CI + one-sided enrichment null
    be = stats.bootstrap_ef(score, fc, ids, CFG.PRIMARY_BUDGET, n_boot=n_boot, seed=seed + 2)
    out["EF_ci_low"] = be["ci_low"]
    out["EF_ci_high"] = be["ci_high"]

    rng2 = np.random.default_rng(seed + 3)
    null_ef = np.empty(n_perm, dtype=float)
    for i in range(n_perm):
        # Permute the continuous outcome (equivalently the Strong flags), not the 0/1 flags
        # fed to a `>1.9` test -- doing the latter would make every null prevalence zero.
        fc_shuffled = rng2.permutation(fc)
        null_ef[i] = stats.enrichment_factor_at_q(score, fc_shuffled, ids, CFG.PRIMARY_BUDGET)[0]
    out["EF_p_perm"] = stats.permutation_p_one_sided(point["EF"], null_ef)

    out["NDCG_ci_note"] = "no interval computed (secondary metric)"
    out["n_boot"] = int(n_boot)
    out["n_perm"] = int(n_perm)
    out["note"] = n_jobs_note or (
        "time-out-of-sample evaluation on the selected experimental panel; "
        "not an unbiased estimate over the unexplored sequence space")
    return out


def budget_table(df: pd.DataFrame, score_column: str, cycle_label: str,
                 budgets: Sequence[float] = CFG.BUDGETS) -> pd.DataFrame:
    """EF / HR / NDCG at each budget. The primary operating point stays 20 %."""
    validate_panel(df, score_column)
    score = df[score_column].to_numpy(dtype=float)
    fc = df["Mean_FC"].to_numpy(dtype=float)
    ids = df["construct_id"].astype(str).to_numpy()
    rows = []
    for q in budgets:
        r = stats.metrics_row(score, fc, ids, q)
        r.update({"cycle": cycle_label, "budget_q": float(q),
                  "is_primary": bool(abs(q - CFG.PRIMARY_BUDGET) < 1e-12)})
        rows.append(r)
    return pd.DataFrame(rows)


def compare_cycles(table_a: Dict[str, object], table_b: Dict[str, object]) -> pd.DataFrame:
    """Side-by-side display only.

    The two cycles differ in candidate source, preselection intensity and selection
    objective, so this returns a descriptive comparison table and deliberately **no**
    head-to-head test and **no** difference estimate.
    """
    keys = ("cycle", "n", "k_at_primary", "Spearman", "Spearman_ci_low", "Spearman_ci_high",
            "Spearman_p_perm", "NDCG", "HR", "EF", "EF_ci_low", "EF_ci_high", "EF_p_perm",
            "strong_prevalence")
    rows = []
    for t in (table_a, table_b):
        rows.append({k: t.get(k) for k in keys})
    df = pd.DataFrame(rows)
    df.attrs["caveat"] = ("PARALLEL PROSPECTIVE EVALUATIONS, NOT A HEAD-TO-HEAD MODEL COMPARISON: "
                          "Round 2 and Round 3 candidates come from different generators with "
                          "different preselection and different selection objectives.")
    return df


def v3_status() -> Dict[str, object]:
    """V3 has no subsequent independent experimental batch."""
    return {
        "model_generation": "V3",
        "prospective_status": "NOT_AVAILABLE",
        "reason": "no subsequent independent experimental batch has been measured; "
                  "Round 3 is part of the V3 training set",
        "do_not_substitute": "internal grouped-CV metrics must not be reported in place of a "
                             "prospective value",
    }


def assert_no_v3_prospective(requested_generation: str) -> None:
    if str(requested_generation).upper() == "V3":
        raise ProspectiveError(
            "V3 has no prospective evaluation. Round 3 is inside the V3 training set, so any "
            "'V3 -> Round 3' number would be in-sample. Leave the cell empty.")
