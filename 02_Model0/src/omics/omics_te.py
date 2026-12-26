# -*- coding: utf-8 -*-
"""Transcriptome × proteome integration and the TE / TE_residual label.

Faithful port of ``GM-指标/gm_clean.py`` plus the (historically scriptless) join to the
CDS database that produced ``111-GM.csv``.

The label is a *transcriptome–proteome expression proxy*, not a measured translation
efficiency. The OLS residual step has almost no effect on this dataset:
Spearman(TE_GM, TE_residual) = 0.9990 and only 4.1% of genes change decile. That is a
fact about the data, not a claim, and is reported by the stage.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression

from common import validation as V

TPM_COLS = ["GM-1_tpm", "GM-2_tpm", "GM-3_tpm"]
PROTEIN_COLS = ["GM-1", "GM-2", "GM-3"]
CDS_LEN = 30


def compute_te_labels(transcript: pd.DataFrame, protein: pd.DataFrame,
                      cds: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Return (labels, qc_flow, regression_info).

    labels columns: GENEID, TE_GM, TE_residual, GM_tpm_mean, GM_protein_mean, mRNA_30nt
    """
    V.require_columns(transcript, ["id"] + TPM_COLS, "transcriptome table")
    V.require_columns(protein, ["protein_id", "DIA_Qvalue"] + PROTEIN_COLS, "proteome table")
    V.require_columns(cds, ["GeneID", "mRNA_seq"], "CDS database")

    t = transcript.rename(columns={"id": "GENEID"}).copy()
    p = protein.rename(columns={"protein_id": "GENEID"}).copy()
    t["GENEID"] = t["GENEID"].astype(str)
    p["GENEID"] = p["GENEID"].astype(str)
    for c in TPM_COLS:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    for c in PROTEIN_COLS + ["DIA_Qvalue"]:
        p[c] = pd.to_numeric(p[c], errors="coerce")

    steps = []
    def rec(step, before, after, criterion, note=""):
        steps.append({"Step": step, "Input_n": int(before), "Excluded_n": int(before - after),
                      "Output_n": int(after), "Criterion": criterion, "Note": note})

    data = pd.merge(t, p, on="GENEID", how="inner")
    rec("S0 inner merge (transcriptome x proteome)", len(data), len(data), "GENEID exact match", "start")

    n = len(data)
    data = data.dropna(subset=TPM_COLS + PROTEIN_COLS)
    rec("S1 dropna on 3 TPM + 3 protein", n, len(data), "complete cases only")

    n = len(data)
    data["GM_tpm_mean"] = data[TPM_COLS].mean(axis=1)
    data = data[data["GM_tpm_mean"] > 1]
    rec("S2 GM_tpm_mean > 1", n, len(data), "mean TPM over 3 replicates > 1")

    n = len(data)
    data["GM_protein_mean"] = data[PROTEIN_COLS].mean(axis=1)
    data = data[data["GM_protein_mean"] > 0]
    rec("S3 GM_protein_mean > 0", n, len(data), "mean protein intensity > 0")

    n = len(data)
    data = data[data["DIA_Qvalue"] <= 0.01]
    rec("S4 DIA_Qvalue <= 0.01", n, len(data), "DIA identification q-value")

    n = len(data)
    data["transcript_CV"] = data[TPM_COLS].std(axis=1) / data[TPM_COLS].mean(axis=1)
    data = data[data["transcript_CV"] < 0.5]
    rec("S5 transcript_CV < 0.5", n, len(data), "SD/mean across 3 replicates (ddof=1)")

    n = len(data)
    data["protein_CV"] = data[PROTEIN_COLS].std(axis=1) / data[PROTEIN_COLS].mean(axis=1)
    data = data[data["protein_CV"] < 0.5]
    rec("S6 protein_CV < 0.5", n, len(data), "SD/mean across 3 replicates (ddof=1)")

    # non-positive replicates would make log2 infinite / undefined
    nonpos = int((data[TPM_COLS].values <= 0).sum() + (data[PROTEIN_COLS].values <= 0).sum())

    log_prot = np.log2(data[PROTEIN_COLS].values)
    log_tpm = np.log2(data[TPM_COLS].values)
    data = data.assign(TE_GM=(log_prot - log_tpm).mean(axis=1))

    n = len(data)
    lo, hi = data["TE_GM"].quantile(0.01), data["TE_GM"].quantile(0.99)
    data = data[(data["TE_GM"] >= lo) & (data["TE_GM"] <= hi)]
    rec("S7 TE_GM within 1st-99th percentile", n, len(data), "[%.6f, %.6f]" % (lo, hi))

    X = data[["GM_tpm_mean"]].values
    y = data["TE_GM"].values
    reg = LinearRegression().fit(X, y)
    data = data.assign(TE_residual=y - reg.predict(X))

    info = {
        "ols_slope": float(reg.coef_[0]),
        "ols_intercept": float(reg.intercept_),
        "ols_r2": float(reg.score(X, y)),
        "n_after_te_trim": int(len(data)),
        "nonpositive_replicate_cells": nonpos,
        "independent_variable": "raw GM_tpm_mean (not log-transformed)",
        "te_gm_formula": "mean_i[ log2(protein_i) - log2(TPM_i) ] over the 3 GM replicates",
    }

    labels = data[["GENEID", "TE_GM", "TE_residual", "GM_tpm_mean", "GM_protein_mean"]].copy()

    # join the first 30 nt of the CDS (historically a separate, scriptless step).
    # Identifier convention: the proteome table carries an 'ncbi_' prefix, the CDS table
    # does not. Normalise BOTH sides first, otherwise the inner join silently yields 0 rows.
    labels["GENEID"] = labels["GENEID"].astype(str).str.replace("^ncbi_", "", regex=True)
    cds2 = cds[["GeneID", "mRNA_seq"]].copy()
    cds2["GENEID"] = cds2["GeneID"].astype(str).str.replace("^ncbi_", "", regex=True)
    cds2["mRNA_30nt"] = cds2["mRNA_seq"].astype(str).str.strip().str.upper().str.slice(0, CDS_LEN)
    before = len(labels)
    labels = labels.merge(cds2[["GENEID", "mRNA_30nt"]], on="GENEID", how="inner")
    rec("S8 inner join to CDS database (mRNA_30nt)", before, len(labels),
        "gene present in the CDS table")
    kept = len(labels) / before if before else 1.0
    if before and (kept == 0 or kept < 0.5):
        raise RuntimeError(
            "CDS join kept only %d of %d genes: identifier conventions almost certainly "
            "differ between the proteome and the CDS table" % (len(labels), before))
    if kept < 0.9:
        print("WARNING: CDS join kept %d of %d genes (%.1f%%)"
              % (len(labels), before, 100 * kept))

    labels = labels.sort_values("GENEID").reset_index(drop=True)
    info["n_final"] = int(len(labels))
    return labels, pd.DataFrame(steps), info


def label_relationship(labels: pd.DataFrame) -> dict:
    """Descriptive facts about the label that Methods must not overstate."""
    from scipy.stats import spearmanr
    rho = float(spearmanr(labels["TE_GM"], labels["TE_residual"])[0])
    q1 = pd.qcut(labels["TE_GM"], 10, labels=False, duplicates="drop")
    q2 = pd.qcut(labels["TE_residual"], 10, labels=False, duplicates="drop")
    moved = int((q1 != q2).sum())
    return {"spearman_TE_GM_vs_TE_residual": rho,
            "n_decile_changed": moved,
            "pct_decile_changed": 100.0 * moved / len(labels)}
