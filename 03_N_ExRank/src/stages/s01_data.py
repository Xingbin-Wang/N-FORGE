# -*- coding: utf-8 -*-
"""Module 1 — training data assembly and supervision encoding.

Scope
-----
This module organises construct-level observations into the model input table and
defines the three supervision signals. It does **not** re-derive the wet-lab
normalisation: ``Mean_FC`` is taken as given by the experimental records, and the
public package never invents a fluorescence pipeline.

Accumulation states (frozen)
----------------------------
    V1 : Round 1                     n = 177   (163 designed + 14 natural references)
    V2 : Round 1 + Round 2           n = 267
    V3 : Round 1 + Round 2 + Round 3 n = 318   (Round 3 contributes 51 measured;
                                                53 designed, 2 construction failures)

Counting units
--------------
Construct level (row) is the statistical unit. In Round 1, 177 constructs correspond to
168 unique peptides and 168 unique DNA molecules: nine peptides were each measured
twice (identical DNA, two independent fluorescence records). Those nine pairs are kept
as separate rows — they are replicate observations of one construct, **not** synonymous
variants — and the grouped CV places each pair in the same group (HD = 0), so they
cannot straddle a train/test split.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional, Sequence

import numpy as np
import pandas as pd

import config as CFG
from common import paths, validation

#: Round label -> number of measured constructs in the accumulated training state.
ROUND_COUNTS = {"Round1": 177, "Round2": 90, "Round3": 51}
ACCUMULATED = {"V1": ("Round1",), "V2": ("Round1", "Round2"), "V3": ("Round1", "Round2", "Round3")}


def canonical_columns() -> list:
    return ["construct_id", "peptide", "dna", "round", "Mean_FC", "log2FC", "Strong",
            "design_type", "is_natural_reference"]


def load_master_table(path: Optional[Path] = None, round_col: str = "round",
                      id_col: str = "library_id", peptide_col: str = "peptide_10aa",
                      dna_col: str = "mRNA_30nt", fc_col: str = "Mean_FC",
                      design_col: str = "design_type") -> pd.DataFrame:
    """Read a construct-level master table into the canonical column schema.

    The historical tables use different column names per round; the mapping is explicit
    rather than guessed, and a mismatch raises instead of producing a table of NaNs.
    """
    p = Path(path) if path else paths.locate("MODEL_TABLE.csv")
    df = pd.read_csv(p, encoding="utf-8-sig")
    mapping = {id_col: "construct_id", peptide_col: "peptide", dna_col: "dna",
               round_col: "round", fc_col: "Mean_FC"}
    missing = [k for k in mapping if k not in df.columns]
    if missing:
        raise validation.ValidationError(
            "master table %s is missing columns %s (has: %s)" % (p.name, missing, list(df.columns)[:40]))
    out = df.rename(columns=mapping)
    out["construct_id"] = out["construct_id"].astype(str)
    out["peptide"] = out["peptide"].astype(str).str.strip().str.upper()
    out["dna"] = out["dna"].astype(str).str.strip().str.upper().str.replace("U", "T", regex=False)
    out["round"] = out["round"].astype(str)
    out["Mean_FC"] = pd.to_numeric(out["Mean_FC"], errors="raise")

    if "log2FC" not in out.columns:
        out["log2FC"] = validation.mean_fc_to_log2(out["Mean_FC"].to_numpy())
    else:
        out["log2FC"] = pd.to_numeric(out["log2FC"], errors="raise")

    out["Strong"] = validation.strong_from_fc(out["Mean_FC"].to_numpy())
    out["is_natural_reference"] = _infer_natural_reference(df, design_col)
    out["design_type"] = df[design_col].astype(str) if design_col in df.columns else ""

    validation.check_peptides(out["peptide"])
    validation.check_dna(out["dna"])
    validation.check_unique(out, "construct_id")
    return out


def _infer_natural_reference(raw: pd.DataFrame, design_col: str) -> pd.Series:
    """Flag natural-reference constructs when the table records it.

    Historically 14 of the 177 Round-1 constructs are natural N-terminal references
    (163 designed + 14 references; confirmed by the project owner). The flag is used for
    descriptive breakdowns only — it is never a model feature and never changes the
    training population: all 177 observations enter V1.
    """
    for c in ("is_natural_reference", "is_natural", "source"):
        if c in raw.columns:
            s = raw[c]
            if s.dtype == bool:
                return s.fillna(False)
            txt = s.astype(str).str.lower()
            return txt.str.contains("natural|native|reference|ref", regex=True)
    if design_col in raw.columns:
        txt = raw[design_col].astype(str).str.lower()
        return txt.str.contains("natural|native|reference", regex=True)
    return pd.Series(False, index=raw.index)


def build_model_table(df: pd.DataFrame, state: str = "V3") -> pd.DataFrame:
    """Restrict an assembled table to one accumulated state (V1 / V2 / V3)."""
    if state not in ACCUMULATED:
        raise ValueError("state must be one of %s" % list(ACCUMULATED))
    rounds = ACCUMULATED[state]
    sub = df[df["round"].isin(rounds)].copy().reset_index(drop=True)
    expected = sum(ROUND_COUNTS[r] for r in rounds)
    if len(sub) != expected:
        raise validation.ValidationError(
            "state %s expects %d constructs (%s), found %d. Do not silently continue: "
            "the accumulated counts are part of the frozen design."
            % (state, expected, " + ".join(str(ROUND_COUNTS[r]) for r in rounds), len(sub)))
    return sub


def data_summary(df: pd.DataFrame) -> Dict[str, object]:
    """Construct / peptide / DNA counts and the replicate structure."""
    pep_counts = df.groupby("peptide").size()
    dna_counts = df.groupby("dna").size()
    aa_multi_dna = df.groupby("peptide")["dna"].nunique()
    return {
        "n_constructs": int(len(df)),
        "n_unique_peptide": int(df["peptide"].nunique()),
        "n_unique_dna": int(df["dna"].nunique()),
        "n_replicated_peptides": int((pep_counts > 1).sum()),
        "n_rows_in_replicated_peptides": int(pep_counts[pep_counts > 1].sum()),
        "n_replicated_dna": int((dna_counts > 1).sum()),
        "n_peptides_with_multiple_dna": int((aa_multi_dna > 1).sum()),
        "n_strong": int(df["Strong"].sum()),
        "strong_prevalence": float(df["Strong"].mean()),
        "mean_fc_min": float(df["Mean_FC"].min()),
        "mean_fc_max": float(df["Mean_FC"].max()),
    }


def assert_log2_consistency(df: pd.DataFrame, tol: float = 1e-12) -> float:
    """``log2FC`` must equal ``log2(Mean_FC)``; returns the max absolute deviation."""
    dev = float(np.max(np.abs(np.log2(df["Mean_FC"].to_numpy()) - df["log2FC"].to_numpy())))
    if dev > tol:
        raise validation.ValidationError(
            "log2FC is not log2(Mean_FC): max deviation %.3e > %.1e" % (dev, tol))
    return dev
