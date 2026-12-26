# -*- coding: utf-8 -*-
"""Input validation. A failure raises; it is never downgraded to a warning."""
from __future__ import annotations

import numpy as np
import pandas as pd

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
_STOPS = {"TAA", "TAG", "TGA"}
_B1 = "TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG"
_B2 = "TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG"
_B3 = "TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: aa for a, b, c, aa in zip(_B1, _B2, _B3, _AA)}


def translate(dna: str) -> str:
    dna = str(dna).upper().replace("U", "T")
    return "".join(CODON.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def check_master(df: pd.DataFrame, features, *, expect_n=None, strict=True) -> pd.DataFrame:
    """Run the invariant checks and return a per-check table."""
    rows = []

    def add(name, expected, actual, ok):
        rows.append(dict(Check=name, Expected=expected, Actual=actual,
                         Verdict="PASS" if ok else "FAIL"))

    add("n_rows", expect_n if expect_n else len(df), len(df),
        (len(df) == expect_n) if expect_n else True)
    add("construct_id_unique", True, df["construct_id"].is_unique, df["construct_id"].is_unique)
    seq = df["peptide_10aa"].astype(str).str.upper()
    add("peptide_len_10", len(df), int((seq.str.len() == 10).sum()),
        bool((seq.str.len() == 10).all()))
    add("peptide_starts_M", len(df), int(seq.str.startswith("M").sum()),
        bool(seq.str.startswith("M").all()))
    dna = df["mRNA_30nt"].astype(str).str.upper().str.replace("U", "T", regex=False)
    add("dna_len_30", len(df), int((dna.str.len() == 30).sum()),
        bool((dna.str.len() == 30).all()))
    add("dna_starts_ATG", len(df), int(dna.str.startswith("ATG").sum()),
        bool(dna.str.startswith("ATG").all()))
    no_stop = dna.apply(lambda s: all(s[i:i + 3] not in _STOPS for i in range(0, 30, 3)))
    add("no_internal_stop", len(df), int(no_stop.sum()), bool(no_stop.all()))
    tr = [translate(s) for s in dna]
    add("dna_translates_to_peptide", 0, int(sum(a != b for a, b in zip(tr, seq))),
        all(a == b for a, b in zip(tr, seq)))
    if "Mean_FC" in df.columns and "log2FC" in df.columns:
        d = np.abs(np.log2(pd.to_numeric(df["Mean_FC"], errors="coerce")) - df["log2FC"])
        add("log2FC_matches_Mean_FC", len(df), int((d <= 1e-6).sum()),
            bool((d <= 1e-6).all()))
    missing = [f for f in features if f not in df.columns]
    add("all_features_present", "none missing", missing or "none", not missing)
    if features:
        nanf = int(df[list(features)].isna().any(axis=1).sum())
        add("no_feature_NaN", 0, nanf, nanf == 0)

    out = pd.DataFrame(rows)
    if strict and (out.Verdict == "FAIL").any():
        raise ValueError("input validation failed://n%s"
                         % out[out.Verdict == "FAIL"].to_string(index=False))
    return out
