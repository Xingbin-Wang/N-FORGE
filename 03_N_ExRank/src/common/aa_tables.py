# -*- coding: utf-8 -*-
"""Amino-acid property lookup tables and the standard (highest-frequency) DNA code.

These tables are the *frozen* definitions used to build the 35 canonical features.
They are reproduced verbatim from the historical frozen extractor so that the
public package computes exactly the same numbers. Do not "improve" them.

Reference: reference/pichia_codon_usage.xlsx (30 identical copies exist across the
historical project; sha256 2c635131... ; q25 over all 64 codons = 7.6).
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd

AA = list("ACDEFGHIKLMNPQRSTVWY")
VALID_DNA = set("ACGT")

#: Formal charge at pH ~7. K/R = +1, D/E = -1, H = 0 (historical definition; H is
#: annotated as polar/category-5 rather than charged in this feature set).
AA_CHARGE = {"A": 0, "R": 1, "N": 0, "D": -1, "C": 0, "E": -1, "Q": 0, "G": 0, "H": 0,
             "I": 0, "L": 0, "K": 1, "M": 0, "F": 0, "P": 0, "S": 0, "T": 0, "W": 0,
             "Y": 0, "V": 0}

#: Kyte-Doolittle hydropathy.
AA_HYDRO = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
            "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
            "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}

#: Historical binary polarity annotation (charged + polar uncharged = 1).
AA_POLARITY = {"D": 1, "E": 1, "K": 1, "R": 1, "H": 1, "S": 1, "T": 1, "N": 1, "Q": 1,
               "Y": 1, "C": 1, "A": 0, "V": 0, "L": 0, "I": 0, "M": 0, "F": 0, "W": 0,
               "G": 0, "P": 0}

#: 1=positive, 2=negative, 3=hydrophobic, 4=polar, 5=special. This is the ordinal
#: category used by pos1/2/3_category (a categorical, not a magnitude).
AA_CATEGORY = {"K": 1, "R": 1, "D": 2, "E": 2, "A": 3, "V": 3, "L": 3, "I": 3, "M": 3,
               "F": 3, "W": 3, "S": 4, "T": 4, "N": 4, "Q": 4, "Y": 4, "C": 4,
               "P": 5, "G": 5, "H": 5}

#: Second residue that permits Met-aminopeptidase cleavage (feature definition).
#: NOTE: the library generator additionally allows V in its design-space rule
#: (M_CLEAVABLE_SECOND_AA = GASTPCV). That is a generation constraint, not the
#: M_cleavage feature; the two are intentionally different and must not be merged.
M_CLEAVE = set("GASTPC")

#: Any 4 consecutive residues all inside this set => Hydro_stretch = 1.
HYDRO_STRETCH_SET = set("AFILMVW")

#: Standard genetic code (DNA alphabet).
CODON2AA = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
STOP_CODONS = frozenset(c for c, a in CODON2AA.items() if a == "*")


class CodonTableError(ValueError):
    """Raised when the supplied codon-usage table does not match the frozen semantics."""


def load_codon_table(path: Path) -> Tuple[pd.DataFrame, Dict[str, float], Dict[str, str], float]:
    """Load the Pichia codon-usage table and derive the standard DNA code.

    Returns
    -------
    (frame, freq_by_codon, highest_freq_codon_by_aa, q25)

    Semantics frozen by the historical pipeline:
      * ``q25`` is the 25th percentile over **all 64 codons, stop codons included**;
      * stop codons are excluded only from the synonymous *generation* space;
      * the highest-frequency codon must be unique for every amino acid.
    """
    d = pd.read_excel(path)
    missing = {"codon", "aa", "frequency_per_thousand"} - set(d.columns)
    if missing:
        raise CodonTableError("codon table missing columns: %s" % sorted(missing))
    d = d.dropna(subset=["codon", "aa", "frequency_per_thousand"]).copy()
    d["codon"] = d["codon"].astype(str).str.upper().str.strip().str.replace("U", "T", regex=False)
    d["aa"] = d["aa"].astype(str).str.strip()
    d["frequency_per_thousand"] = pd.to_numeric(d["frequency_per_thousand"], errors="raise")

    bad = d.loc[~d["codon"].str.fullmatch(r"[ACGT]{3}"), "codon"]
    if not bad.empty:
        raise CodonTableError("invalid codons: %s" % bad.tolist())

    freq = dict(zip(d["codon"], d["frequency_per_thousand"].astype(float)))
    q25 = float(np.percentile(d["frequency_per_thousand"].astype(float).to_numpy(), 25))

    sense = d[~d["aa"].isin(["Stop", "*"])].copy()
    if set(sense["aa"]) != set(AA):
        raise CodonTableError(
            "codon table must contain exactly the 20 standard amino acids (Stop excluded); got %s"
            % sorted(set(sense["aa"]))
        )
    high: Dict[str, str] = {}
    for aa, g in sense.groupby("aa"):
        mx = g["frequency_per_thousand"].max()
        winners = g.loc[g["frequency_per_thousand"] == mx, "codon"].tolist()
        if len(winners) != 1:
            raise CodonTableError("%s: highest-frequency codon is not unique: %s" % (aa, winners))
        high[aa] = winners[0]
    return d, freq, high, q25


def assert_frozen_q25(q25: float, expected: float = 7.6, tol: float = 1e-9) -> None:
    """Guard: a different q25 means a different codon table or different semantics."""
    if abs(float(q25) - float(expected)) > tol:
        raise CodonTableError(
            "Historical low-frequency q25 expected %.1f, got %.6f. "
            "Do not silently change codon-table semantics." % (expected, q25)
        )


def standard_dna(peptide: str, high: Dict[str, str]) -> str:
    """Encode a 10-aa peptide with the highest-frequency codon of each residue.

    Because M has a single codon (ATG), every standard DNA starts with ATG.
    """
    p = str(peptide).strip().upper()
    if len(p) != 10 or p[0] != "M" or any(a not in high for a in p):
        raise ValueError("Invalid peptide_10aa: %r" % (p,))
    return "".join(high[a] for a in p)


def translate(dna: str) -> str:
    """Translate a 30 nt coding sequence; raise on malformed input or stop codons."""
    s = str(dna).strip().upper().replace("U", "T")
    if len(s) != 30 or any(c not in VALID_DNA for c in s):
        raise ValueError("Invalid 30 nt DNA: %r" % (dna,))
    peptide = "".join(CODON2AA.get(s[i:i + 3], "?") for i in range(0, 30, 3))
    if "?" in peptide or "*" in peptide:
        raise ValueError("Cannot translate %s -> %s" % (s, peptide))
    return peptide


def synonymous_codons(codon_table_frame: pd.DataFrame) -> Dict[str, list]:
    """Sense codons per amino acid, sorted by descending frequency (deterministic)."""
    d = codon_table_frame
    sense = d[~d["aa"].isin(["Stop", "*"])].copy()
    out: Dict[str, list] = {}
    for aa, g in sense.groupby("aa"):
        g = g.sort_values(["frequency_per_thousand", "codon"], ascending=[False, True])
        out[aa] = g["codon"].tolist()
    return out
