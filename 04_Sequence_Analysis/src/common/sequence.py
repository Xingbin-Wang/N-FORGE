# -*- coding: utf-8 -*-
"""Sequence definitions shared by every stage.

Two polarity notions live here and must never be merged:

  1. the 11-residue wide polar set, which drives `*_polarity_ratio` and `pos*_polarity`;
  2. the eight-class partition, which drives the local descriptors and the class motifs.

They disagree for the same peptide, so a substitution between them silently changes
a published number.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# ---------------------------------------------------------------- scales
KD_HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# notion 1 — 11-residue wide polar set (used by the 35 canonical features)
POLAR_SET_11 = set("DEKRHSTNQYC")

# notion 2 — eight-class partition (used by the local descriptors and class motifs)
AA_CLASSES = {
    "POLAR_UNCHARGED": ["S", "T", "N", "Q"],
    "POSITIVE_BASIC": ["K", "R", "H"],
    "NEGATIVE_ACIDIC": ["D", "E"],
    "HYDROPHOBIC_ALIPHATIC": ["A", "V", "I", "L", "M"],
    "AROMATIC": ["F", "W", "Y"],
    "GLYCINE": ["G"],
    "PROLINE": ["P"],
    "CYSTEINE": ["C"],
}
CLASS_CODE = {
    "POLAR_UNCHARGED": "O",        # nO = polar uNcharged
    "POSITIVE_BASIC": "B",         # Basic
    "NEGATIVE_ACIDIC": "A",        # Acidic
    "HYDROPHOBIC_ALIPHATIC": "H",  # Hydrophobic
    "AROMATIC": "R",               # aRomatic
    "GLYCINE": "G",
    "PROLINE": "P",
    "CYSTEINE": "C",
}
AA2CLASS = {aa: cls for cls, aas in AA_CLASSES.items() for aa in aas}
POLAR_UNCHARGED = set(AA_CLASSES["POLAR_UNCHARGED"])
POSITIVE_BASIC = set(AA_CLASSES["POSITIVE_BASIC"])
NEGATIVE_ACIDIC = set(AA_CLASSES["NEGATIVE_ACIDIC"])
ALL_POLAR_CHARGED = POLAR_UNCHARGED | POSITIVE_BASIC | NEGATIVE_ACIDIC
HYDROPHOBIC = set(AA_CLASSES["HYDROPHOBIC_ALIPHATIC"]) | set(AA_CLASSES["AROMATIC"])
AA20 = set(KD_HYDROPATHY)


def aa_to_code(aa: str) -> str:
    return CLASS_CODE.get(AA2CLASS.get(str(aa).strip().upper(), ""), "?")


def class_sequence(peptide: str) -> str:
    """Eight-class code string over P2-P10 (M1 excluded)."""
    return "".join(aa_to_code(a) for a in str(peptide).strip().upper()[1:10])


# ---------------------------------------------------------------- local descriptors
SEGMENTS = {"p24": (0, 3), "p57": (3, 6), "p810": (6, 9)}
LOCAL_FEATURES = [
    "local_polar_uncharged_count", "local_polar_all_count", "local_max_polar_run",
    "local_adjacent_polar_pairs", "local_max_hydro_run", "local_adjacent_hydro_pairs",
    "local_polar_hydro_transitions", "p24_polar_count", "p24_hydrophobic_count",
    "p57_polar_count", "p57_hydrophobic_count", "p810_polar_count",
    "p810_hydrophobic_count",
]


def _max_run(flags) -> int:
    best = cur = 0
    for x in flags:
        cur = cur + 1 if x else 0
        best = max(best, cur)
    return best


def local_features(peptide: str) -> dict:
    """The 13 pre-specified local descriptors, computed over P2-P10."""
    v = str(peptide).strip().upper()[1:10]
    pol_u = np.array([a in POLAR_UNCHARGED for a in v])
    pol_a = np.array([a in ALL_POLAR_CHARGED for a in v])
    hyd = np.array([a in HYDROPHOBIC for a in v])
    row = {
        "local_polar_uncharged_count": int(pol_u.sum()),
        "local_polar_all_count": int(pol_a.sum()),
        "local_max_polar_run": _max_run(pol_a),
        "local_adjacent_polar_pairs": int(np.sum(pol_a[:-1] & pol_a[1:])),
        "local_max_hydro_run": _max_run(hyd),
        "local_adjacent_hydro_pairs": int(np.sum(hyd[:-1] & hyd[1:])),
        "local_polar_hydro_transitions": int(np.sum(pol_a[:-1] != pol_a[1:])),
    }
    for name, (a, b) in SEGMENTS.items():
        row["%s_polar_count" % name] = int(pol_a[a:b].sum())
        row["%s_hydrophobic_count" % name] = int(hyd[a:b].sum())
    return row


# ---------------------------------------------------------------- motif indicators
def exact_motif_indicators(sequences, k: int):
    """Return (labels, matrix) for exact k-mer motifs.

    labels[j] = (motif, position_label_or_None, definition)
      POSITION_SPECIFIC : motif occurring at one fixed start offset
      POSITION_AGNOSTIC : motif occurring anywhere in P2-P10
    """
    seqs = [str(s).strip().upper()[1:10] for s in sequences]
    n = len(seqs)
    span = 9
    labels = []
    for start in range(0, span - k + 1):
        observed = sorted({s[start:start + k] for s in seqs if len(s) == span and "?" not in s[start:start + k]})
        for motif in observed:
            labels.append((motif, "P%d" % (start + 2), "POSITION_SPECIFIC"))
    anywhere = set()
    for s in seqs:
        if len(s) != span:
            continue
        for start in range(0, span - k + 1):
            anywhere.add(s[start:start + k])
    for motif in sorted(anywhere):
        labels.append((motif, None, "POSITION_AGNOSTIC"))

    matrix = np.zeros((n, len(labels)), dtype=bool)
    for j, (motif, pos, definition) in enumerate(labels):
        if definition == "POSITION_SPECIFIC":
            start = int(pos[1:]) - 2
            matrix[:, j] = [(len(s) == span and s[start:start + k] == motif) for s in seqs]
        else:
            matrix[:, j] = [(len(s) == span and motif in s) for s in seqs]
    return labels, matrix


def class_motif_indicators(sequences, k: int):
    """Return (labels, matrix) for physicochemical-class motifs."""
    seqs = [class_sequence(s) for s in sequences]
    n = len(seqs)
    span = 9
    labels = []
    for start in range(0, span - k + 1):
        observed = sorted({s[start:start + k] for s in seqs
                           if len(s) == span and "?" not in s[start:start + k]})
        for code in observed:
            labels.append((code, "P%d" % (start + 2), "POSITION_SPECIFIC"))
    anywhere = set()
    for s in seqs:
        if len(s) != span:
            continue
        for start in range(0, span - k + 1):
            anywhere.add(s[start:start + k])
    for code in sorted(anywhere):
        if "?" in code:
            continue
        labels.append((code, None, "POSITION_AGNOSTIC"))

    matrix = np.zeros((n, len(labels)), dtype=bool)
    for j, (code, pos, definition) in enumerate(labels):
        if definition == "POSITION_SPECIFIC":
            start = int(pos[1:]) - 2
            matrix[:, j] = [(len(s) == span and s[start:start + k] == code) for s in seqs]
        else:
            matrix[:, j] = [(len(s) == span and code in s) for s in seqs]
    return labels, matrix


def add_local_columns(dataset: pd.DataFrame, seq_col: str = "peptide_10aa") -> pd.DataFrame:
    lf = pd.DataFrame([local_features(s) for s in dataset[seq_col]], index=dataset.index)
    return pd.concat([dataset, lf], axis=1)
