# -*- coding: utf-8 -*-
"""Module 2 — the 35 canonical features.

Definition freeze
-----------------
The 35 features are reproduced exactly as in the frozen extractor
(``frozenV2_feature_extractor.py``, sha256 archived in the internal archive).
No feature is added, removed, renamed or re-windowed here.

Important details that are easy to get wrong:

* ``pos1_*`` / ``pos2_*`` / ``pos3_*`` describe peptide positions **2 / 3 / 4**
  (``p[i]`` for i = 1..3), not position 1. The initiator Met enters the feature set
  only through ``M_cleavage`` (which reads ``p[1]``) and the segment/global summaries.
* ``seg5_7`` = ``p[4:7]``, ``seg8_10`` = ``p[7:10]``, ``global`` = ``p[0:10]``.
* ``Hydro_stretch`` scans 4-residue windows starting at 0..6 (7 windows).
* ``low_freq_ratio_q25`` uses the **strict** comparison ``freq < 7.6``.
* ``std_codon_freq`` uses the population SD (``ddof=0``), not the sample SD.

The 27 peptide-only features are invariant within a synonymous codon family; only
the 8 DNA features change. ``split_features`` exposes that split so the second-stage
codon search does not recompute the peptide features.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np
import pandas as pd

import config as CFG
from common import aa_tables as AA
from common import paths, rnafold_utils

_KXXD = re.compile(r"K..D")


def peptide_features(peptide: str) -> Dict[str, float]:
    """The 27 features that depend only on the amino-acid sequence."""
    p = str(peptide).strip().upper()
    if len(p) != 10 or p[0] != "M" or any(a not in AA.AA_CHARGE for a in p):
        raise ValueError("Invalid peptide_10aa: %r" % (peptide,))
    f: Dict[str, float] = {}
    f["M_cleavage"] = int(p[1] in AA.M_CLEAVE)

    for i in range(3):
        a = p[i + 1]
        j = i + 1
        f["pos%d_category" % j] = AA.AA_CATEGORY[a]
        f["pos%d_charge" % j] = AA.AA_CHARGE[a]
        f["pos%d_hydro" % j] = AA.AA_HYDRO[a]
        f["pos%d_polarity" % j] = AA.AA_POLARITY[a]

    for label, sub in (("seg5_7", p[4:7]), ("seg8_10", p[7:10]), ("global", p)):
        f["%s_total_charge" % label] = sum(AA.AA_CHARGE[a] for a in sub)
        f["%s_mean_hydro" % label] = float(np.mean([AA.AA_HYDRO[a] for a in sub]))
        f["%s_polarity_ratio" % label] = float(np.mean([AA.AA_POLARITY[a] for a in sub]))

    f["KR_rich"] = int(sum(p.count(a) for a in "KR") >= 3)
    f["DE_rich"] = int(sum(p.count(a) for a in "DE") >= 3)
    f["KxxD"] = int(bool(_KXXD.search(p)))
    f["P_rich"] = int(p.count("P") >= 2)
    f["Hydro_stretch"] = int(
        any(all(a in AA.HYDRO_STRETCH_SET for a in p[i:i + 4]) for i in range(0, 7))
    )
    return f


def dna_features(dna: str, codon_freq: Dict[str, float], q25: float,
                 mfe_15: float, mfe_30: float) -> Dict[str, float]:
    """The 8 features that depend on the nucleotide sequence."""
    s = str(dna).strip().upper().replace("U", "T")
    if len(s) != 30 or not s.startswith("ATG") or any(c not in AA.VALID_DNA for c in s):
        raise ValueError("Invalid 30 nt DNA: %r" % (dna,))
    codons = [s[i:i + 3] for i in range(0, 30, 3)]
    missing = [c for c in codons if c not in codon_freq]
    if missing:
        raise KeyError("codon frequencies missing for: %s" % sorted(set(missing)))
    arr = np.array([codon_freq[c] for c in codons], dtype=float)
    return {
        "MFE_15nt": float(mfe_15),
        "MFE_30nt": float(mfe_30),
        "GC_15": (s[:15].count("G") + s[:15].count("C")) / 15.0,
        "GC_30": (s.count("G") + s.count("C")) / 30.0,
        "mean_codon_freq": float(np.mean(arr)),
        "min_codon_freq": float(np.min(arr)),
        "low_freq_ratio_q25": float(np.mean(arr < q25)),
        "std_codon_freq": float(np.std(arr, ddof=0)),
    }


def feature_row(peptide: str, dna: str, codon_freq: Dict[str, float], q25: float,
                mfe_15: float, mfe_30: float) -> Dict[str, float]:
    """Full 35-feature row, in ``CFG.FEATURES`` order."""
    row: Dict[str, float] = {}
    row.update(dna_features(dna, codon_freq, q25, mfe_15, mfe_30))
    row.update(peptide_features(peptide))
    return {k: row[k] for k in CFG.FEATURES}


def _mfe_pair(dna: str, explicit: Optional[str]) -> tuple:
    """(MFE_15nt, MFE_30nt) with explicit failure instead of a silent zero."""
    r15 = rnafold_utils.fold_window(dna, 15, explicit=explicit)
    r30 = rnafold_utils.fold(dna, explicit=explicit)
    for r, tag in ((r15, "MFE_15nt"), (r30, "MFE_30nt")):
        if not r.ok:
            raise rnafold_utils.RnafoldUnavailable(
                "%s failed for %r: status=%s detail=%s" % (tag, dna, r.status, r.detail)
            )
    return r15.mfe, r30.mfe


def build_feature_matrix(records: Iterable[dict], codon_freq: Dict[str, float], q25: float,
                         rnafold_exe: Optional[str] = None, progress_every: int = 0) -> pd.DataFrame:
    """Compute a 35-column feature frame from ``(peptide, dna)`` records.

    ``records`` items must expose ``peptide`` and ``dna`` keys.
    """
    rows: List[Dict[str, float]] = []
    cache15: Dict[str, float] = {}
    for i, rec in enumerate(records):
        pep = str(rec["peptide"]).strip().upper()
        dna = str(rec["dna"]).strip().upper().replace("U", "T")
        if dna[:15] in cache15:
            m15 = cache15[dna[:15]]
            r30 = rnafold_utils.fold(dna, explicit=rnafold_exe)
            if not r30.ok:
                raise rnafold_utils.RnafoldUnavailable(
                    "MFE_30nt failed for %r: %s %s" % (dna, r30.status, r30.detail))
            m30 = r30.mfe
        else:
            m15, m30 = _mfe_pair(dna, rnafold_exe)
            cache15[dna[:15]] = m15
        rows.append(feature_row(pep, dna, codon_freq, q25, m15, m30))
        if progress_every and (i + 1) % progress_every == 0:
            print("  features: %d rows" % (i + 1), flush=True)
    return pd.DataFrame(rows, columns=list(CFG.FEATURES))


def split_features(df: pd.DataFrame) -> tuple:
    """(peptide-only 27-column frame, DNA 8-column frame)."""
    return df.loc[:, list(CFG.AA_FEATURES)], df.loc[:, list(CFG.DNA_FEATURES)]


def prepare_for_model(df: pd.DataFrame):
    """Return a model-ready copy: category columns as int-coded strings.

    Historical handling differs per learner and is applied in the model layer:
    RF uses ``OrdinalEncoder`` inside its pipeline (unknown = -1), CatBoost declares
    the three columns as native categoricals, XGBoost casts them to pandas
    ``category`` with the frozen universe. Nothing is one-hot encoded.
    """
    out = df.loc[:, list(CFG.FEATURES)].copy()
    for c in CFG.CAT_FEATURES:
        out[c] = pd.to_numeric(out[c], errors="coerce").fillna(-1).astype(int).astype(str)
    return out


def load_reference(which: str = "codon") -> Path:
    if which == "codon":
        return paths.locate_reference("pichia_codon_usage.xlsx")
    if which == "position_frequency":
        return paths.locate_reference("position_frequency.xlsx")
    raise ValueError("unknown reference %r" % which)
