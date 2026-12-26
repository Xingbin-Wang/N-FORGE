# -*- coding: utf-8 -*-
"""Model-0 sequence features (41) — faithful port of the historical implementation.

Source of truth
---------------
``FEATURES-GM.py`` (natural 3,084 genes), with the identical implementations in
``100W-0502-final.py`` (million library) and ``extract_predict_200_v2.py`` (Round 1
designs). The three historical functions were byte-identical; Phase 1 verified numerical
identity on 3,084 natural + 3,000 library sequences for the 35 non-RNA features.

DO NOT change any definition here without a recorded CHANGELOG entry: the frozen models
were trained on exactly these columns, in this order.

Position convention (easy to get wrong)
---------------------------------------
``pos1_*`` describes ``peptide[1]`` = **P2**, not P1. P1 is the invariant initiator Met and
is represented by ``M_charge`` / ``M_cleavage``.

Missing-value convention (historical)
-------------------------------------
``MFE*_missing`` flags are computed BEFORE ``fillna(0)``; the matrix then has zeros in
place of failed MFE values. A genuine MFE of 0.00 (no stable structure, very common for
15-mers) is therefore indistinguishable from a filled value *by number* — the flag is the
only discriminator, and it is 0 for every natural training gene.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import rnafold_utils as RF

# ------------------------------------------------------------------ constants (verbatim)
AA_CHARGE = {'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'E': -1, 'Q': 0, 'G': 0,
             'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0,
             'T': 0, 'W': 0, 'Y': 0, 'V': 0, 'X': 0}
AA_HYDRO = {'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5, 'Q': -3.5, 'E': -3.5,
            'G': -0.4, 'H': -3.2, 'I': 4.5, 'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8,
            'P': -1.6, 'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2, 'X': 0}
AA_POLARITY = {'D': 1, 'E': 1, 'K': 1, 'R': 1, 'H': 1, 'S': 1, 'T': 1, 'N': 1, 'Q': 1,
               'Y': 1, 'C': 1, 'A': 0, 'V': 0, 'L': 0, 'I': 0, 'M': 0, 'F': 0, 'W': 0,
               'G': 0, 'P': 0, 'X': 0}
AA_CATEGORY = {'K': '1', 'R': '1', 'D': '2', 'E': '2',
               'A': '3', 'V': '3', 'L': '3', 'I': '3', 'M': '3', 'F': '3', 'W': '3',
               'S': '4', 'T': '4', 'N': '4', 'Q': '4', 'Y': '4', 'C': '4',
               'P': '5', 'G': '5', 'H': '5', 'X': '0'}
CLEAVAGE_SET = ['G', 'A', 'S', 'T', 'P', 'C']
HYDRO_SET = 'AILMVFW'

FEATURE_ORDER = [
    "MFE_15nt", "MFE_per_nt_15", "MFE_30nt", "MFE_per_nt_30", "GC_15", "GC_30",
    "M_charge", "M_cleavage",
    "pos1_category", "pos1_charge", "pos1_hydro", "pos1_polarity",
    "pos2_category", "pos2_charge", "pos2_hydro", "pos2_polarity",
    "pos3_category", "pos3_charge", "pos3_hydro", "pos3_polarity",
    "seg5_7_total_charge", "seg5_7_mean_hydro", "seg5_7_polarity_ratio",
    "seg8_10_total_charge", "seg8_10_mean_hydro", "seg8_10_polarity_ratio",
    "global_total_charge", "global_mean_hydro", "global_polarity_ratio",
    "KR_rich", "DE_rich", "polyK", "KxxD", "P_rich", "Hydro_stretch",
    "mean_codon_freq", "min_codon_freq", "low_freq_ratio_q25", "std_codon_freq",
    "MFE15_missing", "MFE30_missing",
]

CATEGORICAL = ["pos1_category", "pos2_category", "pos3_category"]
RNA_FEATURES = ["MFE_15nt", "MFE_per_nt_15", "MFE_30nt", "MFE_per_nt_30"]

# One fixed high-frequency codon per residue (historical table; used for DNA generation too)
CODON_TABLE = {
    'F': 'TTT', 'L': 'CTG', 'I': 'ATT', 'M': 'ATG', 'V': 'GTG', 'S': 'TCT', 'P': 'CCT',
    'T': 'ACT', 'A': 'GCT', 'Y': 'TAT', 'H': 'CAT', 'Q': 'CAG', 'N': 'AAT', 'K': 'AAA',
    'D': 'GAT', 'E': 'GAA', 'C': 'TGT', 'R': 'AGA', 'G': 'GGT', 'W': 'TGG',
}
STOP_CODONS = ("TAA", "TAG", "TGA")

_CODON_TABLE_3 = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'CTT': 'L', 'CTC': 'L', 'CTA': 'L',
    'CTG': 'L', 'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'GTT': 'V', 'GTC': 'V',
    'GTA': 'V', 'GTG': 'V', 'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S', 'CCT': 'P',
    'CCC': 'P', 'CCA': 'P', 'CCG': 'P', 'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A', 'TAT': 'Y', 'TAC': 'Y', 'TAA': '*',
    'TAG': '*', 'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q', 'AAT': 'N', 'AAC': 'N',
    'AAA': 'K', 'AAG': 'K', 'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E', 'TGT': 'C',
    'TGC': 'C', 'TGA': '*', 'TGG': 'W', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G',
    'GGG': 'G',
}


# ------------------------------------------------------------------ small helpers
def translate(seq: str) -> str:
    """Translate a nucleotide sequence without Biopython (identical to Seq.translate(to_stop=False))."""
    s = "".join(str(seq).split()).upper()
    return "".join(_CODON_TABLE_3.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def calc_gc(seq: str) -> float:
    return (seq.count('G') + seq.count('C')) / len(seq) if seq else 0.0


def build_codon_dict(codon_xlsx) -> tuple[dict, float]:
    """Load the P. pastoris codon-usage table and its 25th-percentile threshold."""
    df = pd.read_excel(codon_xlsx)
    df["codon"] = df["codon"].astype(str).str.upper()
    d = dict(zip(df["codon"], df["frequency_per_thousand"]))
    return d, float(df["frequency_per_thousand"].quantile(0.25))


def extract_codon_features(seq: str, codon_dict: dict, threshold: float) -> dict:
    codons = [seq[i:i + 3] for i in range(0, len(seq) - 2, 3)]
    freqs = np.array([codon_dict.get(c, np.nan) for c in codons], dtype=float)
    if len(freqs) == 0:
        return {'mean_codon_freq': np.nan, 'min_codon_freq': np.nan,
                'low_freq_ratio_q25': np.nan, 'std_codon_freq': np.nan}
    return {'mean_codon_freq': float(np.nanmean(freqs)),
            'min_codon_freq': float(np.nanmin(freqs)),
            'low_freq_ratio_q25': float(np.mean(freqs < threshold)),
            'std_codon_freq': float(np.nanstd(freqs))}


def detect_motifs(peptide: str) -> dict:
    return {
        'KR_rich': int(sum(peptide.count(x) for x in 'KR') >= 3),
        'DE_rich': int(sum(peptide.count(x) for x in 'DE') >= 3),
        'polyK': int('KKK' in peptide),
        'KxxD': int(any(peptide[i] == 'K' and peptide[i + 3] == 'D'
                        for i in range(len(peptide) - 3))),
        'P_rich': int(peptide.count('P') >= 2),
        'Hydro_stretch': int(any(all(aa in HYDRO_SET for aa in peptide[i:i + 4])
                                 for i in range(len(peptide) - 3))),
    }


def extract_features_from_aa(peptide: str) -> dict:
    """Amino-acid-level features. ``pos{i}`` uses ``peptide[i]`` (i = 1..3 → P2..P4)."""
    peptide = peptide.upper()
    f = {}
    f['M_charge'] = AA_CHARGE.get(peptide[0], 0) if peptide else 0
    f['M_cleavage'] = int(peptide[1] in CLEAVAGE_SET) if len(peptide) > 1 else 0
    for i in range(1, 4):
        aa = peptide[i] if len(peptide) > i else 'X'
        f[f'pos{i}_category'] = int(AA_CATEGORY.get(aa, '0'))
        f[f'pos{i}_charge'] = AA_CHARGE.get(aa, 0)
        f[f'pos{i}_hydro'] = AA_HYDRO.get(aa, 0)
        f[f'pos{i}_polarity'] = AA_POLARITY.get(aa, 0)

    def segment(seg, prefix):
        f[f'{prefix}_total_charge'] = sum(AA_CHARGE.get(a, 0) for a in seg)
        f[f'{prefix}_mean_hydro'] = float(np.mean([AA_HYDRO.get(a, 0) for a in seg])) if seg else 0.0
        f[f'{prefix}_polarity_ratio'] = float(np.mean([AA_POLARITY.get(a, 0) for a in seg])) if seg else 0.0

    segment(peptide[4:7], "seg5_7")
    segment(peptide[7:10], "seg8_10")
    segment(peptide[:10], "global")
    f.update(detect_motifs(peptide[:10]))
    return f


def extract_features_from_dna(seq: str) -> dict:
    return extract_features_from_aa(translate(seq))


# ------------------------------------------------------------------ full matrix
def compute_features(df: pd.DataFrame, seq_col: str, codon_dict: dict, threshold: float,
                     rnafold: bool = True, rnafold_path=None, timeout: int = 10,
                     frozen_mfe: pd.DataFrame | None = None,
                     strict_rnafold: bool = False) -> pd.DataFrame:
    """Compute the 41 Model-0 features for a table of sequences.

    Parameters
    ----------
    seq_col        column holding the 30-nt sequence
    rnafold        True  -> call RNAfold for the four MFE features
                   False -> take them from ``frozen_mfe`` (join on sequence), else fail
    frozen_mfe     DataFrame with columns [seq_col, MFE_15nt, MFE_30nt] used when rnafold=False
    strict_rnafold if True, a missing/invalid RNAfold raises instead of producing a flag

    Returns a new DataFrame with the 41 feature columns in ``FEATURE_ORDER``.
    """
    seqs = df[seq_col].astype(str).str.strip().str.upper().tolist()
    if rnafold:
        if not RF.is_available(rnafold_path):
            msg = ("RNAfold is not available. Either install ViennaRNA (see README section "
                   "'RNAfold') or run this stage against the frozen feature table "
                   "(run_all.py --frozen-features).")
            if strict_rnafold:
                raise RuntimeError(msg)
            raise RuntimeError(msg)
        mfe15 = [RF.fold_window(s, 15, explicit=rnafold_path, timeout=timeout) for s in seqs]
        mfe30 = [RF.fold_window(s, 30, explicit=rnafold_path, timeout=timeout) for s in seqs]
        v15 = [r.mfe if r.ok else None for r in mfe15]
        v30 = [r.mfe if r.ok else None for r in mfe30]
        mfe_source = "rnafold:%s" % (RF.version(rnafold_path) or "unknown-version")
    else:
        if frozen_mfe is None:
            raise RuntimeError("frozen_mfe is required when rnafold=False")
        tmp = frozen_mfe[[seq_col, "MFE_15nt", "MFE_30nt"]].copy()
        tmp["_k"] = tmp[seq_col].astype(str).str.strip().str.upper()
        tmp = tmp.drop_duplicates("_k").set_index("_k")
        v15 = [tmp["MFE_15nt"].get(s, None) for s in seqs]
        v30 = [tmp["MFE_30nt"].get(s, None) for s in seqs]
        mfe_source = "frozen_table"

    rows = []
    for s, m15, m30 in zip(seqs, v15, v30):
        r = {
            "MFE_15nt": m15,
            "MFE_per_nt_15": (m15 / 15) if m15 is not None else None,
            "MFE_30nt": m30,
            "MFE_per_nt_30": (m30 / 30) if m30 is not None else None,
            "GC_15": calc_gc(s[:15]),
            "GC_30": calc_gc(s[:30]),
        }
        r.update(extract_features_from_dna(s))
        r.update(extract_codon_features(s, codon_dict, threshold))
        # historical order: missing flags from the pre-fill state
        r["MFE15_missing"] = int(r["MFE_15nt"] is None or (isinstance(r["MFE_15nt"], float) and np.isnan(r["MFE_15nt"])))
        r["MFE30_missing"] = int(r["MFE_30nt"] is None or (isinstance(r["MFE_30nt"], float) and np.isnan(r["MFE_30nt"])))
        rows.append(r)

    out = pd.DataFrame(rows)[FEATURE_ORDER]
    out = out.fillna(0)          # historical: fillna(0) after flags
    out = out.astype({c: int for c in CATEGORICAL + ["M_charge", "M_cleavage", "KR_rich",
                                                     "DE_rich", "polyK", "KxxD", "P_rich",
                                                     "Hydro_stretch", "MFE15_missing",
                                                     "MFE30_missing"]})
    out.attrs["mfe_source"] = mfe_source
    return out
