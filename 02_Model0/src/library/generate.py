# -*- coding: utf-8 -*-
"""Re-implementation of the two historical million-candidate generation rules.

IMPORTANT
---------
The historical generators used ``random.choice`` inside a multiprocessing pool with **no
random seed**, so re-running them can never reproduce the frozen ``pichia_100w.csv``
files. This module therefore exists to document and reproduce the *rules*, not the
*sequences*. Any analysis that depends on the actual candidates must use the frozen CSVs.

Two rule sets (both start with an invariant initiator Met):
  allow_m_after_p1=True   -> historical "M-version": residues drawn from all 20 amino acids,
                             P/C <= 3, at most 2 Met in total, no stop codon.
  allow_m_after_p1=False  -> historical "no-M version": residues drawn from the 19
                             non-Met amino acids, P/C <= 2, at most 1 Met, no stop codon,
                             and no ATG after the initiator codon.
"""
from __future__ import annotations

import numpy as np

from features.features_model0 import CODON_TABLE, STOP_CODONS

AA20 = list(CODON_TABLE.keys())
AA19 = [a for a in AA20 if a != "M"]


def generate_peptide(rng: np.random.Generator, allow_m_after_p1: bool,
                     max_p: int, max_c: int, max_m: int, length: int = 10) -> str:
    pool = AA20 if allow_m_after_p1 else AA19
    while True:
        pep = "M" + "".join(rng.choice(pool, length - 1))
        if any(pep[i] == pep[i + 1] == pep[i + 2] for i in range(len(pep) - 2)):
            continue
        if pep.count("P") > max_p or pep.count("C") > max_c:
            continue
        if pep.count("M") > max_m:
            continue
        if encode_dna(pep) is None:
            continue
        return pep


def encode_dna(peptide: str) -> str | None:
    """Fixed high-frequency codon per residue; None if a stop codon or a second ATG appears."""
    dna = "".join(CODON_TABLE[a] for a in peptide)
    if any(s in dna for s in STOP_CODONS):
        return None
    first = dna.find("ATG")
    if first == -1:
        return None
    if "ATG" in dna[first + 3:]:
        return None
    return dna


def generate_library(n: int, version: str, seed: int | None = None) -> list[dict]:
    """Generate ``n`` peptides under one historical rule set.

    ``version`` is 'M' or 'noM'. A seed may be supplied for *reproducible new*
    libraries; the historical libraries had none, so a seeded run is a new object and
    must never be presented as the frozen library.
    """
    if version == "M":
        kw = dict(allow_m_after_p1=True, max_p=3, max_c=3, max_m=2)
    elif version == "noM":
        kw = dict(allow_m_after_p1=False, max_p=2, max_c=2, max_m=1)
    else:
        raise ValueError("version must be 'M' or 'noM'")

    rng = np.random.default_rng(seed if seed is not None else 0)
    out, seen = [], set()
    while len(out) < n:
        pep = generate_peptide(rng, **kw)
        if pep in seen:
            continue
        dna = encode_dna(pep)
        seen.add(pep)
        out.append({"seq_id": len(out) + 1, "peptide": pep, "mRNA_30nt": dna})
    return out
