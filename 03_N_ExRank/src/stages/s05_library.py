# -*- coding: utf-8 -*-
"""Module 5 — complementary candidate-library generation (Evolution / Motif / De novo).

Role in the design
------------------
The three libraries are deliberately complementary rather than competing:

* **Evolution** — local exploration around measured parents (1–5 residue substitutions,
  weighted by position, always changing residue identity);
* **Motif** — block recombination that preserves short functional fragments taken from
  measured peptides;
* **De novo** — position-wise sampling from the empirical amino-acid frequency of
  measured N-termini, optionally sharpened/flattened by a temperature.

Design-space guard rails (all three)
------------------------------------
* exactly 10 residues, always starting with M;
* internal P/C/W/M count <= 1 (the initiator M does not count);
* deterministic, set-based de-duplication.

Disclosure boundary
-------------------
The *real* parent peptides, motif blocks and position-frequency tables are research
assets. They are **not** shipped here: every generator takes them as an argument. The
demo uses synthetic parents. The historical library composition cannot be regenerated
from this package alone, by design.
"""
from __future__ import annotations

import random
from collections import Counter
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from common import aa_tables as AA

#: Internal residues whose count is limited in the design space.
SPECIAL_INTERNAL = ("P", "C", "W", "M")
MAX_INTERNAL_SPECIAL = 1


class DesignConstraintError(ValueError):
    """Raised when a sampling request cannot be satisfied under the design constraints."""


def validate_design(peptide: str) -> Tuple[bool, str]:
    """Return (ok, reason). Enforces length, initiator M, and the internal-special cap."""
    p = str(peptide).strip().upper()
    if len(p) != 10:
        return False, "length != 10"
    if p[0] != "M":
        return False, "does not start with M"
    if set(p) - set(AA.AA):
        return False, "non-standard residue"
    inner = p[1:]
    if sum(inner.count(a) for a in SPECIAL_INTERNAL) > MAX_INTERNAL_SPECIAL:
        return False, "internal P/C/W/M count > %d" % MAX_INTERNAL_SPECIAL
    return True, "ok"


def internal_special_count(peptide: str) -> int:
    inner = str(peptide).strip().upper()[1:]
    return sum(inner.count(a) for a in SPECIAL_INTERNAL)


def dedupe(sequences: Iterable[str]) -> List[str]:
    """Order-preserving de-duplication (the historical generators used ``set`` for O(1) checks)."""
    seen = set()
    out = []
    for s in sequences:
        if s not in seen:
            seen.add(s)
            out.append(s)
    return out


def weighted_sample_without_replacement(items: Sequence, weights: Sequence[float],
                                        k: int, rng: random.Random) -> List:
    """Weighted sampling without replacement (Efraimidis-Spirakis keys)."""
    if k > len(items):
        raise DesignConstraintError("cannot sample %d of %d items" % (k, len(items)))
    keyed = []
    for it, w in zip(items, weights):
        if w <= 0:
            continue
        u = rng.random()
        keyed.append((u ** (1.0 / w), it))
    keyed.sort(reverse=True)
    return [it for _, it in keyed[:k]]


# --------------------------------------------------------------------------- Evolution
def evolution_library(parents: Sequence[str], n_target: int, rng: Optional[random.Random] = None,
                      max_mutations: int = 5,
                      site_weights: Optional[Mapping[int, float]] = None,
                      max_attempts_factor: int = 200) -> List[str]:
    """Mutate measured parents at 1..``max_mutations`` internal positions.

    Sites are drawn without replacement and weighted by position; a chosen site always
    changes residue identity. All outputs satisfy :func:`validate_design`.
    """
    rng = rng or random.Random(0)
    parents = [str(p).strip().upper() for p in parents]
    for p in parents:
        ok, why = validate_design(p)
        if not ok:
            raise DesignConstraintError("invalid parent %r: %s" % (p, why))
    positions = list(range(1, 10))
    weights = [float(site_weights.get(i, 1.0)) if site_weights else 1.0 for i in positions]

    out: List[str] = []
    seen = set()
    attempts, max_attempts = 0, max(1000, n_target * max_attempts_factor)
    while len(out) < n_target and attempts < max_attempts:
        attempts += 1
        parent = rng.choice(parents)
        k = rng.randint(1, max_mutations)
        sites = weighted_sample_without_replacement(positions, weights, k, rng)
        residues = list(parent)
        for site in sites:
            alts = [a for a in AA.AA if a != residues[site]]
            residues[site] = rng.choice(alts)
        cand = "".join(residues)
        if cand in seen:
            continue
        ok, _ = validate_design(cand)
        if not ok:
            continue
        seen.add(cand)
        out.append(cand)
    if len(out) < n_target:
        raise DesignConstraintError(
            "only %d/%d valid unique mutants after %d attempts" % (len(out), n_target, attempts))
    return out


# --------------------------------------------------------------------------- Motif
def motif_library(blocks: Sequence[str], n_target: int, rng: Optional[random.Random] = None,
                  n_blocks: Tuple[int, int] = (2, 3), max_attempts_factor: int = 200) -> List[str]:
    """Recombine short blocks (3–4 residues) taken from measured peptides.

    ``blocks`` is the motif asset; the package never hard-codes it. A generated peptide is
    ``M`` followed by concatenated blocks trimmed/padded to nine residues.
    """
    rng = rng or random.Random(0)
    blocks = [str(b).strip().upper() for b in blocks if b]
    if not blocks:
        raise DesignConstraintError("motif block list is empty")
    out: List[str] = []
    seen = set()
    attempts, max_attempts = 0, max(1000, n_target * max_attempts_factor)
    while len(out) < n_target and attempts < max_attempts:
        attempts += 1
        k = rng.randint(*n_blocks)
        parts = [rng.choice(blocks) for _ in range(k)]
        body = "".join(parts)[:9]
        if len(body) < 9:
            body = (body + "".join(rng.choice(blocks) for _ in range(3)))[:9]
        cand = "M" + body
        if cand in seen:
            continue
        ok, _ = validate_design(cand)
        if not ok:
            continue
        seen.add(cand)
        out.append(cand)
    if len(out) < n_target:
        raise DesignConstraintError(
            "only %d/%d valid unique motif recombinants after %d attempts" % (len(out), n_target, attempts))
    return out


# --------------------------------------------------------------------------- De novo
def position_distributions(position_frequency: Mapping[int, Mapping[str, float]],
                           temperature: float = 1.0) -> Dict[int, Dict[str, float]]:
    """Normalise per-position residue frequencies, then apply a temperature.

    ``temperature < 1`` sharpens (more exploitative), ``> 1`` flattens (more diverse).
    The historical de-novo generator used exactly this family of tempered distributions.
    """
    if temperature <= 0:
        raise ValueError("temperature must be positive")
    out: Dict[int, Dict[str, float]] = {}
    for pos, dist in position_frequency.items():
        vals = {a: float(w) for a, w in dist.items() if float(w) > 0}
        if not vals:
            raise DesignConstraintError("position %s has no positive frequency" % pos)
        total = sum(vals.values())
        tempered = {a: (w / total) ** temperature for a, w in vals.items()}
        s = sum(tempered.values())
        out[int(pos)] = {a: w / s for a, w in tempered.items()}
    return out


def denovo_library(position_frequency: Mapping[int, Mapping[str, float]], n_target: int,
                   rng: Optional[random.Random] = None, temperature: float = 1.0,
                   positions: Sequence[int] = tuple(range(2, 11)),
                   max_attempts_factor: int = 200) -> List[str]:
    """Sample position-wise from the tempered empirical distributions (positions 2–10)."""
    rng = rng or random.Random(0)
    dists = position_distributions(position_frequency, temperature)
    missing = [p for p in positions if p not in dists]
    if missing:
        raise DesignConstraintError("position-frequency table missing positions %s" % missing)
    aa_list = {p: sorted(dists[p]) for p in positions}
    w_list = {p: [dists[p][a] for a in aa_list[p]] for p in positions}

    out: List[str] = []
    seen = set()
    attempts, max_attempts = 0, max(1000, n_target * max_attempts_factor)
    while len(out) < n_target and attempts < max_attempts:
        attempts += 1
        residues = ["M"]
        for p in positions:
            residues.append(rng.choices(aa_list[p], weights=w_list[p], k=1)[0])
        cand = "".join(residues)
        if cand in seen:
            continue
        ok, _ = validate_design(cand)
        if not ok:
            continue
        seen.add(cand)
        out.append(cand)
    if len(out) < n_target:
        raise DesignConstraintError(
            "only %d/%d valid unique de-novo peptides after %d attempts" % (len(out), n_target, attempts))
    return out


# --------------------------------------------------------------------------- utilities
def library_summary(sequences: Sequence[str]) -> dict:
    p = [str(s) for s in sequences]
    return {
        "n": len(p),
        "n_unique": len(set(p)),
        "starts_with_M": sum(1 for s in p if s.startswith("M")),
        "max_internal_special": max((internal_special_count(s) for s in p), default=0),
        "residue_usage": dict(Counter("".join(p))),
    }


def exclusion_set(*sequence_lists: Sequence[str]) -> set:
    """Union of already-known sequences, used to keep libraries disjoint."""
    out = set()
    for lst in sequence_lists:
        out.update(str(s) for s in lst)
    return out
