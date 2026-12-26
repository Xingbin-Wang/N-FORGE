# -*- coding: utf-8 -*-
"""Sequence-similarity grouping for the grouped cross-validation.

Grouping rule (frozen, identical for V1/V2/V3)
----------------------------------------------
Three merges are applied on a disjoint-set (union-find) structure:

1. **Identical peptide** — every row with the same 10-aa peptide joins one group.
2. **Explicit Evolution parent family** — construct IDs of the form ``H84-12345``
   share the base ``H84``; all siblings of one base join one group.
3. **Hamming near-neighbour** — two 10-aa peptides at Hamming distance <= ``hd``
   join one group. ``hd = 1`` is the historical value.

The resulting groups are what ``StratifiedGroupKFold`` splits on, so no near-duplicate
peptide can appear in both train and validation folds. Group *counts* (not row counts)
are what stratification balances.
"""
from __future__ import annotations

from typing import Dict, List, Sequence

import numpy as np


class DSU:
    __slots__ = ("parent", "rank")

    def __init__(self, n: int):
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x: int) -> int:
        p = self.parent
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError("hamming() needs equal-length sequences")
    return sum(1 for x, y in zip(a, b) if x != y)


def evolution_base(construct_id: str) -> str:
    """``H84-08306`` -> ``H84``; anything not matching the pattern maps to itself."""
    s = str(construct_id)
    return s.split("-")[0] if s.startswith("H") and "-" in s else s


def build_groups(peptides: Sequence[str], construct_ids: Sequence[str], hd: int = 1) -> List[int]:
    """Return a 0-based group label per row."""
    n = len(peptides)
    if n != len(construct_ids):
        raise ValueError("peptides and construct_ids must have equal length")
    pep = [str(p).strip().upper() for p in peptides]
    ids = [str(x) for x in construct_ids]
    d = DSU(n)

    seen: Dict[str, int] = {}
    for i, p in enumerate(pep):
        if p in seen:
            d.union(i, seen[p])
        else:
            seen[p] = i

    base_map: Dict[str, int] = {}
    for i, x in enumerate(ids):
        b = evolution_base(x)
        if b in base_map:
            d.union(i, base_map[b])
        else:
            base_map[b] = i

    if hd >= 1:
        for i in range(n):
            if len(pep[i]) != 10:
                continue
            for j in range(i):
                if len(pep[j]) == 10 and hamming(pep[i], pep[j]) <= hd:
                    d.union(i, j)

    roots = [d.find(i) for i in range(n)]
    remap: Dict[int, int] = {}
    groups: List[int] = []
    for r in roots:
        if r not in remap:
            remap[r] = len(remap)
        groups.append(remap[r])
    return groups


def group_summary(groups: Sequence[int]) -> dict:
    g = np.asarray(groups)
    sizes = np.bincount(g)
    return {
        "n_rows": int(g.size),
        "n_groups": int(sizes.size),
        "min_group_size": int(sizes.min()) if sizes.size else 0,
        "max_group_size": int(sizes.max()) if sizes.size else 0,
    }


def assert_no_group_leak(train_idx: Sequence[int], test_idx: Sequence[int], groups: Sequence[int]) -> None:
    """Guard used by tests and by the CV driver: no group may straddle a split."""
    g = np.asarray(groups)
    overlap = set(g[np.asarray(train_idx, dtype=int)]) & set(g[np.asarray(test_idx, dtype=int)])
    if overlap:
        raise AssertionError("group leakage between train and test: %s" % sorted(overlap)[:5])
