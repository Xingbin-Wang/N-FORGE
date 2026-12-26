# -*- coding: utf-8 -*-
"""Shared definitions and helpers for the Result 1 computational pipeline.

Derived from the historical `00_common.py`. Changes are limited to:
  (1) path resolution via `config.py` (platform independent);
  (2) Block 1 display label corrected from "P1-P10" to "P2-P10" (label only,
      the computed positions were always P2-P10);
  (3) unused matplotlib plotting helpers removed (not used by any analysis stage).
All numerical algorithms (TV, JS, position sets, BLOCKS) are unchanged.
"""
from __future__ import annotations

import math
import os

import numpy as np
import openpyxl
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

import config as CFG

AA = "ACDEFGHIKLMNPQRSTVWY"
AAIDX = {a: i for i, a in enumerate(AA)}
N_AA = 20
MAXPOS = 50

FAA = str(CFG.INPUT_FASTA)
ROOT = str(CFG.RUN_DIR)
CACHE = str(CFG.CACHE_DIR)

# position groups (0-based index into arrays that start at P1)
P2_P10 = list(range(1, 10))          # indices of P2..P10
P3_P10 = list(range(2, 10))
P11_P50 = list(range(10, 50))
P11_P20 = list(range(10, 20))
P11_P19 = list(range(10, 19))
P11_P18 = list(range(10, 18))

BLOCKS = [
    # (display, positions used for TV (0-based), note)
    ("Block_1", "P2-P10", list(range(1, 10)), "P1 excluded: invariant initiator Met; TV uses P2-P10"),
    ("Block_2", "P11-P20", list(range(10, 20)), ""),
    ("Block_3", "P21-P30", list(range(20, 30)), ""),
    ("Block_4", "P31-P40", list(range(30, 40)), ""),
    ("Block_5", "P41-P50", list(range(40, 50)), ""),
]


def ensure_dirs():
    CFG.ensure_run_dirs()


def read_fasta(path):
    """Read a FASTA file into {header: sequence}.

    NOTE: keyed by header, so duplicated headers would overwrite each other.
    The canonical GS115 proteome has 5,040 unique headers (no duplicates).
    """
    seqs, name, buf = {}, None, []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:], []
            else:
                buf.append(line.upper())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def save_cache(code50, comp, ids):
    os.makedirs(CACHE, exist_ok=True)
    np.savez_compressed(os.path.join(CACHE, "protein_matrices.npz"), code50=code50, comp=comp)
    with open(os.path.join(CACHE, "protein_ids.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(ids))


def load_cache():
    z = np.load(os.path.join(CACHE, "protein_matrices.npz"))
    ids = [l.rstrip("\n") for l in open(os.path.join(CACHE, "protein_ids.txt"), encoding="utf-8")]
    return z["code50"], z["comp"], ids


def write_sheet(wb, title, header, rows, first=False, widths=None):
    ws = wb.active if first else wb.create_sheet()
    ws.title = title
    ws.append(list(header))
    for c in range(1, len(header) + 1):
        ws.cell(row=1, column=c).font = Font(bold=True)
    for r in rows:
        ws.append(list(r))
    ws.freeze_panes = "A2"
    if widths:
        for c, w in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(c)].width = w
    return ws


# ------------------------------------------------------------------ metrics
def tv_distance(p, q):
    """Total variation distance: 0.5 * sum |p_i - q_i|."""
    return 0.5 * float(np.abs(np.asarray(p, dtype=float) - np.asarray(q, dtype=float)).sum())


def js_divergence(p, q):
    """Jensen-Shannon divergence in bits (log2)."""
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    m = 0.5 * (p + q)
    out = 0.0
    for i in range(len(p)):
        if p[i] > 0:
            out += 0.5 * p[i] * math.log2(p[i] / m[i])
        if q[i] > 0:
            out += 0.5 * q[i] * math.log2(q[i] / m[i])
    return float(out)


def js_matrix(P, Q):
    """Vectorised JS for P:(n,20) rows vs Q:(20,)."""
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    M = 0.5 * (P + Q[None, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = np.where(P > 0, P * np.log2(np.where(P > 0, P, 1.0) / M), 0.0)
        t2 = Q[None, :] * np.log2(Q[None, :] / M)
    return 0.5 * (t1.sum(axis=1) + t2.sum(axis=1))
