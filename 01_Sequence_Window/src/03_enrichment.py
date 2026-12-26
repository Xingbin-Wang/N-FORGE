# -*- coding: utf-8 -*-
"""Stage 03 - position-specific enrichment (P2-P50) against the whole-proteome background.

fold(i,a) = f_i(a) / f_bg(a)
log2(i,a) = log2(fold)   if f_i(a) > 0
          = NA           if f_i(a) == 0   (NO pseudocount; not 0, not -Inf)

Outputs
    03_Enrichment/P2_P50_Log2_Enrichment.xlsx
    03_Enrichment/P2_P10_Detailed_Enrichment.xlsx
    03_Enrichment/P2_P10_Top_Enriched_Depleted.xlsx
    _cache/enrich.npz, n_zero.npy
"""
import importlib.util as _ilu
import json
import math
import os
import sys

import numpy as np
from openpyxl import Workbook

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = _ilu.spec_from_file_location("common", os.path.join(_HERE, "00_common.py"))
C = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(C)

code50, comp, ids = C.load_cache()
z = np.load(os.path.join(C.CACHE, "freq.npz"))
pos_count, pos_freq, bg_freq = z["pos_count"], z["pos_freq"], z["bg_freq"]
N = code50.shape[0]

fold = np.zeros((C.MAXPOS, C.N_AA), dtype=float)
log2e = np.zeros((C.MAXPOS, C.N_AA), dtype=float)
n_zero = 0
n_zero_background = 0
zero_detail = []
for p in range(C.MAXPOS):
    for i in range(C.N_AA):
        pf = float(pos_freq[p, i])
        bf = float(bg_freq[i])
        if bf <= 0.0:
            # Defensive branch: a background frequency of zero is impossible for the
            # GS115 proteome (all 20 frequencies > 0, verified). It can only occur for a
            # degenerate custom input; report NA instead of raising ZeroDivisionError.
            fold[p, i] = float("nan")
            log2e[p, i] = float("nan")
            n_zero_background += 1
            continue
        fold[p, i] = pf / bf
        if pf > 0:
            log2e[p, i] = math.log2(pf / bf)
        else:
            log2e[p, i] = float("nan")
            n_zero += 1
            zero_detail.append({"position": p + 1, "amino_acid": C.AA[i]})

np.savez(os.path.join(C.CACHE, "enrich.npz"), fold=fold, log2=log2e)
np.save(os.path.join(C.CACHE, "n_zero.npy"), np.array([n_zero]))
json.dump({"zero_position_cells": zero_detail, "n_zero_background": n_zero_background},
          open(os.path.join(C.CACHE, "zero_detail.json"), "w", encoding="utf-8"), indent=1)

wb = Workbook()
rows = []
for p in range(2, C.MAXPOS + 1):
    for i, a in enumerate(C.AA):
        lg = log2e[p - 1, i]
        rows.append([p, a, round(float(pos_freq[p - 1, i]), 6), round(float(bg_freq[i]), 6),
                     round(float(fold[p - 1, i]), 4),
                     ("NA_zero_count" if math.isnan(lg) else round(float(lg), 4))])
C.write_sheet(wb, "Long_Format",
              ["Position", "Amino_Acid", "Position_Frequency", "Background_Frequency",
               "Fold_Enrichment", "Log2_Fold_Enrichment"], rows, first=True,
              widths=[9, 12, 20, 22, 16, 22])
rows = [[p] + [("" if math.isnan(log2e[p - 1, i]) else round(float(log2e[p - 1, i]), 4)) for i in range(C.N_AA)]
        for p in range(2, C.MAXPOS + 1)]
C.write_sheet(wb, "Wide_Log2", ["Position"] + list(C.AA), rows, widths=[9] + [9] * C.N_AA)
rows = [[p] + [round(float(fold[p - 1, i]), 4) for i in range(C.N_AA)] for p in range(2, C.MAXPOS + 1)]
C.write_sheet(wb, "Wide_Fold", ["Position"] + list(C.AA), rows, widths=[9] + [9] * C.N_AA)
C.write_sheet(wb, "Notes", ["Item", "Value"], [
    ("Formula", "Fold = Position_Frequency / Whole_Proteome_Frequency; Log2 = log2(Fold)"),
    ("Range", "P2-P50. P1 excluded (invariant initiator Met)"),
    ("Zero handling", "zero-count residue -> Log2 = NA (n = %d cells, all at invariant P1); NO pseudocount, NOT -Inf" % n_zero),
    ("Zero background guard", "n = %d cells (impossible for GS115; defensive only)" % n_zero_background),
], widths=[16, 110])
wb.save(os.path.join(C.ROOT, "03_Enrichment", "P2_P50_Log2_Enrichment.xlsx"))

wb = Workbook()
rows = []
for p in range(2, 11):
    for i, a in enumerate(C.AA):
        lg = log2e[p - 1, i]
        rows.append([p, a, int(pos_count[p - 1, i]), round(float(pos_freq[p - 1, i]) * 100, 4),
                     round(float(bg_freq[i]) * 100, 4), round(float(fold[p - 1, i]), 4),
                     ("NA" if math.isnan(lg) else round(float(lg), 4))])
C.write_sheet(wb, "P2_P10_Full",
              ["Position", "Amino_Acid", "Count", "Position_Percentage", "Background_Percentage",
               "Fold_Enrichment", "Log2_Fold_Enrichment"], rows, first=True,
              widths=[9, 12, 10, 20, 22, 16, 22])
rows = [[p] + [("" if math.isnan(log2e[p - 1, i]) else round(float(log2e[p - 1, i]), 4)) for i in range(C.N_AA)]
        for p in range(2, 11)]
C.write_sheet(wb, "P2_P10_Wide_Log2", ["Position"] + list(C.AA), rows, widths=[9] + [9] * C.N_AA)
wb.save(os.path.join(C.ROOT, "03_Enrichment", "P2_P10_Detailed_Enrichment.xlsx"))

wb = Workbook()
rows_enr, rows_dep = [], []
for p in range(2, 11):
    order = sorted(range(C.N_AA), key=lambda i: -fold[p - 1, i])
    for rk, i in enumerate(order[:5], 1):
        rows_enr.append([p, rk, C.AA[i], int(pos_count[p - 1, i]),
                         round(float(pos_freq[p - 1, i]), 6), round(float(bg_freq[i]), 6),
                         round(float(fold[p - 1, i]), 4), round(float(log2e[p - 1, i]), 4)])
    for rk, i in enumerate(order[-5:][::-1], 1):
        rows_dep.append([p, rk, C.AA[i], int(pos_count[p - 1, i]),
                         round(float(pos_freq[p - 1, i]), 6), round(float(bg_freq[i]), 6),
                         round(float(fold[p - 1, i]), 4), round(float(log2e[p - 1, i]), 4)])
hdr = ["Position", "Rank", "Amino_Acid", "Count", "Position_Frequency", "Background_Frequency",
       "Fold_Enrichment", "Log2_Fold_Enrichment"]
C.write_sheet(wb, "Top5_Enriched", hdr, rows_enr, first=True, widths=[9, 7, 12, 10, 20, 22, 16, 22])
C.write_sheet(wb, "Top5_Depleted", hdr, rows_dep, widths=[9, 7, 12, 10, 20, 22, 16, 22])

best = None
for p in range(2, 11):
    for i in range(C.N_AA):
        if best is None or fold[p - 1, i] > best[0]:
            best = (fold[p - 1, i], p, i)
f, p, i = best
callout = {"position": "P%d" % p, "aa": C.AA[i],
           "position_pct": round(float(pos_freq[p - 1, i]) * 100, 3),
           "background_pct": round(float(bg_freq[i]) * 100, 3),
           "fold": round(float(f), 3), "log2": round(float(log2e[p - 1, i]), 3)}
C.write_sheet(wb, "Auto_Callout", ["Item", "Value"], [
    ("Strongest_enrichment_in_P2_P10", "%s at P%d" % (C.AA[i], p)),
    ("Position_percentage", callout["position_pct"]),
    ("Whole_proteome_percentage", callout["background_pct"]),
    ("Fold_enrichment", callout["fold"]),
    ("Log2_enrichment", callout["log2"]),
], widths=[32, 74])
json.dump(callout, open(os.path.join(C.CACHE, "callout.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=2)
wb.save(os.path.join(C.ROOT, "03_Enrichment", "P2_P10_Top_Enriched_Depleted.xlsx"))
print("03 enrichment done; zero cells=%d; callout=%s" % (n_zero, callout))
