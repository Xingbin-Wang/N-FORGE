# -*- coding: utf-8 -*-
"""Stage 04 - Total Variation distance of each position from the background,
and mean TV of the five N-terminal blocks.

TV(P_i) = 0.5 * sum_a | f_i(a) - f_bg(a) |;  TV_percent = TV * 100
Blocks: P2-P10 (9 positions), P11-P20, P21-P30, P31-P40, P41-P50 (10 each).
P1 is excluded from every block mean and from the P2-P50 table.

Outputs
    04_TV/P2_P50_Position_TV.xlsx
    04_TV/Nterminal_10aa_Block_Mean_TV.xlsx
    _cache/tv.npz
"""
import importlib.util as _ilu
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
pos_freq, bg_freq = z["pos_freq"], z["bg_freq"]

tv = np.zeros(C.MAXPOS, dtype=float)
for p in range(C.MAXPOS):
    tv[p] = C.tv_distance(pos_freq[p], bg_freq)
tv_pct = tv * 100.0
np.savez(os.path.join(C.CACHE, "tv.npz"), tv=tv, tv_pct=tv_pct)

wb = Workbook()
rows = [[p + 1, round(float(tv[p]), 6), round(float(tv_pct[p]), 4)] for p in range(1, C.MAXPOS)]
C.write_sheet(wb, "P2_P50_Position_TV", ["Position", "TV_Fraction", "TV_Percentage"], rows, first=True,
              widths=[9, 16, 16])
C.write_sheet(wb, "Reference_P1", ["Item", "Value"], [
    ("P1_TV_Fraction", round(float(tv[0]), 6)),
    ("P1_TV_Percentage", round(float(tv_pct[0]), 4)),
    ("Status", "EXCLUDED from all block means and from the P2-P50 table"),
    ("Reason", "P1 is the invariant initiator methionine (100% M)."),
], widths=[22, 96])
C.write_sheet(wb, "Notes", ["Item", "Value"], [
    ("Definition", "TV(P,Q) = 0.5 * sum_i |P_i - Q_i|; Q = whole-proteome AA background"),
    ("Range", "P2-P50"),
], widths=[14, 88])
wb.save(os.path.join(C.ROOT, "04_TV", "P2_P50_Position_TV.xlsx"))

wb = Workbook()
rows = []
for name, disp, idx, note in C.BLOCKS:
    v = tv[idx]
    rows.append([name, disp, ("P2-P10" if name == "Block_1" else disp), len(idx),
                 round(float(v.mean()), 6), round(float(v.mean() * 100), 4),
                 round(float(np.median(v)), 6), round(float(v.min()), 6), round(float(v.max()), 6),
                 ("P1 is invariant initiator methionine and excluded from compositional-distance calculation." if name == "Block_1" else "")])
C.write_sheet(wb, "Block_Mean_TV",
              ["Block", "Display_Range", "Positions_Used_For_TV", "N_Positions", "Mean_TV",
               "Mean_TV_Percentage", "Median_TV", "Min_TV", "Max_TV", "Reason"],
              rows, first=True, widths=[10, 15, 20, 12, 12, 18, 12, 10, 10, 70])
C.write_sheet(wb, "Notes", ["Item", "Value"], [
    ("Block_1_rule", "Display: P2-P10. TV calculation: P2-P10 only (P1 excluded)."),
    ("Why", "P1 is the invariant initiator methionine; including it would mix a fixed position into a compositional-distance average."),
    ("Caution", "position-level values are not biological replicates and are never used as n in any test."),
], widths=[16, 100])
wb.save(os.path.join(C.ROOT, "04_TV", "Nterminal_10aa_Block_Mean_TV.xlsx"))
print("04 TV done; block means (%):", [round(float(tv[i].mean() * 100), 6) for _, _, i, _ in C.BLOCKS])
