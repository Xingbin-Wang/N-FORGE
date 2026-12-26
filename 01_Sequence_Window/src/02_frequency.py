# -*- coding: utf-8 -*-
"""Stage 02 - P1-P50 position-specific amino-acid frequency and whole-proteome background.

Definitions (verified):
  position frequency  f_i(a) = count_i(a) / N_primary           (fixed denominator)
  background          f_bg(a) = sum over all residues of the N_primary proteins

Outputs
    02_Frequency/P1_P50_AA_Frequency_Wide.xlsx
    02_Frequency/P1_P50_AA_Frequency_Long.xlsx
    02_Frequency/Whole_Proteome_AA_Background.xlsx
    _cache/freq.npz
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
N = code50.shape[0]

pos_count = np.zeros((C.MAXPOS, C.N_AA), dtype=np.int64)
for p in range(C.MAXPOS):
    pos_count[p, :] = np.bincount(code50[:, p].astype(np.int64), minlength=C.N_AA)
pos_freq = pos_count / float(N)

bg_count = comp.sum(axis=0).astype(np.int64)
bg_freq = bg_count / float(bg_count.sum())

np.savez(os.path.join(C.CACHE, "freq.npz"), pos_count=pos_count, pos_freq=pos_freq,
         bg_count=bg_count, bg_freq=bg_freq)

wb = Workbook()
rows = [[p + 1, N] + [round(float(pos_count[p, i]) / N * 100, 4) for i in range(C.N_AA)] for p in range(C.MAXPOS)]
C.write_sheet(wb, "Percentage", ["Position", "N_Proteins"] + list(C.AA), rows, first=True,
              widths=[9, 11] + [8] * C.N_AA)
rows = [[p + 1, N] + [int(pos_count[p, i]) for i in range(C.N_AA)] for p in range(C.MAXPOS)]
C.write_sheet(wb, "Count", ["Position", "N_Proteins"] + list(C.AA), rows, widths=[9, 11] + [8] * C.N_AA)
rows = [[p + 1, N] + [float(pos_freq[p, i]) for i in range(C.N_AA)] for p in range(C.MAXPOS)]
C.write_sheet(wb, "Frequency", ["Position", "N_Proteins"] + list(C.AA), rows, widths=[9, 11] + [10] * C.N_AA)
C.write_sheet(wb, "Notes", ["Item", "Value"], [
    ("Definition", "P1 = initiator Met; P2-P10 = nine residues after Met"),
    ("Primary set", "%d proteins, length >= 50 aa and standard residues within P1-P50" % N),
    ("Percentage", "count / N * 100 (fixed denominator N)"),
    ("Standard amino acids", "20 (ACDEFGHIKLMNPQRSTVWY); non-standard symbols excluded at counting"),
], widths=[22, 90])
wb.save(os.path.join(C.ROOT, "02_Frequency", "P1_P50_AA_Frequency_Wide.xlsx"))

wb = Workbook()
rows = []
for p in range(C.MAXPOS):
    for i, a in enumerate(C.AA):
        rows.append([p + 1, a, int(pos_count[p, i]), float(pos_freq[p, i]),
                     round(float(pos_freq[p, i]) * 100, 4)])
C.write_sheet(wb, "Long_Format", ["Position", "Amino_Acid", "Count", "Frequency", "Percentage"], rows,
              first=True, widths=[9, 12, 10, 12, 12])
wb.save(os.path.join(C.ROOT, "02_Frequency", "P1_P50_AA_Frequency_Long.xlsx"))

wb = Workbook()
rows = [[a, int(bg_count[i]), float(bg_freq[i]), round(float(bg_freq[i]) * 100, 4)] for i, a in enumerate(C.AA)]
rows.append(["TOTAL", int(bg_count.sum()), 1.0, 100.0])
C.write_sheet(wb, "Whole_Proteome_Background", ["Amino_Acid", "Count", "Frequency", "Percentage"], rows,
              first=True, widths=[13, 15, 13, 13])
C.write_sheet(wb, "Notes", ["Item", "Value"], [
    ("Definition", "observed amino-acid composition of all standard residues of the %d primary-set proteins" % N),
    ("Total standard residues", int(bg_count.sum())),
    ("Use", "mandatory background for every enrichment / distance calculation"),
    ("Not used", "a uniform 1/20 = 5% background is NOT used"),
], widths=[26, 100])
wb.save(os.path.join(C.ROOT, "02_Frequency", "Whole_Proteome_AA_Background.xlsx"))

print("02 frequency done: N=%d residues_bg=%d" % (N, int(bg_count.sum())))
