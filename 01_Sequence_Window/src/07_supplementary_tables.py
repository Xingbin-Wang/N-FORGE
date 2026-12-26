# -*- coding: utf-8 -*-
"""Stage 07 - consolidated supplementary tables S1-S6.

HISTORICAL NOTE: this stage was named `07_js.py` in the original project, but it does
NOT compute the Jensen-Shannon divergence. JS is computed in `06_sensitivity.py`.
This script only assembles cached results into supplementary workbooks, hence the
renamed file `07_supplementary_tables.py` (mapping recorded in CHANGELOG.md).

Outputs (07_Supplementary_Data/)
    Table_S1_P1_P50_AA_Frequencies.xlsx
    Table_S2_P2_P50_Log2_Enrichment.xlsx
    Table_S3_P2_P50_TV.xlsx
    Table_S4_Block_MeanTV_Bootstrap.xlsx
    Table_S5_P3_P10_Sensitivity.xlsx
    Table_S6_JS_Robustness.xlsx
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

OUT = os.path.join(C.ROOT, "07_Supplementary_Data")
zf = np.load(os.path.join(C.CACHE, "freq.npz"))
ze = np.load(os.path.join(C.CACHE, "enrich.npz"))
zt = np.load(os.path.join(C.CACHE, "tv.npz"))
zjs = np.load(os.path.join(C.CACHE, "js.npz"))
Z = np.load(os.path.join(C.CACHE, "boot.npz"), allow_pickle=True)
sens = json.load(open(os.path.join(C.CACHE, "sens_summary.json"), encoding="utf-8"))
bs = json.load(open(os.path.join(C.CACHE, "boot_summary.json"), encoding="utf-8"))
qc = json.load(open(os.path.join(C.CACHE, "qc.json"), encoding="utf-8"))

pos_count, pos_freq, bg_count, bg_freq = zf["pos_count"], zf["pos_freq"], zf["bg_count"], zf["bg_freq"]
fold, log2e = ze["fold"], ze["log2"]
tv, tv_pct = zt["tv"], zt["tv_pct"]
js = zjs["js"]
N = int(qc["n_primary"])
gkeys = [str(k) for k in Z["gkeys"]]
bmeans = Z["boot_means"]

# ---------------- S1
wb = Workbook()
rows = []
for p in range(C.MAXPOS):
    for i, a in enumerate(C.AA):
        rows.append([p + 1, a, int(pos_count[p, i]), float(pos_freq[p, i]),
                     round(float(pos_freq[p, i]) * 100, 6)])
C.write_sheet(wb, "P1_P50_AA_Frequencies",
              ["Position", "Amino_Acid", "Count", "Frequency", "Percentage"], rows, first=True,
              widths=[9, 12, 10, 18, 16])
rows = [[a, int(bg_count[i]), float(bg_freq[i]), round(float(bg_freq[i]) * 100, 6)] for i, a in enumerate(C.AA)]
C.write_sheet(wb, "Whole_Proteome_Background", ["Amino_Acid", "Count", "Frequency", "Percentage"], rows,
              widths=[13, 15, 18, 16])
C.write_sheet(wb, "Meta", ["Item", "Value"], [
    ("Primary set", "%d proteins, length >= 50 aa and standard residues within P1-P50" % N),
    ("Total standard residues in background", int(bg_count.sum())),
    ("Decimals", "frequency to 10 decimals, percentage to 6"),
], widths=[30, 90])
wb.save(os.path.join(OUT, "Table_S1_P1_P50_AA_Frequencies.xlsx"))

# ---------------- S2
wb = Workbook()
rows = []
for p in range(2, C.MAXPOS + 1):
    for i, a in enumerate(C.AA):
        lg = log2e[p - 1, i]
        rows.append([p, a, float(pos_freq[p - 1, i]), float(bg_freq[i]), float(fold[p - 1, i]),
                     ("NA" if math.isnan(lg) else float(lg))])
C.write_sheet(wb, "P2_P50_Log2_Enrichment",
              ["Position", "Amino_Acid", "Position_Frequency", "Background_Frequency",
               "Fold_Enrichment", "Log2_Fold_Enrichment"], rows, first=True,
              widths=[9, 12, 20, 22, 18, 22])
C.write_sheet(wb, "Meta", ["Item", "Value"], [
    ("Zero handling", "zero-count cells are NA (no pseudocount)"),
    ("Range", "P2-P50 (P1 excluded)"),
], widths=[18, 90])
wb.save(os.path.join(OUT, "Table_S2_P2_P50_Log2_Enrichment.xlsx"))

# ---------------- S3
wb = Workbook()
rows = [[p + 1, float(tv[p]), round(float(tv_pct[p]), 6), float(js[p])] for p in range(1, C.MAXPOS)]
C.write_sheet(wb, "P2_P50_TV_and_JS", ["Position", "TV_Fraction", "TV_Percentage", "JS_Divergence_bits"],
              rows, first=True, widths=[9, 16, 16, 22])
C.write_sheet(wb, "Block_Mean_TV", ["Block", "Display", "Positions_Used", "N", "Mean_TV", "Mean_TV_Percentage",
                                    "Median_TV", "Min_TV", "Max_TV"],
              [[n, d, ("P2-P10" if n == "Block_1" else d), len(ix), round(float(tv[ix].mean()), 6),
                round(float(tv[ix].mean() * 100), 6), round(float(np.median(tv[ix])), 6),
                round(float(tv[ix].min()), 6), round(float(tv[ix].max()), 6)] for n, d, ix, _ in C.BLOCKS],
              widths=[10, 12, 16, 6, 14, 20, 14, 12, 12])
wb.save(os.path.join(OUT, "Table_S3_P2_P50_TV.xlsx"))

# ---------------- S4
wb = Workbook()
rows = []
for k in ["Block_1_P2_P10", "Block_2_P11_P20", "Block_3_P21_P30", "Block_4_P31_P40", "Block_5_P41_P50"]:
    v = bmeans[:, gkeys.index(k)].astype(float)
    rows.append([k, round(float(bs["obs_means"][k]), 8), round(float(np.median(v)), 8),
                 round(float(v.mean()), 8), round(float(v.std(ddof=1)), 8),
                 round(float(np.percentile(v, 2.5)), 8), round(float(np.percentile(v, 97.5)), 8)])
C.write_sheet(wb, "Block_MeanTV_Bootstrap",
              ["Block", "Observed_Mean_TV", "Bootstrap_Median", "Bootstrap_Mean", "Bootstrap_SD",
               "CI95_lower", "CI95_upper"], rows, first=True, widths=[16, 18, 18, 16, 14, 13, 13])
rows = []
for c in ["Block_1_P2_P10_vs_P11_P50", "Block_1_P2_P10_vs_P11_P20", "Block_1_P2_P10_vs_P11_P19"]:
    d = bs["contrast_" + c]
    rows.append([c, float(d["delta"]), d["CI"][0], d["CI"][1], d["excludes_zero"]])
C.write_sheet(wb, "Predefined_Contrasts",
              ["Contrast", "Observed_Delta_TV", "CI95_lower", "CI95_upper", "CI_excludes_zero"], rows,
              widths=[34, 18, 13, 13, 18])
C.write_sheet(wb, "Meta", ["Item", "Value"], [("Iterations", bs["n_boot"]), ("Seed", bs["seed"]),
                                              ("Positions as replicates", "NO"),
                                              ("CI type", "percentile (2.5-97.5)")], widths=[24, 50])
wb.save(os.path.join(OUT, "Table_S4_Block_MeanTV_Bootstrap.xlsx"))

# ---------------- S5
wb = Workbook()
rows = [[k, round(float(v), 8)] for k, v in sens["observed_means"].items()]
C.write_sheet(wb, "Observed_Means", ["Group", "Mean_TV"], rows, first=True, widths=[12, 16])
rows = []
for c in sens["contrasts"]:
    rows.append([c["group_A"], c["group_B"], c["n_pos_A"], c["n_pos_B"], float(c["observed_delta"]),
                 float(c["bootstrap_mean"]), float(c["SD"]), c["CI95"][0], c["CI95"][1], c["excludes_zero"]])
C.write_sheet(wb, "Contrasts",
              ["Group_A", "Group_B", "N_pos_A", "N_pos_B", "Observed_Delta", "Bootstrap_Mean",
               "Bootstrap_SD", "CI95_lower", "CI95_upper", "CI_excludes_zero"], rows,
              widths=[10, 10, 9, 9, 16, 16, 14, 13, 13, 16])
C.write_sheet(wb, "Verdict", ["Item", "Value"], [
    ("Residual_fraction_historical_definition", sens["residual_fraction_historical_definition"]),
    ("Residual_fraction_caveat", "different downstream reference windows in numerator and denominator; not a paper claim"),
    ("Verdict", sens["verdict"]),
    ("Verdict_text", sens["verdict_text"]),
    ("Interpretation", "P2 is the largest single contributor, but P3-P10 retains a direction-consistent proximal bias (CI excludes zero)."),
], widths=[44, 110])
wb.save(os.path.join(OUT, "Table_S5_P3_P10_Sensitivity.xlsx"))

# ---------------- S6
wb = Workbook()
rows = [[p + 1, float(js[p]), float(tv[p])] for p in range(1, C.MAXPOS)]
C.write_sheet(wb, "P2_P50_JS_and_TV", ["Position", "JS_Divergence_bits", "TV_Fraction"], rows, first=True,
              widths=[9, 22, 16])
C.write_sheet(wb, "Proximal_vs_Downstream", ["Group_A", "Group_B", "Mean_JS_A", "Mean_JS_B", "JS_ratio",
                                             "Mean_TV_A", "Mean_TV_B", "TV_ratio"],
              [["P2-P10", "P11-P50",
                round(float(np.mean([js[i] for i in C.P2_P10])), 8), round(float(np.mean([js[i] for i in C.P11_P50])), 8),
                round(float(np.mean([js[i] for i in C.P2_P10]) / np.mean([js[i] for i in C.P11_P50])), 4),
                round(float(np.mean([tv[i] for i in C.P2_P10]) * 100), 6), round(float(np.mean([tv[i] for i in C.P11_P50]) * 100), 6),
                round(float(np.mean([tv[i] for i in C.P2_P10]) / np.mean([tv[i] for i in C.P11_P50])), 4)]],
              widths=[12, 12, 14, 14, 11, 14, 14, 11])
C.write_sheet(wb, "Meta", ["Item", "Value"], [
    ("Spearman_rank_correlation_JS_vs_TV_P2_P50", sens["spearman_JS_vs_TV"]),
    ("Log_base", "2 (bits)"),
    ("Role", "supporting robustness check only"),
], widths=[46, 80])
wb.save(os.path.join(OUT, "Table_S6_JS_Robustness.xlsx"))
print("07 supplementary data tables done")
