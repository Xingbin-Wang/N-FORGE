#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 12 — assemble the manuscript-facing tables from the stage outputs.

Nothing here recomputes statistics: every sheet is a concatenation of result files written
by earlier stages, so a reader can trace each number back to its producing script.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as CFG

SHEETS = [
    ("S1_Label_QC", "01_TE", "omics_qc_flow.csv"),
    ("S2_Features_Check", "02_Features", "feature_vs_frozen.csv"),
    ("S3_CV_summary", "04_StrictCV", "cv_summary.csv"),
    ("S4_CV_folds", "04_StrictCV", "cv_folds.csv"),
    ("S5_Permutation", "05_Permutation", "permutation_summary.csv"),
    ("S6_Deciles", "06_Deciles", "decile_summary.csv"),
    ("S7_Top_Bottom", "06_Deciles", "top_bottom.csv"),
    ("S8_Transfer_primary", "09_Transfer", "transfer_primary.csv"),
    ("S9_Transfer_uniqueDNA", "09_Transfer", "transfer_unique_dna.csv"),
    ("S10_Transfer_sensitivity", "09_Transfer", "transfer_sensitivity.csv"),
    ("S11_Experimental_summary", "10_Round1", "experimental_summary.csv"),
    ("S12_Top10_constructs", "10_Round1", "top10_constructs.csv"),
    ("S13_Group_summary", "10_Round1", "group_summary.csv"),
    ("S14_Provenance", "11_Provenance", "provenance_crosstab.csv"),
    ("S15_Selection", "08_Selection", "selection_report.json"),
]


def main() -> int:
    CFG.ensure_run_dirs()
    out = CFG.stage_dir("12_Tables")
    xlsx = out / "Result2_Supplementary_Tables.xlsx"
    written = []
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        for sheet, stage, fname in SHEETS:
            p = CFG.RUN_DIR / stage / fname
            if not p.is_file():
                continue
            if p.suffix == ".json":
                df = pd.json_normalize(__import__("json").loads(p.read_text(encoding="utf-8")))
            else:
                df = pd.read_csv(p)
            df.to_excel(xw, sheet_name=sheet[:31], index=False)
            written.append((sheet, len(df)))
    print("wrote %s with %d sheets" % (xlsx.name, len(written)))
    for s, n in written:
        print("   %-26s %4d rows" % (s, n))
    if not written:
        print("NOTE: no stage outputs found yet — run the pipeline first.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
