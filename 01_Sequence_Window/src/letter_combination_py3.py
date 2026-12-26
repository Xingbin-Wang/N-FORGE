# -*- coding: utf-8 -*-
"""Tetrapeptide enumeration and scoring (historical design step).

MODEL (historical, unchanged):
    Score(a1a2a3a4) = f_P2(a1) * f_P3(a2) * f_P4(a3) * f_P5(a4)
where f are HARDCODED position frequencies expressed as PERCENTAGES (0-100) with two
decimals, taken from the historical design table. The product is rounded to two decimals
BEFORE sorting; all 20^4 = 160,000 combinations are enumerated (repeats allowed) and
sorted in descending order.

Do NOT confuse this with the later primary-set analysis: the historical design table
matches the ALL-5,040-protein frequencies for 79/80 cells (and the 5,034 primary set for
29/80). Both bases give SSLS rank 1, but different absolute scores:
    historical hardcoded table  -> 34703.07
    full-precision 5,034 set    -> 34679.57
See audit/Tetrapeptide_Scoring_Audit.md.

The table is GS115-specific. For a non-default input proteome the script refuses to run
unless RESULT1_ALLOW_HISTORICAL_TETRAPEPTIDE=1 is set explicitly.
"""
from __future__ import annotations

import json
import math
import os
import sys

import pandas as pd

import config as CFG
import importlib.util as _ilu

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = _ilu.spec_from_file_location("common", os.path.join(_HERE, "00_common.py"))
C = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(C)

# Base data: hardcoded letter -> P2..P5 percentage frequencies (historical table)
LETTER_FREQUENCY = {
    'A': [9.38, 4.15, 4.54, 4.35],
    'C': [0.54, 0.73, 0.63, 0.77],
    'D': [5.44, 5.93, 4.72, 5.00],
    'E': [3.89, 6.77, 6.57, 5.83],
    'F': [4.76, 5.00, 4.86, 3.95],
    'G': [3.79, 3.95, 3.43, 3.63],
    'H': [0.75, 1.79, 2.04, 2.04],
    'I': [3.37, 4.86, 6.41, 6.55],
    'K': [4.94, 8.27, 7.62, 8.35],
    'L': [6.96, 8.89, 10.89, 9.86],
    'M': [0.99, 1.03, 0.75, 0.65],
    'N': [5.26, 5.54, 5.22, 5.50],
    'P': [4.90, 4.42, 5.89, 5.73],
    'Q': [1.63, 4.76, 5.26, 4.25],
    'R': [2.56, 7.32, 6.23, 6.27],
    'S': [25.89, 11.59, 9.94, 10.62],
    'T': [8.10, 6.83, 5.83, 7.22],
    'V': [5.18, 4.64, 5.69, 5.62],
    'W': [0.38, 0.71, 0.79, 0.75],
    'Y': [1.29, 2.82, 2.70, 3.06],
}
LETTERS = list(LETTER_FREQUENCY.keys())


def generate_4letter_combinations():
    result = []
    for l1 in LETTERS:
        for l2 in LETTERS:
            for l3 in LETTERS:
                for l4 in LETTERS:
                    f2 = LETTER_FREQUENCY[l1][0]
                    f3 = LETTER_FREQUENCY[l2][1]
                    f4 = LETTER_FREQUENCY[l3][2]
                    f5 = LETTER_FREQUENCY[l4][3]
                    total_score = round(f2 * f3 * f4 * f5, 2)
                    result.append({
                        'Tetrapeptide': f"{l1}{l2}{l3}{l4}",
                        'Freq_P2': f2,
                        'Freq_P3': f3,
                        'Freq_P4': f4,
                        'Freq_P5': f5,
                        'Total_score': total_score,
                    })
    df = pd.DataFrame(result)
    # stable sort => deterministic handling of tied rounded scores (AA enumeration order)
    df_sorted = df.sort_values(by='Total_score', ascending=False, kind='mergesort').reset_index(drop=True)
    df_sorted.insert(0, 'Rank', df_sorted.index + 1)
    return df_sorted


def main():
    if not CFG.is_default_input() and os.environ.get("RESULT1_ALLOW_HISTORICAL_TETRAPEPTIDE") != "1":
        print("REFUSED: the historical tetrapeptide frequency table is GS115-specific.")
        print("Custom input detected:", CFG.INPUT_FASTA)
        print("Set RESULT1_ALLOW_HISTORICAL_TETRAPEPTIDE=1 to override (results would NOT be valid for a new proteome).")
        return 2

    out = CFG.RUN_DIR / "09_Tetrapeptide"
    out.mkdir(parents=True, exist_ok=True)
    df = generate_4letter_combinations()
    df.to_csv(out / "4letter_combinations_full.csv", index=False, encoding="utf-8-sig")
    df.head(100).to_csv(out / "top100.csv", index=False, encoding="utf-8-sig")
    df.tail(20).to_csv(out / "bottom20.csv", index=False, encoding="utf-8-sig")

    # export the historical frequency table verbatim for provenance
    rows = []
    for a in LETTERS:
        for j, pos in enumerate(["P2", "P3", "P4", "P5"]):
            rows.append([pos, a, LETTER_FREQUENCY[a][j]])
    pd.DataFrame(rows, columns=["Position", "Amino_Acid", "Historical_frequency_percent"]).to_csv(
        out / "historical_tetrapeptide_frequencies.csv", index=False, encoding="utf-8-sig")

    sel = df[df["Tetrapeptide"].isin(["SSLS", "SSLL", "SSSS", "SSSL", "SSLK"])]
    summary = {
        "n_combinations": int(len(df)),
        "n_unique": int(df["Tetrapeptide"].nunique()),
        "score_units": "product of percentage frequencies (0-100), rounded to 2 decimals",
        "sort": "descending on rounded Total_score; stable sort for ties",
        "min_score": float(df["Total_score"].min()),
        "max_score": float(df["Total_score"].max()),
        "top5": df.head(5)[["Rank", "Tetrapeptide", "Total_score"]].to_dict("records"),
        "key_candidates": sel[["Rank", "Tetrapeptide", "Total_score"]].to_dict("records"),
        "note": "historical hardcoded table; SSLS score 34703.07. Full-precision 5,034 scoring gives 34679.57, also rank 1.",
    }
    json.dump(summary, open(out / "Tetrapeptide_Key_Results.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
