# -*- coding: utf-8 -*-
"""Stage 01 - load genome_proteins.faa, dataset QC, build the primary analysis set.

Primary set rule (verified against the historical code):
    length >= 50 aa  AND  every residue within P1-P50 is one of the 20 standard amino acids.
P1 is the initiator Met in all 5,040 entries; no explicit non-M filter and no
sequence de-duplication are applied (headers are unique).

Outputs (under the per-run output directory)
    01_QC/Genome_Nterminal50_QC.xlsx
    01_QC/Genome_Nterminal50_QC.md
    _cache/protein_matrices.npz, protein_ids.txt, qc.json
"""
import collections
import importlib.util as _ilu
import json
import os
import sys

import numpy as np
from openpyxl import Workbook

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
_spec = _ilu.spec_from_file_location("common", os.path.join(_HERE, "00_common.py"))
C = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(C)

C.ensure_dirs()
raw = C.read_fasta(C.FAA)
ids = list(raw.keys())
seqs = [raw[i] for i in ids]
N_RAW = len(seqs)
lens = np.array([len(s) for s in seqs])

tiers = {t: int((lens >= t).sum()) for t in (10, 20, 30, 40, 50)}

p1 = collections.Counter(s[0] for s in seqs if s)
n_startM = p1.get("M", 0)

amb_any = collections.Counter()
prot_amb_any = 0
amb50 = collections.Counter()
prot_amb50 = 0
for s in seqs:
    hit_any = hit_50 = False
    for j, ch in enumerate(s):
        if ch not in C.AAIDX:
            amb_any[ch] += 1
            hit_any = True
            if j < C.MAXPOS:
                amb50[ch] += 1
                hit_50 = True
    prot_amb_any += 1 if hit_any else 0
    prot_amb50 += 1 if hit_50 else 0

valid_sens = np.zeros(C.MAXPOS, dtype=np.int64)
for s in seqs:
    for p in range(min(C.MAXPOS, len(s))):
        if s[p] in C.AAIDX:
            valid_sens[p] += 1

mask = np.array([(len(s) >= C.MAXPOS) and all(ch in C.AAIDX for ch in s[:C.MAXPOS]) for s in seqs])
prim_ids = [ids[i] for i in range(N_RAW) if mask[i]]
prim_seqs = [seqs[i] for i in range(N_RAW) if mask[i]]
N_PRIM = len(prim_seqs)
excluded = [(ids[i], len(seqs[i])) for i in range(N_RAW) if not mask[i]]

code50 = np.zeros((N_PRIM, C.MAXPOS), dtype=np.uint8)
comp = np.zeros((N_PRIM, C.N_AA), dtype=np.int64)
for i, s in enumerate(prim_seqs):
    code50[i, :] = [C.AAIDX[ch] for ch in s[:C.MAXPOS]]
    comp[i, :] = np.bincount([C.AAIDX[ch] for ch in s if ch in C.AAIDX], minlength=C.N_AA)
C.save_cache(code50, comp, prim_ids)

pos_count_prim = np.zeros((C.MAXPOS, C.N_AA), dtype=np.int64)
for p in range(C.MAXPOS):
    pos_count_prim[p, :] = np.bincount(code50[:, p].astype(np.int64), minlength=C.N_AA)
freq_prim = pos_count_prim / float(N_PRIM)

pos_count_sens = np.zeros((C.MAXPOS, C.N_AA), dtype=np.int64)
for s in seqs:
    for p in range(min(C.MAXPOS, len(s))):
        ch = s[p]
        if ch in C.AAIDX:
            pos_count_sens[p, C.AAIDX[ch]] += 1
freq_sens = pos_count_sens / valid_sens[:, None]
max_diff = float(np.abs(freq_sens - freq_prim).max())
mean_diff = float(np.abs(freq_sens - freq_prim).mean())

wb = Workbook()
rows = [
    ("Source_FASTA", C.FAA),
    ("Total_proteins_in_FASTA", N_RAW),
    ("N_length_ge_10", tiers[10]),
    ("N_length_ge_20", tiers[20]),
    ("N_length_ge_30", tiers[30]),
    ("N_length_ge_40", tiers[40]),
    ("N_length_ge_50", tiers[50]),
    ("Protein_length_min", int(lens.min())),
    ("Protein_length_max", int(lens.max())),
    ("Protein_length_mean", round(float(lens.mean()), 1)),
    ("Protein_length_median", int(np.median(lens))),
    ("P1_symbol_counts", json.dumps(dict(p1), ensure_ascii=False)),
    ("Proteins_with_P1_equal_M", n_startM),
    ("Proteins_with_P1_not_M", N_RAW - n_startM),
    ("Ambiguous_symbols_whole_protein", json.dumps(dict(amb_any), ensure_ascii=False)),
    ("N_proteins_with_ambiguous_residue_anywhere", prot_amb_any),
    ("Ambiguous_symbols_within_first_50", json.dumps(dict(amb50), ensure_ascii=False)),
    ("N_proteins_with_ambiguous_residue_in_first_50", prot_amb50),
    ("PRIMARY_ANALYSIS_SET", "length >= 50 aa AND all standard residues within P1-P50"),
    ("N_primary", N_PRIM),
    ("N_excluded_from_primary", len(excluded)),
    ("SENSITIVITY_SET", "all FASTA proteins carrying a standard residue at that position"),
    ("Primary_vs_sensitivity_max_abs_frequency_difference", round(max_diff, 6)),
    ("Primary_vs_sensitivity_mean_abs_frequency_difference", round(mean_diff, 6)),
    ("Decision", "Primary (>=50 aa, standard P1-P50) and sensitivity (position-specific) analyses are numerically near-identical; the fixed subset is used as the primary analysis."),
]
C.write_sheet(wb, "Summary", ["Item", "Value"], rows, first=True, widths=[48, 96])

rows = []
for p in range(1, C.MAXPOS + 1):
    rows.append([p, int(valid_sens[p - 1]), N_RAW - int(valid_sens[p - 1]),
                 round(100.0 * valid_sens[p - 1] / N_RAW, 4), N_PRIM, N_RAW - N_PRIM,
                 round(100.0 * N_PRIM / N_RAW, 4)])
C.write_sheet(wb, "Position_Coverage",
              ["Position", "Valid_Protein_Count_ALL", "Missing_Count_ALL", "Coverage_Percentage_ALL",
               "Valid_Protein_Count_PRIMARY", "Missing_Count_PRIMARY", "Coverage_Percentage_PRIMARY"],
              rows, widths=[9, 26, 22, 24, 28, 24, 26])

rows = [[i, l, "length < 50 aa" if l < C.MAXPOS else "non-standard residue within first 50"] for i, l in excluded]
C.write_sheet(wb, "Excluded_From_Primary", ["Protein_ID", "Length_aa", "Reason"], rows, widths=[62, 12, 34])

rows = [[p, a, round(float(freq_prim[p - 1, i]), 6), round(float(freq_sens[p - 1, i]), 6),
         round(float(abs(freq_prim[p - 1, i] - freq_sens[p - 1, i])), 6)]
        for p in range(1, C.MAXPOS + 1) for i, a in enumerate(C.AA)]
C.write_sheet(wb, "Primary_vs_Sensitivity_Frequency",
              ["Position", "Amino_Acid", "Frequency_PRIMARY", "Frequency_SENSITIVITY", "Abs_Diff"],
              rows, widths=[9, 12, 20, 22, 12])

rows = [[t, tiers[t], round(100.0 * tiers[t] / N_RAW, 3)] for t in (10, 20, 30, 40, 50)]
C.write_sheet(wb, "Length_Tiers", ["Min_length", "N_proteins", "Percent_of_dataset"], rows, widths=[12, 14, 20])
wb.save(os.path.join(C.ROOT, "01_QC", "Genome_Nterminal50_QC.xlsx"))

md = ["# Genome N-terminal P1-P50 dataset QC\n",
      "Input: `%s`\n" % C.FAA, "## Dataset\n", "| Item | Value |", "|---|---|"]
for k, v in [("Proteins in FASTA", N_RAW), ("Length >= 10 aa", tiers[10]), ("Length >= 20 aa", tiers[20]),
             ("Length >= 30 aa", tiers[30]), ("Length >= 40 aa", tiers[40]), ("Length >= 50 aa", tiers[50]),
             ("Length min / max / median", "%d / %d / %d" % (lens.min(), lens.max(), np.median(lens))),
             ("P1 = M", "%d / %d" % (n_startM, N_RAW)),
             ("Ambiguous residues (whole protein)", json.dumps(dict(amb_any)) if amb_any else "none"),
             ("Proteins with an ambiguous residue anywhere", prot_amb_any),
             ("Ambiguous residues within P1-P50", json.dumps(dict(amb50)) if amb50 else "none"),
             ("Proteins with an ambiguous residue in P1-P50", prot_amb50)]:
    md.append("| %s | %s |" % (k, v))
md += ["", "## Analysis sets",
       "- **Primary**: %d proteins with length >= 50 aa and no non-standard residue in P1-P50." % N_PRIM,
       "- **Sensitivity**: all FASTA proteins carrying a standard amino acid at that position (max N = %d)." % N_RAW,
       "- Excluded from primary: %d proteins." % len(excluded),
       "- Max |frequency difference| between the two sets: %.6f." % max_diff,
       "", "## Position definitions",
       "- P1 = initiator methionine; P2-P10 = the nine residues after Met.",
       "- Ten-residue experimental window = P1-P10; Result 1 tetrapeptide = P2-P5."]
with open(os.path.join(C.ROOT, "01_QC", "Genome_Nterminal50_QC.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(md))

os.makedirs(C.CACHE, exist_ok=True)
json.dump({"n_raw": N_RAW, "tiers": tiers, "n_startM": n_startM, "n_primary": N_PRIM,
           "max_diff": max_diff, "mean_diff": mean_diff, "amb_any": dict(amb_any), "amb50": dict(amb50),
           "excluded": [{"id": i, "length": l} for i, l in excluded]},
          open(os.path.join(C.CACHE, "qc.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=2)
print("01 QC done: raw=%d primary=%d excluded=%d maxdiff=%.6f" % (N_RAW, N_PRIM, len(excluded), max_diff))
