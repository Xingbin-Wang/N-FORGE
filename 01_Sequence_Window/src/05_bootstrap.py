# -*- coding: utf-8 -*-
"""Stage 05 - protein-level bootstrap for block Mean TV and predefined TV contrasts.

Uncertainty is estimated by resampling WHOLE PROTEINS with replacement
(N draws per iteration, N = primary-set size), recomputing the whole-proteome
background and all position-specific frequencies inside each iteration.
Positions are never treated as replicates.

Defaults (paper values): 5,000 iterations, seed 20260920, 95% percentile interval.
Override for testing only via RESULT1_N_BOOT / RESULT1_SEED.

Outputs
    05_Bootstrap/Nterminal_Block_TV_Bootstrap.xlsx
    05_Bootstrap/TV_Predefined_Contrasts.xlsx
    _cache/boot.npz, boot_summary.json
"""
import importlib.util as _ilu
import json
import os
import sys

import numpy as np
from openpyxl import Workbook

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = _ilu.spec_from_file_location("common", os.path.join(_HERE, "00_common.py"))
C = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(C)
import config as CFG

N_BOOT = CFG.N_BOOT
SEED = CFG.SEED_PRIMARY

code50, comp, ids = C.load_cache()
N = code50.shape[0]

code16 = np.ascontiguousarray(code50.astype(np.int16))

cnt_obs = np.zeros((C.MAXPOS, C.N_AA), dtype=np.int64)
for p in range(C.MAXPOS):
    cnt_obs[p, :] = np.bincount(code50[:, p].astype(np.int64), minlength=C.N_AA)
freq_obs = cnt_obs / float(N)
bg_obs = comp.sum(axis=0).astype(float)
bg_obs = bg_obs / bg_obs.sum()
tv_obs = np.array([C.tv_distance(freq_obs[p], bg_obs) for p in range(C.MAXPOS)])

GROUPS = {
    "Block_1_P2_P10": C.P2_P10, "Block_2_P11_P20": C.P11_P20, "Block_3_P21_P30": list(range(20, 30)),
    "Block_4_P31_P40": list(range(30, 40)), "Block_5_P41_P50": list(range(40, 50)),
    "P11_P50": C.P11_P50, "P11_P20": C.P11_P20, "P11_P19": C.P11_P19, "P11_P18": C.P11_P18,
    "P2_P10": C.P2_P10, "P3_P10": C.P3_P10,
}
CONTRASTS = [
    ("Primary", "Block_1_P2_P10", "P11_P50", "Block 1 (P2-P10) vs downstream P11-P50"),
    ("Secondary", "Block_1_P2_P10", "P11_P20", "P2-P10 vs P11-P20 (9 vs 10 positions; supporting only)"),
    ("Secondary_strict_length_matched", "Block_1_P2_P10", "P11_P19", "P2-P10 vs P11-P19 (9 vs 9 positions)"),
]


def block_means(tv):
    return {k: float(np.mean([tv[i] for i in v])) for k, v in GROUPS.items()}


obs_means = block_means(tv_obs)

rng = np.random.default_rng(SEED)
boot_means = np.zeros((N_BOOT, len(GROUPS)), dtype=np.float32)
gkeys = list(GROUPS.keys())
gidx = [GROUPS[k] for k in gkeys]

for b in range(N_BOOT):
    idx = rng.integers(0, N, N)
    sub = np.take(code16, idx, axis=0)
    cnt = np.zeros((C.MAXPOS, C.N_AA), dtype=np.int64)
    for p in range(C.MAXPOS):
        cnt[p, :] = np.bincount(sub[:, p].astype(np.int64), minlength=C.N_AA)
    freq = cnt / float(N)
    bgg = np.take(comp, idx, axis=0).sum(axis=0).astype(float)
    bgg = bgg / bgg.sum()
    tvs = 0.5 * np.abs(freq - bgg[None, :]).sum(axis=1)
    for j, g in enumerate(gidx):
        boot_means[b, j] = float(tvs[g].mean())
    if (b + 1) % 1000 == 0:
        print("bootstrap %d / %d" % (b + 1, N_BOOT))

np.savez_compressed(os.path.join(C.CACHE, "boot.npz"), boot_means=boot_means,
                    gkeys=np.array(gkeys), obs_means=np.array([obs_means[k] for k in gkeys]),
                    tv_obs=tv_obs, bg_obs=bg_obs)


def ci(v):
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


wb = Workbook()
block_names = ["Block_1_P2_P10", "Block_2_P11_P20", "Block_3_P21_P30", "Block_4_P31_P40", "Block_5_P41_P50"]
display = {"Block_1_P2_P10": "P2-P10", "Block_2_P11_P20": "P11-P20", "Block_3_P21_P30": "P21-P30",
           "Block_4_P31_P40": "P31-P40", "Block_5_P41_P50": "P41-P50"}
used = {"Block_1_P2_P10": "P2-P10 (P1 excluded)"}
rows = []
for k in block_names:
    j = gkeys.index(k)
    v = boot_means[:, j].astype(float)
    lo, hi = ci(v)
    rows.append([k, display[k], used.get(k, display[k]), len(GROUPS[k]),
                 round(obs_means[k], 6), round(obs_means[k] * 100, 4),
                 round(float(np.median(v)), 6), round(lo, 6), round(hi, 6),
                 round(float(v.std(ddof=1)), 6)])
C.write_sheet(wb, "Block_Mean_TV_Bootstrap",
              ["Block", "Display_Range", "Positions_Used_For_TV", "N_Positions", "Mean_TV",
               "Mean_TV_Percentage", "Bootstrap_Median", "CI95_lower", "CI95_upper", "Bootstrap_SD"],
              rows, first=True, widths=[16, 15, 22, 12, 12, 18, 18, 13, 13, 14])

rows = [[p + 1, round(float(tv_obs[p]), 6), round(float(tv_obs[p] * 100), 4)] for p in range(1, C.MAXPOS)]
C.write_sheet(wb, "Observed_Position_TV", ["Position", "TV_Fraction", "TV_Percentage"], rows,
              widths=[9, 16, 16])
C.write_sheet(wb, "Method", ["Item", "Value"], [
    ("Method", "protein-level bootstrap"),
    ("Iterations", N_BOOT),
    ("Random_seed", SEED),
    ("RNG", "numpy.random.default_rng (PCG64)"),
    ("Resampling unit", "whole proteins, drawn WITH replacement from the %d-protein primary set" % N),
    ("Draws per iteration", N),
    ("Recomputed each iteration", "whole-proteome background, P1-P50 position-specific frequencies, position TV, block mean TV"),
    ("Positions as replicates", "NO - positions are never treated as biological replicates"),
    ("Confidence interval", "95% percentile interval (2.5th and 97.5th percentiles of the bootstrap distribution)"),
    ("Scope of CI", "block mean TV and predefined contrasts only; NOT per-position CI"),
], widths=[26, 110])
wb.save(os.path.join(C.ROOT, "05_Bootstrap", "Nterminal_Block_TV_Bootstrap.xlsx"))

wb = Workbook()
rows = []
for kind, a, b, desc in CONTRASTS:
    ja, jb = gkeys.index(a), gkeys.index(b)
    d = boot_means[:, ja].astype(float) - boot_means[:, jb].astype(float)
    lo, hi = ci(d)
    obs_d = obs_means[a] - obs_means[b]
    rows.append([kind, a, b, desc, len(GROUPS[a]), len(GROUPS[b]),
                 round(obs_d, 6), round(obs_d * 100, 4), round(float(d.mean()), 6),
                 round(float(d.std(ddof=1)), 6), round(lo, 6), round(hi, 6),
                 "YES" if (lo > 0 or hi < 0) else "NO", round(float((d > 0).mean()), 4)])
C.write_sheet(wb, "Predefined_Contrasts",
              ["Comparison_type", "Group_A", "Group_B", "Description", "N_pos_A", "N_pos_B",
               "Observed_Delta_TV", "Observed_Delta_TV_percentage", "Bootstrap_Mean_Delta",
               "Bootstrap_SD", "CI95_lower", "CI95_upper", "CI_excludes_zero", "Fraction_iterations_Delta_gt_0"],
              rows, first=True, widths=[26, 16, 14, 46, 10, 10, 18, 26, 20, 14, 13, 13, 18, 26])
C.write_sheet(wb, "Notes", ["Item", "Value"], [
    ("Scope", "only these predefined comparisons are reported; no block-vs-block pairwise significance bars"),
    ("Primary", "Block 1 (P2-P10) vs downstream P11-P50"),
    ("Secondary", "P2-P10 vs P11-P20 - position counts differ (9 vs 10), supporting only"),
    ("Strict_length_matched", "P2-P10 vs P11-P19 - both 9 positions"),
    ("Interpretation", "a CI excluding zero indicates a direction-consistent difference; a CI including zero is NOT proof of no difference"),
], widths=[20, 110])
wb.save(os.path.join(C.ROOT, "05_Bootstrap", "TV_Predefined_Contrasts.xlsx"))

summary = {"n_boot": N_BOOT, "seed": SEED, "obs_means": {k: round(v, 6) for k, v in obs_means.items()}}
for kind, a, b, desc in CONTRASTS:
    ja, jb = gkeys.index(a), gkeys.index(b)
    d = boot_means[:, ja].astype(float) - boot_means[:, jb].astype(float)
    lo, hi = ci(d)
    summary["contrast_%s_vs_%s" % (a, b)] = {"delta": round(obs_means[a] - obs_means[b], 6),
                                             "CI": [round(lo, 6), round(hi, 6)],
                                             "excludes_zero": bool(lo > 0 or hi < 0)}
json.dump(summary, open(os.path.join(C.CACHE, "boot_summary.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=2)
print("05 bootstrap done")
print(json.dumps(summary, ensure_ascii=False, indent=2))
