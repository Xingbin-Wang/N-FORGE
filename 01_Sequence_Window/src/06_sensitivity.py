# -*- coding: utf-8 -*-
"""Stage 06 - sensitivity analysis excluding P2, plus the JS divergence robustness check.

Two separate things are produced here:
  (a) P1-P50 JS divergence (bits, log2) and the JS-vs-TV rank agreement;
  (b) P2-driver sensitivity: protein-level bootstrap of group mean TV for
      P2-P10, P3-P10, P11-P50, P11-P19, P11-P18, P2.
Defaults: 5,000 iterations, seed 20260921 (distinct from the primary 20260920).

NOTE on the historical `residual_fraction`: its numerator uses (P3-P10 minus P11-P18)
while its denominator uses (P2-P10 minus P11-P50) - two different downstream reference
windows. It is therefore NOT a clean "fraction of proximal bias retained after removing P2".
It is still computed and written for provenance, but it is NOT used as a paper claim.

Outputs
    06_Sensitivity/P2_P50_JS_Divergence.xlsx
    06_Sensitivity/P3_P10_vs_Downstream_TV.xlsx
    _cache/js.npz, sens_summary.json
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
import config as CFG

N_BOOT = CFG.N_BOOT
SEED = CFG.SEED_SENSITIVITY

code50, comp, ids = C.load_cache()
N = code50.shape[0]
zf = np.load(os.path.join(C.CACHE, "freq.npz"))
pos_freq, bg_freq = zf["pos_freq"], zf["bg_freq"]

# ---------------------------------------------------------------- JS divergence
js = np.array([C.js_divergence(pos_freq[p], bg_freq) for p in range(C.MAXPOS)])
tv = np.array([C.tv_distance(pos_freq[p], bg_freq) for p in range(C.MAXPOS)])
np.savez(os.path.join(C.CACHE, "js.npz"), js=js)

wb = Workbook()
rows = [[p + 1, round(float(js[p]), 6), round(float(tv[p]), 6)] for p in range(1, C.MAXPOS)]
C.write_sheet(wb, "P2_P50_JS_Divergence", ["Position", "JS_Divergence_bits", "TV_Fraction"], rows,
              first=True, widths=[9, 20, 14])


def m(v, idx):
    return float(np.mean([v[i] for i in idx]))


comp_rows = [
    ["P2-P10", "P11-P50", 9, 40, round(m(js, C.P2_P10), 6), round(m(js, C.P11_P50), 6),
     round(m(js, C.P2_P10) / m(js, C.P11_P50), 3), round(m(tv, C.P2_P10), 6), round(m(tv, C.P11_P50), 6),
     round(m(tv, C.P2_P10) / m(tv, C.P11_P50), 3)],
    ["P3-P10", "P11-P18", 8, 8, round(m(js, C.P3_P10), 6), round(m(js, C.P11_P18), 6),
     round(m(js, C.P3_P10) / m(js, C.P11_P18), 3), round(m(tv, C.P3_P10), 6), round(m(tv, C.P11_P18), 6),
     round(m(tv, C.P3_P10) / m(tv, C.P11_P18), 3)],
]
C.write_sheet(wb, "Proximal_vs_Downstream",
              ["Group_A", "Group_B", "N_pos_A", "N_pos_B", "Mean_JS_A", "Mean_JS_B", "JS_ratio",
               "Mean_TV_A", "Mean_TV_B", "TV_ratio"], comp_rows, widths=[12, 12, 9, 9, 12, 12, 11, 12, 12, 11])
order_js = sorted(range(1, C.MAXPOS), key=lambda p: -js[p])
order_tv = sorted(range(1, C.MAXPOS), key=lambda p: -tv[p])
rank_js = {p: k + 1 for k, p in enumerate(order_js)}
rank_tv = {p: k + 1 for k, p in enumerate(order_tv)}


def spearman(x, y):
    def rk(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rk(x), rk(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den


ps = list(range(2, C.MAXPOS + 1))
rho = spearman([js[p - 1] for p in ps], [tv[p - 1] for p in ps])
C.write_sheet(wb, "Agreement", ["Item", "Value"], [
    ("Spearman_rank_correlation_JS_vs_TV_over_P2_P50", round(rho, 4)),
    ("Peak_position_JS", "P%d" % order_js[0]),
    ("Peak_position_TV", "P%d" % order_tv[0]),
    ("P2_rank_JS", rank_js[2]),
    ("P2_rank_TV", rank_tv[2]),
    ("Log_base", "2 (units: bits)"),
    ("Role", "supporting robustness check only; NOT independent biological evidence"),
], widths=[42, 100])
wb.save(os.path.join(C.ROOT, "06_Sensitivity", "P2_P50_JS_Divergence.xlsx"))

# ------------------------------------------------- P2-driver sensitivity (TV, bootstrap)
GROUPS = {"P2_P10": C.P2_P10, "P3_P10": C.P3_P10, "P11_P50": C.P11_P50,
          "P11_P19": C.P11_P19, "P11_P18": C.P11_P18, "P2": [1]}
gkeys = list(GROUPS.keys())
gidx = [GROUPS[k] for k in gkeys]
obs = {k: float(np.mean([tv[i] for i in v])) for k, v in GROUPS.items()}

code16 = np.ascontiguousarray(code50.astype(np.int16))
rng = np.random.default_rng(SEED)
boot = np.zeros((N_BOOT, len(gkeys)), dtype=np.float32)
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
        boot[b, j] = float(tvs[g].mean())
    if (b + 1) % 2000 == 0:
        print("sensitivity bootstrap %d / %d" % (b + 1, N_BOOT))


def contrast(a, b):
    ja, jb = gkeys.index(a), gkeys.index(b)
    d = boot[:, ja].astype(float) - boot[:, jb].astype(float)
    return {"group_A": a, "group_B": b, "n_pos_A": len(GROUPS[a]), "n_pos_B": len(GROUPS[b]),
            "observed_delta": obs[a] - obs[b], "bootstrap_mean": float(d.mean()),
            "SD": float(d.std(ddof=1)),
            "CI95": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))],
            "excludes_zero": bool(np.percentile(d, 2.5) > 0 or np.percentile(d, 97.5) < 0)}


cl = [contrast("P3_P10", "P11_P18"), contrast("P3_P10", "P11_P50"),
      contrast("P2_P10", "P11_P50"), contrast("P2_P10", "P3_P10")]

cA = cl[2]
cB = cl[0]
resid = (cB["observed_delta"] / cA["observed_delta"]) if cA["observed_delta"] else float("nan")
if not cB["excludes_zero"]:
    verdict = "A"; vtext = "A. Removing P2 eliminates the proximal compositional difference."
elif cB["excludes_zero"] and resid < 1.0:
    verdict = "B"; vtext = "B. Removing P2 reduces but does not eliminate the proximal compositional difference."
else:
    verdict = "C"; vtext = "C. Other result - see the numbers below."

wb = Workbook()
rows = [[k, round(obs[k], 6), round(obs[k] * 100, 4)] for k in gkeys]
C.write_sheet(wb, "Observed_Group_Means", ["Group", "Mean_TV", "Mean_TV_Percentage"], rows, first=True,
              widths=[12, 14, 22])
rows = []
for c in cl:
    rows.append([c["group_A"], c["group_B"], c["n_pos_A"], c["n_pos_B"], round(c["observed_delta"], 6),
                 round(c["observed_delta"] * 100, 4), round(c["bootstrap_mean"], 6), round(c["SD"], 6),
                 round(c["CI95"][0], 6), round(c["CI95"][1], 6),
                 "YES" if c["excludes_zero"] else "NO"])
C.write_sheet(wb, "Bootstrap_Contrasts",
              ["Group_A", "Group_B", "N_pos_A", "N_pos_B", "Observed_Delta_TV",
               "Observed_Delta_TV_percentage", "Bootstrap_Mean", "Bootstrap_SD", "CI95_lower",
               "CI95_upper", "CI_excludes_zero"], rows, widths=[12, 12, 9, 9, 18, 26, 16, 14, 13, 13, 16])
C.write_sheet(wb, "Verdict", ["Item", "Value"], [
    ("Analysis_A_P2_P10_vs_P11_P50", "delta = %.6f, 95%% CI [%.6f, %.6f], excludes zero = %s" % (
        cl[2]["observed_delta"], cl[2]["CI95"][0], cl[2]["CI95"][1], cl[2]["excludes_zero"])),
    ("Analysis_B_P3_P10_vs_P11_P18", "delta = %.6f, 95%% CI [%.6f, %.6f], excludes zero = %s" % (
        cl[0]["observed_delta"], cl[0]["CI95"][0], cl[0]["CI95"][1], cl[0]["excludes_zero"])),
    ("Residual_fraction_historical_definition", round(resid, 4)),
    ("Residual_fraction_caveat", "numerator uses P3-P10 vs P11-P18; denominator uses P2-P10 vs P11-P50; different reference windows -> NOT a clean retained fraction; not used as a paper claim"),
    ("Verdict", verdict),
    ("Verdict_text", vtext),
    ("CI_interpretation", "a CI including zero does not prove the difference is absent"),
    ("Bootstrap", "%d protein-level iterations, seed %d" % (N_BOOT, SEED)),
], widths=[48, 120])
wb.save(os.path.join(C.ROOT, "06_Sensitivity", "P3_P10_vs_Downstream_TV.xlsx"))

out = {"observed_means": {k: round(v, 6) for k, v in obs.items()}, "contrasts": cl,
       "residual_fraction_historical_definition": round(resid, 4), "verdict": verdict, "verdict_text": vtext,
       "spearman_JS_vs_TV": round(rho, 4)}
json.dump(out, open(os.path.join(C.CACHE, "sens_summary.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=2)
print("06 sensitivity done")
print(json.dumps(out, ensure_ascii=False, indent=2))
