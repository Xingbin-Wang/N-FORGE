# -*- coding: utf-8 -*-
"""S6 — position-level analyses: omnibus, residue contrasts, pair interactions.

Three sub-analyses with three different populations, and that difference is
deliberate rather than accidental:

  omnibus      blocks carrying >=2 distinct residues at that position AND >=6 rows.
               On the 318-row master this yields n = 313: R3_BRIDGE_EXPLORATION
               (5 constructs) cannot identify a position effect and is excluded.
  residues     every position x residue cell that occurs at all is reported; a cell
               is only modelled when it has >=3 treated and >=5 control rows, so
               the table contains NON_ESTIMABLE rows by design (163 rows).
  pairs        a fixed list of eight residue-pair cells, tested as a nested F of
               cell effects over the two main effects.

Nothing is dropped for being inconvenient: non-estimable rows, low-support tiers
and the boundary P2 omnibus result are all retained.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats as st

from common.sequence import AA20
from common.stats import (bh_fdr, fit_block_adjusted, mask_permutation,
                          pair_interaction, support_tier, t_pvalue)

REPORT_COLUMNS = ["design_position", "residue", "n", "support_by_round",
                  "support_by_block", "support_tier", "beta", "SE", "CI_low",
                  "CI_high", "p", "perm_p", "blocks_informative", "delta_log2FC",
                  "FC_multiplier", "direction", "class_v3", "note", "BH_FDR_q",
                  "class_final"]


# ------------------------------------------------------------------ omnibus
def _rss(frame, extra_cols, outcome, block):
    d = frame.dropna(subset=extra_cols + [outcome]) if extra_cols else frame.dropna(subset=[outcome])
    if len(d) < 10:
        return np.nan, 0
    X = [np.ones(len(d))]
    for c in extra_cols:
        X.append(pd.to_numeric(d[c], errors="coerce").values)
    X.append(pd.get_dummies(d[block].astype(str), drop_first=True, dtype=float).values)
    X = np.column_stack(X)
    y = d[outcome].astype(float).values
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    return float(resid @ resid), X.shape[1]


def omnibus(dataset, cfg):
    p_cfg = cfg["position"]
    seq = dataset[cfg["sequence"]].astype(str).str.upper()
    block, outcome = cfg["block"], cfg["outcome"]
    min_rows = int(p_cfg["omnibus_min_block_rows"])
    min_res = int(p_cfg["omnibus_min_block_residues"])
    rows = []
    for pos in [int(p) for p in p_cfg["omnibus_positions"]]:
        aa = seq.str[pos - 1]
        d = dataset.assign(_aa=aa.values)
        d = d[d["_aa"].isin(AA20) & d[outcome].notna()]
        keep = [b for b, g in d.groupby(block)
                if g["_aa"].nunique() >= min_res and len(g) >= min_rows]
        sub = d[d[block].isin(keep)]
        rec = dict(design_position="P%d" % pos, n=int(len(sub)), blocks=int(len(keep)),
                   n_aa=int(sub["_aa"].nunique()) if len(sub) else 0)
        if len(keep) < 2 or len(sub) < 25:
            rec.update(estimable=False, reason="insufficient blocks")
            rows.append(rec)
            continue
        rss0, k0 = _rss(sub, [], outcome, block)
        dum = pd.get_dummies(sub["_aa"], drop_first=True, dtype=float)
        for c in dum.columns:
            sub["_aa_%s" % c] = dum[c].values
        cols = ["_aa_%s" % c for c in dum.columns]
        rss1, k1 = _rss(sub, cols, outcome, block)
        dfn, dfd = k1 - k0, len(sub) - k1
        F = ((rss0 - rss1) / dfn) / (rss1 / dfd) if dfd > 0 and rss1 > 0 else np.nan
        rec.update(estimable=True, F=F, dfn=int(dfn), dfd=int(dfd),
                   p=float(st.f.sf(F, dfn, dfd)) if np.isfinite(F) else np.nan)
        rows.append(rec)
    table = pd.DataFrame(rows)
    table["q_omnibus_BH"] = bh_fdr(pd.to_numeric(table["p"], errors="coerce").values)
    return table


# ------------------------------------------------------------------ residue contrasts
def residues(dataset, cfg):
    p_cfg = cfg["position"]
    seq_col, block, cluster, outcome = cfg["sequence"], cfg["block"], cfg["cluster"], cfg["outcome"]
    min_treated = int(p_cfg["residue_min_treated"])
    min_control = int(p_cfg["residue_min_control"])
    n_perm = int(p_cfg["residue_perm"])
    seed = int(p_cfg["residue_seed"])
    seq = dataset[seq_col].astype(str).str.upper()
    rows = []
    for pos in [int(p) for p in p_cfg["omnibus_positions"]]:
        base = dataset.copy()
        base["_aa"] = seq.str[pos - 1].values
        base = base[base["_aa"].isin(AA20) & base[outcome].notna()]
        for aa, g in base.groupby("_aa"):
            by_round = g["round"].astype(str).value_counts().to_dict() if "round" in g else {}
            by_block = g[block].astype(str).value_counts().to_dict()
            rec = dict(design_position="P%d" % pos, residue=aa, n=int(len(g)),
                       support_by_round=json.dumps(by_round),
                       support_by_block=json.dumps(by_block))
            ind = pd.Series((base["_aa"] == aa).astype(float), index=base.index)
            if ind.sum() < min_treated or (1 - ind).sum() < min_control:
                rec.update(beta="", SE="", CI_low="", CI_high="", p="", perm_p="",
                           support_tier="", blocks_informative=0,
                           delta_log2FC="", FC_multiplier="", direction="NON_ESTIMABLE",
                           class_v3="EXPLORATORY_LOW_SUPPORT",
                           note="<%d treated or <%d control" % (min_treated, min_control))
                rows.append(rec)
                continue
            d = base.assign(_is=ind.values.astype(float))
            fit = fit_block_adjusted(d, "_is", outcome, block, cluster)
            if not fit["estimable"]:
                rec.update(beta="", SE="", CI_low="", CI_high="", p="", perm_p="",
                           support_tier="", blocks_informative=int(fit["blocks_informative"]),
                           delta_log2FC="", FC_multiplier="", direction="NON_ESTIMABLE",
                           class_v3="NON_ESTIMABLE", note=fit["note"])
                rows.append(rec)
                continue
            beta, se = fit["beta"], fit["se"]
            pv, _used = mask_permutation(d, ind.values, n_perm, seed, outcome, block, cluster)
            tier = support_tier(by_round, by_block, fit["blocks_informative"],
                                min_round_n=int(p_cfg["residue_tier_min_round_n"]),
                                min_block_n=int(p_cfg["residue_tier_min_block_n"]),
                                min_rounds=int(p_cfg["residue_tier_rounds"]),
                                min_blocks=int(p_cfg["residue_tier_blocks"]))
            lo = beta - cfg["ci_multiplier"] * se
            hi = beta + cfg["ci_multiplier"] * se
            rec.update(beta=round(beta, 4), SE=round(se, 4), CI_low=round(lo, 4),
                       CI_high=round(hi, 4),
                       p=round(t_pvalue(beta, se, fit["dof"]), 6),
                       perm_p=round(pv, 6) if np.isfinite(pv) else "",
                       support_tier=tier,
                       blocks_informative=int(fit["blocks_informative"]),
                       delta_log2FC=round(beta, 4), FC_multiplier=round(2.0 ** beta, 4),
                       direction="POSITIVE" if beta > 0 else "NEGATIVE",
                       class_v3=("ROBUST_CANDIDATE" if (tier == "ADEQUATE"
                                                        and np.isfinite(pv) and pv < 0.05
                                                        and lo * hi > 0)
                                 else ("PARTIAL" if tier != "LOW" else "EXPLORATORY_LOW_SUPPORT")),
                       note="")
            rows.append(rec)
    table = pd.DataFrame(rows)
    table["BH_FDR_q"] = np.nan
    for _pos, sub in table.groupby("design_position"):
        table.loc[sub.index, "BH_FDR_q"] = bh_fdr(
            pd.to_numeric(sub["perm_p"], errors="coerce").values)
    table["BH_FDR_q"] = pd.to_numeric(table["BH_FDR_q"], errors="coerce").round(6)

    def final_class(r):
        q = pd.to_numeric(r["BH_FDR_q"], errors="coerce")
        p = pd.to_numeric(r["perm_p"], errors="coerce")
        if r["direction"] == "NON_ESTIMABLE":
            return "NON_ESTIMABLE"
        if not np.isfinite(q):
            return "EXPLORATORY_LOW_SUPPORT"
        if q < 0.05 and r.get("support_tier") == "ADEQUATE":
            return "ROBUST_CANDIDATE"
        if q < 0.10 or (np.isfinite(p) and p < 0.05):
            return "PARTIAL"
        if r.get("support_tier") == "LOW":
            return "EXPLORATORY_LOW_SUPPORT"
        return "NOT_SUPPORTED"

    table["class_final"] = table.apply(final_class, axis=1)
    return table


# ------------------------------------------------------------------ pair interactions
def pairs(dataset, cfg):
    p_cfg = cfg["position"]
    rows = []
    for pos_a, pos_b in p_cfg["pair_list"]:
        rows.append(pair_interaction(
            dataset, str(pos_a), str(pos_b), cfg["outcome"], cfg["block"],
            cfg["sequence"], int(p_cfg["pair_min_cell"]), int(p_cfg["pair_min_cells"]),
            int(p_cfg["pair_perm"]), int(p_cfg["pair_seed"])))
    table = pd.DataFrame(rows)
    table["BH_q"] = bh_fdr(pd.to_numeric(table["p"], errors="coerce").values)
    table["sig_q05"] = table["BH_q"] < cfg["alpha"]
    return table


def run(dataset, cfg):
    return {"omnibus": omnibus(dataset, cfg), "residues": residues(dataset, cfg),
            "pairs": pairs(dataset, cfg)}
