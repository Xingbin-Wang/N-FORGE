# -*- coding: utf-8 -*-
"""S5 — motif scans: exact k-mers and physicochemical-class k-mers.

Both scans follow the archived design:

  * a support tier is assigned before any model is fitted, and only PREFERRED
    motifs are modelled (`preferred_n` floors are frozen per k);
  * the effect is the same block-adjusted slope used for the canonical features;
  * multiplicity is reported in four views - family BH on the parametric p,
    family BH on the permutation p, global BH on the parametric p, global BH on
    the permutation p - and never collapsed into one;
  * a two-stage permutation is used: a cheap screen over every preferred motif,
    then a higher-budget rescore of the shortlist, after which the permutation
    BH views are recomputed.

Nothing here promotes a motif to a design rule. Support counts, the dominant
block share and the selection-confound flag are descriptive only.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common.sequence import class_motif_indicators, exact_motif_indicators
from common.stats import bh_fdr, fit_block_adjusted, mask_permutation, t_pvalue


def _support(dataset, mask, cfg):
    sub = dataset[mask]
    vc = sub[cfg["block"]].astype(str).value_counts()
    share = float(vc.iloc[0] / len(sub)) if len(sub) else np.nan
    rounds = sub["round"].astype(str) if "round" in sub.columns else None
    return dict(
        n_present=int(mask.sum()), n_absent=int((~mask).sum()),
        round1=int((rounds == "Round1").sum()) if rounds is not None else np.nan,
        round2=int((rounds == "Round2").sum()) if rounds is not None else np.nan,
        round3=int((rounds == "Round3").sum()) if rounds is not None else np.nan,
        n_blocks_present=int(sub[cfg["block"]].nunique()),
        blocks=";".join(sorted(sub[cfg["block"]].astype(str).unique())),
        unique_peptide=int(sub[cfg["sequence"]].nunique()),
        dominant_block=str(vc.index[0]) if len(vc) else "",
        dominant_share=share,
        selection_confounded=bool(share >= 0.80) if np.isfinite(share) else False,
    )


def _multiplicity(table, p_col="p", perm_col="perm_p", global_prefix="GLOBAL_MOTIF"):
    out = table.copy()
    out["BH_q_family"] = np.nan
    out["BH_q_family_perm"] = np.nan
    for _fam, idx in out.groupby("family").groups.items():
        out.loc[idx, "BH_q_family"] = bh_fdr(
            pd.to_numeric(out.loc[idx, p_col], errors="coerce").values)
        out.loc[idx, "BH_q_family_perm"] = bh_fdr(
            pd.to_numeric(out.loc[idx, perm_col], errors="coerce").values)
    out[global_prefix + "_BH_q"] = bh_fdr(pd.to_numeric(out[p_col], errors="coerce").values)
    out[global_prefix + "_BH_q_perm"] = bh_fdr(
        pd.to_numeric(out[perm_col], errors="coerce").values)
    return out


def _family_name(k, definition):
    return "%dmer_%s" % (k, "position_specific" if definition == "POSITION_SPECIFIC"
                         else "position_agnostic")


def _scan(dataset, cfg, *, kind, indicator_fn, preferred_n, low_n, k_values,
          perm_screen, perm_final, perm_seed, rescreen_p, rescreen_q, entity_col,
          tier_low="LOW_SUPPORT_DESCRIPTIVE_ONLY", tier_below="INSUFFICIENT_SUPPORT",
          model_from="preferred"):
    outcome, block, cluster = cfg["outcome"], cfg["block"], cfg["cluster"]
    alpha = cfg["alpha"]
    seqs = dataset[cfg["sequence"]].tolist()
    rows = []
    for k in k_values:
        labels, matrix = indicator_fn(seqs, k)
        floor = preferred_n[k]
        for j, (entity, pos, definition) in enumerate(labels):
            mask = pd.Series(matrix[:, j], index=dataset.index)
            sup = _support(dataset, mask, cfg)
            n = sup["n_present"]
            tier = ("PREFERRED" if n >= floor else
                    tier_low if n >= low_n else tier_below)
            row = dict(k=k, **{entity_col: entity}, pos=(pos if pos else "ANY"),
                       definition=definition, family=_family_name(k, definition),
                       support_tier=tier, **sup)
            # The archived scans differ here and the difference is real:
            #   exact motifs are modelled only at PREFERRED support;
            #   class motifs are modelled at LOW_SUPPORT_ONLY too, because a class
            #   motif aggregates residues and its cheap tier is still informative.
            modelled = (tier == "PREFERRED") if model_from == "preferred" else (n >= low_n)
            if not modelled:
                row.update(beta=np.nan, se=np.nan, ci_lo=np.nan, ci_hi=np.nan, p=np.nan,
                           perm_p=np.nan, perm_n=0, blocks_informative=0, estimable=False,
                           note="light record: support below the modelling floor")
                rows.append(row)
                continue
            fit = fit_block_adjusted(dataset.assign(_ind=mask.values.astype(float)),
                                     "_ind", outcome, block, cluster)
            est = bool(fit["estimable"])
            row.update(beta=fit["beta"], se=fit["se"],
                       ci_lo=fit["beta"] - cfg["ci_multiplier"] * fit["se"] if est else np.nan,
                       ci_hi=fit["beta"] + cfg["ci_multiplier"] * fit["se"] if est else np.nan,
                       p=t_pvalue(fit["beta"], fit["se"], fit["dof"]) if est else np.nan,
                       blocks_informative=fit["blocks_informative"],
                       estimable=est, note=fit["note"])
            if est:
                pv, used = mask_permutation(dataset, mask.values, perm_screen, perm_seed,
                                            outcome, block, cluster)
                row.update(perm_p=pv, perm_n=int(used))
            else:
                row.update(perm_p=np.nan, perm_n=0)
            for rnd in ("Round1", "Round2", "Round3"):
                row["%s_n" % rnd.lower()] = 0
                row["%s_beta" % rnd.lower()] = np.nan
            for rnd in ("Round1", "Round2", "Round3"):
                sub = dataset[dataset["round"].astype(str) == rnd]
                ind = mask.loc[sub.index]
                row["%s_n" % rnd.lower()] = int(ind.sum())
                if ind.sum() >= 3 and (~ind).sum() >= 3:
                    rr = fit_block_adjusted(sub.assign(_ind=ind.values.astype(float)),
                                            "_ind", outcome, block, cluster)
                    if rr["estimable"]:
                        row["%s_beta" % rnd.lower()] = rr["beta"]
            rows.append(row)

    table = pd.DataFrame(rows)
    gprefix = "GLOBAL_MOTIF" if kind == "exact" else "GLOBAL_CLASS"
    table = _multiplicity(table, global_prefix=gprefix)

    short = (table["support_tier"] == "PREFERRED") & (
        (pd.to_numeric(table["perm_p"], errors="coerce") < rescreen_p)
        | (pd.to_numeric(table["BH_q_family"], errors="coerce") < rescreen_q))
    table["rescreened"] = False
    cache = {}
    for idx in table.index[short]:
        k = int(table.loc[idx, "k"])
        entity = table.loc[idx, entity_col]
        pos = table.loc[idx, "pos"]
        if k not in cache:
            cache[k] = indicator_fn(seqs, k)
        labels, matrix = cache[k]
        j = next(jj for jj, (e, p, _d) in enumerate(labels)
                 if e == entity and (p if p else "ANY") == pos)
        mask = pd.Series(matrix[:, j], index=dataset.index)
        pv, used = mask_permutation(dataset, mask.values, perm_final, perm_seed,
                                    outcome, block, cluster)
        table.loc[idx, "perm_p"] = pv
        table.loc[idx, "perm_n"] = int(used)
        table.loc[idx, "rescreened"] = True

    table["BH_q_family_perm"] = np.nan
    for _fam, idx in table.groupby("family").groups.items():
        table.loc[idx, "BH_q_family_perm"] = bh_fdr(
            pd.to_numeric(table.loc[idx, "perm_p"], errors="coerce").values)
    table[gprefix + "_BH_q_perm"] = bh_fdr(
        pd.to_numeric(table["perm_p"], errors="coerce").values)

    table["sig_family_q05"] = table["BH_q_family"] < alpha
    table["sig_global_q05"] = table[gprefix + "_BH_q"] < alpha
    table["sig_global_perm_q05"] = table[gprefix + "_BH_q_perm"] < alpha
    return table


def scan_exact(dataset, cfg):
    m = cfg["motif"]
    return _scan(dataset, cfg, kind="exact", indicator_fn=exact_motif_indicators,
                 preferred_n={int(k): int(v) for k, v in m["preferred_n"].items()},
                 low_n=int(m["broad_n"]), k_values=[int(k) for k in m["k_values"]],
                 perm_screen=int(m["perm_screen"]), perm_final=int(m["perm_final"]),
                 perm_seed=int(m["perm_seed"]), rescreen_p=float(m["rescreen_p"]),
                 rescreen_q=float(m["rescreen_q"]), entity_col="motif")


def scan_class(dataset, cfg):
    m = cfg["class_motif"]
    return _scan(dataset, cfg, kind="class", indicator_fn=class_motif_indicators,
                 preferred_n={int(k): int(v) for k, v in m["preferred_n"].items()},
                 low_n=int(m["low_n"]), k_values=[int(k) for k in m["k_values"]],
                 perm_screen=int(m["perm_screen"]), perm_final=int(m["perm_final"]),
                 perm_seed=int(m["perm_seed"]), rescreen_p=float(m["rescreen_p"]),
                 rescreen_q=float(m["rescreen_q"]), entity_col="class_motif",
                 tier_low="LOW_SUPPORT_ONLY", tier_below="BELOW_MIN_SUPPORT",
                 model_from="low")


def run(dataset, cfg):
    return {"exact": scan_exact(dataset, cfg), "class": scan_class(dataset, cfg)}


def summarise(table, entity_col="motif"):
    """Both counting scopes are reported, because they answer different questions.

    `*_q05` counts PREFERRED rows only; `*_q05_all_rows` counts every row in the table.
    For class motifs the two differ (28 vs 38) because the family BH is applied over a
    family that also contains LOW_SUPPORT_ONLY rows.
    """
    pref = table[table.support_tier == "PREFERRED"]
    return dict(rows=int(len(table)), preferred=int(len(pref)),
                modelled=int(table["estimable"].fillna(False).sum()),
                family_q05=int(pref["sig_family_q05"].sum()),
                global_q05=int(pref["sig_global_q05"].sum()),
                global_perm_q05=int(pref["sig_global_perm_q05"].sum()),
                family_q05_all_rows=int(table["sig_family_q05"].sum()),
                global_q05_all_rows=int(table["sig_global_q05"].sum()),
                global_perm_q05_all_rows=int(table["sig_global_perm_q05"].sum()),
                rescreened=int(pref["rescreened"].sum()))
