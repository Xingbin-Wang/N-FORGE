# -*- coding: utf-8 -*-
"""S2 — block-adjusted association for the 32 numeric canonical features."""
from __future__ import annotations

import numpy as np
import pandas as pd

from common.stats import bh_fdr, ci95, fit_block_adjusted, t_pvalue
from .s1_dataset import CONT

FAMILIES = {
    "FAM_RNA_LOCAL": ["MFE_15nt", "MFE_30nt", "GC_15"],
    "FAM_DNA_CODON": ["GC_30", "mean_codon_freq", "min_codon_freq",
                      "low_freq_ratio_q25", "std_codon_freq"],
    "FAM_POS_P2": ["pos1_category", "pos1_charge", "pos1_hydro", "pos1_polarity"],
    "FAM_POS_P3": ["pos2_category", "pos2_charge", "pos2_hydro", "pos2_polarity"],
    "FAM_POS_P4": ["pos3_category", "pos3_charge", "pos3_hydro", "pos3_polarity"],
    "FAM_SEG_PHYS": ["seg5_7_total_charge", "seg5_7_mean_hydro", "seg5_7_polarity_ratio",
                     "seg8_10_total_charge", "seg8_10_mean_hydro", "seg8_10_polarity_ratio",
                     "global_total_charge", "global_mean_hydro", "global_polarity_ratio"],
    "FAM_MOTIF_LOCAL": ["M_cleavage", "KR_rich", "DE_rich", "KxxD", "P_rich", "Hydro_stretch"],
}
F2F = {f: fam for fam, fs in FAMILIES.items() for f in fs}


def run(dataset: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    block = cfg["block"]; cluster = cfg["cluster"]; outcome = cfg["outcome"]
    rows = []
    for f in CONT:
        r = fit_block_adjusted(dataset, f, outcome, block, cluster)
        lo, hi = ci95(r)
        rows.append(dict(
            feature=f, family=F2F[f], n_total=r["n_total"], n_model=r["n_model"],
            blocks_informative=r["blocks_informative"],
            blocks_excluded=r["blocks_excluded"], n_clusters=r["n_clusters"],
            estimable=r["estimable"], se_type=r["se_type"], dof=r["dof"],
            beta=r["beta"], SE=r["se"], CI_low=lo, CI_high=hi,
            p=t_pvalue(r["beta"], r["se"], r["dof"]) if r["estimable"] else np.nan,
            dominant_block_share=r["dominant_block_share"],
            leverage_suspected=r["leverage_suspected"], note=r["note"]))
    t = pd.DataFrame(rows)
    t["q_family"] = np.nan
    for fam, idx in t.groupby("family").groups.items():
        t.loc[idx, "q_family"] = bh_fdr(t.loc[idx, "p"].values)
    est = t.estimable.fillna(False).values
    t["q_global_parametric"] = np.nan
    t.loc[est, "q_global_parametric"] = bh_fdr(t.loc[est, "p"].values)
    return t
