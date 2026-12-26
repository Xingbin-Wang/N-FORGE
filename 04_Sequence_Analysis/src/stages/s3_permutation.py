# -*- coding: utf-8 -*-
"""S3 — two-stage blocked permutation and the three multiplicity views."""
from __future__ import annotations

import numpy as np
import pandas as pd

from common.stats import bh_fdr, two_stage_permutation


def run(assoc: pd.DataFrame, dataset: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    rows = []
    for _, r in assoc.iterrows():
        if not bool(r["estimable"]):
            rows.append(dict(feature=r["feature"], perm_p_screen=np.nan, perm_n_screen=0,
                             perm_p_final=np.nan, perm_n_final=0, rescreened=False))
            continue
        res = two_stage_permutation(dataset, r["feature"], cfg, cfg["outcome"])
        rows.append(dict(feature=r["feature"], **res))
    p = pd.DataFrame(rows)
    t = assoc.merge(p, on="feature", how="left")
    t["q_family_permutation"] = np.nan
    for fam, idx in t.groupby("family").groups.items():
        t.loc[idx, "q_family_permutation"] = bh_fdr(t.loc[idx, "perm_p_final"].values)
    has = t.estimable.fillna(False).values
    t["q_global_permutation"] = np.nan
    t.loc[has, "q_global_permutation"] = bh_fdr(t.loc[has, "perm_p_final"].values)
    alpha = cfg["alpha"]
    t["sig_family"] = t.q_family < alpha
    t["sig_global_parametric"] = t.q_global_parametric < alpha
    t["sig_global_permutation"] = t.q_global_permutation < alpha
    return t
