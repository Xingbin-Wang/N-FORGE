# -*- coding: utf-8 -*-
"""S4 — 13 pre-specified local descriptors: Model A, Model B, LOBO (Model A)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from common.stats import bh_fdr, ci95, fit_block_adjusted, fit_model_b, lobo_model_a, t_pvalue

from common.sequence import LOCAL_FEATURES as LOCAL, add_local_columns as add_local, local_features

def run(dataset: pd.DataFrame, cfg: dict):
    d = add_local(dataset) if LOCAL[0] not in dataset.columns else dataset
    block, cluster, outcome = cfg["block"], cfg["cluster"], cfg["outcome"]
    rows, lobo = [], []
    for f in LOCAL:
        a = fit_block_adjusted(d, f, outcome, block, cluster)
        lo, hi = ci95(a)
        b = fit_model_b(d, f, outcome, block, cluster)
        rows.append(dict(
            descriptor=f, n_total=a["n_total"], n_model_a=a["n_model"],
            blocks_informative_a=a["blocks_informative"], beta_a=a["beta"], se_a=a["se"],
            ci_low_a=lo, ci_high_a=hi,
            p_a=t_pvalue(a["beta"], a["se"], a["dof"]) if a["estimable"] else np.nan,
            n_model_b=b.get("n_model", np.nan), beta_b=b.get("beta", np.nan),
            se_b=b.get("se", np.nan), p_b=b.get("p", np.nan),
            estimable_b=bool(b.get("estimable", False)),
            sign_reversal=(bool(np.sign(a["beta"]) != np.sign(b.get("beta", np.nan)))
                           if a["estimable"] and b.get("estimable") else False),
            attenuation_pct=(100.0 * (a["beta"] - b["beta"]) / a["beta"]
                             if a["estimable"] and b.get("estimable") and a["beta"] != 0
                             else np.nan)))
        l = lobo_model_a(d, f, outcome, block, cluster)
        lobo.append(dict(descriptor=f, full_beta=l["full_beta"],
                         n_lobo_estimable=l["n_lobo_estimable"], n_lobo_total=l["n_lobo_total"],
                         sign_consistent=l.get("sign_consistent", False),
                         classification=l.get("classification", "")))
    t = pd.DataFrame(rows)
    t["q_family_a"] = bh_fdr(t.p_a.values)
    t["q_family_b"] = bh_fdr(t.p_b.values)
    t["sig_family_a"] = t.q_family_a < cfg["alpha"]
    t["sig_family_b"] = t.q_family_b < cfg["alpha"]
    return t, pd.DataFrame(lobo)
