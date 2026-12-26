# -*- coding: utf-8 -*-
"""S8 — Figure 4 source tables, derived from stage outputs only.

No figure is drawn here and no value is typed by hand: every column is either a
stage output or a monotone transform of one (IQR, 2**beta, bin summaries).

Panels
  4A  global / regional physicochemical association: binned response + effect sizes
  4B  local descriptors before vs after global adjustment
  4C  three-model OOF SHAP ranking (rank only; the three scales are never merged)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

FOCUS = ["global_polarity_ratio", "seg5_7_polarity_ratio", "global_mean_hydro"]


def response_table(dataset, cfg, feature="global_polarity_ratio", n_bins=10):
    """Binned mean log2FC against a feature, with n and a normal 95% CI."""
    d = dataset[[feature, cfg["outcome"]]].dropna().sort_values(feature)
    if len(d) < n_bins * 2:
        return pd.DataFrame(columns=["bin", "n", "feature_mean", "log2FC_mean",
                                     "log2FC_sd", "ci_low", "ci_high"])
    d = d.assign(bin=pd.qcut(d[feature].rank(method="first"), n_bins, labels=False))
    g = d.groupby("bin").agg(n=(cfg["outcome"], "size"),
                             feature_mean=(feature, "mean"),
                             log2FC_mean=(cfg["outcome"], "mean"),
                             log2FC_sd=(cfg["outcome"], "std")).reset_index()
    g["ci_low"] = g["log2FC_mean"] - cfg["ci_multiplier"] * g["log2FC_sd"] / np.sqrt(g["n"])
    g["ci_high"] = g["log2FC_mean"] + cfg["ci_multiplier"] * g["log2FC_sd"] / np.sqrt(g["n"])
    return g


def effects_table(assoc, dataset):
    """FC per interquartile range for the headline descriptors."""
    rows = []
    for f in FOCUS:
        r = assoc[assoc.feature == f]
        if not len(r):
            continue
        r = r.iloc[0]
        iqr = float(dataset[f].quantile(0.75) - dataset[f].quantile(0.25))
        if not bool(r.get("estimable", False)):
            rows.append(dict(feature=f, estimable=False, beta=np.nan, iqr=iqr,
                             fc_per_iqr=np.nan, ci_low_fc=np.nan, ci_high_fc=np.nan))
            continue
        rows.append(dict(feature=f, estimable=True, beta=float(r.beta),
                         se=float(r.SE), iqr=iqr,
                         fc_per_iqr=float(2.0 ** (r.beta * iqr)),
                         ci_low_fc=float(2.0 ** (r.CI_low * iqr)),
                         ci_high_fc=float(2.0 ** (r.CI_high * iqr)),
                         p=float(r.p), q_family=float(r.q_family)))
    return pd.DataFrame(rows)


def before_after(local):
    cols = ["descriptor", "beta_a", "se_a", "ci_low_a", "ci_high_a", "p_a",
            "beta_b", "se_b", "p_b", "attenuation_pct", "sign_reversal",
            "q_family_a", "q_family_b", "sig_family_a", "sig_family_b"]
    out = local[[c for c in cols if c in local.columns]].copy()
    out["model_a"] = "informative blocks + CR1"
    out["model_b"] = "full sample, z-scored, no block filter"
    return out


def ranking_panel(shap_dir):
    p = shap_dir / "top10_union_intersection.csv" if shap_dir else None
    if p is None or not p.exists():
        return pd.DataFrame(columns=["feature", "RF_rank", "CatBoost_rank",
                                     "XGBRanker_rank", "n_models_top10"])
    return pd.read_csv(p, encoding="utf-8-sig")


def run(dataset, assoc, local, out_dir, cfg, shap_dir=None):
    out_dir.mkdir(parents=True, exist_ok=True)
    resp = response_table(dataset, cfg)
    resp.to_csv(out_dir / "fig4a_response_bins.csv", index=False, encoding="utf-8-sig")
    eff = effects_table(assoc, dataset)
    eff.to_csv(out_dir / "fig4a_effect_sizes.csv", index=False, encoding="utf-8-sig")
    ba = before_after(local)
    ba.to_csv(out_dir / "fig4b_before_after.csv", index=False, encoding="utf-8-sig")
    rk = ranking_panel(shap_dir)
    rk.to_csv(out_dir / "fig4c_ranking_panel.csv", index=False, encoding="utf-8-sig")
    return {"fig4a_response_rows": int(len(resp)), "fig4a_effect_rows": int(len(eff)),
            "fig4b_rows": int(len(ba)), "fig4c_rows": int(len(rk))}
