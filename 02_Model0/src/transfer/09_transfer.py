#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 09 — Model-0 → Round 1 GFP transfer analysis on the authoritative 177 table.

Inputs
------
round1_200_designs_with_pred.csv   the 200 artificial designs, 41 features + frozen predictions
Round1_177_fluorescence.xlsx       the authoritative measured experiment (RF1-RF3 are already
                                   normalised to the eGFP-only control)

Design decisions fixed here
---------------------------
* primary population = 163 measured **artificial** designs (H/M/L/DIY); natural references excluded
* the transfer ensemble is the mean of per-model **z-scores**, standardised within the analysed
  population (the candidate-selection ensemble uses percentile ranks and is a different object)
* duplicate DNA sequences are aggregated by the mean log2FC (equal weight per unique sequence)
* confidence intervals: i.i.d. bootstrap over rows AND cluster bootstrap over identical DNA
  sequences (9 designs share a DNA with another construct)

Anchors (Phase 1): Lasso 0.4679/0.4478, RF 0.3102/0.3594, CatBoost 0.1805/0.3569,
ensemble 0.3303/0.3967, n=163; unique DNA n=154 Lasso 0.4610.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P
from common import stats as S
from common.round1_guard import assert_round1_match
from features.features_model0 import FEATURE_ORDER
from model0.models import load_frozen, predict_frozen

MODEL_COLS = {"Lasso": "pred_lasso", "RandomForest": "pred_rf", "CatBoost": "pred_catboost"}


def arm(eid: str) -> str:
    s = str(eid).upper()
    if s.startswith("DIY"):
        return "DIY"
    if s.startswith("G") and not s.startswith("H"):
        return "G"
    return s[0]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=CFG.N_BOOT)
    ap.add_argument("--seed", type=int, default=CFG.SEED)
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("09_Transfer")

    # ---------------- design table + frozen prediction identity check
    d200 = pd.read_csv(P.locate("round1_200_designs_with_pred.csv"))
    d200.columns = [str(c).strip().lstrip("\ufeff") for c in d200.columns]
    bundle = load_frozen()
    re_pred = predict_frozen(d200[FEATURE_ORDER], bundle)
    dev = {m: float(np.max(np.abs(re_pred[c] - d200[c])))
           for m, c in MODEL_COLS.items()}
    print("frozen-model reproduction on the 200 designs, max|delta| =", dev)
    pd.DataFrame([{"model": m, "max_abs_delta": d} for m, d in dev.items()]).to_csv(
        out / "frozen_prediction_identity.csv", index=False, encoding="utf-8-sig")

    # ---------------- authoritative fluorescence
    fl = pd.read_excel(P.locate("Round1_177_fluorescence.xlsx"))
    fl.columns = [str(c).strip().lstrip("\ufeff") for c in fl.columns]
    fl["arm"] = fl["Experiment-ID"].map(arm)
    for c in ("RF1", "RF2", "RF3"):
        fl[c] = pd.to_numeric(fl[c], errors="coerce")
    if fl[["RF1", "RF2", "RF3"]].isna().any().any():
        raise SystemExit("authoritative table contains missing replicates — refusing to impute")
    fl["Mean_FC"] = fl[["RF1", "RF2", "RF3"]].mean(axis=1)
    fl["log2FC"] = np.log2(fl["Mean_FC"])
    fl["CV_pct"] = fl[["RF1", "RF2", "RF3"]].std(axis=1, ddof=0) / fl["Mean_FC"] * 100
    fl["pct_over_eGFP"] = (fl["Mean_FC"] - 1) * 100

    # ---------------- hard Round-1 identity guard (fail before any formal statistic)
    guard = assert_round1_match(d200, fl, expected_n=163, expected_unique_dna=154,
                                check_predictions=False,  # identity already checked above
                                report_path=out / "round1_identity_guard.json")
    print("Round-1 guard:", guard["status"], guard["matched_artificial_designs"],
          "designs,", guard["unique_dna_n"], "unique DNA")

    # ---------------- merge
    mg = d200[["Experiment-ID", "mRNA_30nt", "pred_lasso", "pred_rf", "pred_catboost"]].merge(
        fl[["Experiment-ID", "Mean_FC", "log2FC"]], on="Experiment-ID", how="inner")
    mg["arm"] = mg["Experiment-ID"].map(arm)
    print("matched designs: %d (artificial only; natural references are not in the 200 pool)" % len(mg))
    assert len(mg) == 163, "expected 163 measured artificial designs, got %d" % len(mg)

    main_df = mg.copy()
    cols = list(MODEL_COLS.values())
    main_df["ens_z"] = S.zscore_ensemble(main_df, cols)
    main_df["ens_rankpct"] = S.rank_pct_ensemble(main_df, cols)   # reference only

    def block(df, label):
        rows = []
        preds = dict(MODEL_COLS)
        preds["Ensemble (z-score mean)"] = "ens_z"
        for name, col in preds.items():
            x, y = df[col].values, df["log2FC"].values
            d = S.corr(x, y)
            lo, hi = S.bootstrap_ci(x, y, n_boot=args.n_boot, seed=args.seed)
            clo, chi = S.cluster_bootstrap_ci(x, y, df["mRNA_30nt"].values,
                                              n_boot=args.n_boot, seed=args.seed)
            rows.append({"population": label, "model": name, "n": len(df),
                         "spearman": d["spearman"], "pearson": d["pearson"],
                         "ci95_lo": lo, "ci95_hi": hi,
                         "cluster_ci95_lo": clo, "cluster_ci95_hi": chi})
        return rows

    primary = pd.DataFrame(block(main_df, "primary_n163_artificial"))
    primary.to_csv(out / "transfer_primary.csv", index=False, encoding="utf-8-sig")
    print("\nprimary transfer (n=%d):" % len(main_df))
    print(primary[["model", "n", "spearman", "ci95_lo", "ci95_hi", "cluster_ci95_lo",
                   "cluster_ci95_hi", "pearson"]].round(4).to_string(index=False))

    # ---------------- unique-DNA aggregation
    agg = (main_df.groupby("mRNA_30nt")
           .agg(log2FC=("log2FC", "mean"), pred_lasso=("pred_lasso", "mean"),
                pred_rf=("pred_rf", "mean"), pred_catboost=("pred_catboost", "mean"),
                n_records=("log2FC", "size"), arm=("arm", "first"))
           .reset_index())
    agg["ens_z"] = S.zscore_ensemble(agg, cols)
    uniq = pd.DataFrame(block(agg, "unique_DNA_n%d" % len(agg)))
    uniq.to_csv(out / "transfer_unique_dna.csv", index=False, encoding="utf-8-sig")
    print("\nunique DNA (n=%d, %d genes with 2 constructs):" % (len(agg), int((agg.n_records > 1).sum())))
    print(uniq[["model", "n", "spearman", "ci95_lo", "ci95_hi", "pearson"]].round(4)
          .to_string(index=False))

    # ---------------- sensitivity set
    sens = []
    no_L = main_df[main_df.arm != "L"]
    sens.append(pd.DataFrame(block(no_L, "exclude_L_n%d" % len(no_L))))
    q1, q99 = main_df["log2FC"].quantile([0.01, 0.99])
    trimmed = main_df[(main_df.log2FC >= q1) & (main_df.log2FC <= q99)]
    sens.append(pd.DataFrame(block(trimmed, "trim_1pct_n%d" % len(trimmed))))
    sens_all = pd.concat(sens, ignore_index=True)
    sens_all.to_csv(out / "transfer_sensitivity.csv", index=False, encoding="utf-8-sig")

    within = []
    for a in ("H", "M", "DIY"):
        s = main_df[main_df.arm == a]
        if len(s) < 8:
            continue
        for name, col in MODEL_COLS.items():
            rho, p = spearmanr(s[col], s["log2FC"])
            within.append({"group": a, "n": len(s), "model": name, "spearman": float(rho),
                           "p": float(p)})
    pd.DataFrame(within).to_csv(out / "transfer_within_group.csv", index=False, encoding="utf-8-sig")

    # ---------------- ensemble scope sensitivity
    scope = []
    for scope_name, df_ in (("163_artificial", main_df), ("200_all_designs", d200.assign(
            ens_z=lambda x: S.zscore_ensemble(x, cols)))):
        if scope_name == "200_all_designs":
            m2 = df_[["Experiment-ID", "ens_z"]].merge(main_df[["Experiment-ID", "log2FC"]],
                                                       on="Experiment-ID", how="inner")
        else:
            m2 = df_[["Experiment-ID", "ens_z", "log2FC"]]
        d = S.corr(m2["ens_z"], m2["log2FC"])
        scope.append({"zscore_scope": scope_name, "n": len(m2),
                      "spearman": d["spearman"], "pearson": d["pearson"]})
    pd.DataFrame(scope).to_csv(out / "ensemble_scope_sensitivity.csv", index=False,
                               encoding="utf-8-sig")

    # ---------------- group description
    g = (fl.groupby("arm")
         .agg(n=("Mean_FC", "size"), mean_FC=("Mean_FC", "mean"), median_FC=("Mean_FC", "median"),
              sd_FC=("Mean_FC", "std"), min_FC=("Mean_FC", "min"), max_FC=("Mean_FC", "max"),
              strong_n=("Mean_FC", lambda v: int((v > 1.9).sum())))
         .reset_index())
    g["strong_pct"] = g["strong_n"] / g["n"] * 100
    g.to_csv(out / "group_description.csv", index=False, encoding="utf-8-sig")
    print("\ngroups:")
    print(g.round(3).to_string(index=False))

    meta = {"n_primary": int(len(main_df)), "n_unique_dna": int(len(agg)),
            "cluster_bootstrap": "resamples identical DNA sequences",
            "bootstrap": "percentile, %d resamples, seed %d" % (args.n_boot, args.seed),
            "zscore_scope_primary": "within the 163 artificial designs",
            "duplicate_rule": "mean log2FC per unique DNA (equal weight per sequence)",
            "frozen_prediction_max_delta": dev}
    (out / "transfer_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2),
                                           encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
