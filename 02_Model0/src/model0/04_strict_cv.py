#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 04 — leak-free 5x5 cross-validation of the Model-0 framework.

Outputs
-------
04_StrictCV/cv_summary.csv        one row per model, three correlation units side by side
04_StrictCV/cv_folds.csv          every fold × repeat
04_StrictCV/oof_predictions.csv   per-repeat OOF columns + the repeat-averaged prediction
04_StrictCV/leakage_decomposition.csv   (only with --compare)

Primary paper unit = per-repeat complete-OOF Spearman (mean ± SD over the 5 repeats).
The fold-level mean and the consensus-OOF value are reported alongside and are NOT
interchangeable with it.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P
from features.features_model0 import FEATURE_ORDER
from model0 import strict_cv

META = {"gene_id", "peptide_10aa", "first_30nt", "TE_GM", "TE_raw", "TE_residual_log2tpm",
        "transcript_abundance", "protein_abundance", "transcript_CV", "protein_CV",
        "DIA_Qvalue", "QC_status", "TE_residual"}


def load_master():
    df = pd.read_csv(P.locate("model0_training_master.csv"))
    df.columns = [c.lstrip("\ufeff") for c in df.columns]
    missing = [c for c in FEATURE_ORDER if c not in df.columns]
    if missing:
        raise SystemExit("training table is missing features: %s" % missing)
    tgt = "TE_residual" if "TE_residual" in df.columns else "historical_TE_residual"
    return df, tgt



def _combine(out: Path, keep: list[str]) -> None:
    """Merge per-model result files written by separate processes."""
    parts = sorted(out.glob("cv_summary_*.csv"))
    if len(parts) > 1:
        frames = []
        for p in parts:
            d = pd.read_csv(p)
            frames.append(d)
        merged = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["model"], keep="last")
        merged[keep].to_csv(out / "cv_summary.csv", index=False, encoding="utf-8-sig")

    fp = sorted(out.glob("cv_folds_*.csv"))
    if len(fp) > 1:
        pd.concat([pd.read_csv(p) for p in fp], ignore_index=True).drop_duplicates(
            subset=["model", "repeat", "fold"], keep="last").to_csv(
            out / "cv_folds.csv", index=False, encoding="utf-8-sig")

    op = sorted(out.glob("oof_*.csv"))
    op = [p for p in op if p.name != "oof_predictions.csv"]
    if len(op) > 1:
        base = None
        pct_cols = []
        for p in op:
            d = pd.read_csv(p)
            pct_cols += [c for c in d.columns if c.endswith("_oof_pct") and c != "consensus_oof_pct"]
            if base is None:
                base = d.drop(columns=[c for c in d.columns if c == "consensus_oof_pct"])
            else:
                add = d.drop(columns=[c for c in d.columns
                                      if c in base.columns and c != "gene_id"])
                base = base.merge(add, on="gene_id", how="outer")
        pct = [c for c in pct_cols if c in base.columns]
        if pct:
            base["consensus_oof_pct"] = base[pct].mean(axis=1)
        base.to_csv(out / "oof_predictions.csv", index=False, encoding="utf-8-sig")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", default="lasso,rf,catboost")
    ap.add_argument("--repeats", type=int, default=CFG.CV_REPEATS)
    ap.add_argument("--compare", action="store_true",
                    help="also run the leakage decomposition and the Pipeline-Lasso check")
    ap.add_argument("--quick", action="store_true", help="1 repeat (smoke test)")
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("04_StrictCV")
    df, target = load_master()
    print("n=%d  target=%s  features=%d" % (len(df), target, len(FEATURE_ORDER)))

    repeats = 1 if args.quick else args.repeats
    summaries, folds, oofs = [], [], {}
    for name in args.models.split(","):
        name = name.strip()
        print("[strict] %s" % name)
        res = strict_cv.evaluate(df, FEATURE_ORDER, target, name, n_repeats=repeats)
        summaries.append(res["summary"])
        folds.append(res["folds"])
        oofs[name] = res["preds"]
        s = res["summary"]
        print("   per-repeat rho=%.4f±%.4f | consensus=%.4f | fold-mean=%.4f | rmse=%.4f"
              % (s["per_repeat_spearman_mean"], s["per_repeat_spearman_sd"],
                 s["consensus_spearman"], s["fold_spearman_mean"], s["rmse"]))

    summ = pd.DataFrame(summaries)
    keep = ["model", "n_repeats", "n_folds", "per_repeat_spearman_mean", "per_repeat_spearman_sd",
            "per_repeat_pearson_mean", "per_repeat_pearson_sd", "consensus_spearman",
            "consensus_pearson", "consensus_r2", "fold_spearman_mean", "fold_spearman_sd",
            "fold_r2_mean", "rmse", "mae", "best_iter_median", "seconds", "spearman_values", "cfg"]
    summ[keep].to_csv(out / "cv_summary.csv", index=False, encoding="utf-8-sig")
    pd.concat(folds, ignore_index=True).to_csv(out / "cv_folds.csv", index=False, encoding="utf-8-sig")

    # ---- also write one file per model, so that the three models can be run in separate
    # processes (CatBoost degrades badly when it follows Lasso/RF in the same interpreter).
    summ[keep].to_csv(out / ("cv_summary_%s.csv" % "_".join(m.strip() for m in
                                                           args.models.split(","))),
                      index=False, encoding="utf-8-sig")
    pd.concat(folds, ignore_index=True).to_csv(
        out / ("cv_folds_%s.csv" % "_".join(m.strip() for m in args.models.split(","))),
        index=False, encoding="utf-8-sig")

    oof = df[["gene_id", "peptide_10aa", "first_30nt", target]].copy()
    for name, pr in oofs.items():
        for r in range(pr.shape[0]):
            oof["%s_oof_rep%d" % (name, r + 1)] = pr[r]
        oof["%s_oof_mean" % name] = np.nanmean(pr, axis=0)
        oof["%s_oof_pct" % name] = pd.Series(oof["%s_oof_mean" % name]).rank(pct=True).values
    pct_cols = [c for c in oof.columns if c.endswith("_oof_pct")]
    if pct_cols:
        oof["consensus_oof_pct"] = oof[pct_cols].mean(axis=1)
    oof.to_csv(out / "oof_predictions.csv", index=False, encoding="utf-8-sig")
    oof.to_csv(out / ("oof_%s.csv" % "_".join(m.strip() for m in args.models.split(","))),
               index=False, encoding="utf-8-sig")

    # ---- if per-model files from other processes exist, rebuild the combined tables
    _combine(out, keep)

    if args.compare:
        rows = []
        for name in ("lasso", "rf"):
            for cfg in ("strict", "global"):
                print("[%s|%s]" % (name, cfg))
                r = strict_cv.evaluate(df, FEATURE_ORDER, target, name, n_repeats=2, cfg=cfg)
                rows.append(dict(model=name, cfg=cfg, note="scaler %s" % cfg,
                                 per_repeat_spearman_mean=r["summary"]["per_repeat_spearman_mean"],
                                 per_repeat_spearman_sd=r["summary"]["per_repeat_spearman_sd"]))
        # Pipeline(Lasso): scaler inside the alpha-selection loop
        print("[lasso|pipeline]")
        r = strict_cv.evaluate(df, FEATURE_ORDER, target, "lasso", n_repeats=2,
                               pipeline_lasso=True)
        rows.append(dict(model="lasso", cfg="pipeline", note="scaler inside LassoCV",
                         per_repeat_spearman_mean=r["summary"]["per_repeat_spearman_mean"],
                         per_repeat_spearman_sd=r["summary"]["per_repeat_spearman_sd"]))
        for cfg in ("strict", "valstop", "global", "noearly"):
            print("[catboost|%s]" % cfg)
            r = strict_cv.evaluate(df, FEATURE_ORDER, target, "catboost", n_repeats=1, cfg=cfg)
            rows.append(dict(model="catboost", cfg=cfg, note=cfg,
                             per_repeat_spearman_mean=r["summary"]["per_repeat_spearman_mean"],
                             per_repeat_spearman_sd=None))
        pd.DataFrame(rows).to_csv(out / "leakage_decomposition.csv", index=False,
                                  encoding="utf-8-sig")
    return 0


if __name__ == "__main__":
    sys.exit(main())
