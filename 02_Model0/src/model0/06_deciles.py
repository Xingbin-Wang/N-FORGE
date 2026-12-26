#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 06 -- OOF decile structure (descriptive).

Two different top/bottom definitions were used in earlier reports. They are kept
apart from this release onwards:

1. ``equal_count_decile`` (FORMAL descriptive decile trend): ``pd.qcut(score, 10)``
   and D10 - D1. The bootstrap CI and Cohen's d are computed on exactly the same
   D1/D10 samples as the reported difference.
2. ``fixed_score_threshold`` (HISTORICAL supplementary result): score >= 0.9 vs
   <= 0.1. It is NOT the same population as the equal-count deciles; its effect
   size / CI must never be attached to the D10 - D1 number.

Everything here is descriptive: the groups are defined by model predictions on
the same samples, so a Mann-Whitney p value is not external validation. The
conditional permutation (fixed ranking, permuted labels) is also descriptive
consistency evidence, not a model-independent learning claim.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P


def _boot_ci(v, n=2000, seed=7):
    rng = np.random.default_rng(seed)
    v = np.asarray(v, dtype=float)
    means = np.array([rng.choice(v, len(v), replace=True).mean() for _ in range(n)])
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def _contrast(top: np.ndarray, bottom: np.ndarray, rng_seed: int = 11) -> dict:
    """Effect size and CI computed on exactly the two supplied sample vectors."""
    top, bottom = np.asarray(top, float), np.asarray(bottom, float)
    diff = float(top.mean() - bottom.mean())
    pooled = np.sqrt((top.var(ddof=1) + bottom.var(ddof=1)) / 2)
    rng = np.random.default_rng(rng_seed)
    bs = np.array([
        rng.choice(top, len(top), True).mean() - rng.choice(bottom, len(bottom), True).mean()
        for _ in range(5000)
    ])
    return {
        "n_top": int(len(top)), "n_bottom": int(len(bottom)),
        "top_mean": float(top.mean()), "bottom_mean": float(bottom.mean()),
        "difference": diff, "cohens_d": float(diff / pooled),
        "ci_lo": float(np.percentile(bs, 2.5)), "ci_hi": float(np.percentile(bs, 97.5)),
        "mannwhitney_p_descriptive": float(mannwhitneyu(top, bottom).pvalue),
    }


def _decile_labels(score: pd.Series) -> pd.Series:
    """Equal-count deciles; fall back to rank-first only when qcut collapses bins."""
    labels = pd.qcut(score, 10, labels=False, duplicates="drop")
    if labels.nunique() != 10:
        print("NOTE: qcut collapsed bins on tied scores; using rank(method='first') "
              "to keep 10 equal-count groups (counts are reported, not assumed).")
        labels = pd.qcut(score.rank(method="first"), 10, labels=False)
    return labels + 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--oof", default=None, help="explicit OOF csv (default: stage 04 output)")
    ap.add_argument("--target", default="TE_residual")
    ap.add_argument("--n-conditional", type=int, default=20000)
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("06_Deciles")

    oof_path = Path(args.oof) if args.oof else (CFG.RUN_DIR / "04_StrictCV" / "oof_predictions.csv")
    if not oof_path.is_file():
        alt = P.locate("model0_oof_predictions.csv", required=False)
        if alt is None:
            print("ERROR: no OOF table. Run stage 04 first (or pass --oof).")
            return 2
        oof_path = alt
        print("using archived OOF table:", oof_path)

    oof = pd.read_csv(oof_path)
    oof.columns = [c.lstrip("\ufeff") for c in oof.columns]
    ycol = args.target if args.target in oof.columns else (
        "observed_label" if "observed_label" in oof.columns else "historical_TE_residual")
    if ycol not in oof.columns:
        print("ERROR: target column not found in OOF table:", list(oof.columns[:12]))
        return 2
    print("OOF table %s | target=%s | n=%d" % (oof_path.name, ycol, len(oof)))

    pct_map = {}
    for m in ("lasso", "rf", "catboost"):
        for cand in ("%s_oof_pct" % m, "%s_oof_pct" % m.replace("rf", "randomforest")):
            if cand in oof.columns:
                pct_map[m] = cand
                break
    if "consensus_oof_pct" in oof.columns:
        pct_map["consensus"] = "consensus_oof_pct"
    if not pct_map:
        print("ERROR: no percentile columns found; run stage 04 (which writes *_oof_pct).")
        return 2

    dec_rows, equal_rows, fixed_rows = [], [], []
    for name, col in pct_map.items():
        d = _decile_labels(oof[col])
        for k in range(1, 11):
            v = oof.loc[d == k, ycol].values
            lo, hi = _boot_ci(v)
            dec_rows.append({"model": name, "decile": k, "n": int(len(v)),
                             "mean": float(v.mean()), "median": float(np.median(v)),
                             "q1": float(np.percentile(v, 25)), "q3": float(np.percentile(v, 75)),
                             "mean_ci_lo": lo, "mean_ci_hi": hi})
        # FORMAL: equal-count D10 minus D1, same samples for every statistic
        eq = _contrast(oof.loc[d == 10, ycol].values, oof.loc[d == 1, ycol].values)
        eq.update({"model": name, "definition": "equal_count_decile_qcut_D10_minus_D1",
                   "score_column": col})
        equal_rows.append(eq)
        # HISTORICAL SUPPLEMENT: fixed score thresholds, different n and different samples
        fx = _contrast(oof.loc[oof[col] >= 0.9, ycol].values,
                       oof.loc[oof[col] <= 0.1, ycol].values)
        fx.update({"model": name, "definition": "fixed_score_threshold_ge0.9_vs_le0.1",
                   "score_column": col})
        fixed_rows.append(fx)

    dec = pd.DataFrame(dec_rows)
    eqt = pd.DataFrame(equal_rows)
    fxt = pd.DataFrame(fixed_rows)
    dec.to_csv(out / "decile_summary.csv", index=False, encoding="utf-8-sig")
    eqt.to_csv(out / "top_bottom_equal_count.csv", index=False, encoding="utf-8-sig")
    fxt.to_csv(out / "top_bottom_fixed_threshold_historical.csv", index=False, encoding="utf-8-sig")
    print("\nD10 - D1 (equal-count qcut, formal descriptive definition):")
    print(eqt[["model", "n_top", "n_bottom", "top_mean", "bottom_mean",
               "difference", "cohens_d"]].round(4).to_string(index=False))
    print("\nfixed-score-threshold contrast (historical supplement, DIFFERENT samples):")
    print(fxt[["model", "n_top", "n_bottom", "difference", "cohens_d"]]
          .round(4).to_string(index=False))

    # conditional permutation uses the same equal-count D1/D10 masks
    cond = []
    if "consensus" in pct_map:
        col = pct_map["consensus"]
        d = _decile_labels(oof[col])
        hi_mask = (d == 10).values
        lo_mask = (d == 1).values
        obs = oof[ycol].values
        observed = float(obs[hi_mask].mean() - obs[lo_mask].mean())
        rng = np.random.default_rng(CFG.SEED)
        null = np.empty(args.n_conditional)
        for i in range(args.n_conditional):
            p = rng.permutation(obs)
            null[i] = p[hi_mask].mean() - p[lo_mask].mean()
        b = int(np.sum(np.abs(null) >= abs(observed)))
        cond.append({"definition": "equal_count_decile_qcut_D10_minus_D1",
                     "observed_difference": observed, "n_top": int(hi_mask.sum()),
                     "n_bottom": int(lo_mask.sum()),
                     "n_perm": args.n_conditional, "null_sd": float(null.std(ddof=1)),
                     "two_sided_p": (b + 1) / (args.n_conditional + 1),
                     "resolution": 1.0 / (args.n_conditional + 1),
                     "status": "descriptive_only_not_external_validation"})
        pd.DataFrame(cond).to_csv(out / "conditional_permutation.csv", index=False,
                                  encoding="utf-8-sig")
        print("\nconditional permutation (equal-count D10-D1): observed=%.4f  p=%.6g"
              % (observed, cond[0]["two_sided_p"]))

    (out / "decile_positioning.json").write_text(json.dumps({
        "status": "descriptive",
        "why": "deciles are defined by model predictions fitted on the same samples",
        "not_external_validation": True,
        "formal_top_bottom": "equal_count_decile_qcut_D10_minus_D1",
        "historical_supplementary": "fixed_score_threshold_ge0.9_vs_le0.1",
        "different_populations_warning": True,
        "backgrounds": ["label permutation with refit (stage 05)",
                        "conditional permutation without refit (this stage)"],
        "caveat": "Mann-Whitney p between deciles is reported for description only",
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
