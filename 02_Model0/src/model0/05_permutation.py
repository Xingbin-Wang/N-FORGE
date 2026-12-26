#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 05 — model-level label permutation.

Two modes
---------
reuse (default)
    Read the archived 100-permutation results (one null distribution per model plus the
    summary table) that were produced with the same protocol as the strict CV: fold-internal
    scaler, fold-internal alpha selection, fold-internal CatBoost early stopping, single
    5-fold split with seed 101. Re-running 100 permutations × 5 folds is not needed to
    reproduce the paper's p-values; reuse is explicit and recorded.

recompute
    Recompute the null distribution for the requested models with ``--n-perm`` permutations.
    Real and permuted labels go through exactly the same evaluation function.

p-value: p = (b + 1) / (B + 1); never 0. Report the resolution (1/(B+1)) alongside.

Caveat that must survive into Methods: the permutation test uses a single 5-fold split,
whereas the primary CV is 5 repeats × 5 folds. They are two different statistical objects.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P
from common import stats as S
from features.features_model0 import FEATURE_ORDER
from model0 import strict_cv


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["reuse", "recompute"], default="reuse")
    ap.add_argument("--models", default="lasso,rf,catboost")
    ap.add_argument("--n-perm", type=int, default=CFG.N_PERM)
    ap.add_argument("--quick", action="store_true", help="5 permutations (smoke test)")
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("05_Permutation")

    if args.mode == "reuse":
        f = P.locate("model0_permutation_test.csv", required=False)
        if f is None:
            print("ERROR: archived permutation results not found "
                  "(expected model0_permutation_test.csv in the data root).")
            print("       Run with --mode recompute to generate them.")
            return 2
        df = pd.read_csv(f)
        df.to_csv(out / "permutation_summary.csv", index=False, encoding="utf-8-sig")
        for m in ("lasso", "rf", "catboost"):
            nf = P.locate("model0_permutation_null_%s.csv" % m, required=False)
            if nf is not None:
                pd.read_csv(nf).to_csv(out / ("null_%s.csv" % m), index=False, encoding="utf-8-sig")
        (out / "permutation_provenance.json").write_text(json.dumps({
            "mode": "reuse",
            "source_file": str(f),
            "protocol": "single 5-fold split (seed 101), fold-internal scaler, fold-internal "
                        "alpha selection, fold-internal CatBoost early stopping",
            "n_perm": int(df["n_perm"].max()),
            "p_formula": "(b + 1) / (B + 1)",
            "note": "primary CV uses 5 repeats x 5 folds; the permutation test uses one split",
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        print(df.to_string(index=False))
        return 0

    # ---- recompute
    master = pd.read_csv(P.locate("model0_training_master.csv"))
    master.columns = [c.lstrip("\ufeff") for c in master.columns]
    target = "TE_residual" if "TE_residual" in master.columns else "historical_TE_residual"
    y = master[target].values.astype(float)
    n_perm = 5 if args.quick else args.n_perm
    rng = np.random.default_rng(CFG.SEED)

    rows = []
    for name in args.models.split(","):
        name = name.strip()
        print("[%s] real evaluation" % name)
        real = strict_cv.evaluate(master, FEATURE_ORDER, target, name, n_repeats=1,
                                  seeds=(101,), log=lambda *a: None)
        observed = real["summary"]["per_repeat_spearman_mean"]
        null = []
        work = master.copy()
        for i in range(n_perm):
            work[target] = rng.permutation(y)
            r = strict_cv.evaluate(work, FEATURE_ORDER, target, name, n_repeats=1,
                                   seeds=(101,), log=lambda *a: None)
            null.append(r["summary"]["per_repeat_spearman_mean"])
            print("   perm %d/%d  null=%.4f  observed=%.4f" % (i + 1, n_perm, null[-1], observed))
        st = S.permutation_p(observed, null)
        rows.append({"model": name, "n_perm": n_perm, "real_spearman": observed,
                     "null_mean": float(np.mean(null)), "null_sd": float(np.std(null, ddof=1)),
                     "null_max": float(np.max(null)), "b": st["b"], "B": st["B"],
                     "empirical_p": st["p"], "resolution": st["resolution"]})
        pd.DataFrame({"null_spearman": null}).to_csv(out / ("null_%s.csv" % name), index=False,
                                                    encoding="utf-8-sig")

    res = pd.DataFrame(rows)
    res.to_csv(out / "permutation_summary.csv", index=False, encoding="utf-8-sig")
    (out / "permutation_provenance.json").write_text(json.dumps({
        "mode": "recompute", "n_perm": n_perm, "seed": CFG.SEED,
        "protocol": "single 5-fold split (seed 101); identical evaluation for real and "
                    "permuted labels", "p_formula": "(b + 1) / (B + 1)"},
        ensure_ascii=False, indent=2), encoding="utf-8")
    print(res.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
