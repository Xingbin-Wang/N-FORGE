#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 07 — score a frozen million-candidate library with the frozen Model-0.

Inputs (large, from the reproduction-data package)
--------------------------------------------------
pichia_100w_M.csv / pichia_100w_noM.csv          seq_id, peptide, mRNA_30nt
FEATURES-100w_M.csv / FEATURES-100w_noM.csv      41 features + identifiers

Output
------
07_Library/scored_<tag>.csv  seq_id, peptide, mRNA_30nt, out_of_range, pred_*, rank_pct_*,
                             ensemble_rank_score, rank_disagreement

Notes
-----
* Sequences are scored in chunks so peak memory stays bounded.
* ``out_of_range`` uses the training feature min/max (feature-range screen, not a
  multivariate OOD test).
* The percentile ranks are computed over the whole library, exactly as historically.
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
from features.features_model0 import CATEGORICAL, FEATURE_ORDER
from model0.models import load_frozen, predict_frozen
from selection.selection import mark_out_of_range, percentile_rank_columns

LIB_NAMES = {"M": "pichia_100w_M.csv", "noM": "pichia_100w_noM.csv"}
FEAT_NAMES = {"M": "FEATURES-100w_M.csv", "noM": "FEATURES-100w_noM.csv"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="both", choices=["M", "noM", "both"])
    ap.add_argument("--chunk", type=int, default=200_000)
    ap.add_argument("--limit", type=int, default=None, help="score only the first N rows (test)")
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("07_Library")

    train = pd.read_csv(P.locate("FEATURES-GM_frozen.csv"))
    bundle = load_frozen()
    versions = ["M", "noM"] if args.version == "both" else [args.version]

    for ver in versions:
        lib_path = P.locate(LIB_NAMES[ver])
        feat_path = P.locate(FEAT_NAMES[ver])
        print("\n[%s] %s\n      %s" % (ver, lib_path.name, feat_path.name))

        parts = []
        reader = pd.read_csv(feat_path, usecols=["seq_id"] + FEATURE_ORDER + ["mRNA_30nt"],
                             chunksize=args.chunk)
        done = 0
        for chunk in reader:
            if args.limit is not None:
                remaining = args.limit - done
                if remaining <= 0:
                    break
                chunk = chunk.head(remaining)
            feats = chunk[FEATURE_ORDER]
            pred = predict_frozen(feats, bundle)
            block = pd.DataFrame({"seq_id": chunk["seq_id"].values,
                                  "mRNA_30nt": chunk["mRNA_30nt"].astype(str).str.upper().values})
            block = pd.concat([block.reset_index(drop=True), pred.reset_index(drop=True)], axis=1)
            # Explicit feature lists: the training master also carries GENEID / TE_residual /
            # mRNA_30nt, which are not candidate features and must not participate in the
            # historical feature-range screen.
            block["out_of_range"] = mark_out_of_range(
                train, feats,
                numeric=[c for c in FEATURE_ORDER if c not in CATEGORICAL],
                categorical=list(CATEGORICAL)).values
            parts.append(block)
            done += len(chunk)
            print("   scored %d rows" % done, flush=True)

        scored = pd.concat(parts, ignore_index=True)
        # peptide + library order from the frozen library table
        lib = pd.read_csv(lib_path)
        lib["mRNA_30nt"] = lib["mRNA_30nt"].astype(str).str.upper()
        scored = scored.merge(lib[["seq_id", "peptide"]], on="seq_id", how="left")

        if args.limit is None:
            missing = int(scored["peptide"].isna().sum())
            if missing:
                raise SystemExit("seq_id join lost %d rows — library and feature tables differ"
                                 % missing)

        scored = percentile_rank_columns(scored)
        cols = ["seq_id", "peptide", "mRNA_30nt", "out_of_range", "pred_lasso", "pred_rf",
                "pred_catboost", "rank_pct_lasso", "rank_pct_rf", "rank_pct_catboost",
                "ensemble_rank_score", "rank_disagreement"]
        scored[cols].to_csv(out / ("scored_%s.csv" % ver), index=False, encoding="utf-8-sig")

        stats = {"version": ver, "n": int(len(scored)),
                 "n_unique_dna": int(scored["mRNA_30nt"].nunique()),
                 "n_unique_peptide": int(scored["peptide"].nunique()),
                 "out_of_range": int(scored["out_of_range"].sum()),
                 "pred_lasso_min": float(scored["pred_lasso"].min()),
                 "pred_lasso_max": float(scored["pred_lasso"].max())}
        print("   -> %s  n=%d  out_of_range=%d" % ("scored_%s.csv" % ver, stats["n"],
                                                  stats["out_of_range"]))
        (out / ("scored_%s_stats.json" % ver)).write_text(
            __import__("json").dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
