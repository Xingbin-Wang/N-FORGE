#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Non-sensitive end-to-end demonstration of the Result 2 design/scoring flow.

Uses ONLY files shipped inside the public package:
  demo/data/demo_candidates.csv          synthetic 30-nt DNA (seed recorded)
  demo/data/pichia_codon_usage.xlsx      public codon-frequency reference
  demo/data/demo_reference_features.csv  synthetic feature-range reference
  models/*                               frozen Model-0 artifacts

No real designed sequence, no real library, no fluorescence table and no internal
data root is read. The 10% top/bottom pool is a DEMONSTRATION parameter; it is not
the historical 1% candidate-selection setting.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

PKG = Path(__file__).resolve().parents[1]
os.environ["RESULT2_MODEL_DIR"] = str(PKG / "models")   # never inherit an internal model dir
sys.path.insert(0, str(PKG / "src"))

import config as CFG  # noqa: E402
from common import rnafold_utils as RF  # noqa: E402
from features.batch_features import read_input  # noqa: E402
from features.features_model0 import (CATEGORICAL, FEATURE_ORDER, build_codon_dict,  # noqa: E402
                                      compute_features)
from model0.models import load_frozen, predict_frozen  # noqa: E402
from selection.selection import (cluster_candidates, mark_out_of_range,  # noqa: E402
                                 percentile_rank_columns, select_diverse)

DEMO_DATA = PKG / "demo" / "data"
DEMO_Q = 0.10          # demonstration only
TARGET_N = 10
MIN_HAMMING = 3


def main() -> int:
    CFG.ensure_run_dirs()
    out = CFG.stage_dir("demo")

    inp = read_input(DEMO_DATA / "demo_candidates.csv")
    codon_dict, threshold = build_codon_dict(DEMO_DATA / "pichia_codon_usage.xlsx")
    rnafold = os.environ.get("RESULT2_RNAFOLD") or CFG.RNAFOLD_PATH
    if not RF.is_available(rnafold):
        raise SystemExit("RNAfold is required for the demo (declared dependency). "
                         "Set RESULT2_RNAFOLD or install ViennaRNA.")
    feats = compute_features(inp, "dna", codon_dict, threshold,
                             rnafold=True, rnafold_path=rnafold, strict_rnafold=True)
    if list(feats.columns) != FEATURE_ORDER:
        raise SystemExit("demo feature order check failed")

    df = pd.concat([inp[["id", "peptide", "dna"]].reset_index(drop=True),
                    feats.reset_index(drop=True)], axis=1)
    ref = pd.read_csv(DEMO_DATA / "demo_reference_features.csv")
    ref.columns = [str(c).strip().lstrip("\ufeff") for c in ref.columns]
    numeric = [c for c in FEATURE_ORDER if c not in CATEGORICAL]
    df["out_of_range"] = mark_out_of_range(ref, df, numeric=numeric,
                                            categorical=list(CATEGORICAL)).values

    pred = predict_frozen(df[FEATURE_ORDER], load_frozen())
    df = pd.concat([df, pred], axis=1)
    df = percentile_rank_columns(df)

    ok = df[df["out_of_range"] == 0].copy()
    rp = [c for c in df.columns if c.startswith("rank_pct_")]
    high = ok[(ok[rp] >= 1.0 - DEMO_Q).all(axis=1)].copy()
    low = ok[(ok[rp] <= DEMO_Q).all(axis=1)].copy()
    # Demo table is small (7 high-pool candidates); one cluster is the documented
    # historical rule at this size, so the explicit demo flag is required.
    high, _ = cluster_candidates(high, seed=CFG.CLUSTER_SEED,
                                 allow_single_cluster=True, context="demo")
    selected = select_diverse(high, mode="high", target_n=TARGET_N, min_hamming=MIN_HAMMING)

    df.to_csv(out / "demo_results.csv", index=False, encoding="utf-8-sig")
    selected.to_csv(out / "demo_selected.csv", index=False, encoding="utf-8-sig")

    report = {
        "status": "PASS",
        "data_class": "SYNTHETIC / DEMONSTRATION ONLY",
        "n_candidates": int(len(df)),
        "n_features": int(len(FEATURE_ORDER)),
        "n_in_range": int((df["out_of_range"] == 0).sum()),
        "high_pool_n": int(len(high)), "low_pool_n": int(len(low)),
        "n_selected": int(len(selected)),
        "demo_top_bottom_fraction": DEMO_Q,
        "historical_fraction_not_used": 0.01,
        "hamming_min": MIN_HAMMING,
        "min_hamming_observed": None,
        "rank_disagreement_definition": "sample SD of three rank_pct columns (historical)",
        "rnafold_version": RF.version(rnafold),
        "frozen_predictions": True,
        "no_real_sequence_or_label_used": True,
    }
    # Hamming among the selected peptides, computed explicitly for the report.
    if len(selected) > 1:
        seqs = selected["peptide"].astype(str).tolist()
        report["min_hamming_observed"] = min(
            sum(a != b for a, b in zip(x, y)) for i, x in enumerate(seqs) for y in seqs[i + 1:])
    (out / "demo_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                          encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
