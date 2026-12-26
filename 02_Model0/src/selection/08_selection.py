#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 08 — 1% intersections and diversity selection from a scored library.

Outputs
-------
08_Selection/<ver>_pools.json          high/low intersection sizes
08_Selection/<ver>_high_pool.csv       high 1% intersection (out_of_range removed)
08_Selection/<ver>_high_clustered.csv  pool with cluster labels
08_Selection/<ver>_high_diverse.csv    diversity-selected candidates (target 200)
(and the same for the low pool)

Verification anchors (frozen libraries): M = 2,232 / 1,412 ; noM = 2,137 / 1,346.

The final 200-design panel was assembled by hand from these pools; this stage produces the
*pools* and a reproducible round-robin selection, not the historical hand-picked list.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P
from features.features_model0 import FEATURE_ORDER
from selection import selection as SEL

FEATURE_TABLE = {"M": "FEATURES-100w_M.csv", "noM": "FEATURES-100w_noM.csv"}


def attach_cluster_features(scored: pd.DataFrame, ver: str) -> tuple[pd.DataFrame, dict]:
    """Join the 41 frozen features back onto a scored pool by unique seq_id.

    Stage 07 deliberately writes only scores/ranks (not the 300 MB feature matrix).
    Stage 08 therefore re-attaches the clustering features from the corresponding frozen
    feature table. The join must be unique, complete, and preserve the scored row count.
    """
    feat_path = P.locate(FEATURE_TABLE[ver])
    feats = pd.read_csv(feat_path, usecols=["seq_id"] + FEATURE_ORDER)
    scored = scored.copy()
    scored["seq_id"] = scored["seq_id"].astype(str)
    feats["seq_id"] = feats["seq_id"].astype(str)
    if feats["seq_id"].duplicated().any():
        raise SEL.ClusterInputError("frozen feature table has duplicate seq_id: %s" % feat_path)
    merged = scored.merge(feats, on="seq_id", how="left", validate="one_to_one")
    if len(merged) != len(scored):
        raise SEL.ClusterInputError("feature join changed row count: %d -> %d"
                                    % (len(scored), len(merged)))
    missing = [c for c in FEATURE_ORDER if c not in merged.columns]
    if missing:
        raise SEL.ClusterInputError("feature join missing columns: %s" % missing)
    n_missing = int(merged[FEATURE_ORDER].isna().any(axis=1).sum())
    if n_missing:
        raise SEL.ClusterInputError("%d candidates have no frozen feature row" % n_missing)
    audit = {"feature_table": str(feat_path), "rows_before": int(len(scored)),
             "rows_after": int(len(merged)), "feature_columns": len(FEATURE_ORDER),
             "join_key": "seq_id", "join_type": "left_one_to_one",
             "missing_feature_rows": 0, "duplicate_seq_id": 0}
    return merged, audit


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="both", choices=["M", "noM", "both"])
    ap.add_argument("--target-n", type=int, default=200)
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("08_Selection")
    versions = ["M", "noM"] if args.version == "both" else [args.version]
    report = {}

    for ver in versions:
        src = CFG.RUN_DIR / "07_Library" / ("scored_%s.csv" % ver)
        if not src.is_file():
            print("ERROR: %s missing — run stage 07 first." % src)
            return 2
        df = pd.read_csv(src)
        print("\n[%s] scored n=%d  out_of_range=%d" % (ver, len(df), int(df.out_of_range.sum())))

        high, low = SEL.intersection_pools(df)
        print("   high 1%% intersection = %d | low 1%% intersection = %d" % (len(high), len(low)))
        report[ver] = {"scored_n": int(len(df)), "out_of_range": int(df.out_of_range.sum()),
                       "high_intersection": int(len(high)), "low_intersection": int(len(low))}

        for mode, pool in (("high", high), ("low", low)):
            if pool.empty:
                continue
            pool.to_csv(out / ("%s_%s_pool.csv" % (ver, mode)), index=False, encoding="utf-8-sig")
            pool_feat, join_audit = attach_cluster_features(pool, ver)
            cl, summ = SEL.cluster_candidates(pool_feat, context="formal:%s:%s" % (ver, mode))
            cl.to_csv(out / ("%s_%s_clustered.csv" % (ver, mode)), index=False, encoding="utf-8-sig")
            sel = SEL.select_diverse(cl, mode=mode, target_n=args.target_n)
            sel.to_csv(out / ("%s_%s_diverse.csv" % (ver, mode)), index=False, encoding="utf-8-sig")
            s = SEL.selection_summary(cl, sel, mode, target_n=args.target_n)
            s["feature_join"] = join_audit
            report[ver]["%s_selection" % mode] = s
            report[ver]["%s_cluster_audit" % mode] = {**cl.attrs["cluster_audit"],
                                                      "feature_join": join_audit}
            print("   %s: planned_k=%s actual_k=%s selected=%d min_hamming=%d"
                  % (mode, s["planned_k"], s["actual_k"], s["selected_n"],
                     s["min_pairwise_hamming_peptide"]))

    (out / "selection_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                              encoding="utf-8")
    audits = {ver: {k: v for k, v in rep.items() if k.endswith("_cluster_audit")}
              for ver, rep in report.items()}
    (out / "cluster_audit.json").write_text(json.dumps(audits, ensure_ascii=False, indent=2),
                                            encoding="utf-8")
    print("\nselection report written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
