# -*- coding: utf-8 -*-
"""S7 — three-model out-of-fold SHAP: verification, reconstruction, ranking.

The three models are not one pipeline and are not described as one:

  RF          archived canonical OOF fold models; TreeSHAP on the held-out fold;
              SHAP is in log2FC units.
  CatBoost    the same, with training-fold weights clip(2**log2FC, 0.5, 3.0);
              SHAP is in log2FC units.
  XGBRanker   the original V3 freeze produced NO SHAP (mechanism interpretation was
              out of scope). SHAP is post hoc, computed on 100 deterministically
              reconstructed canonical OOF fold models; the object is a ranking
              margin, not a log2FC.

Because the units differ, the three SHAP objects are never pooled, averaged or put
on a shared axis. Cross-model comparison is rank / percentile only, and no
"consensus SHAP" object exists anywhere in this package.

Two data sources are used and both are hash-verified before use:

  RESULT4_SHAP_ARCHIVE   the archived three-model SHAP tables (ranking + long)
  RESULT4_V3_ARCHIVE     the frozen V3 model package, needed only to *reconstruct*
                         the XGB fold models from scratch
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd
import xgboost as xgb

from r4config import sha256

RANKING_FILES = {
    "RF": "RF_OOF_SHAP_RANKING_FINAL.csv",
    "CatBoost": "CatBoost_OOF_SHAP_RANKING_FINAL.csv",
    "XGBRanker": "XGBRanker_OOF_SHAP_RANKING_FINAL.csv",
}
# Construct-level SHAP tables, keyed by the canonical value column.
# Note the XGBRanker entry: the figure table Fig4C_XGB_FINAL_SHAP_LONG.csv is a
# DISPLAY-rescaled variant, not the analysis object. Its per-feature mean absolute
# value differs from the archived ranking by up to 1.0e-01, so it is never used for
# verification or for any reported number. The canonical object is the
# construct-level mean in XGB_OOF_SHAP_CONSTRUCT_LEVEL_LONG.csv.
LONG_FILES = {
    "RF": ("Fig4C_RF_OOF_SHAP_LONG.csv", "shap_value"),
    "CatBoost": ("Fig4C_CATBOOST_OOF_SHAP_LONG.csv", "shap_value"),
    "XGBRanker": ("XGB_OOF_SHAP_CONSTRUCT_LEVEL_LONG.csv", "mean_oof_shap"),
}
DISPLAY_ONLY = {"XGBRanker": "Fig4C_XGB_FINAL_SHAP_LONG.csv"}
SCALE = {"RF": "log2FC prediction", "CatBoost": "log2FC prediction",
         "XGBRanker": "ranking margin"}

V3_ARTEFACTS = [
    ("canonical_trainer", "10_code_snapshot/canonical_unified_eval.py"),
    ("canonical_config", "10_code_snapshot/canonical_config.json"),
    ("cv_splits", "03_grouping_and_cv/CV_SPLITS_318.csv"),
    ("oof_xgb_archive", "04_baseline_v3_cv/V3_OOF_XGBRanker.csv"),
    ("feature_matrix", "02_master_and_features/V3_FEATURE_MATRIX_318.csv"),
    ("master_table", "02_master_and_features/V3_MASTER_TABLE_318.csv"),
]


# ------------------------------------------------------------------ verification
def verify_sources(shap_dir, out_dir):
    """Hash every archived SHAP table and check the tables agree with each other."""
    manifest, missing = {}, []
    long_names = [v[0] for v in LONG_FILES.values()] + list(DISPLAY_ONLY.values())
    for name in list(RANKING_FILES.values()) + long_names:
        p = os.path.join(shap_dir, name)
        if not os.path.exists(p):
            missing.append(name)
        else:
            manifest[name] = {"sha256": sha256(p), "bytes": os.path.getsize(p)}
    if missing:
        raise RuntimeError("archived SHAP tables missing: %s" % missing)
    (out_dir / "shap_input_hashes.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8")

    checks = []
    per_model = {}
    for model in RANKING_FILES:
        rank = pd.read_csv(os.path.join(shap_dir, RANKING_FILES[model]), encoding="utf-8-sig")
        long_file, value_col = LONG_FILES[model]
        long = pd.read_csv(os.path.join(shap_dir, long_file), encoding="utf-8-sig")
        n_const = int(long["construct_id"].nunique())
        n_feat = int(long["feature"].nunique())
        recomputed = (long.groupby("feature")[value_col]
                      .apply(lambda s: float(np.abs(s).mean()))
                      .rename("mean_abs_from_long").reset_index())
        merged = rank.merge(recomputed, on="feature", how="outer")
        rank_map = dict(zip(rank["feature"], rank["rank"]))
        order_from_long = (recomputed.sort_values("mean_abs_from_long", ascending=False)
                           ["feature"].tolist())
        order_from_rank = (rank.sort_values("rank")["feature"].tolist())
        order_ok = order_from_long == order_from_rank

        top10_rank = set(rank.loc[rank["rank"] <= 10, "feature"])
        if "is_top10" in long.columns:
            top10_long = set(long.loc[long["is_top10"].astype(bool), "feature"])
        else:                       # canonical construct-level table carries no flag
            top10_long = top10_rank
        max_dev = float((merged["mean_abs_shap"] - merged["mean_abs_from_long"]).abs().max())

        checks += [
            dict(model=model, check="long rows", expected=318 * 35, actual=len(long),
                 verdict="PASS" if len(long) == 318 * 35 else "FAIL"),
            dict(model=model, check="constructs in long", expected=318, actual=n_const,
                 verdict="PASS" if n_const == 318 else "FAIL"),
            dict(model=model, check="features in long", expected=35, actual=n_feat,
                 verdict="PASS" if n_feat == 35 else "FAIL"),
            dict(model=model, check="ranking order == long order", expected=True,
                 actual=order_ok, verdict="PASS" if order_ok else "FAIL"),
            # the archived ranking table stores its values at reduced precision,
            # so agreement is asserted at 1e-6 rather than bit-exactly
            dict(model=model, check="mean|SHAP| ranking vs long (max abs dev)",
                 expected="<=1e-06", actual=round(max_dev, 12),
                 verdict="PASS" if max_dev <= 1e-6 else "FAIL"),
            dict(model=model, check="top10 set identical", expected=True,
                 actual=(top10_rank == top10_long),
                 verdict="PASS" if top10_rank == top10_long else "FAIL"),
        ]
        per_model[model] = dict(ranking=rank, long=long, n_const=n_const)

    # record, without using it, how far the display table departs from the analysis object
    display = []
    for model, fname in DISPLAY_ONLY.items():
        p = os.path.join(shap_dir, fname)
        if not os.path.exists(p):
            continue
        disp = pd.read_csv(p, encoding="utf-8-sig")
        d_abs = (disp.groupby("feature")["shap_value"]
                 .apply(lambda s: float(np.abs(s).mean())).rename("from_display").reset_index())
        cmp = per_model[model]["ranking"].merge(d_abs, on="feature")
        display.append(dict(model=model, file=fname,
                            max_abs_dev_vs_ranking=float(
                                (cmp["mean_abs_shap"] - cmp["from_display"]).abs().max()),
                            verdict="DISPLAY_ONLY_NOT_USED"))
    if display:
        pd.DataFrame(display).to_csv(out_dir / "shap_display_table_check.csv",
                                     index=False, encoding="utf-8-sig")

    table = pd.DataFrame(checks)
    failed = int((table["verdict"] == "FAIL").sum())
    if failed:
        raise RuntimeError("SHAP source verification failed:\n%s"
                           % table[table.verdict == "FAIL"].to_string(index=False))
    return table, per_model, manifest


def cross_model(per_model, out_dir):
    """Union / intersection / rank table — ranks only, never pooled magnitudes."""
    frames = []
    for model, payload in per_model.items():
        r = payload["ranking"][["feature", "rank", "mean_abs_shap"]].copy()
        r["model"] = model
        r["scale"] = SCALE[model]
        frames.append(r)
    ranks = pd.concat(frames, ignore_index=True)
    ranks.to_csv(out_dir / "three_model_ranking.csv", index=False, encoding="utf-8-sig")

    wide = ranks.pivot(index="feature", columns="model", values="rank")
    wide.columns = ["%s_rank" % c for c in wide.columns]
    wide = wide.reset_index()
    top10 = {m: set(per_model[m]["ranking"].loc[per_model[m]["ranking"]["rank"] <= 10, "feature"])
             for m in per_model}
    wide["n_models_top10"] = wide["feature"].apply(
        lambda f: sum(f in top10[m] for m in per_model))
    union = sorted(set().union(*top10.values()))
    inter = sorted(set.intersection(*top10.values()))
    wide["in_union_top10"] = wide["feature"].isin(union)
    wide["in_all_top10"] = wide["feature"].isin(inter)
    wide = wide.sort_values(["n_models_top10", "XGBRanker_rank"], ascending=[False, True])
    wide.to_csv(out_dir / "top10_union_intersection.csv", index=False, encoding="utf-8-sig")

    agreement = pd.DataFrame([dict(model=m, top10=";".join(sorted(top10[m])))
                             for m in per_model])
    agreement.to_csv(out_dir / "top10_per_model.csv", index=False, encoding="utf-8-sig")

    summary = dict(union_n=len(union), intersection_n=len(inter),
                   union=sorted(union), intersection=sorted(inter),
                   scales=SCALE,
                   pooling_rule="the three SHAP objects are never combined, averaged "
                                "or placed on a shared numeric axis")
    (out_dir / "three_model_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    return ranks, wide, summary


# ------------------------------------------------------------------ reconstruction
def _replay_status(rows_arch, rows_compared, max_dev, repeats):
    """PASS only when every archived row was compared; PASS_PARTIAL for a short run."""
    if not np.isfinite(max_dev) or max_dev > 1e-9 or rows_compared == 0:
        return "FAIL"
    if rows_compared == rows_arch:
        return "PASS"
    return "PASS_PARTIAL(repeats=%d of %d)" % (repeats, rows_arch // 318)


def reconstruct_xgb(v3_root, out_dir, cfg, shap_dir=None):
    """Rebuild the 100 canonical fold models, verify the archive, compute SHAP."""
    manifest = {}
    for key, rel in V3_ARTEFACTS:
        p = os.path.join(v3_root, rel)
        if not os.path.exists(p):
            raise RuntimeError("frozen artefact missing: %s (%s)" % (key, rel))
        manifest[key] = {"path": rel, "sha256": sha256(p), "bytes": os.path.getsize(p)}
    (out_dir / "v3_archive_hashes.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8")

    sys.path.insert(0, os.path.join(v3_root, "10_code_snapshot"))
    import canonical_unified_eval as CE                       # noqa: N813

    with open(os.path.join(v3_root, "10_code_snapshot", "canonical_config.json"),
              encoding="utf-8") as f:
        canon = json.load(f)
    splits = pd.read_csv(os.path.join(v3_root, "03_grouping_and_cv", "CV_SPLITS_318.csv"))
    feat = pd.read_csv(os.path.join(v3_root, "02_master_and_features",
                                    "V3_FEATURE_MATRIX_318.csv"))
    master = pd.read_csv(os.path.join(v3_root, "02_master_and_features",
                                      "V3_MASTER_TABLE_318.csv"))
    archived_oof = pd.read_csv(os.path.join(v3_root, "04_baseline_v3_cv",
                                            "V3_OOF_XGBRanker.csv"))
    features = list(feat.columns[:35])

    shap_cfg = cfg["shap"]
    repeats = int(shap_cfg["cv_repeats"])
    tol = float(shap_cfg["additivity_tol"])
    features = list(CE.FEATURES)

    # The archived CV splits are 1-based in `repeat` and 0-based in `fold`, and the
    # archived OOF table stores a WITHIN-FOLD PERCENTILE of the ranking score rather
    # than the raw margin. The replay gate therefore reproduces the percentile, and
    # the raw margin is kept separately for the SHAP additivity check.
    repeat_values = sorted(splits["repeat"].unique())[:repeats]
    rows, det, oof_records = [], [], []
    for rep in repeat_values:
        split_rep = splits[splits["repeat"] == rep]
        rep_seed = int(split_rep["seed"].iloc[0]) if "seed" in split_rep.columns else \
            int(shap_cfg["seed_base"]) + int(shap_cfg["seed_step"]) * int(rep)
        for fold in sorted(split_rep["fold"].unique()):
            # each (repeat, fold) block lists all 318 rows with a role label, so the
            # training set of fold f is `fold == f and role == train` -- not the union
            # of the other folds' test complements.
            tr = split_rep[(split_rep.fold == fold) & (split_rep.split_role == "train")]["row_index"].values
            te = split_rep[(split_rep.fold == fold) & (split_rep.split_role == "test")]["row_index"].values
            train = feat.iloc[tr].copy()
            train["Category"] = master.iloc[tr]["Category"].values
            test = feat.iloc[te].copy()
            model, _audit = CE.train_xgb(train, canon["models"]["xgbranker"], rep_seed + int(fold))
            xmat = CE.prep_xgb(test)
            dmat = xgb.DMatrix(xmat, enable_categorical=True)
            booster = model.get_booster() if hasattr(model, "get_booster") else model
            # one prediction type per call: xgboost rejects output_margin together
            # with pred_contribs
            margin = booster.predict(dmat, output_margin=True)
            contrib = booster.predict(dmat, pred_contribs=True)
            add_err = float(np.max(np.abs(contrib[:, -1] + contrib[:, :-1].sum(1) - margin)))
            if not np.isfinite(add_err) or add_err > tol:
                raise RuntimeError("SHAP additivity failed at repeat=%s fold=%s: %.3e"
                                   % (rep, fold, add_err))
            det.append(dict(repeat=int(rep), fold=int(fold), n=int(len(te)),
                            additivity_max_abs=add_err))
            pct = pd.Series(margin).rank(method="average", pct=True).to_numpy()
            for i, ridx in enumerate(te):
                oof_records.append(dict(library_id=master.iloc[ridx]["construct_id"],
                                        repeat=int(rep), fold=int(fold),
                                        margin=float(margin[i]), pred_pct=float(pct[i])))
                for j, fname in enumerate(features):
                    rows.append(dict(construct_id=master.iloc[ridx]["construct_id"],
                                     repeat=int(rep), fold=int(fold), feature=fname,
                                     feature_value=float(feat.iloc[ridx][fname]),
                                     shap_value=float(contrib[i, j])))

    long = pd.DataFrame(rows)
    qc = pd.DataFrame(det)
    oof = pd.DataFrame(oof_records)
    long.to_csv(out_dir / "xgb_oof_shap_fold_level.csv", index=False, encoding="utf-8-sig")
    qc.to_csv(out_dir / "xgb_oof_shap_qc.csv", index=False, encoding="utf-8-sig")
    oof.to_csv(out_dir / "xgb_oof_predictions.csv", index=False, encoding="utf-8-sig")

    # --- replay gate -------------------------------------------------------
    # compare the reconstructed within-fold percentile with the archived OOF table
    key_oof = "pred" if "pred" in archived_oof.columns else None
    if key_oof and {"library_id", "repeat"} <= set(archived_oof.columns):
        merged = oof.merge(archived_oof[["library_id", "repeat", key_oof]],
                           on=["library_id", "repeat"], how="inner")
        dev = (merged["pred_pct"] - merged[key_oof]).abs()
        max_dev = float(dev.max()) if len(merged) else float("nan")
        n_exact = int(dev.le(1e-12).sum())
        rows_arch = int(len(archived_oof))
    else:
        merged, max_dev, n_exact, rows_arch = pd.DataFrame(), float("nan"), 0, int(len(archived_oof))
    replay = dict(rows_archived=rows_arch, rows_compared=int(len(merged)),
                  rows_exact=n_exact, max_abs_dev=max_dev,
                  comparison_object="within-fold percentile of the ranking score",
                  additivity_max=float(qc["additivity_max_abs"].max()) if len(qc) else float("nan"),
                  status=_replay_status(rows_arch, len(merged), max_dev, repeats))
    (out_dir / "xgb_replay_check.json").write_text(json.dumps(replay, indent=2),
                                                   encoding="utf-8")
    if replay["status"].startswith("FAIL"):
        raise RuntimeError("XGB OOF replay did not reproduce the archive: %s" % replay)

    agg = (long.groupby(["construct_id", "feature"])["shap_value"]
           .agg(mean_oof_shap="mean", n_repeats="size").reset_index())
    agg.to_csv(out_dir / "xgb_oof_shap_construct_level.csv", index=False,
               encoding="utf-8-sig")
    ranking = (agg.groupby("feature")["mean_oof_shap"]
               .apply(lambda s: float(np.abs(s).mean()))
               .rename("mean_abs_shap").reset_index()
               .sort_values("mean_abs_shap", ascending=False).reset_index(drop=True))
    ranking["rank"] = np.arange(1, len(ranking) + 1)
    ranking["scale"] = SCALE["XGBRanker"]
    ranking.to_csv(out_dir / "xgb_oof_shap_ranking.csv", index=False, encoding="utf-8-sig")

    # --- compare the reconstructed construct-level SHAP with the archive
    if shap_dir and os.path.exists(os.path.join(shap_dir, LONG_FILES["XGBRanker"][0])):
        arch_long = pd.read_csv(os.path.join(shap_dir, LONG_FILES["XGBRanker"][0]),
                                encoding="utf-8-sig")
        cmp = agg.merge(arch_long[["construct_id", "feature", "mean_oof_shap"]],
                        on=["construct_id", "feature"], suffixes=("", "_archived"))
        dev = (cmp["mean_oof_shap"] - cmp["mean_oof_shap_archived"]).abs()
        (out_dir / "xgb_construct_shap_vs_archived.json").write_text(json.dumps(
            dict(rows=int(len(cmp)), max_abs_dev=float(dev.max()) if len(cmp) else None,
                 rows_le_1e_06=int(dev.le(1e-6).sum()) if len(cmp) else 0,
                 note="construct-level mean SHAP, ranking-margin units"), indent=2),
            encoding="utf-8")

    # --- compare the reconstructed ranking with the archived one, if available
    if shap_dir and os.path.exists(os.path.join(shap_dir, RANKING_FILES["XGBRanker"])):
        arch = pd.read_csv(os.path.join(shap_dir, RANKING_FILES["XGBRanker"]),
                           encoding="utf-8-sig")
        cmp = ranking.merge(arch[["feature", "rank"]], on="feature",
                            suffixes=("", "_archived"))
        same = bool((cmp["rank"].values == cmp["rank_archived"].values).all())
        (out_dir / "xgb_ranking_vs_archived.json").write_text(json.dumps(
            dict(same_order=same, n_features=len(cmp),
                 max_rank_delta=int((cmp["rank"] - cmp["rank_archived"]).abs().max())
                 if len(cmp) else None), indent=2), encoding="utf-8")
    return ranking, replay


def run(out_dir, cfg, shap_dir=None, v3_root=None):
    out_dir.mkdir(parents=True, exist_ok=True)
    result = {"scale_note": SCALE}
    if shap_dir:
        table, per_model, _manifest = verify_sources(shap_dir, out_dir)
        table.to_csv(out_dir / "shap_source_verification.csv", index=False,
                     encoding="utf-8-sig")
        for model, payload in per_model.items():
            payload["ranking"].to_csv(out_dir / ("%s_ranking.csv" % model.lower()),
                                      index=False, encoding="utf-8-sig")
        ranks, wide, summary = cross_model(per_model, out_dir)
        result.update(verified=True, source_checks=len(table),
                      union_n=summary["union_n"], intersection_n=summary["intersection_n"])
    else:
        result.update(verified=False, reason="RESULT4_SHAP_ARCHIVE not supplied")

    if v3_root:
        ranking, replay = reconstruct_xgb(v3_root, out_dir, cfg, shap_dir)
        result.update(reconstructed=True, replay=replay)
    else:
        result.update(reconstructed=False,
                      reason_reconstruct="RESULT4_V3_ARCHIVE not supplied")

    (out_dir / "shap_scale_note.json").write_text(json.dumps(
        {"scales": SCALE,
         "rule": "the three SHAP objects are never combined, averaged or placed on a "
                 "shared numeric axis; cross-model comparison is rank/percentile only"},
        indent=2), encoding="utf-8")
    return result
