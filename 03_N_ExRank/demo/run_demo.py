#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""End-to-end demonstration on SYNTHETIC data.

What this proves
----------------
That the plumbing works: the 35-feature code path, the three learners, percentile +
consensus fusion, both codon-search variants, selection, grouped CV and the prospective
metric stack all run together and produce coherent numbers.

What this does NOT prove
------------------------
Nothing about the biology, and nothing about the historical numbers. The peptides are
random, the phenotypes are synthetic, and the MFE values come from a deterministic
placeholder instead of ViennaRNA. Every artefact written here is prefixed ``DEMO_`` and
``demo/data`` is generated on the fly so no research asset is shipped.

The placeholder MFE is used **only** in demo mode. ``paper``/``full`` mode never falls
back to it: they call the real RNAfold path and refuse to run when it is unavailable.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))

import config as CFG  # noqa: E402
from common import aa_tables as AA  # noqa: E402
from common import grouping, paths, stats, validation  # noqa: E402
from stages import s02_features as F  # noqa: E402
from stages import s03_models as M  # noqa: E402
from stages import s04_score as S  # noqa: E402
from stages import s06_codon as C  # noqa: E402
from stages import s07_select as SEL  # noqa: E402
from stages import s08_internal_eval as E  # noqa: E402
from stages import s09_prospective as P9  # noqa: E402

SEED = 20261127
DEMO_BANNER = "DEMO_ONLY: synthetic data, placeholder MFE, not a research result"
#: CatBoost is slow per iteration on this machine (~14 ms/iter even for 48 rows). The demo
#: reduces the iteration count to stay interactive; production always uses the frozen 770.
DEMO_CAT_ITERS = 80
DEMO_CV_FOLDS = 3
DEMO_CV_REPEATS = 2


def log(msg: str) -> None:
    print(msg, flush=True)


def demo_mfe(dna: str) -> tuple:
    """Deterministic placeholder for MFE (DEMO_ONLY).

    Chosen so that GC content and length drive the value monotonically, which keeps the
    downstream model behaviour plausible. It is NOT ViennaRNA and must never be used to
    reproduce a paper number.
    """
    def g(s: str) -> float:
        gc = (s.count("G") + s.count("C")) / len(s)
        return round(-1.0 - 8.0 * gc, 2)
    return g(dna[:15]), g(dna)


def make_synthetic_constructs(n: int, rng: np.random.Generator, codon_frame, options) -> pd.DataFrame:
    """Random valid peptides with a synthetic phenotype spanning all four phenotype bins."""
    seen, rows = set(), []
    target_fc = np.linspace(0.45, 3.6, n)
    rng.shuffle(target_fc)
    while len(rows) < n:
        body = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=9))
        pep = "M" + body
        if pep in seen:
            continue
        if sum(1 for a in body if a in "PCWM") > 1:
            continue
        seen.add(pep)
        dna = AA.standard_dna(pep, {a: sorted(options[a], key=lambda x: (-x[1], x[0]))[0][0]
                                     for a in options})
        rows.append({"construct_id": "DEMO-%03d" % (len(rows) + 1), "peptide": pep,
                     "dna": dna, "round": "Round1",
                     "Mean_FC": float(target_fc[len(rows)])})
    df = pd.DataFrame(rows)
    df["log2FC"] = validation.mean_fc_to_log2(df["Mean_FC"].to_numpy())
    df["Strong"] = validation.strong_from_fc(df["Mean_FC"].to_numpy())
    return df


def build_features(df: pd.DataFrame, codon_freq, q25) -> pd.DataFrame:
    rows = []
    for _, r in df.iterrows():
        m15, m30 = demo_mfe(r["dna"])
        rows.append(F.feature_row(r["peptide"], r["dna"], codon_freq, q25, m15, m30))
    return pd.DataFrame(rows, columns=list(CFG.FEATURES))


def main() -> int:
    run_dir = Path(os.environ.get("RESULT3_RUN_DIR", ROOT / "outputs" / "demo"))
    out = run_dir / "demo"
    out.mkdir(parents=True, exist_ok=True)
    log(DEMO_BANNER)
    log("run dir: %s" % run_dir)

    rng = np.random.default_rng(SEED)

    # ---------------------------------------------------------------- 1. reference + data
    codon_path = paths.locate_reference("pichia_codon_usage.xlsx")
    codon_frame, codon_freq, high, q25 = AA.load_codon_table(codon_path)
    AA.assert_frozen_q25(q25, CFG.CODON_Q25)
    options = C.codon_options(codon_frame)
    log("1. codon table loaded: %d codons, q25=%.2f, %d amino acids"
        % (len(codon_freq), q25, len(options)))

    constructs = make_synthetic_constructs(64, rng, codon_frame, options)
    constructs.to_csv(out / "DEMO_01_constructs.csv", index=False, encoding="utf-8-sig")
    log("2. synthetic constructs: %d (FC %.2f..%.2f, Strong=%d)"
        % (len(constructs), constructs.Mean_FC.min(), constructs.Mean_FC.max(), int(constructs.Strong.sum())))

    feats = build_features(constructs, codon_freq, q25)
    validation.check_feature_frame(feats, "demo feature matrix")
    model_df = pd.concat([constructs.reset_index(drop=True), feats], axis=1)
    model_df.to_csv(out / "DEMO_02_features.csv", index=False, encoding="utf-8-sig")
    log("3. features: %d x %d, order verified" % (feats.shape[0], feats.shape[1]))

    # ---------------------------------------------------------------- 2. train + score
    tr = model_df.head(48).reset_index(drop=True)
    te = model_df.tail(16).reset_index(drop=True)
    rf = M.train_rf(tr, SEED)
    cb = M.train_catboost(tr, SEED, weighted=True,
                          params={**CFG.CAT_PARAMS, "iterations": DEMO_CAT_ITERS})
    xgb, pair_audit = M.train_xgbr(tr, SEED)
    pair_audit.to_csv(out / "DEMO_03_pair_audit.csv", index=False, encoding="utf-8-sig")
    log("4. trained RF (unweighted) / CatBoost (FCContinuous) / XGBRanker "
        "(pairs=%d, repeat_fill=%d)" % (int(pair_audit.target.sum()), int(pair_audit.repeat_fill.sum())))
    log("   DEMO SCALING: CatBoost iterations=%d (frozen value is %d); CV %d folds x %d repeats "
        "(frozen protocol is %d x %d)"
        % (DEMO_CAT_ITERS, CFG.CAT_PARAMS["iterations"], DEMO_CV_FOLDS, DEMO_CV_REPEATS,
           CFG.CV_FOLDS, CFG.CV_REPEATS))

    raw = S.predict_raw({"RF": rf, "CatBoost": cb, "XGBRanker": xgb}, te)
    scored = S.consensus_from_raw(raw, scope=None)
    scored.insert(0, "construct_id", te["construct_id"].to_numpy())
    scored.to_csv(out / "DEMO_04_scored.csv", index=False, encoding="utf-8-sig")
    log("5. consensus on %d held-out constructs: mean=%.3f, max=%.3f"
        % (len(scored), scored.Consensus.mean(), scored.Consensus.max()))

    # ---------------------------------------------------------------- 3. codon search
    pep = str(constructs.iloc[0]["peptide"])
    total, radices = C.theoretical_space(pep, options)
    r2_cands, r2_info = C.generate_round2_candidates(pep, options, C.Round2Settings())
    log("6. Round 2 codon search on %s: space=%d, initial=%d (%s)"
        % (pep, total, len(r2_cands), r2_info["generation_mode"]))
    # Demonstrate the *sampling* branch too: pick a peptide whose space exceeds the
    # Round-2 enumeration threshold, and use demo-scaled Round-3 settings so it stays quick.
    big_pep, big_space = None, 0
    for p_ in constructs["peptide"]:
        sp, _ = C.theoretical_space(p_, options)
        if 20000 < sp <= 80000:
            big_pep, big_space = p_, sp
            break
    if big_pep:
        r2_demo = C.Round2Settings(max_candidates_per_peptide=3000)   # demo-scaled cap
        _, big_info = C.generate_round2_candidates(big_pep, options, r2_demo)
        log("   sampling branch: %s space=%d -> %s, initial=%d "
            "(demo cap %d; frozen cap is %d)"
            % (big_pep, big_space, big_info["generation_mode"], big_info["n_initial_valid"],
               r2_demo.max_candidates_per_peptide, C.Round2Settings().max_candidates_per_peptide))

    r3_demo = C.Round3Settings(enumerate_all_if_total_le=5000, max_variants_per_peptide=20000)
    r3_cands, r3_info = C.generate_round3_candidates(
        pep, options, r3_demo, candidate_id="DEMO-001")
    log("   Round 3 codon search (demo-scaled thresholds: enumerate<=%d, cap=%d): "
        "target=%d, kept=%d (%.1f%% coverage, %s)"
        % (r3_demo.enumerate_all_if_total_le, r3_demo.max_variants_per_peptide,
           r3_info["target_variants"], len(r3_cands), 100 * r3_info["coverage"],
           r3_info["generation_mode"]))
    log("   Round 3 frozen thresholds would be: enumerate<=%d, cap=%d, target=%d for this space"
        % (C.Round3Settings().enumerate_all_if_total_le, C.Round3Settings().max_variants_per_peptide,
           C.round3_target(total, C.Round3Settings())))

    # score the Round-2 variant set with the frozen three-model stack, within-peptide scope
    base_row = model_df[model_df.construct_id == constructs.iloc[0]["construct_id"]].iloc[0]
    var_rows, var_meta = [], []
    for dna in r2_cands[:400]:
        m15, m30 = demo_mfe(dna)
        df_ = F.dna_features(dna, codon_freq, q25, m15, m30)
        row = {k: float(base_row[k]) for k in CFG.AA_FEATURES}
        row.update(df_)
        var_rows.append({k: row[k] for k in CFG.FEATURES})
        ok, why = C.constraint_ok(dna, pep, CFG.HOMOPOLYMER_MAX)
        var_meta.append({"dna": dna, "constraint_pass": ok, "reason": why,
                         "is_baseline": dna == C.highest_frequency_baseline(pep, options)})
    var_df = pd.DataFrame(var_rows)
    var_raw = S.predict_raw({"RF": rf, "CatBoost": cb, "XGBRanker": xgb}, var_df)
    var_raw["dna"] = [m["dna"] for m in var_meta]
    var_scored = S.consensus_from_raw(var_raw, scope=None)
    var_scored["constraint_pass"] = [m["constraint_pass"] for m in var_meta]
    var_scored["is_baseline"] = [m["is_baseline"] for m in var_meta]
    var_scored["pct_min"] = var_scored[["pct_RF", "pct_CatBoost", "pct_XGBRanker"]].min(axis=1)
    sel2 = C.select_round2(var_scored, top_n=4)
    var_scored.to_csv(out / "DEMO_05_codon_variants.csv", index=False, encoding="utf-8-sig")
    log("7. Round 2 selection: primary consensus=%.4f, equals baseline=%s, n_eligible=%d"
        % (sel2["primary_consensus"], sel2["primary_equals_baseline"], sel2["n_eligible"]))

    r3_scored = var_scored.copy()
    sel3 = C.select_round3(r3_scored, keep_n=30, gap=0.005)
    log("   Round 3-style selection: primary=%.4f, alternative==primary=%s"
        % (sel3["primary_consensus"], sel3["alternative_equals_primary"]))

    # ---------------------------------------------------------------- 4. selection utilities
    nov = SEL.novelty_table(constructs["peptide"].tolist(), constructs["peptide"].tolist()[:32])
    nov_sum = SEL.novelty_summary(nov)
    ood = SEL.feature_ood_percentile(feats.tail(16), feats.head(48))
    labels, cmeta = SEL.cluster_features(feats, k=6, seed=SEED)
    div = SEL.diversity_select(model_df.assign(cluster=labels), n_select=8, min_hd=6)
    log("8. novelty median HD=%.1f | OOD pct median=%.2f | clusters=%d | diverse pick=%d"
        % (nov_sum["median"], float(np.median(ood)), len(set(labels)), len(div)))
    (out / "DEMO_06_selection.json").write_text(json.dumps(
        {"novelty": nov_sum, "cluster": cmeta, "n_diverse_selected": int(len(div))},
        indent=2, ensure_ascii=False), encoding="utf-8")

    # ---------------------------------------------------------------- 5. grouped CV (small)
    cv_repeat, cv_oof = E.run_grouped_cv(
        model_df, n_splits=DEMO_CV_FOLDS, n_repeats=DEMO_CV_REPEATS, verbose=False,
        cat_params={**CFG.CAT_PARAMS, "iterations": DEMO_CAT_ITERS})
    cv_sum = E.summarise_repeats(cv_repeat)
    cv_repeat.to_csv(out / "DEMO_07_cv_repeat.csv", index=False, encoding="utf-8-sig")
    cv_sum.to_csv(out / "DEMO_08_cv_summary.csv", index=False, encoding="utf-8-sig")
    cons = cv_sum[cv_sum.model_component == "Consensus"]
    log("9. grouped CV (%d folds x %d repeats, demo scale): Consensus %s"
        % (DEMO_CV_FOLDS, DEMO_CV_REPEATS,
           ", ".join("%s=%.3f" % (r.metric, r["mean"]) for _, r in cons.iterrows())))

    # ---------------------------------------------------------------- 6. prospective (small)
    panel = model_df.tail(32).reset_index(drop=True)
    raw_p = S.predict_raw({"RF": rf, "CatBoost": cb, "XGBRanker": xgb}, panel[list(CFG.FEATURES)])
    panel["score"] = S.consensus_from_raw(raw_p, scope=None)["Consensus"].to_numpy()
    res = P9.evaluate_panel(panel, "score", "DEMO_cycle", n_boot=200, n_perm=200, seed=SEED)
    (out / "DEMO_09_prospective.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    log("10. prospective (demo panel n=%d): rho=%.3f [%.3f, %.3f] p=%.3f | EF=%.2f p=%.3f"
        % (res["n"], res["Spearman"], res["Spearman_ci_low"], res["Spearman_ci_high"],
           res["Spearman_p_perm"], res["EF"], res["EF_p_perm"]))
    log("    V3 prospective status: %s" % P9.v3_status()["prospective_status"])
    try:
        P9.assert_no_v3_prospective("V3")
    except P9.ProspectiveError as exc:
        log("    guard OK: %s" % str(exc)[:80])

    # ---------------------------------------------------------------- 7. summary
    summary = {
        "banner": DEMO_BANNER,
        "n_constructs": int(len(constructs)),
        "n_features": int(feats.shape[1]),
        "codon_space_round2": int(total),
        "codon_initial_round2": int(len(r2_cands)),
        "codon_target_round3": int(r3_info["target_variants"]),
        "demo_cat_iters": DEMO_CAT_ITERS,
        "codon_kept_round3": int(len(r3_cands)),
        "cv_repeats": DEMO_CV_REPEATS,
        "cv_folds": DEMO_CV_FOLDS,
        "consensus_cv": {r.metric: float(r["mean"]) for _, r in cons.iterrows()},
        "prospective_demo": {k: res[k] for k in ("n", "Spearman", "EF", "Spearman_p_perm")},
        "note": "Synthetic peptides and phenotypes; placeholder MFE. Not a scientific result.",
    }
    (out / "DEMO_00_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                              encoding="utf-8")
    log("")
    log("DEMO COMPLETE -> %s" % out)
    log("Every file above is DEMO_ONLY and must not be reported as a research result.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
