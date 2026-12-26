#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Unified entry point for the Result 4 public methods code.

Modes
-----
test      unit + contract tests only; needs no research data
demo      full pipeline on synthetic data (never touches research data)
paper     full pipeline on RESULT4_DATA_ROOT; writes a run directory
archive   paper + SHAP verification/reconstruction (needs the frozen archives)

Each run writes <out>/acceptance_report.json with per-stage PASS / FAIL /
SKIPPED / NOT TESTED. A stage that produced no output is FAIL; a stage that was
explicitly not run is NOT TESTED. Nothing is ever upgraded from NOT TESTED to PASS.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import subprocess
import sys
import traceback
from pathlib import Path

PKG = Path(__file__).resolve().parent
SRC = PKG / "src"
sys.path.insert(0, str(SRC))

RESULTS = {}
OUTPUT_LOG = []


def record(stage, status, detail=""):
    RESULTS[stage] = {"status": status, "detail": detail}
    OUTPUT_LOG.append("[%s] %s%s" % (status, stage, (" - " + detail) if detail else ""))


def run_tests():
    cmd = [sys.executable, str(PKG / "tests" / "run_tests.py")]
    p = subprocess.run(cmd, cwd=str(PKG))
    record("tests", "PASS" if p.returncode == 0 else "FAIL",
           "returncode=%d" % p.returncode)
    return p.returncode


def _step(name, fn, out_dir, outputs):
    try:
        res = fn()
        missing = [o for o in outputs if not (out_dir / o).exists()]
        if missing:
            record(name, "FAIL", "produced no output: %s" % missing)
            return None
        record(name, "PASS", "outputs=%d" % len(outputs))
        return res
    except Exception as exc:                                        # noqa: BLE001
        record(name, "FAIL", "%s: %s" % (type(exc).__name__, exc))
        traceback.print_exc()
        return None


def pipeline(mode, root, cfg_name, perm_scale, with_shap, shap_dir, v3_root):
    if root:
        os.environ["RESULT4_DATA_ROOT"] = str(root)
    from r4config import load_config, make_run_dir
    from stages import (s1_dataset, s2_global, s3_permutation, s4_local,
                        s5_motif, s6_position)

    cfg = load_config(cfg_name)
    cfg["n_perm_screen"] = max(50, int(cfg["n_perm_screen"] * perm_scale))
    cfg["n_perm_short"] = max(100, int(cfg["n_perm_short"] * perm_scale))
    for block_key in ("motif", "class_motif"):
        cfg[block_key]["perm_screen"] = max(20, int(cfg[block_key]["perm_screen"] * perm_scale))
        cfg[block_key]["perm_final"] = max(40, int(cfg[block_key]["perm_final"] * perm_scale))
    cfg["position"]["residue_perm"] = max(20, int(cfg["position"]["residue_perm"] * perm_scale))
    cfg["position"]["pair_perm"] = max(20, int(cfg["position"]["pair_perm"] * perm_scale))

    run_id = dt.datetime.now().strftime("%Y%m%dT%H%M%S")
    out = make_run_dir(mode, run_id)

    expect_n = None if mode == "demo" else cfg.get("expected_n")

    (out / "s1_dataset").mkdir(parents=True, exist_ok=True)
    dataset = _step("s1_dataset",
                    lambda: s1_dataset.run(cfg, out / "s1_dataset", expect_n=expect_n),
                    out / "s1_dataset",
                    ["analysis_dataset.csv", "data_validation_checks.csv",
                     "feature_testing_universe.csv"])
    if dataset is None:
        return out, cfg, run_id
    dataset, _checks = dataset if isinstance(dataset, tuple) else (dataset, None)

    def stage_dir(name):
        d = out / name
        d.mkdir(parents=True, exist_ok=True)
        return d

    assoc = _step("s2_global", lambda: s2_global.run(dataset, cfg), out / "s2_global",
                  [])
    if assoc is not None:
        stage_dir("s2_global")
        assoc.to_csv(out / "s2_global" / "association.csv", index=False, encoding="utf-8-sig")

    perm = None
    if assoc is not None:
        perm = _step("s3_permutation", lambda: s3_permutation.run(assoc, dataset, cfg),
                     out / "s3_permutation", [])
        if perm is not None:
            stage_dir("s3_permutation")
            perm.to_csv(out / "s3_permutation" / "association_with_permutation.csv",
                        index=False, encoding="utf-8-sig")

    local = _step("s4_local", lambda: s4_local.run(dataset, cfg), out / "s4_local", [])
    if local is not None:
        stage_dir("s4_local")
        local[0].to_csv(out / "s4_local" / "local_models_A_B.csv", index=False,
                        encoding="utf-8-sig")
        local[1].to_csv(out / "s4_local" / "local_LOBO_modelA.csv", index=False,
                        encoding="utf-8-sig")

    motif = _step("s5_motif", lambda: s5_motif.run(dataset, cfg), out / "s5_motif", [])
    if motif is not None:
        stage_dir("s5_motif")
        motif["exact"].to_csv(out / "s5_motif" / "exact_motifs_all_tiers.csv",
                              index=False, encoding="utf-8-sig")
        exact_pref = motif["exact"][motif["exact"].support_tier == "PREFERRED"]
        exact_pref.to_csv(out / "s5_motif" / "exact_motifs_preferred.csv",
                          index=False, encoding="utf-8-sig")
        motif["class"].to_csv(out / "s5_motif" / "class_motifs_all_tiers.csv",
                              index=False, encoding="utf-8-sig")
        summary = {"exact": s5_motif.summarise(motif["exact"]),
                   "class": s5_motif.summarise(motif["class"], "class_motif")}
        (out / "s5_motif" / "motif_summary.json").write_text(
            json.dumps(summary, indent=2), encoding="utf-8")

    pos = _step("s6_position", lambda: s6_position.run(dataset, cfg), out / "s6_position", [])
    if pos is not None:
        stage_dir("s6_position")
        pos["omnibus"].to_csv(out / "s6_position" / "position_omnibus.csv",
                              index=False, encoding="utf-8-sig")
        pos["residues"].to_csv(out / "s6_position" / "position_residue.csv",
                               index=False, encoding="utf-8-sig")
        pos["pairs"].to_csv(out / "s6_position" / "position_pairs.csv",
                            index=False, encoding="utf-8-sig")

    fig = None
    if assoc is not None and local is not None:
        from stages import s8_figure_data
        stage_dir("s8_figure_data")
        fig = _step("s8_figure_data",
                    lambda: s8_figure_data.run(dataset, assoc, local[0],
                                               out / "s8_figure_data", cfg,
                                               shap_dir=(out / "s7_shap") if with_shap else None),
                    out / "s8_figure_data",
                    ["fig4a_response_bins.csv", "fig4a_effect_sizes.csv",
                     "fig4b_before_after.csv", "fig4c_ranking_panel.csv"])

    if with_shap:
        from stages import s7_shap
        stage_dir("s7_shap")
        _step("s7_shap", lambda: s7_shap.run(out / "s7_shap", cfg, shap_dir, v3_root),
              out / "s7_shap", [])
    else:
        record("s7_shap", "NOT TESTED",
               "needs RESULT4_V3_ARCHIVE / RESULT4_SHAP_ARCHIVE; run --mode archive")

    meta = {
        "run_id": run_id,
        "mode": mode,
        "config": cfg.get("config_version"),
        "config_path": cfg.get("_config_path"),
        "config_sha256": cfg.get("_config_sha256"),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "numpy": _version("numpy"),
        "pandas": _version("pandas"),
        "scipy": _version("scipy"),
        "data_root": os.environ.get("RESULT4_DATA_ROOT", ""),
        "shap_archive": str(shap_dir or ""),
        "v3_archive": str(v3_root or ""),
        "n_perm_screen": cfg["n_perm_screen"],
        "n_perm_short": cfg["n_perm_short"],
    }
    (out / "run_config.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return out, cfg, run_id


def _version(mod):
    try:
        return __import__(mod).__version__
    except Exception:                                              # noqa: BLE001
        return "unavailable"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["test", "demo", "paper", "archive"])
    ap.add_argument("--data-root", default=None)
    ap.add_argument("--config", default=None, help="config name (default: demo for demo mode)")
    ap.add_argument("--perm-scale", type=float, default=1.0,
                    help="scale permutation budgets; demo only, 1.0 = publication values")
    ap.add_argument("--shap-dir", default=None, help="archived three-model SHAP tables")
    ap.add_argument("--skip-shap", action="store_true")
    a = ap.parse_args()

    if a.mode == "test":
        rc = run_tests()
        print("\n".join(OUTPUT_LOG))
        print("\nRESULT: %s" % RESULTS.get("tests", {}).get("status", "FAIL"))
        sys.exit(rc)

    from r4config import shap_source_dir, v3_archive

    root = a.data_root
    cfg_name = a.config or ("demo" if a.mode == "demo" else "canonical")
    if a.mode == "demo":
        root = a.data_root or str(PKG / "demo" / "data")
        if not (PKG / "demo" / "data" / "demo_round1.csv").exists():
            subprocess.run([sys.executable, str(PKG / "demo" / "make_demo_data.py")],
                           check=True, cwd=str(PKG))
        if a.perm_scale == 1.0:
            a.perm_scale = 0.05
        record("research_data", "SKIPPED", "demo mode uses synthetic data only")

    with_shap = (a.mode == "archive" or a.shap_dir is not None) and not a.skip_shap
    shap_dir = Path(a.shap_dir).resolve() if a.shap_dir else shap_source_dir(required=False)
    v3_root = v3_archive(required=False) if with_shap else None

    out, cfg, run_id = pipeline(a.mode, root, cfg_name, a.perm_scale, with_shap,
                                shap_dir, v3_root)

    acc = {"mode": a.mode, "run_id": run_id, "config": cfg.get("config_version"),
           "stages": RESULTS, "generated_at": dt.datetime.now().isoformat(timespec="seconds")}
    (out / "acceptance_report.json").write_text(json.dumps(acc, indent=2), encoding="utf-8")
    (out / "run_log.txt").write_text("\n".join(OUTPUT_LOG) + "\n", encoding="utf-8")

    print("\n".join(OUTPUT_LOG))
    ok = all(v["status"] in ("PASS", "NOT TESTED", "SKIPPED") for v in RESULTS.values())
    print("\nACCEPTANCE: %s" % ("PASS" if ok else "FAIL"))
    print("run directory: %s" % out)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
