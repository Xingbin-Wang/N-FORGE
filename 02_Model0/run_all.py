#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Unified entry point for the Result 2 computational pipeline.

Modes
-----
test    tiny, fast smoke run (features on 50 sequences, 1 CV repeat, small bootstrap).
demo    synthetic/non-sensitive candidates through the complete design-scoring-selection
        flow. Needs no real library, no real experimental sequence and no internal data.
paper   reproduction of the reported results: omics, features (frozen MFE), strict CV,
        permutation (archived values reused), deciles, both frozen libraries + selection,
        transfer with cluster bootstrap, Round 1, provenance.
full    paper + RNAfold feature recomputation and a retrained Model-0 copy (slow).

Configuration rule (fixed in v1.0.1)
----------------------------------
CLI --data-root / --data-root-big are written to ``os.environ`` *before* ``config``
is imported. The main process (input pre-check, hashing, run_config), every child
stage and every validation step therefore resolve exactly the same roots. Paths may
contain spaces or Unicode characters and the current working directory is irrelevant.

Acceptance rule
---------------
A run is reported PASS only when every required stage was actually executed, every
required output exists, and every numeric anchor passes. Explicitly skipped stages
are SKIPPED, stages outside the plan are NOT TESTED, and missing expected results are
FAIL. ``23/23``-style counts can no longer hide an unexecuted stage.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
from datetime import datetime
from pathlib import Path

PKG = Path(__file__).resolve().parent
SRC = PKG / "src"
EXPECTED = PKG / "expected_results"

STAGES = {
    "omics": ("omics/01_omics_te.py", ["--"]),
    "features": ("features/02_features.py", ["--mode"]),
    "train": ("model0/03_model0_train.py", []),
    "cv": ("model0/04_strict_cv.py", []),
    "perm": ("model0/05_permutation.py", ["--mode"]),
    "deciles": ("model0/06_deciles.py", []),
    "library": ("library/07_library_score.py", []),
    "selection": ("selection/08_selection.py", []),
    "transfer": ("transfer/09_transfer.py", []),
    "round1": ("transfer/10_round1.py", []),
    "provenance": ("selection/11_provenance.py", []),
    "tables": ("12_tables.py", []),
    "demo": ("demo/run_demo.py", []),
}

SMALL_INPUTS = ["GS_transcriptome.xlsx", "GS_proteome.xlsx", "cds_database.csv",
                "111-GM.csv", "FEATURES-GM_frozen.csv", "pichia_codon_usage.xlsx",
                "model0_training_master.csv", "round1_200_designs_with_pred.csv",
                "Round1_177_fluorescence.xlsx"]
BIG_INPUTS = ["pichia_100w_M.csv", "pichia_100w_noM.csv",
              "FEATURES-100w_M.csv", "FEATURES-100w_noM.csv"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def software_versions() -> dict:
    out = {"python": sys.version.split()[0], "executable": sys.executable,
           "platform": platform.platform()}
    for mod in ("numpy", "pandas", "scipy", "sklearn", "catboost", "joblib", "openpyxl", "Bio"):
        try:
            m = __import__(mod)
            out[mod] = getattr(m, "__version__", "unknown")
        except Exception:  # noqa: BLE001
            out[mod] = None
    return out


def apply_cli_config(args, run_dir: Path) -> dict:
    """Single source of truth: CLI values are pushed into os.environ before config import."""
    mapping = {
        "RESULT2_RUN_DIR": str(run_dir),
        "PYTHONIOENCODING": "utf-8",
    }
    if args.data_root:
        mapping["RESULT2_DATA_ROOT"] = str(Path(args.data_root).expanduser().resolve())
    if args.data_root_big:
        mapping["RESULT2_DATA_ROOT_BIG"] = str(Path(args.data_root_big).expanduser().resolve())
    if args.model_dir:
        mapping["RESULT2_MODEL_DIR"] = str(Path(args.model_dir).expanduser().resolve())
    if args.rnafold:
        mapping["RESULT2_RNAFOLD"] = args.rnafold
    mapping.setdefault("RESULT2_SEED", "20261126")
    os.environ.update(mapping)
    sys.path.insert(0, str(SRC))
    for mod in ("config", "common", "common.paths", "common.rnafold_utils"):
        sys.modules.pop(mod, None)
    import config as CFG  # noqa: E402
    return {"cli_overrides": mapping,
            "data_root": str(CFG.DATA_DIR), "data_root_big": str(CFG.DATA_DIR_BIG),
            "model_dir": str(CFG.MODEL_DIR), "run_dir": str(CFG.RUN_DIR)}


def prepare_output(out: Path) -> None:
    if out.exists() and any(out.iterdir()):
        raise SystemExit(
            "REFUSED: output directory is not empty: %s\n"
            "Each run writes to a fresh directory (output isolation)." % out)
    out.mkdir(parents=True, exist_ok=True)


def run_stage(rel: str, extra: list[str], env: dict, log) -> None:
    path = (PKG / rel) if rel.startswith("demo/") else (SRC / rel)
    if not path.is_file():
        raise SystemExit("MISSING STAGE: %s" % path)
    cmd = [sys.executable, str(path)] + extra
    log.write("\n$ %s\n" % " ".join(cmd))
    log.flush()
    # stdin=DEVNULL / close_fds prevent inherited-handle stalls on Windows/CatBoost.
    kwargs = dict(env=env, capture_output=True, text=True,
                  encoding="utf-8", errors="replace", stdin=subprocess.DEVNULL, close_fds=True)
    proc = subprocess.run(cmd, **kwargs)
    if proc.stdout:
        log.write(proc.stdout)
        print(proc.stdout.rstrip()[-1500:])
    if proc.stderr:
        log.write("[stderr]\n" + proc.stderr)
    log.flush()
    if proc.returncode != 0:
        raise SystemExit("STAGE FAILED (%s), exit code %d\n%s"
                         % (rel, proc.returncode, proc.stderr[-2000:]))


# ------------------------------------------------------------------ validation
def _get(df, col, where=None):
    if where:
        for k, v in where.items():
            df = df[df[k] == v]
    if col not in df.columns or df.empty:
        return None
    return df[col].iloc[0]


def _required_outputs(mode: str, args) -> dict[str, str]:
    """Relative path -> stage that must have produced it ('' = not stage-bound)."""
    common = {
        "04_StrictCV/cv_summary.csv": "cv",
        "06_Deciles/decile_summary.csv": "deciles",
        "06_Deciles/top_bottom_equal_count.csv": "deciles",
        "09_Transfer/transfer_primary.csv": "transfer",
        "10_Round1/experimental_summary.csv": "round1",
    }
    if mode == "demo":
        return {"demo/demo_results.csv": "demo", "demo/demo_report.json": "demo"}
    if mode == "test":
        return {**common, "02_Features/feature_vs_frozen.csv": "features"}
    out = dict(common)
    out.update({
        "01_TE/te_label_facts.json": "omics",
        "02_Features/feature_vs_frozen.csv": "features",
        "05_Permutation/permutation_summary.csv": "perm",
        "06_Deciles/top_bottom_fixed_threshold_historical.csv": "deciles",
        "09_Transfer/round1_identity_guard.json": "transfer",
        "07_Library/scored_M.csv": "library",
        "07_Library/scored_noM.csv": "library",
        "08_Selection/selection_report.json": "selection",
        "08_Selection/cluster_audit.json": "selection",
        "11_Provenance/provenance_summary.json": "provenance",
    })
    return out


def _skipped_stages(args) -> set[str]:
    s = set()
    if args.skip_cv:
        s.add("cv")
    if args.skip_permutation:
        s.add("perm")
    if args.skip_library:
        s.update(("library", "selection", "provenance"))
    return s


def validate(run_dir: Path, mode: str, planned: list[str], args) -> dict:
    """Explicit PASS/FAIL/SKIPPED/NOT TESTED accounting for one run."""
    import pandas as pd

    anchors_file = EXPECTED / ("demo_anchors.json" if mode == "demo" else "anchors.json")
    checks: list[dict] = []
    skipped = _skipped_stages(args)

    def add(name, expected, actual, tol, status=None):
        ok = actual is not None and abs(float(actual) - float(expected)) <= tol
        checks.append({"check": name, "expected": expected, "actual": actual,
                       "tolerance": tol, "status": status or ("PASS" if ok else "FAIL")})

    def add_eq(name, expected, actual, status=None):
        checks.append({"check": name, "expected": expected, "actual": actual,
                       "tolerance": 0, "status": status or
                       ("PASS" if expected == actual else "FAIL")})

    # ---- required output existence: never silently skip a missing file
    for rel, stage in _required_outputs(mode, args).items():
        p = run_dir / rel
        st = "SKIPPED" if stage in skipped else ("PASS" if p.is_file() and p.stat().st_size else "FAIL")
        checks.append({"check": "output:" + rel, "expected": "exists and non-empty",
                       "actual": str(p) if p.exists() else "MISSING",
                       "tolerance": None, "status": st, "stage": stage})

    if not anchors_file.is_file():
        checks.append({"check": "anchor_file", "expected": str(anchors_file),
                       "actual": "MISSING", "status": "FAIL", "tolerance": None})
    else:
        anchors = json.loads(anchors_file.read_text(encoding="utf-8"))
        if mode == "demo":
            p = run_dir / "demo" / "demo_report.json"
            if p.is_file():
                j = json.loads(p.read_text(encoding="utf-8"))
                for k, v in anchors.items():
                    if not k.startswith("_"):
                        add_eq("demo_" + k, v, j.get(k))
        else:
            f = run_dir / "01_TE" / "te_label_facts.json"
            if f.is_file():
                j = json.loads(f.read_text(encoding="utf-8"))
                add_eq("n_genes", anchors["labels"]["n_genes"], j.get("n_final"))
                add("ols_slope", anchors["labels"]["ols_slope"], j.get("ols_slope"), 1e-10)
                add("ols_intercept", anchors["labels"]["ols_intercept"], j.get("ols_intercept"), 1e-8)
                add("ols_r2", anchors["labels"]["ols_r2"], j.get("ols_r2"), 1e-10)

            f = run_dir / "02_Features" / "feature_vs_frozen.csv"
            if f.is_file():
                d = pd.read_csv(f)
                add_eq("features_all_identical", True, bool((d.n_identical == d.n).all()))

            f = run_dir / "04_StrictCV" / "cv_summary.csv"
            if f.is_file():
                d = pd.read_csv(f)
                # Tolerance basis: with fixed seeds and 5 repeats the same environment
                # reproduces these means to <1e-3; 0.005 absorbs library-level float
                # summation order while still detecting any scientific change. Quick
                # (single-repeat) smoke runs use the previous, documented 0.05 band.
                for m, exp in anchors["strict_cv"].items():
                    if m not in set(d["model"]):
                        continue
                    nrep = int(_get(d, "n_repeats", {"model": m}) or 0)
                    tol = 0.005 if nrep >= 5 else 0.05
                    add("cv_%s_spearman" % m, exp,
                        _get(d, "per_repeat_spearman_mean", {"model": m}), tol)

            f = run_dir / "05_Permutation" / "permutation_summary.csv"
            if f.is_file():
                d = pd.read_csv(f)
                add("perm_max_p", anchors["permutation"]["max_p"],
                    float(d.empirical_p.max()), 1e-9,
                    status="SKIPPED" if "perm" in skipped else None)

            f = run_dir / "09_Transfer" / "transfer_primary.csv"
            if "transfer" in anchors and f.is_file():
                d = pd.read_csv(f)
                add_eq("transfer_n", anchors["transfer"]["n"],
                       int(_get(d, "n", {"model": "Lasso"})))
                for m, exp in anchors["transfer"]["spearman"].items():
                    add("transfer_%s_spearman" % m, exp,
                        _get(d, "spearman", {"model": m}) if m in set(d.model) else None, 1e-4)
                for m, exp in anchors["transfer"]["pearson"].items():
                    add("transfer_%s_pearson" % m, exp,
                        _get(d, "pearson", {"model": m}) if m in set(d.model) else None, 1e-4)

            f = run_dir / "09_Transfer" / "transfer_unique_dna.csv"
            if "transfer" in anchors and f.is_file():
                d = pd.read_csv(f)
                add_eq("unique_dna_n", anchors["transfer"]["n_unique"],
                       int(_get(d, "n", {"model": "Lasso"})))
                add("unique_dna_lasso_spearman", anchors["transfer"]["unique_lasso_spearman"],
                    _get(d, "spearman", {"model": "Lasso"}), 1e-3)

            f = run_dir / "10_Round1" / "experimental_summary.csv"
            if "round1" in anchors and f.is_file():
                d = pd.read_csv(f)
                add_eq("top_construct", anchors["round1"]["top_id"],
                       _get(d, "top_ID", {"population": "all_measured_177"}))
                add("top_pct_over_eGFP", anchors["round1"]["top_pct"],
                    _get(d, "top_pct_over_eGFP", {"population": "all_measured_177"}), 1e-3)
                add_eq("n_strong_177", anchors["round1"]["n_strong"], int(
                    _get(d, "n_Strong", {"population": "all_measured_177"})))

            f = run_dir / "11_Provenance" / "provenance_summary.json"
            if "provenance" in anchors and f.is_file():
                j = json.loads(f.read_text(encoding="utf-8"))
                for k, v in anchors["provenance"].items():
                    add_eq("prov_" + k, v, j.get(k),
                           status="SKIPPED" if "provenance" in skipped else None)

            f = run_dir / "08_Selection" / "selection_report.json"
            if "intersections" in anchors and f.is_file():
                j = json.loads(f.read_text(encoding="utf-8"))
                for ver, vals in anchors["intersections"].items():
                    if ver in j:
                        add_eq("high_%s" % ver, vals["high"], j[ver]["high_intersection"])
                        add_eq("low_%s" % ver, vals["low"], j[ver]["low_intersection"])
                        for mode in ("high", "low"):
                            s = j[ver].get("%s_selection" % mode, {})
                            add_eq("%s_%s_planned_k" % (ver, mode), 12, s.get("planned_k"))
                            add_eq("%s_%s_actual_k" % (ver, mode), 12, s.get("actual_k"))
                            add_eq("%s_%s_hamming_ok" % (ver, mode), True,
                                   s.get("hamming_constraint_satisfied"))
                            add_eq("%s_%s_duplicates" % (ver, mode), 0,
                                   s.get("duplicate_selected_peptides"))

    all_stages = list(STAGES)
    stage_status = {}
    for s in all_stages:
        if s in planned:
            stage_status[s] = "PASS"          # subprocess returned 0
        elif s in skipped and mode in ("paper", "full"):
            stage_status[s] = "SKIPPED"
        else:
            stage_status[s] = "NOT TESTED"

    counts = {k: 0 for k in ("PASS", "FAIL", "SKIPPED", "NOT TESTED")}
    for c in checks:
        counts[c["status"]] = counts.get(c["status"], 0) + 1
    for s in stage_status.values():
        counts[s] = counts.get(s, 0) + 1

    failed = [c for c in checks if c["status"] == "FAIL"]
    incomplete = bool(skipped) and mode in ("paper", "full")
    status = "FAIL" if failed else ("INCOMPLETE" if incomplete else "PASS")
    return {
        "status": status, "mode": mode, "counts": counts,
        "checks": checks, "stage_status": stage_status,
        "planned_stages": planned, "explicitly_skipped_stages": sorted(skipped),
        "numeric_tolerance_basis": ("5-repeat paper CV: 0.005 on per-repeat Spearman; "
                                    "1-repeat smoke CV: 0.05; frozen predictions 1e-6; "
                                    "anchored correlations 1e-4/1e-3"),
        "missing_output_is_failure": True,
        "failed_checks": [c["check"] for c in failed],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Result 2 computational pipeline")
    ap.add_argument("--mode", choices=["test", "demo", "paper", "full"], default="paper")
    ap.add_argument("--output", default=None)
    ap.add_argument("--data-root", default=None)
    ap.add_argument("--data-root-big", default=None)
    ap.add_argument("--model-dir", default=None)
    ap.add_argument("--skip-library", action="store_true", help="skip both 1M library stages")
    ap.add_argument("--skip-cv", action="store_true")
    ap.add_argument("--skip-permutation", action="store_true")
    ap.add_argument("--compare", action="store_true")
    ap.add_argument("--rnafold", default=None)
    ap.add_argument("--validate", dest="validate", action="store_true", default=True)
    ap.add_argument("--no-validate", dest="validate", action="store_false")
    args = ap.parse_args()

    run_dir = Path(args.output).expanduser().resolve() if args.output else \
        PKG / "outputs" / ("run_" + datetime.now().strftime("%Y%m%d_%H%M%S"))
    try:
        prepare_output(run_dir)
    except SystemExit as e:
        print(e)
        return 2

    resolved = apply_cli_config(args, run_dir)
    import config as CFG  # noqa: E402
    from common import rnafold_utils as RF  # noqa: E402
    from common.paths import locate, MissingInput  # noqa: E402

    missing = []
    if args.mode != "demo":
        for n in SMALL_INPUTS:
            try:
                locate(n)
            except MissingInput:
                missing.append(n)
        if args.mode != "test" and not args.skip_library:
            for n in BIG_INPUTS:
                try:
                    locate(n)
                except MissingInput:
                    missing.append(n)
    if missing:
        print("ERROR: required inputs not found:")
        for m in missing:
            print("   -", m)
        print("\nSet --data-root / --data-root-big (or RESULT2_DATA_ROOT / RESULT2_DATA_ROOT_BIG).")
        print("Small inputs default to %s\nLarge frozen libraries default to %s"
              % (CFG.DATA_DIR, CFG.DATA_DIR_BIG))
        return 2

    rna = RF.describe_environment(args.rnafold)
    cfg = {
        "started": datetime.now().isoformat(timespec="seconds"),
        "mode": args.mode, "output_dir": str(run_dir),
        "config_resolution": resolved,
        "data_root": str(CFG.DATA_DIR), "data_root_big": str(CFG.DATA_DIR_BIG),
        "model_dir": str(CFG.MODEL_DIR),
        "software": software_versions(), "rnafold": rna,
        "skip_library": bool(args.skip_library), "skip_cv": bool(args.skip_cv),
        "skip_permutation": bool(args.skip_permutation),
        "paper_reproduction_mode": (args.mode in ("paper", "full") and not args.skip_library
                                    and not args.skip_cv and not args.skip_permutation),
    }
    (run_dir / "run_config.json").write_text(json.dumps(cfg, ensure_ascii=False, indent=2),
                                             encoding="utf-8")
    (run_dir / "software_versions.json").write_text(json.dumps(cfg["software"], indent=2),
                                                   encoding="utf-8")
    (run_dir / "rnafold_environment.json").write_text(json.dumps(rna, ensure_ascii=False, indent=2),
                                                     encoding="utf-8")

    plan: list[tuple[str, list[str]]] = []
    if args.mode == "demo":
        plan = [("demo", [])]
    elif args.mode == "test":
        plan = [("features", ["--mode", "frozen", "--limit", "50"]),
                ("cv", ["--models", "lasso", "--quick"]),
                ("deciles", ["--n-conditional", "500"]),
                ("transfer", ["--n-boot", "200"]),
                ("round1", []), ("tables", [])]
    else:
        plan.append(("omics", []))
        plan.append(("features", ["--mode", "rnafold" if args.mode == "full" else "frozen"]))
        if args.mode == "full":
            os.environ["RESULT2_ALLOW_TRAIN"] = "1"
            plan.append(("train", []))
        if not args.skip_cv:
            for m in ("lasso", "rf", "catboost"):
                plan.append(("cv", ["--models", m]))
        if args.compare and not args.skip_cv:
            plan.append(("cv", ["--models", "lasso", "--compare"]))
        if not args.skip_permutation:
            plan.append(("perm", ["--mode", "recompute" if args.mode == "full" else "reuse"]))
        plan.append(("deciles", []))
        if not args.skip_library:
            plan += [("library", []), ("selection", []), ("provenance", [])]
        plan += [("transfer", []), ("round1", []), ("tables", [])]

    env = dict(os.environ)  # includes the CLI overrides resolved above
    log_path = run_dir / "run_log.txt"
    planned_names = [p[0] for p in plan]
    try:
        with open(log_path, "w", encoding="utf-8") as log:
            log.write("Result 2 pipeline\nstarted: %s\nmode: %s\noutput: %s\n"
                      % (cfg["started"], args.mode, run_dir))
            for name, extra in plan:
                rel = STAGES[name][0]
                print("[run]", rel)
                run_stage(rel, extra, env, log)
            log.write("\nALL PLANNED STAGES COMPLETED\n")
    except SystemExit as e:
        print(e)
        with open(log_path, "a", encoding="utf-8") as log:
            log.write("\nFAILED: %s\n" % e)
        report = {"status": "FAIL", "reason": str(e), "planned_stages": planned_names}
        (run_dir / "acceptance_report.json").write_text(
            json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        (run_dir / "run_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
        return 1

    if args.mode != "demo":
        integ = {}
        for n in SMALL_INPUTS:
            p = locate(n)
            integ[str(p)] = sha256(p)
        (run_dir / "input_integrity.json").write_text(json.dumps(
            {"hashed_after_run": integ,
             "note": "inputs are read-only; this hash set identifies the exact files used"},
            indent=2), encoding="utf-8")

    report: dict = {"stage_execution": "COMPLETED", "planned_stages": planned_names}
    if args.validate:
        v = validate(run_dir, args.mode, planned_names, args)
        report["acceptance"] = v
        (run_dir / "acceptance_report.json").write_text(
            json.dumps(v, ensure_ascii=False, indent=2), encoding="utf-8")
        print("ACCEPTANCE: %s  PASS=%d FAIL=%d SKIPPED=%d NOT_TESTED=%d"
              % (v["status"], v["counts"]["PASS"], v["counts"]["FAIL"],
                 v["counts"]["SKIPPED"], v["counts"]["NOT TESTED"]))
        for c in v["checks"]:
            if c["status"] == "FAIL":
                print("  FAIL", c["check"], "expected", c["expected"], "got", c["actual"])
        if v["status"] in ("FAIL", "INCOMPLETE"):
            (run_dir / "run_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
            return 1
    (run_dir / "run_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("\nDONE. Output:", run_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
