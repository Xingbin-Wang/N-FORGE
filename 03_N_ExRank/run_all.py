#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Unified entry point for the Result 3 public methods package.

Modes
-----
``--mode test``    Unit tests only. Seconds. No real data, no candidate libraries.
``--mode demo``    End-to-end run on *synthetic* non-sensitive data: features ->
                   training -> consensus -> codon search -> selection -> grouped CV ->
                   prospective metrics. Small on purpose.
``--mode paper``   Checks the real evidence tables, then runs stage 01 (construct-table
                   assembly) only. Requires the real inputs; refuses to fall back to
                   demo data. It does NOT compute the paper statistics; it exits with
                   code 3 (PARTIAL). Stages 02-10 are Python APIs (README section
                   "Running individual stages").
``--mode full``    Same as paper plus the check for the large frozen candidate-library
                   asset. Also stage 01 only; exits with code 3 (PARTIAL).

Exit codes
----------
0  completed as declared (test suite passed / demo finished)
2  required inputs missing - deliberate refusal, nothing computed
3  PARTIAL - stage 01 data assembly only; the remaining stages were not executed

Every mode writes into its own run directory and refuses to reuse a non-empty one, so a
previous result can never be silently overwritten.

``run_all.py`` never reads ``expected_results/`` in order to print numbers: the anchors are
used by the test suite to *check* computed values, not to supply them.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

# ``config`` is deliberately NOT imported at module level: it resolves RESULT3_DATA_ROOT /
# RESULT3_DATA_ROOT_BIG / RESULT3_MODEL_DIR at import time. Importing it here would bind the
# defaults before argparse runs and silently ignore --data-root / --data-root-big. It is
# imported inside ``main`` after the command-line overrides have been written to os.environ.


# --------------------------------------------------------------------------- helpers
def _log(lines: list, msg: str) -> None:
    print(msg, flush=True)
    lines.append(msg)


def software_versions() -> dict:
    import numpy
    import pandas
    import scipy
    import sklearn
    try:
        import catboost
        cb = catboost.__version__
    except Exception:
        cb = "NOT_INSTALLED"
    try:
        import xgboost
        xgb = xgboost.__version__
    except Exception:
        xgb = "NOT_INSTALLED"
    try:
        import joblib
        jl = joblib.__version__
    except Exception:
        jl = "NOT_INSTALLED"
    try:
        import openpyxl
        ox = openpyxl.__version__
    except Exception:
        ox = "NOT_INSTALLED"
    from common import rnafold_utils
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": numpy.__version__,
        "pandas": pandas.__version__,
        "scipy": scipy.__version__,
        "scikit_learn": sklearn.__version__,
        "catboost": cb,
        "xgboost": xgb,
        "joblib": jl,
        "openpyxl": ox,
        "rnafold": rnafold_utils.version(),
        "rnafold_executable": rnafold_utils.find_rnafold(),
        "note": ("Historical environment was not fully recorded. sklearn 1.8.0 is the version "
                 "recorded inside the frozen model pickles; the verified environment above is "
                 "the one this package was tested with."),
    }


def input_integrity(paths: list) -> list:
    from common import paths as P
    rows = []
    for p in paths:
        p = Path(p)
        rows.append({"path": str(p), "exists": p.is_file(),
                     "sha256": P.sha256(p) if p.is_file() else None,
                     "bytes": p.stat().st_size if p.is_file() else 0})
    return rows


def prepare_run_dir(run_dir: Path) -> Path:
    from common import paths as P
    return P.require_output_isolation(run_dir, "run")


# --------------------------------------------------------------------------- modes
def run_tests(run_dir: Path, log: list) -> int:
    _log(log, "[test] running the public test suite")
    cmd = [sys.executable, str(ROOT / "tests" / "run_tests.py"), "--run-dir", str(run_dir)]
    return subprocess.call(cmd)


def run_demo(run_dir: Path, log: list) -> int:
    _log(log, "[demo] running the synthetic end-to-end demonstration")
    env = dict(os.environ)
    env["RESULT3_RUN_DIR"] = str(run_dir)
    cmd = [sys.executable, str(ROOT / "demo" / "run_demo.py")]
    return subprocess.call(cmd, env=env)


PAPER_INPUTS = {
    "01_data": ["MODEL_TABLE.csv"],
    "02_features": ["V3_FEATURE_MATRIX_318.csv"],
    "08_internal_eval": ["V3_REPEAT_LEVEL_METRICS.csv"],
    "09_prospective": ["P1_ANALYSIS_READY_90.csv", "cycle2_constructs.csv"],
}


def check_paper_inputs() -> list:
    from common import paths as P
    missing = []
    for stage, names in PAPER_INPUTS.items():
        for n in names:
            try:
                P.locate(n)
            except P.MissingInput:
                missing.append((stage, n))
    return missing


def run_paper(run_dir: Path, log: list) -> int:
    _log(log, "[paper] checking the real evidence inputs")
    missing = check_paper_inputs()
    if missing:
        _log(log, "")
        _log(log, "STOPPED: paper mode needs the real evidence tables, which are not part of")
        _log(log, "the public code package (they contain unpublished sequence-level records).")
        _log(log, "Missing inputs:")
        for stage, n in missing:
            _log(log, "  %-18s %s" % (stage, n))
        _log(log, "")
        _log(log, "Point RESULT3_DATA_ROOT (and RESULT3_DATA_ROOT_BIG for candidate libraries)")
        _log(log, "at the internal data directory, or pass --data-root / --data-root-big.")
        _log(log, "Demo data are deliberately NOT substituted for paper data.")
        return 2

    _log(log, "[paper] inputs found; running the partial stage driver (stage 01 only)")
    return _dispatch_stages(run_dir, log, mode="paper")


def run_full(run_dir: Path, log: list) -> int:
    _log(log, "[full] historical-scale run requested")
    missing = check_paper_inputs()
    big = []
    for n in ("ALL_1p5M_ranking_compact.csv.gz",):
        try:
            from common import paths as P
            P.locate(n)
        except Exception:
            big.append(n)
    if missing or big:
        _log(log, "")
        _log(log, "STOPPED: full mode needs the internal research assets.")
        for stage, n in missing:
            _log(log, "  missing (small):        %s (%s)" % (n, stage))
        for n in big:
            _log(log, "  missing (large/frozen): %s" % n)
        _log(log, "")
        _log(log, "These assets are intentionally outside the public code package.")
        return 2
    return _dispatch_stages(run_dir, log, mode="full")


def _dispatch_stages(run_dir: Path, log: list, mode: str) -> int:
    """Partial stage driver: stage 01 (construct-table assembly) only.

    This entry point is deliberately *not* a complete paper pipeline. It assembles the
    construct-level tables for the V1 / V2 / V3 accumulated states and writes them to
    ``<run_dir>/01_Data/``. It does not recompute features, train or score models,
    generate candidates, run the codon search, select candidates, run the grouped
    cross-validation or the prospective evaluation. Those stages are Python APIs under
    ``src/stages/``; see README.md section "Running individual stages".

    Returns 3 (PARTIAL) so a caller cannot mistake this for a completed paper run.
    """
    from stages import s01_data

    out = run_dir
    _log(log, "[%s] stage 01: data assembly" % mode)
    master = s01_data.load_master_table()
    states = {}
    for st in ("V1", "V2", "V3"):
        try:
            states[st] = s01_data.build_model_table(master, st)
        except Exception as exc:  # noqa: BLE001
            _log(log, "  %s: %s" % (st, exc))
    for st, df in states.items():
        out.joinpath("01_Data", "%s_master.csv" % st).parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out / "01_Data" / ("%s_master.csv" % st), index=False, encoding="utf-8-sig")
        _log(log, "  %s n=%d  %s" % (st, len(df), s01_data.data_summary(df)))

    _log(log, "")
    _log(log, "PARTIAL: stage 01 data assembly only. NOT EXECUTED by this entry point:")
    for code, label in (("03_02", "feature extraction (recomputation)"),
                        ("03_03", "model training"),
                        ("03_04", "consensus scoring"),
                        ("03_05", "candidate generation"),
                        ("03_06", "codon search"),
                        ("03_07", "candidate selection"),
                        ("03_08", "sequence-space analysis (Hamming / MDS)"),
                        ("03_09", "grouped cross-validation"),
                        ("03_10", "prospective evaluation")):
        _log(log, "  %s %s" % (code, label))
    _log(log, "")
    _log(log, "These stages are Python APIs in src/stages/*.py; see README.md section")
    _log(log, "'Running individual stages' for the call signatures. No paper statistic")
    _log(log, "has been computed by this run.")
    return 3


# --------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description="Result 3 public methods package")
    ap.add_argument("--mode", choices=["test", "demo", "paper", "full"], default="test")
    ap.add_argument("--run-dir", default=None)
    ap.add_argument("--data-root", default=None)
    ap.add_argument("--data-root-big", default=None)
    args = ap.parse_args()

    if args.data_root:
        os.environ["RESULT3_DATA_ROOT"] = args.data_root
    if args.data_root_big:
        os.environ["RESULT3_DATA_ROOT_BIG"] = args.data_root_big

    # Imported here, after the overrides above: config resolves its directories at import time.
    import config as cfg

    run_dir = Path(args.run_dir).resolve() if args.run_dir else (
        ROOT / "outputs" / ("%s_%s" % (args.mode, datetime.now().strftime("%Y%m%d_%H%M%S"))))
    run_dir = prepare_run_dir(run_dir)

    t0 = time.time()
    log: list = []
    _log(log, "Result 3 public methods package")
    _log(log, "mode      : %s" % args.mode)
    _log(log, "run dir   : %s" % run_dir)
    _log(log, "package   : %s" % ROOT)
    _log(log, "")

    vers = software_versions()
    (run_dir / "software_versions.json").write_text(json.dumps(vers, indent=2), encoding="utf-8")
    _log(log, "python %s | numpy %s | pandas %s | sklearn %s | catboost %s | xgboost %s"
         % (vers["python"], vers["numpy"], vers["pandas"], vers["scikit_learn"],
            vers["catboost"], vers["xgboost"]))
    _log(log, "RNAfold: %s" % (vers["rnafold"] or "NOT AVAILABLE (MFE-dependent paths will refuse to run)"))

    run_cfg = {
        "mode": args.mode,
        "run_dir": str(run_dir),
        "data_root": str(cfg.DATA_DIR),
        "data_root_big": str(cfg.DATA_DIR_BIG),
        "model_dir": str(cfg.MODEL_DIR),
        "seed": cfg.SEED,
        "n_boot": cfg.N_BOOT,
        "n_perm": cfg.N_PERM,
        "cv_folds": cfg.CV_FOLDS,
        "cv_repeats": cfg.CV_REPEATS,
        "primary_budget": cfg.PRIMARY_BUDGET,
        "strong_fc": cfg.STRONG_FC,
        "entry_scope": ("run_all.py dispatches stage 01 (data assembly) only; stages 02-10 "
                        "are Python APIs under src/stages (see README)"),
        "started_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    (run_dir / "run_config.json").write_text(json.dumps(run_cfg, indent=2), encoding="utf-8")

    if args.mode == "test":
        rc = run_tests(run_dir, log)
    elif args.mode == "demo":
        rc = run_demo(run_dir, log)
    elif args.mode == "paper":
        rc = run_paper(run_dir, log)
    else:
        rc = run_full(run_dir, log)

    dur = time.time() - t0
    _log(log, "")
    _log(log, "exit code: %d   elapsed: %.1f s" % (rc, dur))
    (run_dir / "run_log.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    (run_dir / "input_integrity.json").write_text(
        json.dumps(input_integrity(sorted(ROOT.glob("reference/*"))), indent=2), encoding="utf-8")
    return rc


if __name__ == "__main__":
    sys.exit(main())
