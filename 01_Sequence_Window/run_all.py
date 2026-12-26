#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Unified entry point for the Result 1 computational pipeline.

Usage
-----
python run_all.py                      # full paper reproduction (5,000 bootstrap iterations)
python run_all.py --core-only          # skip bootstrap / sensitivity / supplementary tables
python run_all.py --bootstrap 200      # faster exploratory run (NOT the paper value)
python run_all.py --input path/to.faa  # custom proteome (proteome stages only)
python run_all.py --output my_run      # explicit output directory
python run_all.py --validate           # compare outputs with expected_results/ (default on)

Design rules
------------
* Every stage runs with the same interpreter (sys.executable) and the same run directory.
* The first failing stage stops the pipeline and returns a non-zero exit code.
* Outputs are isolated per run; an existing non-empty output directory is refused.
* data/ and expected_results/ are never written to.
* Inputs are hashed before and after the run to prove they were not modified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

PKG = Path(__file__).resolve().parent
SRC = PKG / "src"
DATA = PKG / "data"
EXPECTED = PKG / "expected_results"
DEFAULT_FASTA = DATA / "genome_proteins.faa"

CORE_STAGES = [
    "01_load_and_qc.py",
    "02_frequency.py",
    "03_enrichment.py",
    "04_tv_distance.py",
]
BOOT_STAGES = ["05_bootstrap.py", "06_sensitivity.py"]
TABLE_STAGES = ["07_supplementary_tables.py"]
DESIGN_STAGES = ["letter_combination_py3.py"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def software_versions() -> dict:
    import numpy
    import openpyxl
    import pandas
    return {
        "python": sys.version.split()[0],
        "executable": sys.executable,
        "platform": platform.platform(),
        "numpy": numpy.__version__,
        "pandas": pandas.__version__,
        "openpyxl": openpyxl.__version__,
    }


def prepare_output(out: Path) -> None:
    if out.exists():
        if any(out.iterdir()):
            raise SystemExit(
                "REFUSED: output directory is not empty: %s\n"
                "Each run must write to a fresh directory (output isolation)." % out
            )
    out.mkdir(parents=True, exist_ok=True)


def run_stage(script: str, env: dict, log) -> None:
    path = SRC / script
    if not path.is_file():
        raise SystemExit("MISSING STAGE: %s" % path)
    log.write("\n$ %s %s\n" % (sys.executable, path))
    log.flush()
    proc = subprocess.run([sys.executable, str(path)], env=env,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    if proc.stdout:
        log.write(proc.stdout)
    if proc.stderr:
        log.write("[stderr]\n" + proc.stderr)
    log.flush()
    if proc.returncode != 0:
        raise SystemExit("STAGE FAILED (%s), exit code %d\n%s" % (script, proc.returncode, proc.stderr[-2000:]))


def load_json(p: Path):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def validate(run_dir: Path, core_only: bool) -> dict:
    """Compare computed results with the frozen baseline in expected_results/."""
    import csv
    import numpy as np

    checks = []

    def add(name, expected, actual, tol=0.0):
        if isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
            ok = abs(expected - actual) <= tol
            diff = abs(expected - actual)
        else:
            ok = expected == actual
            diff = None
        checks.append({"check": name, "expected": expected, "actual": actual,
                       "abs_diff": diff, "tolerance": tol, "status": "PASS" if ok else "FAIL"})

    exp_qc = load_json(EXPECTED / "proteome_qc.json")
    got_qc = load_json(run_dir / "_cache" / "qc.json")
    add("N_raw", exp_qc["N_raw"], got_qc["n_raw"])
    add("N_primary", exp_qc["N_primary"], got_qc["n_primary"])
    add("N_excluded", exp_qc["N_excluded"], len(got_qc.get("excluded", [])))
    add("P1_all_M", exp_qc["P1_all_M"], 1 if got_qc["n_startM"] == got_qc["n_raw"] else 0)

    zf = np.load(run_dir / "_cache" / "freq.npz")
    add("background_standard_residues", exp_qc["background_standard_residues"], int(zf["bg_count"].sum()))

    # background frequencies
    with open(EXPECTED / "background_frequencies.csv", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            i = "ACDEFGHIKLMNPQRSTVWY".index(row["Amino_Acid"])
            add("bg_freq_" + row["Amino_Acid"], float(row["Frequency"]), float(zf["bg_freq"][i]), 1e-9)

    # positional TV
    zt = np.load(run_dir / "_cache" / "tv.npz")
    with open(EXPECTED / "positional_TV.csv", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            p = int(row["Position"])
            add("TV_P%d" % p, float(row["TV_fraction"]), float(zt["tv"][p - 1]), 1e-9)

    # block means
    with open(EXPECTED / "TV_block_means.csv", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            a, b = [int(x) for x in row["Positions_Used"].replace("P", "").split("-")]
            add("block_" + row["Positions_Used"], float(row["Mean_TV_percent"]),
                float(zt["tv"][a - 1:b].mean() * 100), 1e-6)

    # log2 max
    ze = np.load(run_dir / "_cache" / "enrich.npz")
    mx = float(np.nanmax(np.abs(ze["log2"][1:10, :])))
    add("max_abs_log2_P2_P10", exp_qc["max_abs_log2"], mx, 1e-6)
    add("zero_log2_cells", exp_qc["zero_log2_cells"], int(np.isnan(ze["log2"]).sum()))

    if not core_only:
        Z = np.load(run_dir / "_cache" / "boot.npz", allow_pickle=True)
        gkeys = [str(k) for k in Z["gkeys"]]
        bm = Z["boot_means"]
        with open(EXPECTED / "bootstrap_contrasts.csv", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                ja, jb = gkeys.index(row["Group_A"]), gkeys.index(row["Group_B"])
                d = bm[:, ja].astype(float) - bm[:, jb].astype(float)
                lo, hi = np.percentile(d, [2.5, 97.5])
                add("boot_CI_low_" + row["Group_A"] + "_vs_" + row["Group_B"], float(row["CI95_lower"]), float(lo), 1e-6)
                add("boot_CI_high_" + row["Group_A"] + "_vs_" + row["Group_B"], float(row["CI95_upper"]), float(hi), 1e-6)

        jsn = load_json(run_dir / "_cache" / "sens_summary.json")
        exp_s = load_json(EXPECTED / "sensitivity.json")
        add("sens_verdict", exp_s["verdict"], jsn["verdict"])
        add("js_spearman", exp_s["spearman_JS_vs_TV"], jsn["spearman_JS_vs_TV"], 1e-4)

        tp = load_json(run_dir / "09_Tetrapeptide" / "Tetrapeptide_Key_Results.json")
        exp_tp = load_json(EXPECTED / "tetrapeptide_key.json")
        add("tetrapeptide_combinations", exp_tp["n_combinations"], tp["n_combinations"])
        add("tetrapeptide_unique", exp_tp["n_unique"], tp["n_unique"])
        add("SSLS_score", exp_tp["ssls_score"], tp["key_candidates"][0]["Total_score"], 1e-9)
        add("SSLS_rank", exp_tp["ssls_rank"], tp["key_candidates"][0]["Rank"])

    failed = [c for c in checks if c["status"] == "FAIL"]
    return {"total_checks": len(checks), "passed": len(checks) - len(failed),
            "failed": len(failed), "checks": checks,
            "status": "PASS" if not failed else "FAIL"}


def main() -> int:
    ap = argparse.ArgumentParser(description="Result 1 computational pipeline")
    ap.add_argument("--input", type=str, default=str(DEFAULT_FASTA))
    ap.add_argument("--output", type=str, default=None)
    ap.add_argument("--core-only", action="store_true")
    ap.add_argument("--bootstrap", type=int, default=None, help="bootstrap iterations (default 5000)")
    ap.add_argument("--seed", type=int, default=None, help="primary bootstrap seed (default 20260920)")
    ap.add_argument("--validate", dest="validate", action="store_true", default=True)
    ap.add_argument("--no-validate", dest="validate", action="store_false")
    args = ap.parse_args()

    inp = Path(args.input).expanduser().resolve()
    if not inp.is_file():
        print("ERROR: input FASTA not found:", inp)
        return 2

    default_input = inp == DEFAULT_FASTA.resolve()
    run_dir = Path(args.output).expanduser().resolve() if args.output else \
        PKG / "outputs" / ("run_" + datetime.now().strftime("%Y%m%d_%H%M%S"))
    try:
        prepare_output(run_dir)
    except SystemExit as e:
        print(e)
        return 2

    if args.bootstrap is not None:
        n_boot = args.bootstrap
    else:
        n_boot = 5000
    seed = args.seed if args.seed is not None else 20260920

    env = dict(os.environ)
    env["RESULT1_RUN_DIR"] = str(run_dir)
    env["RESULT1_INPUT"] = str(inp)
    env["RESULT1_N_BOOT"] = str(n_boot)
    env["RESULT1_SEED"] = str(seed)
    env.setdefault("RESULT1_SEED_SENS", "20260921")
    env["PYTHONIOENCODING"] = "utf-8"

    cfg = {
        "started": datetime.now().isoformat(timespec="seconds"),
        "input_fasta": str(inp),
        "input_is_default_gs115": default_input,
        "input_sha256_before": sha256(inp),
        "output_dir": str(run_dir),
        "core_only": bool(args.core_only),
        "bootstrap_iterations": n_boot,
        "seed_primary": seed,
        "seed_sensitivity": int(env["RESULT1_SEED_SENS"]),
        "paper_reproduction_mode": bool(default_input and n_boot == 5000 and seed == 20260920 and not args.core_only),
        "software": software_versions(),
    }
    (run_dir / "run_config.json").write_text(json.dumps(cfg, ensure_ascii=False, indent=2), encoding="utf-8")
    (run_dir / "software_versions.json").write_text(json.dumps(cfg["software"], ensure_ascii=False, indent=2), encoding="utf-8")

    stages = list(CORE_STAGES)
    if not args.core_only:
        stages += BOOT_STAGES + TABLE_STAGES
        if default_input:
            stages += DESIGN_STAGES
        else:
            print("NOTE: custom input detected -> tetrapeptide design stages are skipped,")
            print("      because the historical frequency table is GS115-specific.")

    log_path = run_dir / "run_log.txt"
    try:
        with open(log_path, "w", encoding="utf-8") as log:
            log.write("Result 1 pipeline\nstarted: %s\ninput: %s\noutput: %s\niterations: %d\nseed: %d\n"
                      % (cfg["started"], inp, run_dir, n_boot, seed))
            for s in stages:
                print("[run]", s)
                run_stage(s, env, log)
            log.write("\nALL STAGES COMPLETED\n")
    except SystemExit as e:
        print(e)
        with open(log_path, "a", encoding="utf-8") as log:
            log.write("\nFAILED: %s\n" % e)
        return 1

    sha_after = sha256(inp)
    input_ok = sha_after == cfg["input_sha256_before"]
    (run_dir / "input_integrity.json").write_text(json.dumps({
        "input": str(inp), "sha256_before": cfg["input_sha256_before"],
        "sha256_after": sha_after, "unchanged": input_ok}, indent=2), encoding="utf-8")
    if not input_ok:
        print("ERROR: input file changed during the run")
        return 1

    report = {"input_integrity": "PASS"}
    if args.validate and default_input:
        v = validate(run_dir, args.core_only)
        report["validation"] = v
        (run_dir / "validation_report.json").write_text(json.dumps(v, indent=2), encoding="utf-8")
        print("VALIDATION: %d/%d passed" % (v["passed"], v["total_checks"]))
        if v["failed"]:
            for c in v["checks"]:
                if c["status"] == "FAIL":
                    print("  FAIL", c["check"], "expected", c["expected"], "got", c["actual"])
            return 1
    elif args.validate and not default_input:
        report["validation"] = "SKIPPED (custom input; frozen baseline is GS115-specific)"
        (run_dir / "validation_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")

    (run_dir / "run_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("\nDONE. Output:", run_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
