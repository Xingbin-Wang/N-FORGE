#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Test runner. Returns non-zero on any failure.

Usage
-----
    python tests/run_tests.py [--run-dir DIR] [--pattern test_public]

Only the public suite is registered here. Internal numerical-regression tests that need
the real research assets live in the review package and are executed separately with an
explicit data root; they are never part of the public run.
"""
from __future__ import annotations

import argparse
import json
import sys
import unittest
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(HERE))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", default=None)
    ap.add_argument("--pattern", default="test_public")
    args = ap.parse_args()

    loader = unittest.TestLoader()
    try:
        suite = loader.loadTestsFromName(args.pattern)
    except Exception as exc:  # noqa: BLE001
        print("FATAL: cannot load test module %r: %s" % (args.pattern, exc))
        return 3

    runner = unittest.TextTestRunner(verbosity=2)
    result = runner.run(suite)

    summary = {
        "pattern": args.pattern,
        "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "tests_run": result.testsRun,
        "failures": len(result.failures),
        "errors": len(result.errors),
        "skipped": len(result.skipped),
        "passed": result.wasSuccessful(),
    }
    print(json.dumps(summary, indent=2))
    if args.run_dir:
        out = Path(args.run_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "test_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())
