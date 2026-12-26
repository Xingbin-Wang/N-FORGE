#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Run public or internal tests and return non-zero on failure.

Scopes
------
public    no real design / frozen library / 177 table; safe for the public methods package.
internal  exact regression against the owner's real data; requires the reproduction-data
          packages and is not expected to run inside the public package.
all       both suites.

RNAfold-dependent public tests are reported as SKIPPED (not passed) when the executable
is absent.
"""
import argparse
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--scope", choices=["public", "internal", "all"], default="public")
    args = ap.parse_args()
    patterns = {"public": ["test_public.py"], "internal": ["test_internal_regression.py"],
                "all": ["test_public.py", "test_internal_regression.py"]}[args.scope]
    loader = unittest.defaultTestLoader
    suite = unittest.TestSuite()
    for pat in patterns:
        suite.addTests(loader.discover(str(HERE), pattern=pat))
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    print("\nScope: %s | Ran %d tests: failures=%d errors=%d skipped=%d"
          % (args.scope, result.testsRun, len(result.failures), len(result.errors),
             len(result.skipped)))
    sys.exit(0 if result.wasSuccessful() else 1)
