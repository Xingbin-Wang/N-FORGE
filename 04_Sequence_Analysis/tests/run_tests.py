#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Test runner for the four test classes.

  unit             pure functions, no data
  data_contract    schema / translation / validation behaviour
  integration      full s1-s6 pipeline on synthetic data
  regression       anchor comparison against the frozen results (needs data)

A class that cannot run is reported as SKIPPED; it is never reported as PASS.
"""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
sys.path.insert(0, str(PKG / "src"))
sys.path.insert(0, str(HERE))


def main() -> int:
    loader = unittest.TestLoader()
    suite = loader.discover(str(HERE), pattern="test_*.py", top_level_dir=str(HERE))
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    print("\nTOTAL run=%d failures=%d errors=%d skipped=%d"
          % (result.testsRun, len(result.failures), len(result.errors),
             len(result.skipped)))
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())
