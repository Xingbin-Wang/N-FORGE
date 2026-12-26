#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stand-in for the RNAfold CLI, used only by the test-suite.

It reproduces the *interface* (sequence on stdin, dot-bracket + energy on the second line,
a version string for --version) so that ``rnafold_utils`` can be tested end-to-end on a
machine without ViennaRNA. It is NOT a folding algorithm and must never be used for real
energies.

Behaviour is selected with FAKE_RNAFOLD_MODE:
  ok       (default) energy = -1.0 * number of C    -> deterministic and hand-checkable
  zero     energy = 0.00                             -> genuine "no structure" case
  garbage  no parenthesised number                   -> UNPARSEABLE
  error    exit code 3                               -> EXIT_ERROR
  slow     sleeps 5 s                                -> TIMEOUT
"""
import os
import sys
import time

MODE = os.environ.get("FAKE_RNAFOLD_MODE", "ok")

if any(a in ("--version", "-version") for a in sys.argv[1:]):
    print("RNAfold 9.9.9-fake")
    sys.exit(0)

raw = sys.stdin.read() or ""
parts = raw.strip().split()
seq = parts[0] if parts else ""
if not seq:
    sys.exit(1)

if MODE == "error":
    sys.stderr.write("simulated failure\n")
    sys.exit(3)
if MODE == "slow":
    time.sleep(5)

if MODE == "garbage":
    print(seq)
    print("." * len(seq))
    sys.exit(0)

energy = 0.0 if MODE == "zero" else -1.0 * seq.count("C")
print(seq)
print("%s (%5.2f)" % ("." * len(seq), energy))
