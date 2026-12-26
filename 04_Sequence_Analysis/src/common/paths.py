# -*- coding: utf-8 -*-
"""Logical-name resolution for inputs (see README 'Path and data roots')."""
from __future__ import annotations

from pathlib import Path

from r4config import data_root


def locate(filename: str, required: bool = True) -> Path:
    root = data_root()
    p = root / filename
    if p.exists():
        return p
    if required:
        searched = [str(root)]
        raise FileNotFoundError(
            "input not found: %s\nsearched: %s\n"
            "RESULT4_DATA_ROOT should point at the directory holding this file."
            % (filename, ", ".join(searched)))
    return p


def reference(name: str) -> Path:
    from r4config import REFERENCE_DIR
    p = REFERENCE_DIR / name
    if not p.exists():
        raise FileNotFoundError("reference file missing: %s" % p)
    return p
