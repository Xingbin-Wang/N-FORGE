# -*- coding: utf-8 -*-
"""Input-file resolution and integrity helpers.

Every input is addressed by a *logical name* (e.g. ``"round1_200_designs_with_pred.csv"``).
`locate()` searches the small-data root, then the large-data root, then — for tests only —
an explicit extra directory. Nothing here depends on a user name, a drive letter or the
current working directory.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Iterable

import config as CFG


class MissingInput(RuntimeError):
    """Raised when a required input file cannot be found in any declared data root."""


def search_roots(extra: Iterable[Path] | None = None) -> list[Path]:
    roots = [CFG.DATA_DIR, CFG.DATA_DIR_BIG]
    if extra:
        roots.extend(Path(p) for p in extra)
    return roots


def locate(name: str, extra: Iterable[Path] | None = None, required: bool = True) -> Path | None:
    """Return the first existing path for a logical input name.

    Raises MissingInput (with the searched roots and the environment variables that
    control them) instead of silently proceeding with a missing file.
    """
    for root in search_roots(extra):
        p = root / name
        if p.is_file():
            return p
    if not required:
        return None
    roots = "\n".join("  - %s" % r for r in search_roots(extra))
    raise MissingInput(
        "Required input not found: %s\nSearched:\n%s\n"
        "Set RESULT2_DATA_ROOT (small inputs) and/or RESULT2_DATA_ROOT_BIG "
        "(frozen million-candidate libraries) to the directories that contain it, "
        "or pass --data-root / --data-root-big on the command line." % (name, roots)
    )


def locate_model(name: str) -> Path:
    p = CFG.MODEL_DIR / name
    if not p.is_file():
        raise MissingInput(
            "Frozen model not found: %s\nExpected in RESULT2_MODEL_DIR=%s\n"
            "The four frozen artifacts are distributed with the code package." % (name, CFG.MODEL_DIR)
        )
    return p


def sha256(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def require_output_isolation(target: Path, what: str = "output") -> Path:
    """Refuse to write into an existing non-empty directory."""
    if target.exists() and any(target.iterdir()):
        raise SystemExit(
            "REFUSED: %s directory is not empty: %s\n"
            "Each run writes to a fresh directory so frozen inputs and earlier results "
            "are never overwritten." % (what, target)
        )
    target.mkdir(parents=True, exist_ok=True)
    return target
