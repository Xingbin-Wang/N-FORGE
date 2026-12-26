# -*- coding: utf-8 -*-
"""Portable RNAfold (ViennaRNA) invocation shared by Result 3 (and Result 2 via the shared interface).

Why this module exists
----------------------
The historical pipeline called the RNAfold **command-line program** through
``subprocess`` with the sequence on stdin and parsed the minimum free energy from the
second output line. That is preserved here verbatim; only program *discovery*, error
handling and version reporting are new. No parameter, temperature, energy model or
window length is changed.

Key rule: a failure is never reported as a valid numeric MFE. The historical code
conflated "RNAfold returned MFE = 0.00" with "RNAfold was not available" in one of the
three implementations (``extract_predict_200_v2.py`` returned ``0`` on exception). This
module returns an explicit status instead; the *feature* modules keep the historical
missing-value convention (``MFE*_missing`` flags, then ``fillna(0)``) so that downstream
matrices are unchanged.

Backend
-------
CLI only. The ViennaRNA Python API is a documented alternative but is NOT implemented
here, because CLI is what the historical numbers were produced with.

Discovery order (documented in README §RNAfold)
-----------------------------------------------
1. explicit path argument
2. ``RESULT3_RNAFOLD`` environment variable
3. ``RNAFOLD_PATH`` environment variable (generic name shared with later Results)
4. ``RNAfold`` on PATH
5. a small set of standard install locations (Linux/macOS package managers, Windows
   ViennaRNA default installer directory, conda prefixes on PATH)

Nothing is hard-coded to a personal computer path.

Shared-interface version: 1.0. Imported unchanged from the Result 2 public package;
do not change the CLI call, status strings or MFE parsing without a new interface version.
Public functions intended for reuse: ``is_available``, ``version``, ``describe_environment``,
``fold_window``, ``FoldResult``. The 35-feature definition itself lives in src/stages/s02_features.py, not here.
"""
from __future__ import annotations

INTERFACE_VERSION = "1.0"
INTERFACE_CONTRACT = (
    "CLI subprocess with sequence on stdin; parse MFE from the second output line; "
    "explicit non-OK statuses; genuine MFE 0.00 is OK; no energy-model parameters changed."
)

import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

# ------------------------------------------------------------------ status codes
OK = "OK"                      # computed successfully (value may be 0.00 = no structure)
NO_EXECUTABLE = "NO_EXECUTABLE"
TIMEOUT = "TIMEOUT"
EXIT_ERROR = "EXIT_ERROR"
UNPARSEABLE = "UNPARSEABLE"
INVALID_SEQUENCE = "INVALID_SEQUENCE"
NOT_CALLED = "NOT_CALLED"

VALID_BASES = set("ACGTU")


class RnafoldUnavailable(RuntimeError):
    """Raised by feature builders when an MFE value cannot be obtained.

    A missing MFE is never silently replaced by 0: the numeric value 0.00 is a
    legitimate energy (no structure), so conflating the two would corrupt features.
    """



@dataclass(frozen=True)
class FoldResult:
    """Result of one RNAfold call."""
    status: str
    mfe: float | None = None
    sequence: str = ""
    detail: str = ""
    version: str | None = None

    @property
    def ok(self) -> bool:
        return self.status == OK

    def per_nt(self, length: int | None = None) -> float | None:
        if self.mfe is None:
            return None
        n = length if length else len(self.sequence)
        return self.mfe / n if n else None


_CACHE: dict[str, FoldResult] = {}
_VERSION_CACHE: dict[str, str | None] = {}

# RNAfold writes a PostScript structure file (rna.ps) into the *current directory* unless it is
# asked not to. Rather than change the command line (which would alter nothing energetically but
# would deviate from the historical invocation), every call runs inside one per-process scratch
# directory, so the caller's working tree stays clean.
_WORKDIR: str | None = None


def workdir() -> str:
    global _WORKDIR
    if _WORKDIR is None or not os.path.isdir(_WORKDIR):
        _WORKDIR = tempfile.mkdtemp(prefix="rnafold_call_")
    return _WORKDIR


# ------------------------------------------------------------------ discovery
def candidate_paths(explicit: str | os.PathLike | None = None) -> list[str]:
    cands: list[str] = []
    if explicit:
        cands.append(str(explicit))
    for var in ("RESULT3_RNAFOLD", "RNAFOLD_PATH"):
        v = os.environ.get(var)
        if v:
            cands.append(v)
    w = shutil.which("RNAfold")
    if w:
        cands.append(w)
    w = shutil.which("RNAfold.exe")
    if w:
        cands.append(w)
    # standard install locations (not user-specific)
    cands += [
        "/usr/bin/RNAfold",
        "/usr/local/bin/RNAfold",
        "/opt/homebrew/bin/RNAfold",
        "/opt/conda/bin/RNAfold",
        "/usr/share/ViennaRNA/bin/RNAfold",
        r"C:\Program Files (x86)\ViennaRNA Package\RNAfold.exe",
        r"C:\Program Files\ViennaRNA Package\RNAfold.exe",
    ]
    out, seen = [], set()
    for c in cands:
        if not c:
            continue
        p = str(Path(c).expanduser())
        if p not in seen and Path(p).is_file():
            seen.add(p)
            out.append(p)
    return out


def find_rnafold(explicit: str | os.PathLike | None = None) -> str | None:
    """Locate the executable.

    An *explicitly* requested binary (argument or RESULT3_RNAFOLD) must exist; if it does
    not, this returns None instead of silently falling back to a different RNAfold. Falling
    back would make a typo in the configuration look like a successful run with other
    software. Only when nothing is requested explicitly do PATH / standard locations apply.
    """
    requested = explicit or os.environ.get("RESULT3_RNAFOLD")
    if requested:
        p = Path(str(requested)).expanduser()
        return str(p) if p.is_file() else None
    c = candidate_paths(None)
    return c[0] if c else None


def is_available(explicit: str | os.PathLike | None = None) -> bool:
    return find_rnafold(explicit) is not None


def version(explicit: str | os.PathLike | None = None, timeout: int = 20) -> str | None:
    """Return the RNAfold version string, or None when it cannot be determined."""
    exe = find_rnafold(explicit)
    if exe is None:
        return None
    if exe in _VERSION_CACHE:
        return _VERSION_CACHE[exe]
    ver = None
    for flag in ("--version", "-version"):
        try:
            p = subprocess.run([exe, flag], capture_output=True, text=True, timeout=timeout)
            txt = (p.stdout or "") + (p.stderr or "")
            m = re.search(r"RNAfold\s+([0-9][0-9A-Za-z.\-]*)", txt)
            if m:
                ver = m.group(1)
                break
            if txt.strip():
                first = txt.strip().splitlines()[0][:120]
                ver = first
                break
        except (OSError, subprocess.SubprocessError):
            continue
    _VERSION_CACHE[exe] = ver
    return ver


# ------------------------------------------------------------------ sequence
def normalize_sequence(seq: str) -> str:
    """Uppercase, strip whitespace, drop a trailing newline. DNA bases kept as DNA.

    Historical behaviour: the DNA 30-nt string was passed to RNAfold unchanged (no T->U
    conversion); ViennaRNA accepts both alphabets and returns identical energies.
    """
    s = "".join(str(seq).split()).upper()
    return s


def is_valid(seq: str) -> bool:
    return bool(seq) and set(seq).issubset(VALID_BASES)


# ------------------------------------------------------------------ call
def fold(seq: str, explicit: str | os.PathLike | None = None, timeout: int = 10,
         use_cache: bool = True) -> FoldResult:
    """Compute the minimum free energy of one sequence with the historical CLI call."""
    s = normalize_sequence(seq)
    if not is_valid(s):
        return FoldResult(INVALID_SEQUENCE, None, s, "non-nucleotide characters present")

    exe = find_rnafold(explicit)
    if exe is None:
        return FoldResult(NO_EXECUTABLE, None, s,
                          "RNAfold executable not found; see README section 'RNAfold'")
    key = "%s|%s" % (exe, s)
    if use_cache and key in _CACHE:
        return _CACHE[key]

    try:
        proc = subprocess.run([exe], input=s + "\n", capture_output=True, text=True,
                              timeout=timeout, cwd=workdir())
    except subprocess.TimeoutExpired:
        res = FoldResult(TIMEOUT, None, s, "RNAfold timed out after %ds" % timeout)
        _CACHE[key] = res
        return res
    except OSError as e:
        res = FoldResult(NO_EXECUTABLE, None, s, "cannot execute RNAfold: %s" % e)
        _CACHE[key] = res
        return res

    if proc.returncode != 0:
        res = FoldResult(EXIT_ERROR, None, s,
                         "exit code %d: %s" % (proc.returncode, (proc.stderr or "").strip()[:300]))
        _CACHE[key] = res
        return res

    mfe = parse_mfe(proc.stdout or "")
    if mfe is None:
        res = FoldResult(UNPARSEABLE, None, s,
                         "no parenthesised energy on the second output line: %r"
                         % (proc.stdout or "")[:200])
    else:
        res = FoldResult(OK, mfe, s, "", version(exe))
    _CACHE[key] = res
    return res


_EQ = re.compile(r"\(\s*(-?\d+(?:\.\d+)?)\s*\)\s*$")


def parse_mfe(stdout: str) -> float | None:
    """Parse the MFE from RNAfold stdout.

    Expected shape (two lines):
        AAACCCGGGUUU
        .......(((...)))....... ( -3.40)
    """
    lines = [ln for ln in (stdout or "").strip().splitlines() if ln.strip()]
    if len(lines) < 2:
        return None
    m = _EQ.search(lines[1])
    if m:
        return float(m.group(1))
    # fall back: last parenthesised number on the energy line
    m = re.findall(r"\(\s*(-?\d+(?:\.\d+)?)\s*\)", lines[1])
    return float(m[-1]) if m else None


def fold_window(seq: str, length: int, explicit: str | os.PathLike | None = None,
                timeout: int = 10) -> FoldResult:
    """Fold ``seq[:length]`` — the historical 15-nt and 30-nt windows."""
    return fold(normalize_sequence(seq)[:length], explicit=explicit, timeout=timeout)


def clear_cache() -> None:
    _CACHE.clear()
    _VERSION_CACHE.clear()


def describe_environment(explicit: str | os.PathLike | None = None) -> dict:
    """Small JSON-friendly report used by run_all.py and the Methods sheet."""
    exe = find_rnafold(explicit)
    return {
        "available": exe is not None,
        "executable": exe,
        "version": version(explicit) if exe else None,
        "search_order": ["explicit argument", "RESULT3_RNAFOLD", "RNAFOLD_PATH",
                         "PATH (RNAfold / RNAfold.exe)", "standard install locations"],
        "notes": "CLI backend; sequence passed on stdin; DNA alphabet kept unchanged",
    }
