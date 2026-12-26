#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 02b — MFE regression: current RNAfold vs the frozen MFE values.

Why this exists
---------------
The historical RNAfold version was never recorded, so the 41-feature matrix cannot be
*proven* reproducible from sequence alone. This stage does the strongest available check:
it recomputes the 15-nt and 30-nt MFE for a sample of natural sequences with the RNAfold
currently installed and compares them with the values stored in the frozen feature table.

Outcomes
--------
* all values identical  -> the frozen MFE column is reproducible with the installed version;
                           record the version and the exact command line in the report;
* small differences     -> report the magnitude and the version; the frozen values remain
                           authoritative and are NOT modified;
* RNAfold unavailable   -> exit code 0 with status "RNAFOLD_UNAVAILABLE" (this is a
                           documented limitation, not a silent success).

Only a sample is folded (default 200 sequences) — the full 3,084-gene set and the two
million-candidate libraries are deliberately not recomputed.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P
from common import rnafold_utils as RF


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--seed", type=int, default=CFG.SEED)
    ap.add_argument("--rnafold", default=CFG.RNAFOLD_PATH)
    ap.add_argument("--timeout", type=int, default=10)
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("02_Features")

    env = RF.describe_environment(args.rnafold)
    print("RNAfold:", json.dumps(env, ensure_ascii=False))
    frozen = pd.read_csv(P.locate("FEATURES-GM_frozen.csv"))
    if not env["available"]:
        report = {"status": "RNAFOLD_UNAVAILABLE", "rnafold": env,
                  "note": "MFE values were NOT recomputed; the frozen table stays authoritative"}
        (out / "mfe_regression.json").write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                                encoding="utf-8")
        print("RNAfold not available -> MFE regression skipped (recorded, not silently passed)")
        return 0

    rng = np.random.default_rng(args.seed)
    n = min(args.n, len(frozen))
    idx = rng.choice(len(frozen), size=n, replace=False)
    sample = frozen.iloc[np.sort(idx)][["mRNA_30nt", "MFE_15nt", "MFE_30nt"]].copy()
    print("folding %d sampled sequences" % n)

    rows = []
    for r in sample.itertuples():
        s = str(r.mRNA_30nt).upper()
        f15 = RF.fold_window(s, 15, explicit=args.rnafold, timeout=args.timeout)
        f30 = RF.fold_window(s, 30, explicit=args.rnafold, timeout=args.timeout)
        rows.append({"mRNA_30nt": s,
                     "MFE_15nt_frozen": float(r.MFE_15nt), "MFE_15nt_now": f15.mfe,
                     "status_15": f15.status,
                     "MFE_30nt_frozen": float(r.MFE_30nt), "MFE_30nt_now": f30.mfe,
                     "status_30": f30.status})
    d = pd.DataFrame(rows)
    d["delta_15"] = d["MFE_15nt_now"] - d["MFE_15nt_frozen"]
    d["delta_30"] = d["MFE_30nt_now"] - d["MFE_30nt_frozen"]
    d.to_csv(out / "mfe_regression.csv", index=False, encoding="utf-8-sig")

    def summarise(col):
        v = d[col].dropna()
        return {"n": int(len(v)), "n_zero": int(np.sum(np.abs(v) < 1e-9)),
                "max_abs": float(np.abs(v).max()) if len(v) else None,
                "mean_abs": float(np.abs(v).mean()) if len(v) else None}

    s15, s30 = summarise("delta_15"), summarise("delta_30")
    exact = (s15["n_zero"] == s15["n"] and s30["n_zero"] == s30["n"] and
             int((d["status_15"] != RF.OK).sum()) == 0 and int((d["status_30"] != RF.OK).sum()) == 0)
    report = {"status": "EXACT_MATCH" if exact else "DIFFERENCES_FOUND",
              "rnafold": env, "n_sequences": int(n),
              "mfe_15nt": s15, "mfe_30nt": s30,
              "n_non_ok_status": {"15": int((d["status_15"] != RF.OK).sum()),
                                  "30": int((d["status_30"] != RF.OK).sum())},
              "command": "RNAfold <sequence> on stdin; MFE parsed from the 2nd stdout line",
              "policy": "frozen MFE values remain authoritative in both outcomes"}
    (out / "mfe_regression.json").write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                            encoding="utf-8")
    print("\nMFE 15nt: n=%d identical=%d max|delta|=%.4g" % (s15["n"], s15["n_zero"], s15["max_abs"]))
    print("MFE 30nt: n=%d identical=%d max|delta|=%.4g" % (s30["n"], s30["n_zero"], s30["max_abs"]))
    print("status:", report["status"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
