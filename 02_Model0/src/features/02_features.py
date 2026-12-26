#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 02 — the 41 Model-0 features for the natural training sequences.

Two modes
---------
frozen (default) : the four MFE features are taken from FEATURES-GM_frozen.csv (join on the
                   30-nt sequence) and the other 37 features are *recomputed* from the
                   sequence. Requires no ViennaRNA. This is the mode used for paper
                   reproduction, because the historical RNAfold version is unknown.
rnafold          : all 41 features are recomputed, calling RNAfold for the MFE features.
                   Requires ViennaRNA; see README section 'RNAfold'.

Both modes verify the result against the frozen feature table and write a per-feature
maximum absolute difference.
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
from features import features_model0 as F


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["frozen", "rnafold"], default="frozen")
    ap.add_argument("--rnafold", default=CFG.RNAFOLD_PATH)
    ap.add_argument("--limit", type=int, default=None, help="only the first N rows (smoke test)")
    args = ap.parse_args()

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("02_Features")

    seqs = pd.read_csv(P.locate("111-GM.csv"))
    seqs["GENEID"] = seqs["GENEID"].astype(str).str.replace("^ncbi_", "", regex=True)
    if args.limit:
        seqs = seqs.head(args.limit)
    frozen = pd.read_csv(P.locate("FEATURES-GM_frozen.csv"))
    codon_dict, thr = F.build_codon_dict(P.locate("pichia_codon_usage.xlsx"))

    print("sequences: %d | codon threshold (q25) = %.6f" % (len(seqs), thr))
    env = RF.describe_environment(args.rnafold)
    print("RNAfold: %s" % json.dumps(env, ensure_ascii=False))

    if args.mode == "rnafold" and not env["available"]:
        print("ERROR: --mode rnafold requested but RNAfold is not available.")
        print("       Install ViennaRNA or run without --mode (frozen MFE).")
        return 2

    feats = F.compute_features(
        seqs, "mRNA_30nt", codon_dict, thr,
        rnafold=(args.mode == "rnafold"),
        rnafold_path=args.rnafold,
        frozen_mfe=frozen.rename(columns={"mRNA_30nt": "mRNA_30nt"})
        if args.mode == "frozen" else None,
    )
    merged = pd.concat([seqs[["GENEID", "TE_residual", "mRNA_30nt"]], feats], axis=1)
    merged.to_csv(out / "features_gm.csv", index=False, encoding="utf-8-sig")

    # ---- verify against the frozen feature matrix
    fz = frozen.copy()
    fz["_k"] = fz["mRNA_30nt"].astype(str).str.upper()
    now = merged.copy()
    now["_k"] = now["mRNA_30nt"].astype(str).str.upper()
    m = now.merge(fz, on="_k", suffixes=("_now", "_frozen"))
    rows = []
    for c in F.FEATURE_ORDER:
        a = pd.to_numeric(m[c + "_now"], errors="coerce").values
        b = pd.to_numeric(m[c + "_frozen"], errors="coerce").values
        ok = np.isclose(a, b, rtol=0, atol=1e-9, equal_nan=True)
        rows.append({"feature": c, "n": len(m), "n_identical": int(ok.sum()),
                     "max_abs_diff": float(np.nanmax(np.abs(a - b))) if len(m) else None})
    chk = pd.DataFrame(rows)
    chk.to_csv(out / "feature_vs_frozen.csv", index=False, encoding="utf-8-sig")

    mode_info = {"mode": args.mode, "rnafold": env,
                 "mfe_source": feats.attrs.get("mfe_source"),
                 "n_sequences": int(len(merged)),
                 "features_all_identical": bool((chk.n_identical == chk.n).all()),
                 "max_abs_diff_over_all_features": float(chk.max_abs_diff.max())}
    (out / "feature_mode.json").write_text(json.dumps(mode_info, ensure_ascii=False, indent=2),
                                           encoding="utf-8")

    print("\nfeature check vs frozen table: %d/%d features identical on %d sequences"
          % (int((chk.n_identical == chk.n).sum()), len(chk), len(m)))
    bad = chk[chk.n_identical != chk.n]
    if len(bad):
        print(bad.to_string(index=False))
        if args.mode == "frozen":
            print("NOTE: differences in frozen mode would indicate a change in the 37 "
                  "non-RNA features; investigate before proceeding.")
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
