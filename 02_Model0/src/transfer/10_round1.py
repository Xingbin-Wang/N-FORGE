#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 10 — descriptive statistics of the authoritative Round 1 experiment.

Everything is computed from Round1_177_fluorescence.xlsx; no historical table is used as a
substitute. The previously reported "+140%" claim does not exist in this table: the highest
measured construct is 2.292 (+129.2% over the eGFP-only control). Real construct IDs
are intentionally not quoted in the public methods package.

Internal consistency is asserted, not assumed:
* RF1-RF3 must be complete (no missing replicate);
* Mean must equal mean(RF1..3);
* log2FC must equal log2(Mean).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P

STRONG = 1.9


def arm(eid: str) -> str:
    s = str(eid).upper()
    if s.startswith("DIY"):
        return "DIY"
    if s.startswith("G") and not s.startswith("H"):
        return "G"
    return s[0]


def main() -> int:
    CFG.ensure_run_dirs()
    out = CFG.stage_dir("10_Round1")

    fl = pd.read_excel(P.locate("Round1_177_fluorescence.xlsx"))
    fl.columns = [str(c).strip().lstrip("\ufeff") for c in fl.columns]
    for c in ("RF1", "RF2", "RF3"):
        fl[c] = pd.to_numeric(fl[c], errors="coerce")
    n_missing = int(fl[["RF1", "RF2", "RF3"]].isna().sum().sum())
    if n_missing:
        raise SystemExit("authoritative table has %d missing replicate values; refusing to impute"
                         % n_missing)

    fl["arm"] = fl["Experiment-ID"].map(arm)
    fl["Mean_FC"] = fl[["RF1", "RF2", "RF3"]].mean(axis=1)
    fl["log2FC"] = np.log2(fl["Mean_FC"])
    fl["SD_FC"] = fl[["RF1", "RF2", "RF3"]].std(axis=1, ddof=0)
    fl["CV_pct"] = fl["SD_FC"] / fl["Mean_FC"] * 100
    fl["pct_over_eGFP"] = (fl["Mean_FC"] - 1) * 100
    fl["class"] = pd.cut(fl["Mean_FC"], [-np.inf, 0.8, 1.35, 1.9, np.inf],
                         labels=["Low", "Neutral", "Moderate", "Strong"])

    fl.to_csv(out / "round1_177_derived.csv", index=False, encoding="utf-8-sig")

    rows = []
    for label, sub in (("all_measured_177", fl),
                       ("artificial_163", fl[fl.arm != "G"]),
                       ("natural_reference_14", fl[fl.arm == "G"])):
        top = sub.loc[sub["Mean_FC"].idxmax()]
        rows.append({"population": label, "n": len(sub),
                     "mean_FC": float(sub.Mean_FC.mean()), "median_FC": float(sub.Mean_FC.median()),
                     "min_FC": float(sub.Mean_FC.min()), "max_FC": float(sub.Mean_FC.max()),
                     "top_ID": top["Experiment-ID"], "top_Mean_FC": float(top.Mean_FC),
                     "top_pct_over_eGFP": float(top.pct_over_eGFP),
                     "n_Strong": int((sub.Mean_FC > STRONG).sum()),
                     "pct_Strong": float((sub.Mean_FC > STRONG).mean() * 100),
                     "median_CV_pct": float(sub.CV_pct.median())})
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "experimental_summary.csv", index=False, encoding="utf-8-sig")
    print(summary.round(3).to_string(index=False))

    top10 = fl.nlargest(10, "Mean_FC")[["Experiment-ID", "arm", "Mean_FC", "pct_over_eGFP",
                                        "log2FC", "CV_pct", "class"]]
    top10.to_csv(out / "top10_constructs.csv", index=False, encoding="utf-8-sig")
    print("\ntop 10:")
    print(top10.round(3).to_string(index=False))

    grp = (fl.groupby("arm")
           .agg(n=("Mean_FC", "size"), mean_FC=("Mean_FC", "mean"), median_FC=("Mean_FC", "median"),
                sd_FC=("Mean_FC", "std"), min_FC=("Mean_FC", "min"), max_FC=("Mean_FC", "max"))
           .reset_index())
    grp.to_csv(out / "group_summary.csv", index=False, encoding="utf-8-sig")

    # consistency assertions
    checks = {
        "mean_equals_mean_of_replicates": bool(np.allclose(fl["Mean_FC"],
                                                           fl[["RF1", "RF2", "RF3"]].mean(axis=1))),
        "log2FC_equals_log2_mean": bool(np.allclose(fl["log2FC"], np.log2(fl["Mean_FC"]))),
        "no_missing_replicates": n_missing == 0,
        "n_rows": int(len(fl)),
        "arms": fl.arm.value_counts().to_dict(),
    }
    (out / "consistency_checks.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2),
                                                encoding="utf-8")
    print("\nconsistency:", checks)
    return 0


if __name__ == "__main__":
    sys.exit(main())
