#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 01 — transcriptome × proteome integration and the TE_residual label.

Inputs  : GS_transcriptome.xlsx, GS_proteome.xlsx, cds_database.csv
Outputs : 01_TE/te_labels.csv, 01_TE/omics_qc_flow.csv, 01_TE/te_label_facts.json,
          01_TE/frozen_label_comparison.csv

The frozen 111-GM.csv / GM_cleaned_frozen.xlsx are compared against, never modified.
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
from omics import omics_te


def main() -> int:
    CFG.ensure_run_dirs()
    out = CFG.stage_dir("01_TE")

    t = pd.read_excel(P.locate("GS_transcriptome.xlsx"))
    p = pd.read_excel(P.locate("GS_proteome.xlsx"))
    cds = pd.read_csv(P.locate("cds_database.csv"))
    print("transcriptome %s | proteome %s | CDS %s" % (t.shape, p.shape, cds.shape))

    labels, flow, info = omics_te.compute_te_labels(t, p, cds)
    print("\nfiltering chain:")
    print(flow.to_string(index=False))

    labels.to_csv(out / "te_labels.csv", index=False, encoding="utf-8-sig")
    flow.to_csv(out / "omics_qc_flow.csv", index=False, encoding="utf-8-sig")

    facts = omics_te.label_relationship(labels)
    facts.update(info)
    facts["rna_30nt_equals_cds_first30"] = bool(
        labels["mRNA_30nt"].str.len().eq(30).all())
    (out / "te_label_facts.json").write_text(
        json.dumps(facts, ensure_ascii=False, indent=2), encoding="utf-8")
    print("\nlabel facts: n=%d  OLS %s=%.6g, intercept=%.6g, R2=%.6g" %
          (info["n_final"], "slope", info["ols_slope"], info["ols_intercept"], info["ols_r2"]))
    print("Spearman(TE_GM, TE_residual)=%.6f   decile changed=%.2f%%" %
          (facts["spearman_TE_GM_vs_TE_residual"], facts["pct_decile_changed"]))

    # ---- comparison with the frozen label tables (read-only)
    rows = []
    try:
        g = pd.read_excel(P.locate("GM_cleaned_frozen.xlsx"))
        g["GENEID"] = g["GENEID"].astype(str).str.replace("^ncbi_", "", regex=True)
        m = labels.merge(g, on="GENEID", suffixes=("_now", "_frozen"), how="inner")
        for c in ("TE_GM", "TE_residual"):
            d = (m[c + "_now"] - m[c + "_frozen"]).abs()
            rows.append({"comparison": "%s vs frozen GM_cleaned" % c, "n": len(m),
                         "max_abs_delta": float(d.max())})
    except Exception as e:  # noqa: BLE001
        rows.append({"comparison": "GM_cleaned_frozen.xlsx", "n": 0, "max_abs_delta": None,
                     "error": str(e)})
    try:
        f = pd.read_csv(P.locate("111-GM.csv"))
        f["GENEID"] = f["GENEID"].astype(str).str.replace("^ncbi_", "", regex=True)
        m2 = labels.merge(f[["GENEID", "TE_residual", "mRNA_30nt"]], on="GENEID",
                          suffixes=("_now", "_frozen"), how="inner")
        d = (m2["TE_residual_now"] - m2["TE_residual_frozen"]).abs()
        same_seq = (m2["mRNA_30nt_now"] == m2["mRNA_30nt_frozen"]).sum()
        rows.append({"comparison": "TE_residual vs 111-GM.csv", "n": len(m2),
                     "max_abs_delta": float(d.max())})
        rows.append({"comparison": "mRNA_30nt exact string match vs 111-GM.csv",
                     "n": len(m2), "max_abs_delta": None, "n_identical": int(same_seq)})
    except Exception as e:  # noqa: BLE001
        rows.append({"comparison": "111-GM.csv", "n": 0, "max_abs_delta": None, "error": str(e)})

    cmp_df = pd.DataFrame(rows)
    cmp_df.to_csv(out / "frozen_label_comparison.csv", index=False, encoding="utf-8-sig")
    print("\nvs frozen:")
    print(cmp_df.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
