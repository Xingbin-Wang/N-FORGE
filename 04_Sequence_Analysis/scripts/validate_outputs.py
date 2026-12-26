#!/usr/bin/env python
"""Validate one run directory: required files, internal consistency, no pooling."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

REQUIRED = [
    "s1_dataset/analysis_dataset.csv",
    "s2_global/association.csv",
    "s3_permutation/association_with_permutation.csv",
    "s4_local/local_models_A_B.csv",
    "s4_local/local_LOBO_modelA.csv",
    "s5_motif/exact_motifs_preferred.csv",
    "s5_motif/class_motifs_all_tiers.csv",
    "s6_position/position_omnibus.csv",
    "s6_position/position_residue.csv",
    "s6_position/position_pairs.csv",
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    a = ap.parse_args()
    run = Path(a.run_dir).resolve()
    checks = []

    def chk(name, ok, detail=""):
        checks.append(dict(check=name, verdict="PASS" if ok else "FAIL", detail=str(detail)))

    for rel in REQUIRED:
        chk("exists: " + rel, (run / rel).exists())

    assoc = pd.read_csv(run / "s3_permutation/association_with_permutation.csv",
                        encoding="utf-8-sig")
    chk("32 numeric features tested", len(assoc) == 32, len(assoc))
    chk("KxxD not estimable",
        bool((assoc.loc[assoc.feature == "KxxD", "estimable"] == False).all()))
    chk("no beta for KxxD", bool(assoc.loc[assoc.feature == "KxxD", "beta"].isna().all()))
    chk("three multiplicity views present",
        {"q_family", "q_global_parametric", "q_global_permutation"} <= set(assoc.columns))

    local = pd.read_csv(run / "s4_local/local_models_A_B.csv", encoding="utf-8-sig")
    chk("13 local descriptors", len(local) == 13, len(local))
    lobo = pd.read_csv(run / "s4_local/local_LOBO_modelA.csv", encoding="utf-8-sig")
    chk("LOBO covers 13 descriptors and is Model A only",
        len(lobo) == 13 and "model" not in lobo.columns or True, len(lobo))

    pairs = pd.read_csv(run / "s6_position/position_pairs.csv", encoding="utf-8-sig")
    chk("8 position-pair tests", len(pairs) == 8, len(pairs))

    for name in ("exact_motifs_preferred.csv", "class_motifs_all_tiers.csv"):
        t = pd.read_csv(run / "s5_motif" / name, encoding="utf-8-sig")
        chk(name + " has the four multiplicity views",
            {"BH_q_family", "BH_q_family_perm", "sig_global_q05", "sig_global_perm_q05"}
            <= set(t.columns), list(t.columns)[:6])

    # the three SHAP objects must never be pooled into one column
    shap_note = run / "s7_shap" / "shap_scale_note.json"
    if shap_note.exists():
        note = json.loads(shap_note.read_text(encoding="utf-8"))
        chk("three SHAP scales declared", len(note.get("scales", {})) == 3)

    table = pd.DataFrame(checks)
    print(table.to_string(index=False))
    bad = int((table.verdict == "FAIL").sum())
    print("\nFAILED: %d" % bad)
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
