# -*- coding: utf-8 -*-
"""S1 — build and validate the canonical analysis dataset."""
from __future__ import annotations

import pandas as pd

from common import paths, validation
from common.stats import informative_blocks

FEATURES = [
    "MFE_15nt", "MFE_30nt", "GC_15", "GC_30", "M_cleavage",
    "pos1_category", "pos1_charge", "pos1_hydro", "pos1_polarity",
    "pos2_category", "pos2_charge", "pos2_hydro", "pos2_polarity",
    "pos3_category", "pos3_charge", "pos3_hydro", "pos3_polarity",
    "seg5_7_total_charge", "seg5_7_mean_hydro", "seg5_7_polarity_ratio",
    "seg8_10_total_charge", "seg8_10_mean_hydro", "seg8_10_polarity_ratio",
    "global_total_charge", "global_mean_hydro", "global_polarity_ratio",
    "KR_rich", "DE_rich", "KxxD", "P_rich", "Hydro_stretch",
    "mean_codon_freq", "min_codon_freq", "low_freq_ratio_q25", "std_codon_freq",
]
CAT = ["pos1_category", "pos2_category", "pos3_category"]
CONT = [f for f in FEATURES if f not in CAT]


def build(round_paths, feature_matrix, groups, order_from=None):
    frames = []
    for rnd, p in round_paths.items():
        d = pd.read_csv(p, encoding="utf-8-sig").rename(
            columns={"peptide": "peptide_10aa", "DNA": "mRNA_30nt",
                     "design_type_or_library": "design_type"})
        d["round"] = rnd
        d["__source_file"] = p.name
        frames.append(d)
    r = pd.concat(frames, ignore_index=True)
    fm = pd.read_csv(feature_matrix, encoding="utf-8-sig")[FEATURES]
    if order_from is not None:
        om = pd.read_csv(order_from, encoding="utf-8-sig")
        order = list(om["construct_id"].astype(str))
        r["construct_id"] = r["construct_id"].astype(str)
        if set(order) != set(r["construct_id"]):
            raise ValueError("construct_id sets differ between round tables and master")
        r = r.set_index("construct_id").loc[order].reset_index()
        chk = om.set_index("construct_id").loc[order]
        if not (r["peptide_10aa"].values == chk["peptide_10aa"].values).all():
            raise ValueError("peptide mismatch vs frozen master")
        if not np_allclose(r["Mean_FC"].values, chk["Mean_FC"].values):
            raise ValueError("Mean_FC mismatch vs frozen master")
    if len(r) != len(fm):
        raise ValueError("feature matrix rows (%d) != master rows (%d)" % (len(fm), len(r)))
    r = pd.concat([r.reset_index(drop=True), fm.reset_index(drop=True)], axis=1)
    g = pd.read_csv(groups, encoding="utf-8-sig")
    g["construct_id"] = g["construct_id"].astype(str)
    r = r.merge(g[["construct_id", "group_id"]].rename(
        columns={"group_id": "seq_aware_group"}), on="construct_id", how="left",
        validate="one_to_one")

    def block(row):
        cid = str(row["construct_id"])
        if row["round"] == "Round1":
            return "R1_DIY" if cid.upper().startswith("DIY") else "R1_" + cid[0].upper()
        return ("R2_" if row["round"] == "Round2" else "R3_") + str(row["design_type"])

    r["selection_block_fine"] = r.apply(block, axis=1)
    return r


def np_allclose(a, b, atol=1e-9):
    import numpy as np
    return np.allclose(a, b, atol=atol)


def run(cfg, out_dir, expect_n=None, strict=True):
    # the round label must be the canonical "Round1/2/3", not the config key
    keymap = {"Round1": "round1", "Round2": "round2", "Round3": "round3"}
    rp = {rnd: paths.locate(cfg["inputs"][key]) for rnd, key in keymap.items()}
    fm = paths.locate(cfg["inputs"]["feature_matrix"])
    gr = paths.locate(cfg["inputs"]["groups"])
    of = paths.locate(cfg["inputs"]["master_order"], required=False)
    m = build(rp, fm, gr, order_from=of if of.exists() else None)
    checks = validation.check_master(m, FEATURES, expect_n=expect_n, strict=strict)
    m.to_csv(out_dir / "analysis_dataset.csv", index=False, encoding="utf-8-sig")
    checks.to_csv(out_dir / "data_validation_checks.csv", index=False, encoding="utf-8-sig")
    universe = []
    for f in FEATURES:
        if f in CAT:
            universe.append(dict(Feature=f, Is_Numeric="NO", In_32="NO",
                                 Estimable="NO", In_Global_BH="NO",
                                 Reason="nominal categorical"))
            continue
        info, dead, _ = informative_blocks(m, f, "selection_block_fine")
        est = len(info) >= 2
        universe.append(dict(Feature=f, Is_Numeric="YES", In_32="YES",
                             Estimable="YES" if est else "NO",
                             In_Global_BH="YES" if est else "NO",
                             Blocks_Informative=len(info), Blocks_Excluded=len(dead),
                             Reason="estimable" if est else "informative_blocks<2"))
    pd.DataFrame(universe).to_csv(out_dir / "feature_testing_universe.csv",
                                  index=False, encoding="utf-8-sig")
    return m, checks


if __name__ == "__main__":
    import argparse, sys, os
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from r4config import load_config, make_run_dir
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    from pathlib import Path
    run(load_config(), Path(a.out))
