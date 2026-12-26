# -*- coding: utf-8 -*-
"""Generate a NON-SENSITIVE synthetic dataset with the same schema as the real one.

Fixed seed. Sequences are random draws from a uniform residue alphabet; no real
design sequence, construct ID or phenotype is used or derivable from this file.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "data"
SEED = 424242
AA = list("ACDEFGHIKLMNPQRSTVWY")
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
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2,
          I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9,
          Y=-1.3, V=4.2)
POLAR = set("DEKRHSTNQYC")
TABLE = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT",
         "H": "CAT", "I": "ATT", "K": "AAG", "L": "TTG", "M": "ATG", "N": "AAT",
         "P": "CCT", "Q": "CAA", "R": "AGA", "S": "TCT", "T": "ACT", "V": "GTT",
         "W": "TGG", "Y": "TAT"}


def feats(pep):
    v = pep[1:10]
    pol = [a in POLAR for a in v]
    row = {
        "MFE_15nt": -round(abs(np.random.default_rng(SEED).normal(1, 0.4)), 2),
        "MFE_30nt": -round(abs(np.random.default_rng(SEED + 1).normal(1.4, 0.6)), 2),
        "GC_15": round(sum(c in "GC" for c in TABLE[pep[0]] * 5) / 15.0, 4),
        "GC_30": 0.45,
        "M_cleavage": int(pep[1] in set("GASTPC")),
        "pos1_category": int(np.random.default_rng(SEED + 2).integers(1, 6)),
        "pos1_charge": {"K": 1, "R": 1, "D": -1, "E": -1}.get(pep[1], 0),
        "pos1_hydro": KD[pep[1]],
        "pos1_polarity": int(pep[1] in POLAR),
        "pos2_category": int(np.random.default_rng(SEED + 3).integers(1, 6)),
        "pos2_charge": {"K": 1, "R": 1, "D": -1, "E": -1}.get(pep[2], 0),
        "pos2_hydro": KD[pep[2]],
        "pos2_polarity": int(pep[2] in POLAR),
        "pos3_category": int(np.random.default_rng(SEED + 4).integers(1, 6)),
        "pos3_charge": {"K": 1, "R": 1, "D": -1, "E": -1}.get(pep[3], 0),
        "pos3_hydro": KD[pep[3]],
        "pos3_polarity": int(pep[3] in POLAR),
        "seg5_7_total_charge": sum({"K": 1, "R": 1, "D": -1, "E": -1}.get(a, 0) for a in v[4:7]),
        "seg5_7_mean_hydro": float(np.mean([KD[a] for a in v[4:7]])),
        "seg5_7_polarity_ratio": float(np.mean([a in POLAR for a in v[4:7]])),
        "seg8_10_total_charge": sum({"K": 1, "R": 1, "D": -1, "E": -1}.get(a, 0) for a in v[7:10]),
        "seg8_10_mean_hydro": float(np.mean([KD[a] for a in v[7:10]])),
        "seg8_10_polarity_ratio": float(np.mean([a in POLAR for a in v[7:10]])),
        "global_total_charge": sum({"K": 1, "R": 1, "D": -1, "E": -1}.get(a, 0) for a in pep),
        "global_mean_hydro": float(np.mean([KD[a] for a in pep])),
        "global_polarity_ratio": float(np.mean(pol)),
        "KR_rich": int(sum(a in "KR" for a in pep) >= 3),
        "DE_rich": int(sum(a in "DE" for a in pep) >= 3),
        "KxxD": int("K" in pep and "D" in pep[3:]),
        "P_rich": int(pep.count("P") >= 2),
        "Hydro_stretch": int(any(all(a in "AFILMVW" for a in pep[i:i + 4]) for i in range(0, 7))),
        "mean_codon_freq": round(float(np.random.default_rng(SEED + 5).uniform(15, 30)), 3),
        "min_codon_freq": round(float(np.random.default_rng(SEED + 6).uniform(5, 15)), 3),
        "low_freq_ratio_q25": round(float(np.random.default_rng(SEED + 7).uniform(0, 0.5)), 3),
        "std_codon_freq": round(float(np.random.default_rng(SEED + 8).uniform(4, 10)), 3),
    }
    return row


def main(n=120, blocks_per_round=("R1_A", "R1_B", "R2_A", "R3_A")):
    rng = np.random.default_rng(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for i in range(n):
        pep = "M" + "".join(rng.choice(AA, 9))
        dna = "".join(TABLE[a] for a in pep)
        blk = blocks_per_round[i % len(blocks_per_round)]
        base = 0.02 * sum(a in POLAR for a in pep[1:]) + rng.normal(0, 0.35)
        mfc = round(float(2 ** base), 6)   # round first, then derive log2FC from it
        rows.append(dict(construct_id="DEMO%04d" % (i + 1),
                         round="Round1" if blk.startswith("R1") else
                               ("Round2" if blk.startswith("R2") else "Round3"),
                         design_type=blk.split("_", 1)[1],
                         peptide_10aa=pep, mRNA_30nt=dna,
                         Mean_FC=mfc, log2FC=round(float(np.log2(mfc)), 9),
                         Strong=int(mfc > 1.9), group_id=i // 2,
                         **feats(pep)))
    df = pd.DataFrame(rows)
    df[["construct_id", "round", "peptide_10aa", "mRNA_30nt", "Mean_FC", "log2FC",
        "Strong", "design_type"]].to_csv(OUT / "rounds_demo.csv", index=False,
                                         encoding="utf-8-sig")
    df[FEATURES].to_csv(OUT / "feature_matrix_demo.csv", index=False, encoding="utf-8-sig")
    df[["construct_id", "group_id"]].to_csv(OUT / "groups_demo.csv", index=False,
                                            encoding="utf-8-sig")
    # the pipeline expects three round files; demo uses one shared file per round
    # Deliberately NOT the study file names: a demo file must never be mistakable for
    # the 318-construct inputs.
    names = {1: "demo_round1.csv", 2: "demo_round2.csv", 3: "demo_round3.csv"}
    for i, rnd in enumerate(["Round1", "Round2", "Round3"], start=1):
        df[df["round"] == rnd][["construct_id", "round", "peptide_10aa", "mRNA_30nt",
                                "Mean_FC", "log2FC", "Strong", "design_type"]].to_csv(
            OUT / names[i], index=False, encoding="utf-8-sig")
    df[["construct_id"] + FEATURES].to_csv(OUT / "demo_feature_matrix.csv", index=False,
                                           encoding="utf-8-sig")
    df[["construct_id", "group_id"]].to_csv(OUT / "demo_groups.csv", index=False,
                                            encoding="utf-8-sig")
    df[["construct_id", "peptide_10aa", "mRNA_30nt", "Mean_FC", "log2FC"]].to_csv(
        OUT / "demo_master_order.csv", index=False, encoding="utf-8-sig")
    (OUT / "DEMO_README.txt").write_text(
        "SYNTHETIC DEMO DATA. Random sequences, random IDs, simulated phenotype.\n"
        "No real Result 4 sequence, construct or measurement is present or derivable.\n"
        "Seed = %d, n = %d.\n" % (SEED, n), encoding="utf-8")
    print("demo data written to", OUT, "rows:", len(df))


if __name__ == "__main__":
    main()
