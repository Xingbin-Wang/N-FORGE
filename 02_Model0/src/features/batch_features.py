#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Lightweight reusable entry point for batch feature calculation on external DNA.

This stage was missing from the frozen package: ``full`` recomputed natural features
and the million-library stage consumed frozen feature tables, but there was no public
way to take a new table of artificial 30-nt DNA sequences and obtain the 41 Model-0
features + frozen-model predictions. This script fills that gap without embedding any
real candidate sequence.

Input CSV columns (header required):
    id              optional identifier (row number used if absent)
    dna  or mRNA_30nt   30-nt coding sequence (ATG + 9 codons)
    peptide         optional 10-aa translation; checked against the DNA, never trusted

Output CSV: id, peptide, dna, the 41 features in FEATURE_ORDER, optionally pred_*.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG  # noqa: E402
from common import paths as P  # noqa: E402
from features.features_model0 import (FEATURE_ORDER, build_codon_dict, compute_features,  # noqa: E402
                                      translate)


def read_input(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str)
    df.columns = [str(c).strip().lstrip("\ufeff") for c in df.columns]
    seq_col = next((c for c in ("dna", "DNA", "mRNA_30nt") if c in df.columns), None)
    if seq_col is None:
        raise SystemExit("INPUT ERROR: expected a 'dna' or 'mRNA_30nt' column; got %s"
                         % list(df.columns))
    if df[seq_col].isna().any():
        raise SystemExit("INPUT ERROR: empty DNA sequence at row(s) %s"
                         % df.index[df[seq_col].isna()].tolist()[:10])
    df = df.rename(columns={seq_col: "dna"})
    df["dna"] = df["dna"].astype(str).str.strip().str.upper().str.replace("U", "T", regex=False)
    bad_len = df[df["dna"].str.len() != 30]
    if len(bad_len):
        raise SystemExit("INPUT ERROR: %d sequences are not 30 nt (first rows: %s)"
                         % (len(bad_len), bad_len.index.tolist()[:10]))
    bad_char = df[~df["dna"].str.fullmatch(r"[ACGT]+")]
    if len(bad_char):
        raise SystemExit("INPUT ERROR: %d sequences contain non-ACGT characters"
                         % len(bad_char))
    if "id" not in df.columns:
        df["id"] = ["row_%d" % (i + 1) for i in range(len(df))]
    if df["id"].duplicated().any():
        raise SystemExit("INPUT ERROR: duplicate 'id' values are not allowed")
    df["peptide_from_dna"] = df["dna"].map(translate)
    if "peptide" in df.columns:
        given = df["peptide"].astype(str).str.strip().str.upper()
        mismatch = given != df["peptide_from_dna"]
        if mismatch.any():
            raise SystemExit("INPUT ERROR: %d peptide/DNA translation mismatches (first rows: %s)"
                             % (int(mismatch.sum()), df.index[mismatch].tolist()[:10]))
    return df


def main() -> int:
    ap = argparse.ArgumentParser(description="Batch 41-feature calculation for external DNA")
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--codon-table", default=None)
    ap.add_argument("--batch-size", type=int, default=250)
    ap.add_argument("--rnafold", default=None, help="explicit RNAfold executable")
    ap.add_argument("--frozen-mfe", default=None,
                    help="CSV with dna/MFE_15nt/MFE_30nt instead of calling RNAfold")
    ap.add_argument("--score", action="store_true", help="append frozen Model-0 predictions")
    ap.add_argument("--report", default=None)
    args = ap.parse_args()

    inp = Path(args.input).expanduser().resolve()
    outp = Path(args.output).expanduser().resolve()
    outp.parent.mkdir(parents=True, exist_ok=True)

    df = read_input(inp)
    if args.codon_table:
        codon_path = Path(args.codon_table).expanduser().resolve()
    else:
        codon_path = P.locate("pichia_codon_usage.xlsx")
    codon_dict, threshold = build_codon_dict(codon_path)

    frames = []
    for start in range(0, len(df), max(1, args.batch_size)):
        chunk = df.iloc[start:start + max(1, args.batch_size)].copy()
        frozen = None
        if args.frozen_mfe:
            frozen = pd.read_csv(args.frozen_mfe)
            frozen.columns = [str(c).strip().lstrip("\ufeff") for c in frozen.columns]
        feats = compute_features(chunk, "dna", codon_dict, threshold,
                                 rnafold=not bool(args.frozen_mfe),
                                 rnafold_path=args.rnafold or CFG.RNAFOLD_PATH,
                                 frozen_mfe=frozen, strict_rnafold=True)
        if list(feats.columns) != FEATURE_ORDER:
            raise SystemExit("FEATURE ORDER ERROR: expected 41 columns in FEATURE_ORDER")
        merged = pd.concat([chunk[["id", "peptide_from_dna", "dna"]].reset_index(drop=True),
                            feats.reset_index(drop=True)], axis=1)
        merged = merged.rename(columns={"peptide_from_dna": "peptide"})
        frames.append(merged)
    result = pd.concat(frames, ignore_index=True)

    if args.score:
        from model0.models import load_frozen, predict_frozen
        pred = predict_frozen(result[FEATURE_ORDER], load_frozen())
        result = pd.concat([result, pred], axis=1)

    result.to_csv(outp, index=False, encoding="utf-8-sig")
    report = {
        "input": str(inp), "output": str(outp), "n_sequences": int(len(result)),
        "n_features": int(len(FEATURE_ORDER)), "batch_size": args.batch_size,
        "codon_table": str(codon_path), "codon_threshold": threshold,
        "mfe_source": "frozen_mfe_table" if args.frozen_mfe else "RNAfold CLI",
        "rnafold_version": None,
        "scored_with_frozen_model": bool(args.score),
        "feature_order_verified": list(result.columns[:len(FEATURE_ORDER) + 3])[3:] == FEATURE_ORDER,
    }
    if not args.frozen_mfe:
        from common import rnafold_utils as RF
        report["rnafold_version"] = RF.version(args.rnafold or CFG.RNAFOLD_PATH)
    rp = Path(args.report).expanduser().resolve() if args.report else outp.with_suffix(".report.json")
    rp.parent.mkdir(parents=True, exist_ok=True)
    rp.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print("batch features: %d sequences, %d columns -> %s" % (len(result), result.shape[1], outp))
    return 0


if __name__ == "__main__":
    sys.exit(main())
