#!/usr/bin/env python
"""Classical MDS (PCoA) of measured constructs from pairwise Hamming distance.

Figure 3B: two-dimensional classical multidimensional scaling of the 318 measured
decapeptides over the Hamming distance between equal-length amino-acid sequences.
Deterministic: double-centre the squared distance matrix, eigendecompose, keep the two
largest positive eigenvalues. Variance fractions are reported relative to the sum of
positive eigenvalues (the same convention used for the 6.18 % / 4.85 % values in the
figure legend when the input is the 318-construct peptide set).

This module recomputes exactly the deterministic PCoA that was cross-checked against the
frozen coordinates (max |stored - recomputed| < 1e-9 in the project's figure-data build);
it introduces no new statistic. It needs only numpy and pandas.

Usage
-----
    python src/analysis/sequence_space_mds.py --input peptides.csv --seq-col peptide \
        --out mds_coordinates.csv [--meta-out mds_meta.json]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Sequence, Tuple

import numpy as np
import pandas as pd


def hamming_matrix(peptides: Sequence[str]) -> np.ndarray:
    """Pairwise Hamming distance between equal-length sequences (0 on the diagonal)."""
    seqs: List[str] = [str(p) for p in peptides]
    n = len(seqs)
    if n == 0:
        raise ValueError("empty peptide list")
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError("all peptides must have the same length, got %s" % sorted(lengths))
    d = np.zeros((n, n), dtype=float)
    for i in range(n):
        a = seqs[i]
        for j in range(i + 1, n):
            b = seqs[j]
            v = sum(1 for x, y in zip(a, b) if x != y)
            d[i, j] = d[j, i] = float(v)
    return d


def classical_mds(dist: np.ndarray, n_components: int = 2) -> Tuple[np.ndarray, np.ndarray]:
    """Classical MDS (PCoA) on a precomputed distance matrix.

    Returns (coordinates, eigenvalue_array_sorted_descending).
    """
    dist = np.asarray(dist, dtype=float)
    n = dist.shape[0]
    if dist.shape != (n, n):
        raise ValueError("distance matrix must be square")
    j = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * j @ (dist ** 2) @ j
    ev, vec = np.linalg.eigh(b)
    order = np.argsort(ev)[::-1]
    ev, vec = ev[order], vec[:, order]
    coords = vec[:, :n_components] * np.sqrt(np.maximum(ev[:n_components], 0.0))
    return coords, ev


def run(peptides: Sequence[str], n_components: int = 2) -> Tuple[np.ndarray, dict]:
    """Compute coordinates and variance summaries for a peptide list."""
    d = hamming_matrix(peptides)
    coords, ev = classical_mds(d, n_components=n_components)
    pos = ev[ev > 1e-9]
    total = float(pos.sum()) if pos.size else float("nan")
    frac = [float(ev[k] / total * 100.0) if total > 0 else float("nan") for k in range(n_components)]
    meta = {
        "n_points": int(len(peptides)),
        "distance_metric": "Hamming distance on the peptide",
        "method": "classical MDS (PCoA): double-centred squared distances, eigendecomposition",
        "random_seed_if_any": "NA (deterministic)",
        "positive_eigenvalues": int(pos.size),
        "variance_fraction_percent": {f"MDS{k + 1}": round(frac[k], 4) for k in range(n_components)},
    }
    return coords, meta


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", required=True, help="CSV table with one peptide per row")
    ap.add_argument("--seq-col", default="peptide", help="peptide column name (default: peptide)")
    ap.add_argument("--id-col", default="", help="optional construct ID column")
    ap.add_argument("--out", required=True, help="output CSV for the MDS coordinates")
    ap.add_argument("--meta-out", default="", help="optional JSON with variance fractions")
    args = ap.parse_args(argv)

    df = pd.read_csv(args.input)
    if args.seq_col not in df.columns:
        raise SystemExit("column %r not found; columns: %s" % (args.seq_col, list(df.columns)))
    coords, meta = run(df[args.seq_col].astype(str).tolist(), n_components=2)

    out = pd.DataFrame({"MDS1": coords[:, 0], "MDS2": coords[:, 1]})
    if args.id_col and args.id_col in df.columns:
        out.insert(0, "construct_id", df[args.id_col].values)
    out.insert(0, "row_index", np.arange(len(out)))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    if args.meta_out:
        Path(args.meta_out).parent.mkdir(parents=True, exist_ok=True)
        with open(args.meta_out, "w", encoding="utf-8") as fh:
            json.dump(meta, fh, indent=2)
    print(json.dumps(meta, indent=2))
    print("wrote %s (%d rows)" % (args.out, len(out)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
