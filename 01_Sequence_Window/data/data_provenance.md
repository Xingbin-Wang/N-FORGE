# Data Provenance

## genome_proteins.faa

| Field | Value |
|---|---|
| Organism | *Komagataella phaffii* GS115 (syn. *Pichia pastoris* GS115) |
| Database | NCBI RefSeq |
| Assembly | GCF_000027005.1 |
| Protein count | 5,040 |
| File size | 2,915,381 bytes |
| SHA-256 | c94b1d06541ee3498962bddb5df6b506981b882fdb7296fafac6c72e0926cf4f |
| Standard residues (primary set of 5,034) | 2,399,064 |
| Sequence IDs | XP_* RefSeq accessions, unique (no duplicated headers) |
| Modification | none — byte-identical copy of the file used for the published analysis |

Download date and exact retrieval URL were not recorded in the historical project files and are
therefore not asserted here.

## historical_tetrapeptide_frequencies.csv

Hardcoded P2–P5 position frequencies (percent, two decimals) used by the historical tetrapeptide
scoring program `letter_combination_py3.py`.

Verification against recomputation from `genome_proteins.faa`:

| Comparison basis | Matching cells (of 80) |
|---|---|
| All 5,040 proteins, rounded to 2 decimals | 79 |
| Primary set of 5,034, rounded to 2 decimals | 29 |

One cell does not reproduce: **P4-H = 2.04** in the historical table vs 2.00 (5,040) and
2.01 (5,034) recomputed. The historical P4 column also sums to 100.01%. The value is kept
verbatim; it is **not** silently corrected. See `../audit/Tetrapeptide_Scoring_Audit.md`.

Consequence: the historical table reproduces the all-5,040 frequencies, not the 5,034
primary set used for the published positional analyses. Both scoring bases place SSLS at
rank 1, with different absolute scores (34,703.07 vs 34,679.57).
