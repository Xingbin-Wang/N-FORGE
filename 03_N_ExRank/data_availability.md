# Data availability

## What ships with this package

| Asset | Class | Notes |
|---|---|---|
| `reference/pichia_codon_usage.xlsx` | PUBLIC-METHODS-CANDIDATE | *Komagataella phaffii* codon usage table (64 codons, frequency per thousand). A published species-level reference, not a study asset. sha256 `2c635131b45c...`, q25 = 7.6 over all 64 codons. |
| `reference/position_frequency_SYNTHETIC_DEMO_ONLY.csv` | PUBLIC-DEMO | Synthetic 20 x 9 residue-frequency table generated for the demo. **Not** the study's positional frequencies. |
| `configs/v1.json`, `v2.json`, `v3.json` | PUBLIC-METHODS-CANDIDATE | Frozen model-generation specifications (features, hyper-parameters, weights, CV protocol). No sequences. |
| `expected_results/anchors.json` | PUBLIC-METHODS-CANDIDATE | Hand-computable reference values used by the tests. |
| `models/v1`, `models/v2`, `models/v3` | PUBLIC-MODEL-ARTIFACT | Frozen N-ExRank artifacts (RF `.joblib`, CatBoost `.cbm`, XGBRanker `.json`, consensus/schema JSON). Released by the author's decision (2026-12-25) under the repository MIT License; see `models/README.md` for file list, hashes and provenance. A tree ensemble does not store training rows, but deep trees on n = 177 can be partially memorising. |

## What is withheld

| Asset | Class | Reason |
|---|---|---|
| Round 1/2/3 construct tables (`MODEL_TABLE.csv`, `V1_V2_267_master_features.csv`, `V3_MASTER_TABLE_318.csv`) | INTERNAL-RESEARCH-ASSET | Unpublished designed sequences and measured phenotypes |
| Round 2/3 design workbooks, final experimental DNA | INTERNAL-RESEARCH-ASSET | Contains the molecules that were actually synthesised |
| Candidate libraries (Evolution / Motif / De novo), ~1.5 M and ~2.9 M scored rows | INTERNAL-RESEARCH-ASSET | Complete candidate universes |
| Real parent peptides, motif blocks, position-frequency table | INTERNAL-RESEARCH-ASSET | Directly disclose the design inputs |
| Per-construct model predictions | INTERNAL-RESEARCH-ASSET | Reveals both sequence and score |

The frozen models are **not** withheld: they ship in `models/v1`–`v3/` (see the first table).
Licence: the code and the released frozen model artefacts are covered by the repository MIT
License (root `LICENSE`, Copyright (c) 2026 Xingbin Wang). It does not extend to the research
data that are not included here or to third-party data.

## How to run the stages

Point `RESULT3_DATA_ROOT` at the internal data directory that holds the tables above, and
`RESULT3_DATA_ROOT_BIG` at the directory holding the candidate libraries. `run_all.py --mode
paper` checks for each required file first and lists what is missing; it never substitutes
demo data. When the files are present it runs **stage 01 (data assembly) only** and exits
with code 3 (PARTIAL), listing the stages that were not executed. Model training, scoring,
candidate generation, codon search, selection, grouped CV and prospective evaluation are
Python APIs under `src/stages/` — see README.md "Running individual stages".

## Reproducibility boundary

- The statistical results are reproducible from the archived tables.
- The historical candidate libraries are **not** bit-reproducible from this package: the
  parent/motif assets are internal and some seeds are unrecorded (see CHANGELOG C1).
- Round 2's sampled variant sets are reproducible only by running the archived optimiser
  script; this package re-implements the method (CHANGELOG C1/C2).
