# 02 · Model0 — natural-omics prior model (Result 2)

Computational methods for cold-start N-terminal decapeptide design: omics integration,
TE_residual supervision, 41-feature extraction (incl. RNAfold), Model-0 training/freezing,
strict repeated cross-validation, label permutation, decile evaluation, two million-scale
candidate libraries, library scoring, diversity selection, Round 1 phenotype processing and
transfer evaluation.

Correspondence: Results 2.2 · Methods 4.7–4.11 · Figure 2 · Supplementary Fig. S2, S3 ·
Supplementary Tables S4–S6.

## Code modules

| Code ID | Module | Script(s) |
|---|---|---|
| 02_01 | Omics_Integration | `src/omics/01_omics_te.py`, `src/omics/omics_te.py` |
| 02_02 | TE_Residual_Calculation | `src/omics/omics_te.py` |
| 02_03 | Sequence_Feature_Extraction | `src/features/02_features.py`, `src/features/features_model0.py`, `src/features/batch_features.py`, `src/features/02b_mfe_regression.py` |
| 02_04 | Model_Training | `src/model0/03_model0_train.py`, `src/model0/models.py` |
| 02_05 | Strict_Cross_Validation | `src/model0/04_strict_cv.py`, `src/model0/strict_cv.py` |
| 02_06 | Label_Permutation | `src/model0/05_permutation.py` |
| 02_07 | Decile_Evaluation | `src/model0/06_deciles.py` |
| 02_08 | Candidate_Library_Generation | `src/library/generate.py` |
| 02_09 | Library_Scoring | `src/library/07_library_score.py` |
| 02_10 | Candidate_Selection | `src/selection/08_selection.py`, `src/selection/selection.py`, `src/selection/11_provenance.py` |
| 02_11 | Round1_Phenotype_Processing | `src/transfer/10_round1.py` |
| 02_12 | Transfer_Evaluation | `src/transfer/09_transfer.py` |
| 02_13 | Transfer_Sensitivity | `src/transfer/09_transfer.py` (sensitivity arm) |

Shared: `src/config.py`, `src/common/{paths,stats,validation,rnafold_utils,round1_guard}.py`,
`src/12_tables.py` (table assembly).

## Modes

| Mode | Data required | Purpose |
|---|---|---|
| `test` | small reproduction-data package | fast smoke test |
| `demo` | none (synthetic `demo/data/`) | non-sensitive end-to-end method demonstration |
| `paper` | reproduction data A + frozen library B | reproduce reported numbers |
| `full` | same as `paper` + RNAfold | recompute MFE and a retrained copy of Model-0 |

```bash
python -m pip install -r requirements.txt
python run_all.py --mode demo
python run_all.py --mode test
python tests/run_tests.py --scope public     # no real data needed
python run_all.py --mode paper --data-root <small-data-dir> --data-root-big <frozen-library-dir>
```

Every run writes to a fresh `outputs/run_<timestamp>/` and an `acceptance_report.json`.

## Data and model assets

- `models/` — frozen Model-0 artifacts (Lasso, RF, CatBoost, scaler); see `models/README.md`.
- `demo/data/` — synthetic candidate/reference tables for `--mode demo`.
- Real omics matrices, frozen million-candidate libraries and the Round 1 fluorescence table
  are **not** included; see `data_availability.md`.
- `expected_results/anchors.json` (public subset) and `demo_anchors.json`.

## Validation status (carried over, not re-run here)

Public tests 44/44, internal regression 58/58, demo PASS, K=12 clustering acceptance PASS on
the four frozen pools (previous run, v1.0.1). Environment verified then: Python 3.12 /
Windows 11 / RNAfold 2.7.2. Linux/macOS not tested.

## Known limitations

- Both candidate libraries have no recorded random seed; the frozen CSVs are the only
  authoritative products and cannot be regenerated row-by-row.
- Historical RNAfold version and the historical Python/numpy/pandas stack were not recorded
  (scikit-learn 1.8.0 is read from the frozen pickles).
- The 5×5 cross-validation is a post-hoc strictly isolated evaluation, not the procedure used
  when Model-0 was originally designed. Permutation uses a single 5-fold split.
- The equal-weight ensemble for transfer averages z-scored predictions; it is **not** the
  percentile-rank consensus used by N-ExRank (Result 3).
- `rank_disagreement` is the sample SD of the three `rank_pct` columns.
- Clustering requires all 34 numeric + 3 categorical features; a missing feature or a
  single-cluster collapse is an error. `out_of_range` is a feature-range screen, not a
  multivariate OOD test.
- The final 200-design panel was assembled by hand; no script claims to regenerate it.

## License

The code in this directory and the frozen Model-0 artefacts in `models/` are released under
the MIT License (Copyright (c) 2026 Xingbin Wang); see the repository root `LICENSE`.
