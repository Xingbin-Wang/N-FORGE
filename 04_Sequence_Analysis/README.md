# 04 · Sequence Analysis — phenotype association and model interpretation (Result 4)

Statistical association and out-of-fold SHAP methods on the 318 measured constructs:
35-feature system, block-adjusted association with a two-stage permutation null, 13 local
descriptors, exact and class motif scans, position-level analyses, and construct-level OOF
SHAP for the three model components.

Correspondence: Results 2.4 · Methods 4.16–4.18 · Figure 4 · Supplementary Fig. S4 ·
Supplementary Tables S9–S11.

## Code modules

| Code ID | Module | Script | Main output |
|---|---|---|---|
| 04_01 | Analysis_Dataset | `src/stages/s1_dataset.py` | `analysis_dataset.csv`, `feature_testing_universe.csv` |
| 04_02 | Global_Feature_Association | `src/stages/s2_global.py` | `association.csv` (β, CR1 SE, CI, p, family/global BH) |
| 04_03 | Permutation_Analysis | `src/stages/s3_permutation.py` | `association_with_permutation.csv` (two-stage 2,000 → 5,000) |
| 04_04 | Local_Descriptor_Analysis | `src/stages/s4_local.py` | `local_models_A_B.csv`, `local_LOBO_modelA.csv` |
| 04_05 | Motif_Analysis | `src/stages/s5_motif.py` | exact/class motif tables, `motif_summary.json` |
| 04_06 | Position_Specific_Analysis | `src/stages/s6_position.py` | `position_omnibus/residue/pairs` |
| 04_07 | Out_of_Fold_SHAP | `src/stages/s7_shap.py` | three-model verification, ranking, top-10 union/intersection |
| 04_08 | Figure_and_Table_Data | `src/stages/s8_figure_data.py` | Figure 4A/4B/4C source tables |

Shared: `src/r4config.py`, `src/common/{paths,sequence,stats,validation}.py`,
`config/canonical.yaml`, `config/demo.yaml`, `reference/FEATURE_DICTIONARY.md`.

## Modes

| mode | data | permutation budget | S7 |
|---|---|---|---|
| `test` | none (53 tests) | — | not run |
| `demo` | synthetic (120 rows) | scaled down | NOT TESTED |
| `paper` | `RESULT4_DATA_ROOT` | publication values | optional |
| `archive` | `RESULT4_DATA_ROOT` | publication values | verification + XGB reconstruction |

```bash
python -m pip install -r requirements.txt
python run_all.py --mode test
python run_all.py --mode demo
export RESULT4_DATA_ROOT=/path/to/protected/inputs      # no default on purpose
python run_all.py --mode paper
export RESULT4_SHAP_ARCHIVE=/path/to/SHAP_ARCHIVE
export RESULT4_V3_ARCHIVE=/path/to/V3_Final_Model
python run_all.py --mode archive
```

A stage that produced no output is `FAIL`; a stage not run is `NOT TESTED`.

## Data and model inputs

- No real construct table, peptide, coding DNA, phenotype or per-construct SHAP value ships
  here. Real inputs are the protected reproduction tables (`RESULT4_DATA_ROOT`, described in
  `docs/DATA_INTERFACE.md`).
- `models/` holds only `README.md` (the loading contract). The frozen V3 artifacts are shipped
  in `../03_N_ExRank/models/v3/` (`V3_RF.joblib`, `V3_CatBoost.cbm`, `V3_XGBRanker.json`,
  `V3_feature_schema.json`); S7 `archive` mode additionally expects the frozen V3 archive
  layout referenced by `RESULT4_V3_ARCHIVE`.
- Demo data (120 synthetic peptides) serve the pipeline check only.

## Validation status (carried over, not re-run here)

53 tests (unit 25, data_contract 10, integration 8, regression 10); anchor regression and the
three-model SHAP chain were verified in the previous acceptance run (RF/CatBoost SHAP are
archive-verified, not recomputed; XGB replay gate 6360/6360 at 1.1e-16). Environment verified
then: Windows 11, Python 3.12.9, numpy 2.4.6 / 2.5.2, pandas 2.3.3, scipy 1.17.1,
scikit-learn 1.9.0, xgboost 3.4.1, catboost 1.2.10, shap 0.51.0.

## Known limitations (`docs/REMAINING_OPEN_ISSUES.md`)

- RF/CatBoost SHAP values are archive-verified; the archived OOF fold models were not retrained.
- Position–residue permutation column: provenance and budget (400) verified, refits not re-run.
- 16 sequence groups (60 rows, 18.9 %) straddle two selection blocks; 37 rows in R2_Evolution.
- 95 % CI uses 1.96 while p uses t(dof) — about 0.4 % CI-width difference.
- Raw plate-level fluorescence readings are not part of the analysis archive (`Mean_FC`
  cannot be recomputed from wells); whether raw files can be shared is an author-to-confirm
  item (see `docs/REMAINING_OPEN_ISSUES.md` O5).
- Cross-round batch comparability was not established.
- No Linux/WSL run; verification is Windows 11 only.
- Frozen model files are released by the author's decision (2026-12-25) under
  `02_Model0/models/` and `03_N_ExRank/models/`; this package keeps the loading contract only.
- Licence and citation metadata are at the repository root (`../LICENSE`, `../CITATION.cff`).
  The repository is released under the MIT License (Copyright (c) 2026 Xingbin Wang); the
  software citation is `Wang, X. N-FORGE (Version 1.0.0) [Computer software]`. Repository
  URL, DOI and the article citation will be added once available.
