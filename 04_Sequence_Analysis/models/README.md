# models/ — frozen V3 model loading interface

**This directory contains no model binary.** It ships this README only. The three frozen V3
artefacts (random forest, CatBoost, XGBRanker) are released with the Supplementary Code under
`../03_N_ExRank/models/v3/` (author's decision, 2026-12-25).

## What the artefacts are

| artefact | format | released file | role in Result 4 |
|---|---|---|---|
| random forest | `.joblib` | `../03_N_ExRank/models/v3/V3_RF.joblib` | out-of-fold SHAP object 1 (units: log2FC) |
| CatBoost | `.cbm` | `../03_N_ExRank/models/v3/V3_CatBoost.cbm` | out-of-fold SHAP object 2 (units: log2FC) |
| XGBRanker | `.json` | `../03_N_ExRank/models/v3/V3_XGBRanker.json` | out-of-fold SHAP object 3 (units: ranking margin, not log2FC) |

Their SHAP values are defined on the archived out-of-fold fold models, so they cannot be
replaced by a freshly trained model without changing the numbers.

## What `--mode archive` still needs

`src/stages/s7_shap.py` does not read the three binaries directly. It resolves
`RESULT4_V3_ARCHIVE` as the **full frozen V3 research archive layout**, whose members are
listed in `s7_shap.py::V3_ARTEFACTS`:

```
10_code_snapshot/canonical_unified_eval.py
10_code_snapshot/canonical_config.json
03_grouping_and_cv/CV_SPLITS_318.csv
04_baseline_v3_cv/V3_OOF_XGBRanker.csv
02_master_and_features/V3_FEATURE_MATRIX_318.csv
02_master_and_features/V3_MASTER_TABLE_318.csv
```

That archive is a research data asset and is **not** part of this code package. The released
`../03_N_ExRank/models/v3/` folder holds only the three model files (plus consensus and schema
records); it is **not** a substitute for `RESULT4_V3_ARCHIVE`. In addition, verifying the
archived SHAP tables needs `RESULT4_SHAP_ARCHIVE` (the archived three-model SHAP tables), which
is also not part of this package.

## How to run the SHAP stage with those assets

1. Obtain the frozen V3 research archive and point `RESULT4_V3_ARCHIVE` at its root.
2. Point `RESULT4_SHAP_ARCHIVE` at the directory holding the archived OOF SHAP tables.
3. Run:

   ```bash
   python run_all.py --mode archive
   ```

`src/stages/s7_shap.py` resolves the archive through `src/r4config.py`. If a variable is unset,
or the directory does not exist, the stage **stops** with the searched path and the variable name
in the error. It never falls back to an approximate retrain, and it never writes a placeholder
SHAP table.

## Digest gate

Before any model is read, S7 verifies the SHA-256 of each required artefact against the run
configuration and `expected_results/anchors.json`. A substituted or re-exported model is detected
at that gate, and the stage fails rather than producing numbers that look valid.

The archived SHAP tables are checked the same way (`RESULT4_SHAP_ARCHIVE`), and the XGBRanker
reconstruction must additionally replay the archived out-of-fold predictions row by row, with the
within-fold percentiles matching to 1.11e-16 before the reconstructed SHAP is accepted.

## Related records

- `docs/DISCLOSURE_CHECK.md` — disclosure status of each artefact.
- `docs/REMAINING_OPEN_ISSUES.md` — O1 (RF/CatBoost verified, not recomputed), O7 (model
  release decision: resolved 2026-12-25 — binaries released under `03_N_ExRank/models/`).
- `CODE_AVAILABILITY.md` — code, data and model availability.
