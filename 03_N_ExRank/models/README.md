# models/ — frozen N-ExRank artifacts (V1 / V2 / V3)

Frozen task-specific models for the three experimental cycles. All models use the same
35-feature order (`V3_feature_schema.json` holds the order for V3; the same order is in
`src/config.py::FEATURES`). The package code retrains from `configs/v1.json`–`v3.json`; the
binaries here are the frozen artifacts released by the author's decision (2026-12-25).

Licence: these frozen model artefacts are released with the code under the repository MIT
License (root `LICENSE`, Copyright (c) 2026 Xingbin Wang). All model binaries and frozen
JSON records in this directory are kept byte-identical to the original archive, including
their original CRLF line endings where present; Git must not normalise them
(`.gitattributes`: `03_N_ExRank/models/** -text`).

| Dir | Training n | RF (unweighted) | CatBoost (FCContinuous weight) | XGBRanker (`rank:pairwise`) | Consensus spec |
|---|---:|---|---|---|---|
| `v1/` | 177 (Round 1) | `V1_RF.joblib` | `V1_CatBoost.cbm` | `V1_XGBRanker.json` | equal 1:1:1 percentile ranks |
| `v2/` | 267 (Round 1+2) | `V2_RF.joblib` | `V2_CatBoost.cbm` | `V2_XGBRanker.json` | `V2_Consensus_weights.json` |
| `v3/` | 318 (Round 1+2+3) | `V3_RF.joblib` | `V3_CatBoost.cbm` | `V3_XGBRanker.json` | `V3_Consensus.json`; feature order in `V3_feature_schema.json` |

## Scoring with the frozen models (no retraining)

```bash
python src/analysis/predict_frozen_models.py --model-version v3 \
    --features features.csv --out predictions.csv
```

The helper (`src/analysis/predict_frozen_models.py`, Code ID 03_03 / 03_04) loads the three
learners, verifies that their stored feature names equal the canonical 35-feature order, and
calls the package's own preparation and scoring functions. By default it writes only the raw
predictions (`pred_RF_log2FC`, `pred_CatBoost_log2FC`, `pred_XGB_raw`). Percentiles and the
consensus are added only when a scoring scope is stated explicitly:

* `--percentile-scope current-batch` — average-rank percentile inside the input rows of this
  run only (a within-batch percentile; **not** a historical library percentile).
* `--percentile-scope reference-population --reference-features ref.csv` — percentile
  against an explicit reference population scored with the same frozen models.

The input CSV must contain the 35 canonical feature columns (extra identifier columns are
kept); they may arrive in any order and are reordered to the frozen order after checking.

## Provenance (original file names and locations before this package)

| Packaged file | Original name | Original directory (research-side archive) |
|---|---|---|
| `v1/V1_RF.joblib` | `final_RF_aligned_fixed_model.joblib` | `算法模型/二代模型评价与三代模型构建/二代模型评价+加入100/GFP_Nterm_V1_R2_V2_StrongBiased_Package_v2_fixed/input/models/` |
| `v1/V1_CatBoost.cbm` | `CatBoost_v2_original_params__Weight_FCContinuous.cbm` | same directory |
| `v1/V1_XGBRanker.json` | `final_XGBRanker_D_strong_biased_fixed_model.json` | same directory |
| `v2/V2_*.{joblib,cbm,json}` | `V2_RF_primary.joblib`, `V2_CatBoost_FCContinuous_primary.cbm`, `V2_XGB_Baseline_primary.json`, `Consensus_Equal_PRIMARY.json` | `算法模型/二代模型评价与三代模型构建/二代模型评价+加入100/V2模型最终版/` |
| `v3/V3_RF.joblib` | `V3_RF.joblib` | `算法模型/第三轮学习/V3_Final_Model_v1/06_final_models/` |
| `v3/V3_CatBoost.cbm` | `V3_CatBoost.cbm` | same directory |
| `v3/V3_XGBRanker.json` | `V3_XGBRanker.json` | same directory |
| `v3/V3_Consensus.json` | `V3_Consensus.json` | same directory |
| `v3/V3_feature_schema.json` | `feature_schema.json` | same directory |

`V2_Consensus_weights.json` is the original `Consensus_Equal_PRIMARY.json` (equal weights of
the three within-reference percentile ranks); `V3_Consensus.json` is the V3 counterpart.

## File hashes and training sample size

SHA-256 of each packaged file, computed on 2026-12-25. Each packaged file is byte-identical
to the research-archive file it was copied from: the original SHA-256 and the packaged
SHA-256 are the same value for every row.

| Generation | Packaged file | Original filename | Original SHA-256 | Packaged SHA-256 | Training n |
|---|---|---|---|---|---:|
| V1 | `v1/V1_RF.joblib` | `final_RF_aligned_fixed_model.joblib` | `51c8ddb3abe6d7001307d76ba369ec4f413e98ad0243f75ab1e9766f6da96768` | `51c8ddb3abe6d7001307d76ba369ec4f413e98ad0243f75ab1e9766f6da96768` | 177 |
| V1 | `v1/V1_CatBoost.cbm` | `CatBoost_v2_original_params__Weight_FCContinuous.cbm` | `4388da04fde887bfc2b3e2475a44a1e33c441aafd3986869c5497a87116f7894` | `4388da04fde887bfc2b3e2475a44a1e33c441aafd3986869c5497a87116f7894` | 177 |
| V1 | `v1/V1_XGBRanker.json` | `final_XGBRanker_D_strong_biased_fixed_model.json` | `08b0b5c36f983e934c450018fec773e71caae8c4905903c1bc33a4e6a8108516` | `08b0b5c36f983e934c450018fec773e71caae8c4905903c1bc33a4e6a8108516` | 177 |
| V2 | `v2/V2_RF.joblib` | `V2_RF_primary.joblib` | `f504d910ad45639d15900b2bd9d5d0c4200ce2e18e23a0a6e53317d943c20b6c` | `f504d910ad45639d15900b2bd9d5d0c4200ce2e18e23a0a6e53317d943c20b6c` | 267 |
| V2 | `v2/V2_CatBoost.cbm` | `V2_CatBoost_FCContinuous_primary.cbm` | `c55572c1b5f0daef207dc838aa850e6d2c81d9a665c2ae6c6416f13b20f97edf` | `c55572c1b5f0daef207dc838aa850e6d2c81d9a665c2ae6c6416f13b20f97edf` | 267 |
| V2 | `v2/V2_XGBRanker.json` | `V2_XGB_Baseline_primary.json` | `885da4ba7a225bf0ea2e64e79b4ba0736228cfe1eb5ef972719d6ef7e0540c3f` | `885da4ba7a225bf0ea2e64e79b4ba0736228cfe1eb5ef972719d6ef7e0540c3f` | 267 |
| V2 | `v2/V2_Consensus_weights.json` | `Consensus_Equal_PRIMARY.json` | `c328207d7a706d10654350167074eb6d2f4dfbf6d2260230e78f6998f7ee2ace` | `c328207d7a706d10654350167074eb6d2f4dfbf6d2260230e78f6998f7ee2ace` | 267 |
| V3 | `v3/V3_RF.joblib` | `V3_RF.joblib` | `24ff9b38e101b6d3c4d8ed5068d43248882921607e0f3ea747df39ee52bb020a` | `24ff9b38e101b6d3c4d8ed5068d43248882921607e0f3ea747df39ee52bb020a` | 318 |
| V3 | `v3/V3_CatBoost.cbm` | `V3_CatBoost.cbm` | `f8316c1df99a71dc12727dbdc8d81c5247cbf2a46ececb7200a9ddfd77ff6f5c` | `f8316c1df99a71dc12727dbdc8d81c5247cbf2a46ececb7200a9ddfd77ff6f5c` | 318 |
| V3 | `v3/V3_XGBRanker.json` | `V3_XGBRanker.json` | `f9161b5f96e24cac405d093d89c38d8545579eade2f07fe6a256df9cf12d3827` | `f9161b5f96e24cac405d093d89c38d8545579eade2f07fe6a256df9cf12d3827` | 318 |
| V3 | `v3/V3_Consensus.json` | `V3_Consensus.json` | `92077358d586204e187ace1d0d1694d3b2b0c72876caf522a318476770beb91d` | `92077358d586204e187ace1d0d1694d3b2b0c72876caf522a318476770beb91d` | 318 |
| V3 | `v3/V3_feature_schema.json` | `feature_schema.json` | `3c9ce37e9a26abbfd93d488f851aa33019d9bfdd8939334d82a177104fa157c9` | `3c9ce37e9a26abbfd93d488f851aa33019d9bfdd8939334d82a177104fa157c9` | 318 |

## Erratum note on `v3/V3_feature_schema.json`

The `catboost_weight` string in this frozen JSON ends with "final all-267 fit may use all
267". That sample size is the V2 generation (267 constructs); the V3 model was fitted on 318
constructs (see `V3_Consensus.json`: `"training_n": 318`). The text is a descriptive note
inside a frozen record — it is not a training parameter and did not affect model fitting.
The file is kept byte-identical to the original archive (`3c9ce37e…fa157c9`); no model binary
or frozen configuration was edited. For V3, read "all-267" in that note as the corresponding
final full-sample fit on all 318 constructs.

Origin of the stale wording (checked against the original archive, 2026-12-25): the string is
hard-coded in the V2 model-freeze export script
`GFP_V2_XGB_Audit_and_ModelFreeze_CANONICAL/GFP_V2_XGB_Audit_Freeze_Package/src/export_keep_models.py`
(line 39, `schema={... 'catboost_weight': 'FCContinuous: clip(2**log2FC,0.5,3.0); during CV
training-fold only; final all-267 fit may use all 267' ...}`), appears in the V2 frozen
`feature_schema.json`, and then reappears unchanged in the V3-era snapshot
`第三轮学习/Final_Model_Frozen_R3n46/code_snapshot/feature_schema.json` from which the packaged
V3 JSON derives. It is therefore a V2 export string carried into the V3 snapshot, not a V3
training setting. V3's own `V3_Consensus.json` records `"training_n": 318`.

## Loading notes

- RF: V1 and V2 `.joblib` files are dicts containing the fitted sklearn `Pipeline` under the
  key `pipeline` (plus `features`, `categorical_features`, `numeric_features`, …); V3 is the
  fitted `Pipeline` itself. `src/analysis/predict_frozen_models.py` handles both shapes.
- CatBoost: `CatBoostRegressor().load_model(...)`. XGBRanker:
  `xgboost.XGBRanker().load_model(...)`. All three expose the same 35 feature names in
  `src/config.py::FEATURES` order.
- Feature order must equal `FEATURES` in `src/config.py`; `s03_models.assert_feature_order`
  rejects a mismatching model, and the helper also checks the stored feature names of all
  three learners before scoring.
- Environment: fit under scikit-learn 1.8.0 (per the frozen pickles); verified stack for the
  package is scikit-learn 1.9.0, catboost 1.2.10, xgboost 3.4.1, Python 3.12.9. Loading under
  1.9.0 may emit `InconsistentVersionWarning`.
- V3 training n = 318; the older `Final46` (n = 46 Round 3) model is **not** included and
  must not be used for the current manuscript numbers.
