# models/ — frozen Model-0 artifacts

Frozen after training on the 3,084 natural genes (41-feature space, target TE_residual).
`src/model0/models.py` loads these files by the names below and validates the 41-feature
order against `features/features_model0.py::FEATURE_ORDER`; do not rename, reorder or refit.

Licence: these frozen Model-0 artefacts are released with the code under the repository MIT
License (root `LICENSE`, Copyright (c) 2026 Xingbin Wang). The files are kept byte-identical
to the original frozen archive; see `SHA256SUMS.txt` at the repository root.

| File | Model | Role |
|---|---|---|
| `lasso_model-GM.pkl` | Lasso regression | prediction |
| `rf_model-GM.pkl` | Random Forest regressor | prediction |
| `catboost_model-v2-GM.cbm` | CatBoost regressor | prediction |
| `scaler_features.pkl` | StandardScaler for the 38 numeric features | applied before Lasso / RF |

## Loading contract

- Feature order: `FEATURE_ORDER` in `src/features/features_model0.py` (41 features; 3 of them
  categorical: `pos1_category`, `pos2_category`, `pos3_category`).
- The scaler is fitted on the natural training set and covers the 38 numeric features only;
  categorical features pass through unchanged.
- Loading is validated at run time: a frozen model whose column set/order deviates from the
  package raises `ModelIntegrationError`.
- Environment: models were produced with scikit-learn 1.8.0 (read from the pickles); another
  version may raise `InconsistentVersionWarning`. Python ≥ 3.10, numpy, pandas,
  scikit-learn, catboost, joblib are required.
- Historical Model-0 fit seed: 42.

## Provenance

These are the four files that shipped in `models/` of the original Result 2 public methods
package (`Result2_Public_Methods_Code_v1.0.1`, files unchanged). They are included in this
distribution by the author's decision (2026-12-25) to release the frozen model files.
