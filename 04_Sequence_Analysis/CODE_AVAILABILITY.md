# Code and data availability

## Code

The analysis code for Result 4 is provided as `04_Sequence_Analysis/` of the N-FORGE
Supplementary Code (v1.0). It contains the statistical association analysis, the motif and
position analyses, and the out-of-fold SHAP verification and reconstruction logic. It is
designed to run without the study data: `python run_all.py --mode test` needs no input at
all, and `--mode demo` runs the full pipeline on synthetic data.

Licence: the repository is released under the MIT License (Copyright (c) 2026 Xingbin Wang).
The licence text and citation metadata are at the repository root (`../LICENSE`,
`../CITATION.cff`).

Reproducing the published numbers requires the protected inputs, which are supplied separately
as the research data package.

## Data

The construct-level master table (peptide, 30-nt coding DNA, round, block, phenotype and the
35 canonical features) is a research data asset. It is not distributed with this code
package; real research data are organised separately from the Supplementary Code.

Raw plate-level fluorescence readings are **not** part of the analysis archive
(`docs/REMAINING_OPEN_ISSUES.md` O5): `Mean_FC` is the per-construct aggregate over biological
replicates, and the plate-level values are not reproduced here. Whether raw plate files can be
archived or shared is to be confirmed by the authors; availability must not be assumed.

## Models

The three V3 components (random forest, CatBoost, XGBRanker) are frozen binary artefacts. They
are released with this Supplementary Code under `../03_N_ExRank/models/v3/` (author's decision,
2026-12-25); this package keeps only the loading contract in `models/README.md`.

The SHAP stage (`--mode archive`) additionally needs two assets that are **not** part of this
code package: the full frozen V3 archive layout (canonical trainer snapshot, CV splits,
archived OOF predictions, feature matrix and master table) and the archived OOF SHAP tables.
Both are gated on environment variables; without them the stage stops and says why, rather
than retraining an approximate model. The three model files in `../03_N_ExRank/models/v3/`
alone do not satisfy the `RESULT4_V3_ARCHIVE` contract.

## Environment

Python 3.12 (verified 3.12.9) with numpy, pandas and scipy for the statistical stages; the
SHAP stage additionally needs scikit-learn 1.9.0, xgboost 3.4.1, catboost 1.2.10 and shap
0.51.0. `requirements.txt` and `environment.yml` pin the versions that were actually
exercised.
