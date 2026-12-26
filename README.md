# N-FORGE

N-FORGE (*N-terminal Feedback-guided Optimization and Ranking for Gene Expression*) is a
computational framework for designing N-terminal coding sequences of the ten-amino-acid
design window in *Komagataella phaffii* (*Pichia pastoris*). It combines a natural-omics
prior model, task-specific machine-learning ranking models and experimental feedback to
propose, score and iteratively refine N-terminal decapeptides for heterologous protein
expression.

This repository contains the computational code, reference inputs and released frozen models
for the first four results of the study (release **v1.0.0**, MIT License).

## Overview

1. **N-terminal sequence window analysis** (`01_Sequence_Window/`): proteome quality control,
   position-specific amino-acid composition, positional enrichment, total variation distance
   and bootstrap analysis, and tetrapeptide scoring.
2. **Natural omics-informed prior modelling** (`02_Model0/`): integration of transcriptome and
   proteome data, the TE_residual target, 41-feature N-terminal coding-sequence encoding,
   Model-0 training and evaluation, candidate-library generation and scoring, and Round 1
   transfer evaluation.
3. **Iterative N-ExRank learning and candidate design** (`03_N_ExRank/`): task-specific
   ranking models (N-ExRank V1–V3), consensus percentile scoring, candidate generation,
   synonymous-codon search, selection, sequence-space analysis, grouped cross-validation and
   prospective evaluation.
4. **Sequence–phenotype association and model interpretation** (`04_Sequence_Analysis/`):
   block-adjusted feature–phenotype association, permutation analysis, local physicochemical
   descriptors, motif and position-specific analyses, and out-of-fold SHAP interpretation.

Result 5 of the study (cross-target expression and metabolic production validation) is an
experimental validation section and involves no independent custom computational code; it is
therefore not included in this repository.

## Repository Structure

```
N-FORGE/
├── 01_Sequence_Window/          Result 1 computational package
│   ├── data/                    reference proteome, historical tetrapeptide frequencies
│   ├── src/  tests/  expected_results/
│   ├── run_all.py  requirements.txt  environment.yml
│   └── README.md  Methods.md  CHANGELOG.md
├── 02_Model0/                   Result 2 computational package (+ frozen Model-0 in models/, demo/)
├── 03_N_ExRank/                 Result 3 computational package (+ frozen N-ExRank V1/V2/V3 in models/, configs/, docs/, demo/)
├── 04_Sequence_Analysis/        Result 4 computational package (+ config/, docs/, demo/, scripts/, reference/)
├── .gitignore
├── .gitattributes
├── README.md
├── LICENSE
├── CITATION.cff
├── METHODS_CODE_MAP.csv         Code ID → module → script → manuscript Methods section
└── SHA256SUMS.txt               SHA-256 of every released file except itself
```

Each Result directory is a self-contained Python package with its own `run_all.py`,
`requirements.txt`, documentation and tests. The packages share no code at run time by design;
a few helpers appear in more than one package because the four analyses were validated
independently.

## Code Module Index

Thirty-eight numbered computation modules (`01_01` … `04_08`) are listed in
[`METHODS_CODE_MAP.csv`](METHODS_CODE_MAP.csv) with their function, source files, entry point,
required input and expected output. The same numbers appear in each package README.

| Range | Package | Modules |
|---|---|---|
| 01_01–01_07 | [`01_Sequence_Window`](01_Sequence_Window/README.md) | proteome QC · amino-acid frequency · positional enrichment · total variation distance · bootstrap · sensitivity · tetrapeptide scoring |
| 02_01–02_13 | [`02_Model0`](02_Model0/README.md) | omics integration · TE_residual · 41-feature extraction · Model-0 training · strict CV · label permutation · decile evaluation · candidate-library generation · library scoring · candidate selection · Round 1 phenotype processing · transfer evaluation · transfer sensitivity |
| 03_01–03_10 | [`03_N_ExRank`](03_N_ExRank/README.md) | training-data preparation · 35-feature extraction · model training · consensus scoring · candidate generation · codon optimization · candidate selection · sequence-space analysis · grouped CV · prospective evaluation |
| 04_01–04_08 | [`04_Sequence_Analysis`](04_Sequence_Analysis/README.md) | analysis dataset · global association · permutation · local descriptors · motif analysis · position-specific analysis · out-of-fold SHAP · figure/table data |

## Software Requirements

- **Python 3.12.9** is the interpreter used for verification. Other versions are not claimed
  to be supported.
- Dependencies are declared per Result directory (`requirements.txt`; `environment.yml` for
  conda). Install each Result separately — the four packages were validated with their own
  environments:
  - Result 1: see `01_Sequence_Window/requirements.txt`;
  - Results 2–3: numpy, pandas, scipy, scikit-learn, joblib, CatBoost, XGBoost
    (`02_Model0/requirements.txt`, `03_N_ExRank/requirements.txt`);
  - Result 4: numpy, pandas, scipy, scikit-learn, XGBoost, CatBoost, shap
    (`04_Sequence_Analysis/requirements.txt`; `requirements-lock.txt` records the exercised
    versions).
- **External software**: ViennaRNA `RNAfold` is required only for the MFE features of Results 2
  and 3. It is not bundled; install it through your package manager or conda (see
  `environment.yml`). Features that need it degrade gracefully where documented, and demo mode
  substitutes a placeholder MFE.
- Frozen models were fitted under scikit-learn 1.8.0; loading them with a newer scikit-learn
  may emit an `InconsistentVersionWarning`.

## Installation

Download the repository archive from GitHub and unpack it (or clone the repository once its
URL is available), then install the dependencies of each Result directory you intend to use:

```bash
cd N-FORGE
cd 03_N_ExRank            # or 01_Sequence_Window, 02_Model0, 04_Sequence_Analysis
python -m venv .venv
# Windows: .venv\Scripts\activate        Linux/macOS: source .venv/bin/activate
python -m pip install -r requirements.txt
```

No package installation step (`setup.py`, `pyproject.toml`) is provided or required.

## Quick Start

Each package is operated through its own `run_all.py`. Runs write to a fresh
`outputs/<run>/` directory and refuse to reuse a non-empty one. `python run_all.py --help`
lists the modes and options.

**Result 1 — shipped reference inputs only**

```bash
cd 01_Sequence_Window
python run_all.py                    # full pipeline, 5,000 bootstrap iterations (paper value)
python run_all.py --core-only        # QC → frequency → enrichment → TV only
python run_all.py --bootstrap 200    # fast check, NOT the paper value
python tests/run_tests.py
```

**Result 2 — separate demo, test and protected-data modes**

```bash
cd 02_Model0
python run_all.py --mode demo        # synthetic demonstration, not a research result
python run_all.py --mode test        # or: python tests/run_tests.py --scope public
python run_all.py --mode paper --data-root <omics-and-table-dir> --data-root-big <frozen-library-dir>
```

`paper` and `full` require the research inputs that are not part of this repository;
`full` additionally invokes RNAfold.

**Result 3 — explicit partial scope of the paper/full entry point**

```bash
cd 03_N_ExRank
python run_all.py --mode test        # public unit tests, no data needed
python run_all.py --mode demo        # synthetic end-to-end demonstration
python run_all.py --mode paper --data-root <data-dir>   # input check + stage 01 (data assembly) only
```

`--mode paper` and `--mode full` check for the research inputs (exit code 2 if missing), then
execute **stage 01 (data assembly) only** and exit with code 3 (PARTIAL), listing the stages
they did not run. No single command reproduces the full Result 3 analysis; model training,
scoring, candidate generation and evaluation are Python stage functions under
`03_N_ExRank/src/stages/` with documented call signatures in
[`03_N_ExRank/README.md`](03_N_ExRank/README.md).

Frozen-model inference for Result 3 (no retraining):

```bash
cd 03_N_ExRank
python src/analysis/predict_frozen_models.py --model-version v3 \
    --features features.csv --out predictions.csv
```

**Result 4 — separate demo, test, paper and archive modes**

```bash
cd 04_Sequence_Analysis
python run_all.py --mode test        # no input needed
python run_all.py --mode demo        # synthetic pipeline
export RESULT4_DATA_ROOT=/path/to/protected/inputs      # not included in this repository
python run_all.py --mode paper
export RESULT4_SHAP_ARCHIVE=/path/to/SHAP_ARCHIVE
export RESULT4_V3_ARCHIVE=/path/to/V3_Final_Model
python run_all.py --mode archive
```

## Pretrained Models

Frozen model artefacts released with this repository (author-approved, 2026-12-25):

- **Model-0** (`02_Model0/models/`): Lasso, Random Forest, CatBoost and the feature scaler
  (`lasso_model-GM.pkl`, `rf_model-GM.pkl`, `catboost_model-v2-GM.cbm`,
  `scaler_features.pkl`). Loading notes and feature order:
  [`02_Model0/models/README.md`](02_Model0/models/README.md).
- **N-ExRank** (`03_N_ExRank/models/`): three generations, each with Random Forest (`.joblib`),
  CatBoost (`.cbm`) and XGBRanker (`.json`), plus consensus records and the 35-feature order:

  | Generation | Training samples | Directory |
  |---|---|---|
  | V1 | 177 | `03_N_ExRank/models/v1/` |
  | V2 | 267 | `03_N_ExRank/models/v2/` |
  | V3 | 318 | `03_N_ExRank/models/v3/` |

  File names, original and packaged SHA-256 hashes, the V3 feature-schema erratum note and
  loading notes: [`03_N_ExRank/models/README.md`](03_N_ExRank/models/README.md).

Model loading and scoring contract:

- Feature order must equal `FEATURES` in the package configuration (`02_Model0/src/config.py`,
  `03_N_ExRank/src/config.py`; the V3 order is also stored in
  `03_N_ExRank/models/v3/V3_feature_schema.json`).
- For N-ExRank,
  [`03_N_ExRank/src/analysis/predict_frozen_models.py`](03_N_ExRank/src/analysis/predict_frozen_models.py)
  loads a chosen generation and scores a 35-feature table. Three scoring scopes are distinct:
  - **Raw model predictions** (default): `pred_RF_log2FC`, `pred_CatBoost_log2FC`,
    `pred_XGB_raw`.
  - **Within-batch percentile ranking** (`--percentile-scope current-batch`): percentiles are
    computed within the submitted batch only and are **not** historical library percentiles.
  - **Reference-based consensus scoring** (`--percentile-scope reference-population
    --reference-features <file>`): percentiles and the 1:1:1 consensus are computed against an
    explicit ranking reference population that the user supplies.

The frozen models predict only within the 35-feature (N-ExRank) or 41-feature (Model-0) input
contracts stated in the respective package documentation. No model was retrained for this
release.

## Data Availability

Included in this repository:

- the computational code for Results 1–4;
- reference data: the *K. phaffii* GS115 reference proteome, the historical tetrapeptide
  frequency table, the codon-usage table and the feature dictionary;
- minimal synthetic example data for demonstration and tests;
- model configuration records and the frozen models listed above.

Not included (organised separately as research data assets, not yet deposited):

- the transcriptome and proteome matrices and the Model-0 training table;
- construct-level sequence tables, measured phenotypes and the Round 1–3 master tables;
- the two million-scale candidate libraries of Result 2;
- the complete frozen V3 archive and the per-construct out-of-fold SHAP tables.

Raw plate-level fluorescence readings are not part of the analysis archive; their archiving
and sharing status has not been confirmed. No data repository DOI or URL is asserted here.

## Reproducibility Scope

- The code reproduces the **methods and statistics** of Results 1–4 from the described inputs.
  Complete numerical reproduction of Results 2–4 requires the research data assets listed
  above; `demo` and `test` runs use synthetic inputs and must not be reported as results.
- Known limitations carried over from the validated packages:
  - Result 1: the historical tetrapeptide frequency table reproduces the all-5,040-protein
    basis and differs from the 5,034-protein primary set in one cell (kept verbatim);
    experimental fluorescence normalisation was performed outside the code.
  - Result 2: the two million-scale candidate libraries have no recorded random seed;
    `TE_residual` is an omics-derived proxy for translation efficiency; the z-score ensemble
    used for transfer evaluation is not the percentile consensus of Result 3.
  - Result 3: two different synonymous-codon searches were used in Round 2 and Round 3;
    Round 2 sampled variants cannot be regenerated bit-for-bit; the three model generations
    are different data states, not a monotone improvement series; the `paper`/`full` entry
    point executes stage 01 only (exit code 3).
  - Result 4: RF and CatBoost SHAP values are archive-verified rather than recomputed; the
    position–residue permutation refits were not re-executed; 16 sequence groups span two
    selection blocks; 95 % intervals use 1.96 while p values use t(dof).
  - Historical software stacks were only partially recorded (scikit-learn 1.8.0 is recovered
    from the frozen pickles); verification was performed on Windows 11 only, with no
    Linux/WSL run.
- `SHA256SUMS.txt` lists the SHA-256 of every released file except itself. Text files are
  stored and checked out with LF line endings (see `.gitattributes`); frozen model artefacts
  and binary files are byte-identical to the original archive.
- Tests and acceptance records in the packages were produced in earlier validation rounds;
  this release was assembled from those packages without re-running the full analyses.

## Citation

Citation metadata is provided in [`CITATION.cff`](CITATION.cff):

> Wang, X. *N-FORGE* (Version 1.0.0) [Computer software].

The author list of the associated article is separate from the software citation above. A
DOI, repository URL and article citation will be added once they are available.

## License

The original code and documentation in this repository are released under the
[MIT License](LICENSE) (Copyright (c) 2026 Xingbin Wang). The frozen Model-0 and N-ExRank
V1/V2/V3 model artefacts released here are covered by the same license.

The MIT License does not extend to: research data that are not included in this repository
or that are distributed separately; third-party data or software (for example, the ViennaRNA
Package, which is installed separately and governed by its own license); or the manuscript
text, figures and supplementary materials.

## Contact

Xingbin Wang

## Provenance

The repository was assembled on 2026-12-25 from the four validated project packages:

| Result | Base package (project archive) | Original version |
|---|---|---|
| 1 | `Result1_Submission_Ready_Code_v1.0` | v1.0 |
| 2 | `Result2_Final_Code_Release_20261126/04_Public_Package/Result2_Public_Methods_Code_v1.0.1` | v1.0.1 |
| 3 | `Result3_Final_Code_Closeout_RC2_20261127/Result3_Public_Methods_Code_v1.0_RC2` | v1.0 RC2 |
| 4 | `RESULT4_FINAL_CLOSEOUT_RC2_FINAL/01_PUBLIC_METHODS_CODE/Result4_Public_Methods_Code_RC2_FINAL` | RC2_FINAL |

Changes made while assembling the public code (Supplementary Code v1.0): English READMEs
rewritten for the repository; superseded release manifests/checksums removed; one early
exploratory script removed from Result 1 with its reference removed from the entry point;
frozen N-ExRank model files added with a per-file SHA-256 provenance table; helpers added for
Figure 3B classical MDS (`03_N_ExRank/src/analysis/sequence_space_mds.py`) and frozen-model
inference (`03_N_ExRank/src/analysis/predict_frozen_models.py`); Methods-section mapping
corrected to the current manuscript numbering; Result 3 entry point repaired and its partial
scope stated explicitly; local absolute paths removed from public documentation.

Release v1.0.0 (GitHub release preparation): MIT License adopted; citation metadata completed
for the software author; Git configuration added (`.gitignore`, `.gitattributes`); text files
normalised to LF line endings; repository README rewritten. No computational formula, model
parameter, threshold, seed, feature definition or statistical method was modified.
