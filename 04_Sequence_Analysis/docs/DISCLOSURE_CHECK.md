# Public package disclosure check

Scope: does `04_Sequence_Analysis/` of the N-FORGE Supplementary Code (v1.0) contain, or
allow reconstruction of, protected research assets?

## Files reviewed

| asset class | present? | note |
|---|---|---|
| Real construct IDs | **NO** | only `DEMO0001…` synthetic identifiers |
| Real peptide sequences | **NO** | demo sequences are uniform random draws from 20 residues |
| Real coding DNA | **NO** | demo DNA is codon-mapped from the synthetic peptides |
| Per-construct phenotypes | **NO** | demo phenotype is simulated from a seeded model |
| Per-construct SHAP values | **NO** | no SHAP table ships; S7 reads a user-supplied archive |
| Real motif strings from the study | **NO** | S5 computes motifs at run time from the user's data |
| Full 35-feature matrix | **NO** | only the synthetic demo feature matrix (`demo/data/`) |
| Frozen V3 model artefacts | **NO** | not in this directory; the frozen V3 files are released separately under `../03_N_ExRank/models/v3/`, `models/` here ships a README only |
| Run outputs | **NO** | `outputs/` is not shipped |
| Absolute build paths | **NO** | enforced by `tests/unit/test_portability.py` |

The per-package `Public_Package_Manifest.csv` of the original delivery was superseded when
this repository was assembled; file-level sizes and SHA-256 values for the shipped
Supplementary Code are listed in the repository-root `SHA256SUMS.txt`.

## `models/README.md` (this package)

The RC2 packer excluded the whole `models/` directory, so the loading contract was documented in
the source tree but never shipped. The package ships `models/README.md` and excludes any model
binary from this directory. The file contains:

- artefact names, serialisation formats and the SHAP unit of each model;
- the environment variable and the command to run;
- a statement that the stage stops rather than retrains;
- a description of the digest gate.

It contains **no** path from the build machine, no construct identifier, no sequence, no fold
assignment, no hyper-parameter value beyond what `Methods.md` already publishes, and no digest of
a real artefact. Classification: `PUBLIC-METHODS`.

The packaging rule is therefore: `models/**` is excluded **except** `models/README.md`, and any
future `.joblib` / `.cbm` / `.json` model file placed there must be excluded by extension, so that
the README can never be a back door for a binary.

## Residual risk

The **statistical configuration** is public: feature names, thresholds, seeds, permutation
budgets. Feature names alone do not reveal sequences. A reader who already holds a construct's
peptide could recompute its features — this package supplies the method, not the data.

## Model disclosure status

| artefact | status | note |
|---|---|---|
| RF `.joblib` | **RELEASED** elsewhere | packaged as `03_N_ExRank/models/v3/V3_RF.joblib` (author's decision, 2026-12-25); not in this directory |
| CatBoost `.cbm` | **RELEASED** elsewhere | `03_N_ExRank/models/v3/V3_CatBoost.cbm`; not in this directory |
| XGBRanker `.json` | **RELEASED** elsewhere | `03_N_ExRank/models/v3/V3_XGBRanker.json`; not in this directory |
| archived ranking tables | `PUBLIC-METHODS-CANDIDATE` | aggregate, 35 rows; not shipped in this code package; disclosure is dealt with in the separate data package |
| archived construct-level SHAP tables | `INTERNAL-RESEARCH-ASSET` | per-construct attribution is study data; the full SHAP archive is not part of this code package |

**Model disclosure (2026-12-25):** the author decided to release the frozen Model-0 artifacts
(`02_Model0/models/`) and the frozen N-ExRank V1/V2/V3 artifacts (`03_N_ExRank/models/`) with
the Supplementary Code. This Result 4 package itself contains no model binary; it keeps only
the loading contract in `models/README.md`. SHAP reproduction still needs the frozen V3
archive layout and the archived OOF SHAP tables, neither of which is in this code package.

## A specific check that was added in RC2

`Fig4C_XGB_FINAL_SHAP_LONG.csv` — a display-rescaled table that looks like the analysis object —
is **not** shipped and is explicitly marked `DISPLAY_ONLY_NOT_USED`. It differs from the archived
ranking by up to 1.01e-01, enough to reorder features, and using it as figure source data would
have produced a figure that does not match the reported ranking.

## Verdict

The package as delivered contains no protected asset. The remaining release items are
documented decisions or author-level metadata — aggregate ranking tables not shipped with the
code, and publication identifiers (repository URL, DOI, article citation) to be added to
`../CITATION.cff` once available — not undisclosed content. The repository is released under
the MIT License (root `LICENSE`; software author Xingbin Wang in `CITATION.cff`).
