# Methods to code mapping

One row per methods paragraph. `Original_Source` is the historical script that produced the
frozen number; `Formal_Source` is where the method now lives. Column descriptions and the
config keys are in `config/canonical.yaml`.

| ID | Analysis | Formal source | Function | Evidence | Limitation |
|---|---|---|---|---|---|
| M1 | Dataset assembly and integrity gate | `src/stages/s1_dataset.py` | `build(), run()` | REPRODUCED | feature matrix has no key; positional alignment asserted row by row |
| M2 | 35-feature definition | `src/stages/s1_dataset.py` | `FEATURES, CAT, CONT` | CONFIRMED | definitions inherited unchanged |
| M3 | Informative-block criteria | `src/common/stats.py` | `informative_blocks()` | REPRODUCED | the 0.80 share is a leverage flag, never an exclusion rule |
| M4 | Block-adjusted OLS with CR1 | `src/common/stats.py` | `fit_block_adjusted()` | REPRODUCED | max |delta beta| 4.9e-07 vs the frozen table |
| M5 | Family and global BH | `src/common/stats.py` | `bh_fdr()` | REPRODUCED | counts 4 / 3 |
| M6 | Two-stage blocked permutation | `src/common/stats.py` | `blocked_permutation(), two_stage_permutation()` | REPRODUCED | 31/31 permutation p exact |
| M7 | Three multiplicity views | `src/stages/s3_permutation.py` | `run()` | REPRODUCED | 4 / 3 / 2 |
| M8 | 13 local descriptors | `src/common/sequence.py + src/stages/s4_local.py` | `local_features(), run()` | REPRODUCED | 13/13 exact |
| M9 | Model B full-sample z regression | `src/common/stats.py` | `fit_model_b()` | REPRODUCED | no informative-block filter; beta recovered as beta_std/sd |
| M10 | LOBO on Model A | `src/common/stats.py` | `lobo_model_a()` | REPRODUCED | Model A only; scope corrected in the documentation |
| M11 | Exact motif scan | `src/stages/s5_motif.py` | `scan_exact()` | REPRODUCED | 236 preferred; beta, p and four BH views exact |
| M12 | Class motif scan | `src/stages/s5_motif.py` | `scan_class()` | REPRODUCED | 3418 rows; modelled floor differs from the exact scan |
| M13 | Position omnibus | `src/stages/s6_position.py` | `omnibus()` | REPRODUCED | n = 313 by design; P2 F = 2.102923, q = 0.047207 |
| M14 | Position-residue contrasts | `src/stages/s6_position.py` | `residues()` | REPRODUCED | 163 rows including 58 non-estimable; BH within position |
| M15 | Position-pair interactions | `src/stages/s6_position.py` | `pairs()` | REPRODUCED | F and p exact; no pair reaches BH q < 0.05 |
| M16 | Three-model SHAP verification | `src/stages/s7_shap.py` | `verify_sources(), cross_model()` | REPRODUCED | 18 checks; display-rescaled XGB table excluded from use |
| M17 | XGBRanker OOF SHAP reconstruction | `src/stages/s7_shap.py` | `reconstruct_xgb()` | REPRODUCED | replay 6360/6360, max |delta| 1.11e-16; post hoc SHAP, ranking-margin units |
| M18 | Figure 4 source tables | `src/stages/s8_figure_data.py` | `run()` | REPRODUCED | derived from stage outputs only; no value typed |

Status legend: `REPRODUCED` a re-run matched the frozen values · `CONFIRMED` verified from
code without a numeric comparison · `PARTIAL` reproduced with a documented gap.

No row is `PARTIAL` in RC2. The residual limitations are stated in
`REMAINING_OPEN_ISSUES.md` and concern scope (O1, O2, O7, O8), not agreement with a frozen value.
