# CHANGELOG — historical code → submission code

Every change is classified as one of:

- **A. portability** — paths, configuration, program discovery, entry point, output isolation
- **B. engineering robustness** — input checks, error handling, logging, tests
- **C. scientific method** — a change that can move a number (post-hoc standardisation only)
- **D. documentation / label** — wording, docstrings, display names

No category-C change alters a reported Result 2 number: the frozen models, the frozen label,
the frozen libraries and the frozen experiment are used as-is. Where the *evaluation* method
was standardised (strict cross-validation), the historical numbers are reported alongside the
new ones and the difference is quantified.

## Summary

| Class | Count | Effect on reported results |
|---|---:|---|
| A (portability) | 14 | none |
| B (robustness) | 12 | none (normal inputs) |
| C (scientific method) | 5 | described below; historical values retained |
| D (documentation) | 6 | none |

---

## A. Portability

| # | File | Change | Effect |
|---|---|---|---|
| A1 | `src/config.py` (new) | Central `pathlib` configuration; paths derived from `Path(__file__)`; two data roots (small / large); env overrides | none |
| A2 | all stages | Hard-coded `C:\Users\...\Desktop\...` inputs replaced by `common.paths.locate()` | none |
| A3 | `src/common/paths.py` (new) | Logical-name input resolution across two roots with an actionable error message | none |
| A4 | `run_all.py` (new) | Single entry point, three modes, per-run output directory, per-stage logging | none |
| A5 | `run_all.py` | Refuses a non-empty output directory (output isolation) | none |
| A6 | `src/common/rnafold_utils.py` (new) | RNAfold discovery order, version reporting, safe subprocess, no shell | none |
| A7 | `src/common/rnafold_utils.py` | Windows `C:\Program Files (x86)\ViennaRNA Package\RNAfold.exe` is now one candidate among several, not the only path | none |
| A8 | `src/features/features_model0.py` | Translation implemented locally (codon table) instead of Biopython, removing a dependency | none (identical output) |
| A9 | `src/model0/models.py` | Frozen artifact loading validated against the 41-feature order | none |
| A10 | `src/library/07_library_score.py` | Chunked scoring of 1M candidates (bounded memory); outputs to the run directory | none |
| A11 | `src/12_tables.py` (new) | Supplementary tables assembled from stage outputs | none |
| A12 | `tests/` (new) | unittest suite + fixtures, no hard-coded paths | none |
| A13 | `run_all.py` | `RESULT2_CAT_THREADS` / `thread_count` exposed: unlimited threads degraded CatBoost wall time ~6× on the verification machine | none to results; ~1e-6 drift possible from summation order |
| A14 | `run_all.py` | Each model is evaluated in its own process (same reason) | none |

## B. Engineering robustness

| # | File | Change | Effect |
|---|---|---|---|
| B1 | `common/validation.py` | Column / dtype / sequence / uniqueness checks with explicit messages | none |
| B2 | `omics/omics_te.py` | CDS join normalises the `ncbi_` prefix on both sides and raises if >10% of rows are lost (the historical inner join could silently return 0 rows) | none on valid input |
| B3 | `omics/omics_te.py` | Non-positive replicate values counted and reported (they would make `log2` undefined) | none (count is 0) |
| B4 | `features/features_model0.py` | MFE failure returns an explicit status; the missing flag is set before `fillna(0)`, as historically | none |
| B5 | `common/rnafold_utils.py` | Timeout, non-zero exit and unparseable output are distinct statuses; never mapped to MFE = 0 | none |
| B6 | `transfer/09_transfer.py` | Refuses to impute missing fluorescence replicates | none (none exist) |
| B7 | `transfer/10_round1.py` | Asserts `Mean == mean(RF1..3)` and `log2FC == log2(Mean)` | none |
| B8 | `library/07_library_score.py` | Fails if the `seq_id` join loses rows | none |
| B9 | `selection/08_selection.py` | Fails if stage 07 output is absent instead of producing an empty selection | none |
| B10 | all stages | Non-zero exit on failure; `run_all` stops at the first failing stage | none |
| B11 | `run_all.py` | Inputs hashed after the run; `software_versions.json`, `rnafold_environment.json` recorded | none |
| B12 | `tests/test_pipeline.py` | Static check that no absolute path exists in `src/` | none |

## C. Scientific method (post-hoc; historical values retained)

| # | Item | Historical | Standardised | Why it is category C |
|---|---|---|---|---|
| C1 | Model-0 internal evaluation | single 80/20 hold-out, global scaler before the split, CatBoost early stopping on the hold-out | 5-fold × 5 repeats, all preprocessing inside the outer training fold | the reported internal metric is now leak-free; historical numbers are reproduced separately |
| C2 | Correlation reporting unit | fold-level mean | per-repeat complete-OOF mean ± SD (primary), consensus OOF and fold-level reported alongside | three different quantities; mixing them was the main reporting risk |
| C3 | Lasso alpha selection with scaling | scaler fitted before the split, then `LassoCV` | `Pipeline(StandardScaler, LassoCV)` is a limited implementation comparison; the scaler is fitted once outside `LassoCV`'s internal alpha CV and the three constant columns are also scaled. It is **not** a fully nested inner-preprocessing control. | measured; difference ≤ 0.0002 |
| C4 | Transfer confidence intervals | none reported | i.i.d. bootstrap **and** cluster bootstrap over identical DNA sequences | nine designs share a DNA; resampling rows overstates independence |
| C5 | OOF decile inference | Mann–Whitney p quoted | deciles labelled descriptive; permutation backgrounds reported instead | the grouping is model-defined, so an ordinary two-sample test is not external validation |

Measured consequences of C1–C3 (identical folds, 2 repeats):

| Configuration | Lasso | RF | CatBoost |
|---|---|---|---|
| fold-internal scaler (strict) | 0.1822 | 0.1866 | 0.2017 |
| global scaler (historical) | 0.1823 | 0.1865 | 0.2017 |
| early stopping on the test fold (historical) | — | — | 0.2031 |
| fixed 2,000 iterations, no early stopping | — | — | 0.1790 |

Neither historical irregularity inflates the metric. Early stopping contributes +0.0227.

## D. Documentation / labels

| # | Item | Change |
|---|---|---|
| D1 | `pos1_*` | Docstring states that `pos1` is P2, not P1 (the historical code was correct; the name invites misreading) |
| D2 | `out_of_range` | Documented as a feature-range screen, not a multivariate OOD test |
| D3 | ensembles | The candidate-selection (percentile-rank) and transfer (z-score) ensembles are named separately everywhere |
| D4 | `TE_residual` | Documented as an omics proxy; the residualisation is reported as nearly a no-op (ρ = 0.9990) |
| D5 | 200-design panel | Documented as hand-assembled from the pools; no automation is implied |
| D6 | MFE | Documented that 81.1% of 15-nt natural sequences have a genuine MFE of 0.00 |

## Superseded scripts (not shipped, recorded for provenance)

| Script | Problem | Replacement |
|---|---|---|
| Phase 1 `v04_strict_cv.py` | CatBoost early-stopping validation set was left inside the training set, so early stopping never triggered and the protocol was not leak-free | `src/model0/04_strict_cv.py` (train 80% / early stop 20%) |
| Phase 1 `v04b_strict_cv_lean.py` | same defect, plus mixed-model execution | same |
| `check_model_performance.py` (historical) | reads an obsolete 132-row table and does not reproduce the paper values | `src/transfer/09_transfer.py` |

---

## v1.0 (2026-11-26) — external-review fixes and asset separation

| # | Class | Change | Effect on frozen science |
|---|---|---|---|
| V1 | B | `run_all.py` applies `--data-root`, `--data-root-big`, `--model-dir` to `os.environ` before importing `config`; main process, pre-check, hashing, children and validation share one configuration. Added integration test with a real external data directory. | none |
| V2 | B | `src/common/round1_guard.py` hard gate: unique Experiment-ID, exact 163-design join, Experiment-ID↔DNA equality, 30 nt / ATG / 10-aa translation, 154 unique DNA, natural-reference exclusion, frozen-prediction tolerance. Duplicate authoritative DNA is reported, not rejected. | none; refuses mismatched inputs |
| V3 | B | Acceptance accounting: required output existence, PASS/FAIL/SKIPPED/NOT TESTED, `acceptance_report.json`; a missing expected result is FAIL; a paper run with skipped stages is INCOMPLETE. | none |
| V4 | B | 5-repeat paper CV anchor tolerance tightened to 0.005 (quick smoke CV keeps 0.05); documented basis is floating/summation order, not test convenience. | none |
| V5 | B | `rank_disagreement` restored to the historical sample SD of three `rank_pct` columns (source: both historical ensemble scripts, line 169; 200-design script, line 183). Earlier max−min substitution was wrong. | changes secondary ordering only; does not change the two library intersection counts |
| V6 | C | OOF top/bottom split: equal-count `qcut` D10−D1 (n=309/309, Δ=1.3677, effect size and CI on the same samples) is now formal; fixed-score ≥0.9 vs ≤0.1 (Δ=1.4601) is a separate historical supplementary file. Conditional permutation uses the equal-count masks. | descriptive regrouping only; no model retraining |
| V7 | B | `src/features/batch_features.py` new reusable entry point for external 30-nt DNA tables: format checks, translation check, 41 features in fixed order, shared RNAfold, batching, optional frozen-model scoring. | none |
| V8 | A | `--mode demo` + synthetic `demo/` assets: complete non-sensitive flow without real libraries or real designs; top/bottom 10% is explicitly a demo parameter. | none |
| V9 | D | Methods/README/CHANGELOG corrected: scaler covers 38 non-categorical columns (35 varying + 3 constant); Lasso description is outer-fold-only, not fully nested; historical irregularities "small effect in completed paired tests"; RNAfold full 3,084-sequence regression; authoritative vs pre-imputation missingness distinguished. | none |
| V10 | A/D | Public methods package separated from internal research assets. Real sequences, libraries, fluorescence tables, per-candidate outputs and historical source archive are excluded from the public package and indexed separately. | none |

Science status: no frozen model, frozen label, frozen library, authoritative 177-row table
or previously reported main result was modified.
| V11 | B | `library/07_library_score.py` 向 `mark_out_of_range` 显式传入 41 特征中的 38 个非类别列与 3 个类别列；训练主表中的 `GENEID`/`TE_residual`/`mRNA_30nt` 不参与范围筛查 | 修复首次完整 paper 运行中 library 阶段将辅助列误判为缺失特征的问题；冻结交集基准不变 |
| V12 | B | 验收修正：Round-1 守卫产物路径改为 `09_Transfer/`；来源核查优先读取冻结 216 构建体主名册（200 人工 + 16 天然，其中 2 条未测），不再用 177 表的 14 条天然参考误作 attempted 总数 | 恢复权威 n_attempted=216；主名册为内部数据，不进入公开包 |

---

## v1.0.1 (2026-11-26) — final focused patch

| # | Class | Change | Effect |
|---|---|---|---|
| V101-1 | B/C | Stage 08 re-attaches the 34 numeric + 3 categorical clustering features from the frozen `FEATURES-100w_*` tables by unique `seq_id`; checks row count, completeness, missing values and duplicate IDs | restores the historical KMeans path; four pools now obtain 12 clusters each |
| V101-2 | B | `cluster_candidates` / `require_cluster_features` raise `ClusterInputError` on missing features or single-cluster collapse in formal mode; demo must opt in via `allow_single_cluster=True` | no silent single-cluster PASS |
| V101-3 | B | `selection_summary` records planned K, actual K, feature count, duplicate selected peptides, Hamming constraint and selection status; Stage 08 writes `cluster_audit.json` | auditable clustering/selection |
| V101-4 | B | `run_all.py` acceptance now checks planned K=12, actual K=12, Hamming constraint and zero duplicate selections for all four pools | regression guard |
| V101-5 | B | Tests split into `public` (no real design/library/177 data) and `internal` (exact regression on owner data); RNAfold-dependent public tests are SKIPPED when absent; `run_tests.py --scope` added | public package independently testable |
| V101-6 | A/D | Public package excludes internal test file/log; internal review package excludes real pools, selection tables, 200-design/177 tables, ID maps and per-row outputs; adds internal data index | asset protection |

Frozen results: intersection counts unchanged (2,232/1,412; 2,137/1,346). The hand-picked
200-design panel is untouched. Main scientific results are unaffected; only the previously
broken algorithmic clustering/selection step is restored.
