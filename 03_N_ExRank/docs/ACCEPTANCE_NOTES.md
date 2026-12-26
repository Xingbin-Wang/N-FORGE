# Acceptance notes — what was actually executed

This file records only runs that really happened on the verification machine. Nothing here is
projected or assumed.

> **Historical record (pre-release package).** The runs below were made on the RC2 candidate
> package before the frozen model files were added to `models/`. They are retained unchanged
> as historical acceptance evidence and were not re-run for the N-FORGE Supplementary Code
> v1.0 release. The only release-v1.0 changes to this package are the frozen-model folder,
> the `run_all.py` entry-point/exit-code wording, `predict_frozen_models.py`, and
> documentation; model training/scoring code was not modified.

## Environment

Python 3.12.9 · numpy 2.4.6 · pandas 2.3.3 · scipy 1.17.1 · scikit-learn 1.9.0 ·
catboost 1.2.10 · xgboost 3.4.1 · joblib 1.5.1 · openpyxl 3.1.5 · ViennaRNA 2.7.2 (RNAfold on PATH)
Windows 11 (win32), single machine.

## Runs

| # | Command | Mode | Result |
|---|---|---|---|
| 1 | `python tests/run_tests.py` | test | **77 tests, 0 failures, 0 errors, 0 skipped**, ~4.5 s |
| 2 | `python run_all.py --mode demo` | demo | exit 0, **~23 s**, all 10 stages produced output |
| 3 | `python run_all.py --mode paper` | paper | exit **2**, deliberate refusal: lists the 5 missing evidence tables and the variables to set |
| 4 | `python run_all.py --mode full` | full | exit **2**, deliberate refusal: same plus the missing large frozen artefact |
| 5 | extracted to a fresh directory, then `--mode test` | test | **77/77 pass**, ~10 s |
| 6 | extracted to a fresh directory, then `--mode demo` | demo | exit 0, ~23 s |
| 7 | `05_Test_Runs/internal_regression.py` | internal | **8/8 PASS** against the frozen evidence tables |

## Internal numerical regression detail

| Check | Result |
|---|---|
| Round-1 counts 177 / 168 / 168; `max|log2FC − log2(FC)|` | PASS, 6.22e-15 |
| No peptide carries two different DNA molecules | PASS |
| 27 peptide features vs stored columns | PASS, max abs delta 4.44e-16 (1 ULP) |
| GC + codon features vs stored columns | PASS, max abs delta 3.55e-15 |
| MFE parity, 20 real sequences, RNAfold 2.7.2 | PASS, **max delta 0.00e+00** for both windows |
| consensus = mean of three within-batch percentiles (n = 90) | PASS, 1.11e-16 |
| metric stack vs frozen V3 repeat-1 Consensus | PASS: Spearman 2.1e-06, NDCG 1.5e-06, HR 0.0, EF 2.2e-16 |
| group count vs frozen V3 CV table | PASS, 264 = 264 over 318 rows |

Tolerances are per metric and are printed by the script; none were widened to force a pass. The
~2e-06 on Spearman/NDCG is a tie effect in the rounded frozen prediction column and is
explained in `docs/NDCG_DEFINITION.md`.

## Not executed (and not claimed)

| Item | Status | Reason |
|---|---|---|
| Retraining V1 / V2 / V3 production models | **NOT RUN** | explicit prohibition; also unnecessary — frozen artefacts exist |
| Full 5 x 20 grouped CV on the real 177/267/318 tables | **NOT RUN** | would take hours and would retrain models; the metric stack is validated against frozen OOF instead |
| Million-scale candidate scoring | **NOT RUN** | requires internal libraries |
| Full 110-peptide synonymous search | **NOT RUN** | requires the internal 1.5 M reference distribution |
| Linux / WSL execution | **NOT TESTED** | only `pathlib`-based portability was designed in; no Linux machine was used |
| Frozen model loading parity | **PARTIAL** | models load and warn (sklearn 1.8.0 → 1.9.0); during this historical acceptance run the frozen model files were not in the package, because the release decision had not yet been taken. The author's decision of 2026-12-25 releases them under `models/`; loading was re-checked for v1.0 (all three learners, V1/V2/V3, stored 35-feature names verified) but numeric parity was not re-measured |

## Cross-platform status

| Level | Applies to |
|---|---|
| Actually executed | Windows 11, Python 3.12.9 |
| Designed for, not executed | Linux / macOS (all paths are `pathlib`; RNAfold discovery includes standard POSIX locations) |
| Not tested | any other platform |

`pathlib` is not evidence of portability, so Linux is recorded as untested rather than as
supported.
