# Reproduction guide

## 0. What you need

| item | what it is | how to obtain |
|---|---|---|
| this package | methods code | — |
| `RESULT4_DATA_ROOT` | six protected CSV files | from the corresponding author |
| `RESULT4_SHAP_ARCHIVE` | seven archived SHAP tables | from the corresponding author |
| `RESULT4_V3_ARCHIVE` | frozen V3 model package | Result 3 code release |

None of the three archives is shipped here. `models/README.md` documents the loading contract for
the V3 package: environment variable, digest gate, and the hard stop when the archive is absent.

## 1. Test the code without any data

```bash
python run_all.py --mode test
```

Expected: `TOTAL run=53 failures=0 errors=0` (the regression tests are skipped without data).

## 2. Run the synthetic demo

```bash
python run_all.py --mode demo
```

Expected: S1–S6 and S8 `PASS`, S7 `NOT TESTED`, `ACCEPTANCE: PASS`.

## 3. Reproduce the paper statistics

```bash
export RESULT4_DATA_ROOT=/path/to/Result4_Protected_Reproduction_Data_RC2
python run_all.py --mode paper
```

Runtime is dominated by S3 and S5, both permutation-bound. Expect tens of minutes.

Check the run:

```bash
python scripts/validate_outputs.py outputs/paper_YYYYMMDDTHHMMSS
```

## 4. Add the SHAP chain

```bash
export RESULT4_SHAP_ARCHIVE=/path/to/SHAP_ARCHIVE
export RESULT4_V3_ARCHIVE=/path/to/V3_Final_Model_v1
python run_all.py --mode archive
```

S7 does four things, in this order:

1. SHA-256 every archived SHAP table before reading it.
2. Verify that each model's construct-level table reproduces its ranking table — identical
   feature order and mean |SHAP| within 1e-6 — and that the top-10 sets agree.
3. Reconstruct the 100 canonical XGBRanker fold models and require the replayed within-fold
   percentiles to match the archived OOF table row by row.
4. Emit the three-model ranking plus the top-10 union and intersection.

If the replay gate fails, S7 raises and the stage is marked `FAIL`. It never falls back to an
approximate model.

## 5. Regression anchors

```bash
export RESULT4_RUN_DIR=outputs/paper_YYYYMMDDTHHMMSS
python tests/run_tests.py
```

Expected: 53 tests, no failures, no skips. `expected_results/anchors.json` records where each
anchor came from; none was produced by this package. Static count: unit 25 · data_contract 10 ·
integration 8 · regression 10.

## 6. Interpreting the numbers you get

| quantity | expectation |
|---|---|
| beta, SE, p for the 32 features | match the frozen table to about 5e-7 (it stores 6 decimals) |
| permutation p | exact match at the publication budget |
| multiplicity counts | 4 / 3 / 2 |
| exact motifs | 236 preferred, family 37, global 36 |
| class motifs | 3418 rows, 353 preferred, family 38, global 32 |
| position omnibus | P2 F = 2.102923, n = 313 |
| residue contrasts | 163 rows |
| pair tests | 8 rows, F and p exact |
| XGB replay | 3600/6360 rows at one repeat; 6360/6360 at twenty, max abs deviation about 1e-16 |

If a number falls outside these tolerances, stop and report it. Do not relax an anchor to make a
run pass.
