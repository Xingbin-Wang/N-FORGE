# CHANGELOG — Result 4 formal code

Categories: **A** portability · **B** engineering robustness · **C** scientific method
(could change numbers) · **D** documentation and labels.

Base for comparison: `RESULT4_FINAL_CLOSEOUT_RC1`.

---

## RC2 — 2026-12-01

### C — scientific method

**C1. Exact motif scan completed to four multiplicity views.**
RC1 produced the effect estimate and family BH only. RC2 adds the global parametric view, the
global permutation view, the two-stage rescore (B = 500 then 2000) and the recomputation of the
permutation BH views after the rescore. Result: 236 preferred motifs, family q<0.05 = 37,
global q<0.05 = 36, global-permutation q<0.05 = 0 — all matching the frozen table, with beta, p
and both q columns at **0.00e+00** deviation.

**C2. Class motif scan ported (3418 tests).**
New in RC2. Requires a modelling floor **different** from the exact scan: class motifs are
modelled at `LOW_SUPPORT_ONLY` (support >= 4), not only at `PREFERRED`. Two implementation
errors had to be fixed before it matched:

- position-specific class motifs were labelled `ANY` because the indicator builder returned the
  numeric offset `0`, which the row writer treats as falsy;
- applying the exact-motif floor dropped 26 modelled rows and shifted one family BH decision.

After both fixes: 3418/3418 rows matched, tier agreement 1.0000, 379 modelled rows,
beta/SE/p at 0.00e+00, family q<0.05 = 38, global q<0.05 = 32.

**C3. Position–residue table restored from 99 to 163 rows.**
The RC1 port applied `min_n = 8` and reported only estimable cells. The archived rule reports
**every** position x residue cell and labels the ones it cannot model: a cell is fitted when
treated >= 3 and control >= 5, otherwise it is written as `NON_ESTIMABLE` with the reason. 163
rows, 105 estimable, 58 non-estimable, beta matched at 0.00e+00.

**C4. Eight position-pair interaction tests ported.**
New in RC2: nested F of `cell + block` against `posA + posB + block`, cells with >= 5
observations, at least 4 qualifying cells, 300 permutations that shuffle cell labels inside
blocks while holding the additive residual sum of squares at its observed value, BH across the
eight tests. F and p match the frozen table at **0.00e+00**. No pair reaches BH q < 0.05.

**C5. SHAP verification made three-model and hash-gated.**
RC1 verified RF/CatBoost only by provenance and left XGB to a guarded stub. RC2 verifies all
three construct-level tables against their rankings (18 checks, 0 FAIL) and **executes** the XGB
reconstruction with a replay gate that must reproduce the archived OOF row by row
(6360/6360, max |delta| = 1.11e-16).

Two defects were found while building that gate:

- **the fold-selection defect.** The archived splits store all 318 rows per fold block with a
  role label. Selecting `fold != f and role == train` trains on the union of the other folds'
  training sets — four times too many rows. It produced a plausible model (Spearman 0.62 with
  the archive) and would have passed any plausibility check.
- **the comparison-object defect.** The archived OOF column is a **within-fold percentile**, not
  a raw margin. Comparing margins to percentiles is meaningless; the gate now compares
  percentiles and keeps margins for the additivity check only.

**C6. A display table was caught masquerading as an analysis object.**
`Fig4C_XGB_FINAL_SHAP_LONG.csv` is rescaled for plotting. Its per-feature mean absolute value
differs from the archived ranking by up to **1.01e-01** — enough to reorder features. RC2
verifies XGB against `XGB_OOF_SHAP_CONSTRUCT_LEVEL_LONG.csv` instead and records the display
table as `DISPLAY_ONLY_NOT_USED`.

**C7. Figure source data derived rather than transcribed.**
`s8_figure_data.py` now computes the FC-per-IQR from beta and the observed IQR, builds the
binned response from the analysis dataset, and takes the 4C panel from the SHAP ranking. RC1
left `fc_per_iqr` as a NaN placeholder.

### A — portability

**A1. `src/config.py` renamed to `src/r4config.py`.** The package now has a `config/` **directory**
(configuration files), and a module named `config` beside it resolves to the directory as a
namespace package when the working directory is the package root — an import that silently
returns nothing. Renaming removes the collision permanently.

**A2. Configuration moved to YAML.** `config/canonical.yaml` and `config/demo.yaml` replace
`configs/canonical.json`. The loader still accepts JSON siblings, and the config SHA-256 is
recorded in every run manifest.

**A3. Demo and paper configurations are key-compatible.** A portability test asserts that both
files expose the same keys for `motif`, `class_motif`, `position` and `shap`, so a demo run
cannot exercise a code path the paper run never reaches.

**A4. Three additional wrappers.** `scripts/run_demo.py`, `scripts/run_paper.py` and
`scripts/validate_outputs.py`. The last one checks a run directory for the required outputs, the
32-feature frame, the non-estimable KxxD row, the 13 descriptors, the eight pair tests and the
declared SHAP scales.

### B — engineering robustness

**B1. Tests split into four classes and grown from 15 to 51.**
`unit` (estimator, BH, informative-block rule, permutation guard, descriptor values, portability),
`data_contract` (schema, translation, feature universe), `integration` (s1–s8 on synthetic data),
`regression` (anchors, skipped unless both a data root and a run directory are supplied).

**B2. New guards for defects that actually occurred.**
`test_eighty_percent_share_is_not_an_exclusion_rule` pins the leverage-only semantics;
`test_model_b_uses_the_full_sample` pins Model B's population; `test_insufficient_cells_is_reported_not_dropped`
pins the pair-test contract; `test_permutation_actually_permutes` keeps guarding the RC1 defect.

**B3. `run_all.py` reports `PASS` only when a stage wrote its declared outputs.** A stage with
no output is `FAIL`, and a stage not run is `NOT TESTED`. The acceptance file records the Python,
numpy, pandas and scipy versions actually used, plus the config hash.

**B4. Replay gates raise instead of warning.** S7 raises when additivity fails or when the OOF
replay does not match; there is no silent fallback to an approximate model.

### D — documentation and labels

**D1. The environment claim in RC1 was wrong.** RC1 wrote "Windows 11, Python 3.12.10"; the
executed interpreter is **3.12.9**. RC2 states the measured versions and keeps the frozen V3 lock
(which differs only in numpy: 2.5.2 locked, 2.4.6 executed) as a separate row, so no two
contradictory version claims coexist.

**D2. `docs/DATA_DICTIONARY.md`, `docs/FEATURE_DEFINITIONS.md`, `docs/REPRODUCTION_GUIDE.md`
and `docs/METHODS_TO_CODE_MAPPING.md` added**; `docs/FEATURE_DICTIONARY.md` folded into the
definitions file so there is one source.

**D3. The four populations are now stated explicitly** and no longer left to inference: the
association model uses per-feature informative blocks; the position omnibus uses 313 rows; the
residue table reports 163 cells including 58 non-estimable ones; the motif scans use all 318.

**D4. Demo files renamed so they cannot be mistaken for the study inputs.**
The demo generator previously wrote `V3_MASTER_TABLE_318.csv`, `Round1_final_measured.csv` and so
on — the same names as the protected inputs, in a different directory. They are now
`demo_master_order.csv`, `demo_round1.csv`, `demo_feature_matrix.csv`, … and `config/demo.yaml`
points at those names. The risk being removed is mundane and real: a demo file copied into the
wrong directory would satisfy a filename check and quietly substitute synthetic data.

**D5. Two counting scopes made explicit in the motif summary.**
`s5_motif.summarise` now reports both `*_q05` (PREFERRED rows only) and `*_q05_all_rows`. For
class motifs the two differ — 28 versus 38 family hits — because family BH is applied over a
family that also contains `LOW_SUPPORT_ONLY` rows. Reporting one number without saying which scope
it covers is exactly how a "38" becomes a "28" in a manuscript.

**D6. Regression anchors extended.** `expected_results/anchors.json` now also carries the class
motif counts (3418 / 353 / 379, family 38 and global 32 over all rows), the residue row counts
(163 / 105 / 58) and the eight pair definitions. Two regression tests were added, and a defect was
fixed: the class stored the run directory as `cls.run`, which shadows `unittest.TestCase.run` and
breaks the test loader.

---

## RC1 — 2026-12-01 (summary of the earlier release)

Statistical core rewritten from scratch and verified: 31/31 estimable betas and 31/31 permutation
p values reproduced; Model B corrected to the full-sample z-scored definition; two-stage
permutation restored; LOBO scope corrected to Model A; 313 explained by the omnibus block rule;
position and exact-motif analyses re-run in a sandbox.

Carried forward unchanged in RC2: the estimator, the informative-block rule, the permutation
design, the multiplicity scheme, Model A/B and LOBO.
