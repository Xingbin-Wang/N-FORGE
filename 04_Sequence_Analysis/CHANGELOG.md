# CHANGELOG — Result 4 formal code

Categories: **A** portability · **B** engineering robustness · **C** scientific method
(would change numbers) · **D** documentation/labels.

Base for comparison: the v1 code package (`RESULT4_MANUSCRIPT_PACKAGE_v1/07_CODE_PACKAGE`)
and its audit successor `RESULT4_CANONICAL_AUDIT_v2`.

---

## RC2_FINAL_CANDIDATE — 2026-12-01

Integration step only. **No category A, B or C change.** No estimator, threshold, seed,
permutation budget, output schema or result was touched; the four statistical outputs used for
the figures and the supplementary candidates were copied byte-for-byte from the RC2 archive run.

### D — documentation and packaging

**D4. `models/README.md` now ships.** The RC2 packer excluded the entire `models/` directory
(a blanket directory rule meant to keep model binaries out), so the loading contract existed in
the source tree but never reached the zip, even though the manifest documented it. The final
packer excludes `models/**` **except** `models/README.md`, and the README was rewritten to state
the artefact list, the environment variable, the digest gate, and the hard stop when the archive
is absent. No binary is added.

**D5. Test count corrected to 53.** `README.md`, `RELEASE_NOTES.md` and
`docs/REPRODUCTION_GUIDE.md` said 51; the static count is 53 (unit 25, data_contract 10,
integration 8, regression 10). Two regression tests were added during RC2 after those documents
were written. The tests themselves are unchanged and were not re-run for this count.

**D6. Open issue O2 restated as `COLUMN_PROVENANCE_VERIFIED`.** The earlier wording said the
position–residue permutation column was "reproduced at the publication budget". The audit showed
what was actually established: identical key set, `perm_p = k/401` consistent with a
400-permutation budget, and an independent BH recomputation from `perm_p` reproducing the stored
q with a maximum deviation of 5e-07. The 400 refits were **not** re-executed, and a value pattern
alone cannot prove that every refit converged.

**D7. O8 added.** Verification is Windows 11 only; no Linux/WSL run was performed and no
cross-platform claim is made.

**D8. `CITATION.cff`.** (RC2-era record; superseded.) Version string follows the final identity;
the author, repository and DOI fields were placeholders in the RC2 candidate. The MIT licence
noted here was a carried-over placeholder at that stage; it was subsequently adopted formally
for the v1.0.0 release (root `LICENSE`, Copyright (c) 2026 Xingbin Wang).

---

### C — scientific method

**C1. Model B reimplemented to the frozen definition.**
v1 fitted Model B on the informative-block subset without z-scaling. The frozen table was
produced by a **full-sample, z-scored** regression. Consequence: 13 point estimates were off
by up to 3.0e-03. After the fix all 13 `beta_after` match the frozen values to 0.00e+00.

**C2. Permutation restored to the two-stage design.**
v1 used a single stage of B=2000. The archived design screens at 2000 (seed 20260928) and
rescoring at 5000 (seed 20260929) for p<0.10. Consequence: v1's `global_polarity` p was
0.001499 instead of 0.000600 and its global permutation q was 0.023238 instead of 0.015497.
After the fix all 31 permutation p values match the frozen values exactly.

**C3. LOBO scope narrowed in the documentation, not in the code.**
LOBO was always Model A only. The v1 manuscript sentence that read the 13/13 result as
robustness of the *adjusted* attenuation is withdrawn. No number changed; the interpretation
is corrected.

**C4. Position-omnibus population explained.**
`n = 313` is produced by the archived inclusion rule (blocks with ≥2 residues and ≥6 rows);
it excludes `R3_BRIDGE_EXPLORATION` (B1–B5, n=5). No re-run was needed and no number changed.

### A — portability

**A1.** All paths moved to `pathlib`; `RESULT4_DATA_ROOT` / `RESULT4_V3_ARCHIVE` replace the
build machine's absolute paths recorded in the v2 config.
**A2.** Single configuration file `configs/canonical.json`; stage modules no longer carry
their own constants.
**A3.** Four run modes (`test` / `demo` / `paper` / `archive`) behind one entry point.
**A4.** Output isolation: `make_run_dir` refuses an existing run directory.

### B — engineering robustness

**B1. Permutation-overwrite defect closed.** In the v2 build, `fit_block_adjusted` rebuilt the
outcome from the original column and silently discarded the permutation, producing p = 1.0
everywhere. Fixed by an explicit `outcome_col` parameter; guarded by
`tests/test_public.py::TestStatistics::test_permutation_actually_permutes`.
**B2.** Input validation is a hard gate: 19 assertions, non-zero exit on failure.
**B3.** SHAP stage verifies SHA-256 of every required artefact before computing anything, and
stops if additivity fails.
**B4.** `run_all.py` writes `acceptance_report.json` with PASS / FAIL / SKIPPED / NOT TESTED;
an absent output is FAIL, never PASS.
**B5.** Missing-input errors name the searched directory and the variable to set.

**B6. Round-label defect in the dataset builder (found by anchor regression).**
`run_all.py` passed the config keys `round1/round2/round3` straight into the builder, so
`block()` never matched `"Round1"` and every row received an `R3_` prefix — 8 blocks instead
of 12, and `global_polarity_ratio` beta came out 1.443 instead of 2.248798. The demo run did
not catch it because the demo data is synthetic and nothing was compared to a frozen value.
Fixed by mapping to the canonical labels. This is exactly why the anchor regression exists:
**a pipeline can "pass" every stage and still be wrong.**

**B7. Public-package leakage guard.** Run outputs (which contain real peptides when
`--mode paper` is used) are written outside the public package by policy; the packer excludes
`outputs/` and the disclosure scan verifies that no non-demo CSV carries sequence columns.

### D — documentation

**D1.** `docs/COMPUTATIONAL_METHODS_FACTS.md` separates CONFIRMED / REPRODUCED / PARTIAL /
UNVERIFIED per fact.
**D2.** `expected_results/anchors.json` carries provenance for every anchor.
**D3.** Scale warning for the three SHAP objects is stated in README, Methods and code.

---

## Integrity incident (disclosed)

During the Position re-run, the sandbox override of `OUT` did not apply on the first attempt
and the archived script wrote `03_POSITION_OMNIBUS_CORRECTED.csv` and
`03_RESIDUE_EFFECTS_CORRECTED.csv` back into the frozen `RESULT4_INFERENCE_v3_CORRECTION`
directory.

- Content impact: **none**. Both files were rewritten byte-identically; SHA-256 equals the
  value recorded in `EVIDENCE_COPY_MANIFEST.csv`
  (`07cb7f4b…` and `c38ffedd…` respectively).
- What changed: file modification timestamps only.
- Corrective action: the sandbox guard is now in place (`OUT` is redirected to the run
  directory) and the re-run output is archived under
  `03_RERUN_WORK/position/OUT_RERUN/` for comparison.
- Lesson recorded: a re-run harness must assert that its output path is inside the run
  directory **before** invoking the archived script, not after.
