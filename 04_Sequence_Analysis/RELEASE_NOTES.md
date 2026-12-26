# Release notes

> **Historical record.** This note describes the pre-v1.0 RC2 candidate package state. In the
> N-FORGE Supplementary Code v1.0 the frozen model artifacts are released with the code under
> `02_Model0/models/` and `03_N_ExRank/models/` (author's decision, 2026-12-25). The sentences
> below about model artefacts being internal, and about the package not being a public release,
> refer to the RC2 package of 2026-12-01, not to the v1.0 Supplementary Code.

## RC2_FINAL_CANDIDATE — 2026-12-01

Final integration candidate for the closed computation phase. **Not** a public release: the
model artefacts remain `INTERNAL-RESEARCH-ASSET` and no Zenodo deposit or DOI exists.

This identity is a **documentation and packaging** step over `CANDIDATE_RC2`. No estimator,
configuration value, threshold, seed, permutation budget or output schema was changed, and no
statistical result was recomputed.

### Changes relative to CANDIDATE_RC2

| # | change | class |
|---|---|---|
| 1 | `models/README.md` is now shipped (previously excluded by a blanket `models/` directory exclusion in the packer); no binary is added | D — packaging |
| 2 | test count corrected from 51 to 53 in `README.md`, `RELEASE_NOTES.md` and `docs/REPRODUCTION_GUIDE.md` (static count: unit 25, data_contract 10, integration 8, regression 10) | D — documentation |
| 3 | open issue O2 restated: the position–residue permutation column is `COLUMN_PROVENANCE_VERIFIED`, not reproduced | D — documentation |
| 4 | limitation 2 rewritten with the measured numbers from the column audit | D — documentation |

### What is complete

- All six statistical stages implemented and executed on the 318-construct master:
  association, two-stage permutation, local descriptors, exact motifs, class motifs, position
  omnibus, position–residue contrasts, position-pair interactions.
- Three-model SHAP verification with input hashing, plus a deterministic XGBRanker
  reconstruction gated on a row-by-row replay of the archived out-of-fold predictions.
- 53 automated tests in four classes; a synthetic demo that exercises the whole pipeline; a
  paper mode that refuses to run without research data.
- Figure 4A/4B/4C source tables generated from stage outputs, never typed.
- Every method mapped to its implementing module in `docs/METHODS_TO_CODE_MAPPING.md`.

### Known limitations

1. RF and CatBoost SHAP are **verified against the archive**, not recomputed: their SHAP is
   defined on the archived OOF fold models, and retraining would produce a different model.
   XGBRanker is the only component reconstructed from code, and its replay matches the archived
   OOF percentiles row by row (6360/6360 at 1.11e-16).
2. The position–residue permutation column is **provenance-verified, not re-executed**. The audit
   established that the column is produced by a 400-permutation budget (seed 20260935), that
   `perm_p = k/401`, and that an independent BH recomputation from `perm_p` alone reproduces the
   stored `BH_FDR_q` with a maximum deviation of 5e-07 — i.e. six-decimal storage rounding.
   It did not re-run the 400 permutations.
3. 16 sequence groups (60 rows, 18.9%) straddle two selection blocks; within-block
   exchangeability is approximate for those rows. See
   `PERMUTATION_EXCHANGEABILITY_AUDIT.md` in the internal review package.
4. Cross-round batch comparability has not been established, so cross-round direction agreement
   is not replication.
5. Motif and position results are exploratory by design.
6. Verified on Windows 11 only. No Linux/WSL run has been performed, and no cross-platform
   compatibility is claimed.

### What is deliberately absent

- Any real sequence, construct identifier, phenotype or per-construct SHAP value.
- Any model binary.
- Any figure image or manuscript text.
