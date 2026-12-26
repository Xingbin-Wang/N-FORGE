# CHANGELOG — Result 3 Public Methods Code v1.0 (RC1)

Change classes follow the project standard (`05_Project_Publication_Code_Standard.md` §15):

- **A — portability**: paths, configuration, program discovery, entry point, output layout.
- **B — engineering robustness**: validation, error handling, logging, tests.
- **C — scientific method**: anything that can change a number.
- **D — documentation / labelling**: wording, display names, docstrings.

Classes A/B/D must not change any existing number. Class C entries are listed individually
with the historical value and the new value, or with an explicit statement that the number is
unchanged and why.

---

## C entries (numerics-affecting) — read these first

### C1. Round 2 synonymous-codon search: re-implemented, not replayed

- **Historical**: `codon_optimizer.py` v4.0.0 draws its sample from a `random.Random` stream
  seeded by `20260713 + sha256(peptide)[:12]`, consuming draws in an order that depends on the
  attempt counter and the 4-mode cycle.
- **This package**: `s06.generate_round2_candidates` reproduces the **method** — the same two
  regimes (full enumeration below 20 000, otherwise five extreme encodings plus the same
  4-mode adaptive cycle), the same constraints, the same baseline retention, and the same
  selection rule. The RNG is a Python `random.Random` with the same seed derivation and the
  same mode cycling, so for a given peptide the draw sequence matches the historical code's
  structure.
- **What is NOT guaranteed**: bit-identical sampled sets. The historical sampler's exact
  attempt ordering also depends on set-iteration behaviour in the archived implementation.
- **Consequence**: the Round-2 *method* is reproduced; the historical candidate set is only
  reproducible by running the archived script. No frozen Round-2 statistic is recomputed here.
- **Verification**: the actual Round-2 design decisions (which DNA was made) are verified
  against the experimental record separately — `final_DNA == 主选DNA` for 90/90 constructs.

### C2. Round 3 synonymous-codon search: uniform sampling, 80 % target, 1.5 M cap

Unchanged from the historical `codon_optimize_80pct.py`:
`target = total if total <= 50000 else min(ceil(0.80 * total), 1_500_000)`,
uniform sampling without replacement over the mixed-radix index space, seed
`20260903 + sha256(candidate_id)[:8]`, standard DNA forced into the sample, **no**
homopolymer constraint, 27 peptide features copied and only the 8 DNA features recomputed,
percentile against the global 1.5 M reference distribution, top-1 plus a 0.005-window
low-disagreement alternative. Reproduced as specified; **no** frozen number changes.

### C3. CatBoost sample weight

`clip(2 ** log2FC, 0.5, 3.0)` computed from the **training fold only**, applied in
`sample_weight`. Unchanged.

### C4. Random forest sample weight

**None.** The historical production RF bundle records `weight_name = Weight_NoWeight`, and
all 21 byte-identical copies agree. `train_rf()` therefore defaults to an unweighted fit.
The earlier selection stage compared four weight modes on n = 177 and NoWeight won; that
comparison is documented but not re-run here.

### C5. NDCG gain

**Linear gain**, via `sklearn.metrics.ndcg_score`. `sklearn` uses the supplied relevance as
the gain and applies a `1/log2(rank+1)` discount. There is **no** `2**rel - 1` term. This
entry exists because an earlier internal report wrongly described the gain as exponential;
the correction is quantified in `docs/NDCG_DEFINITION.md` (linear 0.8101 vs exponential
0.6995 for V3 repeat 1). **No frozen value changes** — the frozen values were always produced
by `ndcg_score`.

### C6. `k` for the top-q budget

`ceil(n * q)`, not `round`. Historical `unified_eval.py` used `round` (V1 k = 35, V2 k = 53);
the pre-specified protocol and v1.2 canonical use `ceil` (36, 54, 64). This package implements
`ceil` and documents the historical difference. Frozen values are the `ceil` ones.

### C7. Top-k tie handling

HR/EF: descending score, ties broken by **construct ID ascending** (ED-4).
NDCG: scikit-learn's own **tie averaging**, no ID tie-break.
The asymmetry is intentional and is stated in `src/common/stats.py` and Methods.

### C8. Group construction

DSU over three relations (identical peptide, shared Evolution parent base, Hamming <= 1).
Verified: the package reproduces **264 groups over 318 rows**, matching the frozen V3 CV
table exactly.

### C9. Prospective score basis

Cycle 1 is evaluated on the **final (synthesised) DNA** score, Cycle 2 on the **stage-1
global percentile**. These differ and are documented in `docs/PROSPECTIVE_SCORE_LINEAGE.md`.
The alternative cycle-1 basis (stage-1 standard-DNA percentile) gives rho = 0.2861 instead of
0.2102; it is available as a sensitivity column and is *not* the primary. No frozen number
changes.

### C10. Demo scaling (DEMO ONLY, not a method change)

`--mode demo` reduces CatBoost `iterations` from 770 to 80 and the CV from 5x20 to 3x2, and
scales the codon-search caps. Every run prints the reductions. Demo outputs are prefixed
`DEMO_` and must never be reported as a research result. `paper`/`full` modes use the frozen
values and refuse to fall back to the demo.

---

## A entries (portability)

| # | Change |
|---|---|
| A1 | Every path derived from `Path(__file__)`; no drive letters, no user names, no `Desktop` in data/model resolution. The only absolute paths in the package are the standard ViennaRNA install locations inside `rnafold_utils.candidate_paths()`, which is executable discovery, not data. |
| A2 | Two data roots (`RESULT3_DATA_ROOT`, `RESULT3_DATA_ROOT_BIG`) resolved by `common.paths.locate()`. |
| A3 | Single entry point `run_all.py` with `test` / `demo` / `paper` / `full`. |
| A4 | Per-run output directories with an isolation guard. |
| A5 | `src/config.py` is the only place that reads environment variables or defines analysis constants. |
| A6 | `rnafold_utils` imported unchanged from the Result 2 public package (shared interface v1.0); only the environment variable name was renamed `RESULT2_RNAFOLD` -> `RESULT3_RNAFOLD`. |
| A7 | Windows and Linux paths handled with `pathlib` throughout. |

## B entries (robustness)

| # | Change |
|---|---|
| B1 | `common.validation`: required-column, peptide, DNA, uniqueness, category-universe and feature-order checks. A mis-ordered feature matrix now raises instead of silently predicting. |
| B2 | `guard_join()` refuses an inner join that loses more than 20 % of rows. |
| B3 | `mean_fc_to_log2()` raises on non-positive `Mean_FC` instead of emitting `-inf`. |
| B4 | Codon table is validated against the frozen semantics: q25 over all 64 codons must be 7.6, and the highest-frequency codon must be unique per amino acid. |
| B5 | RNAfold failures surface as explicit statuses; MFE is never replaced by 0. |
| B6 | `run_all.py` writes `run_config.json`, `software_versions.json`, `input_integrity.json`, `run_log.txt`; non-zero exit propagates. |
| B7 | `assert_no_group_leak()` runs inside every CV fold. |
| B8 | Cost matrix built only from the training fold; validation fold contributes predictions only. |
| B9 | Stratification guard: raises when a phenotype bin has fewer members than folds (the historical V1 table has 18 Strong — exactly the binding constraint at 5 folds). |
| B10 | 77 unit tests, including a static check for absolute paths and a check that no research sequence is shipped. |
| B11 | `s09.assert_no_v3_prospective()` makes a "V3 prospective" number impossible to produce by accident. |

## D entries (documentation / labelling)

| # | Change |
|---|---|
| D1 | `pos1/2/3_*` documented as peptide positions **2/3/4** at the point of definition and in the tests. |
| D2 | `ROBUST_ALTERNATIVE` documented as "least model disagreement inside the near-optimal window", explicitly **not** a robustness claim. |
| D3 | "Best model score" documented as the best **explored** candidate, never a global or theoretical optimum. |
| D4 | The three "weight" concepts (CatBoost training weight, RF training weight, consensus fusion weight) separated in module docstrings. |
| D5 | The two codon searches documented as **different methods**, not two versions of one. |
| D6 | The within-batch / within-library / global percentile scopes named and kept apart in `s04_score`. |
| D7 | `score_column` and `dna_column` made explicit parameters of the prospective API so a score basis cannot be left implicit. |
| D8 | Internal-vs-prospective and "not a monotone-improvement story" caveats placed in module docstrings where the numbers are produced, not only in the paper. |

---

## Not changed on purpose

- The 35-feature definitions, windows, column order and category coding.
- The hyper-parameters of all three learners.
- The pair quotas `1200 / 900 / 450 / 300 / 150` and the four phenotype cut points.
- The consensus weights (1/3 each, never optimised).
- The CV protocol (5 folds x 20 repeats, seed `30042 + 97*(repeat+1)`, `hd = 1`).
- `Strong = FC > 1.90` (strict) and the primary budget of 20 %.
- Every frozen statistic. Nothing in this package replaces a published number.

## Known limitations carried forward

1. Round-2 sampled sets are not bit-reproducible (C1).
2. Historical software versions are only partially recorded; sklearn 1.8.0 is inferred from
   the pickle metadata.
3. Frozen repeat-level metrics reproduce to ~2e-6 for Spearman/NDCG because the frozen OOF
   column has ties that CSV rounding can flip; HR/EF reproduce exactly.
4. Family-group ties are only detected for the known Evolution naming pattern `H<digits>-<id>`.
   Motif and De-novo families rely on the peptide-similarity rule alone.
