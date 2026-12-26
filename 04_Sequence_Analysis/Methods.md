# Result 4 — Computational Methods (formal code description)

Scope: statistical association between N-terminal coding-sequence features and the GFP
fluorescence/OD phenotype across 318 measured constructs, plus out-of-fold SHAP
interpretation of the three V3 ranking components. Historical practice and later
normalisation are kept separate; where they differ, both are stated.

---

## 1. Boundary

| Item | Decision |
|---|---|
| Statistical unit | construct (318), not unique peptide (306) |
| Phenotype | `log2FC` = log2(mean fluorescence/OD relative to plate-matched WT GFP) |
| Phenotype is not protein abundance | reporter readout only |
| Synonymous-codon comparisons | out of scope |
| Supplementary wet-lab data for high-expression constructs | out of scope |
| New analyses | none; this package reproduces existing analyses |

## 2. Inputs

Six protected files: three canonical round tables (177 / 90 / 51), the frozen 35-feature
matrix, the sequence-group assignment, and the frozen master table used to fix row order.
The feature matrix carries **no identifier column** — it is aligned by row position, and the
alignment is asserted row by row against the master (`peptide`, `DNA`, `Mean_FC`).

## 3. Processing rules

1. Concatenate the three round tables; harmonise `peptide→peptide_10aa`, `DNA→mRNA_30nt`.
2. Order rows by the frozen master's `construct_id` sequence; assert the ID sets are equal.
3. Assert peptide / coding DNA / `Mean_FC` agreement row by row; abort on any mismatch.
4. Attach the feature matrix by position (row counts must match).
5. Derive `selection_block_fine`: Round 1 → `R1_{H,L,M,G,DIY}` by identifier prefix;
   Round 2/3 → `R{n}_{design_type}`. Twelve blocks result.
6. Merge `seq_aware_group` (264 groups).

## 4. Association model

`log2FC ~ feature + C(selection_block_fine)` fitted on the informative-block subset.

**Informative block** requires all four:
`n ≥ 4`; `nunique > 1`; within-block `SD ≥ 0.02 × pooled SD`;
and (two levels each occurring `≥ 2` times, or `≥ 3` distinct levels).

**The 0.80 single-block share is not an inclusion criterion.** It flags
`leverage_suspected` when one block contributes more than 80% of the weighted variance.
An earlier Methods draft described it as a filter; that was a text error, not code behaviour.

Standard errors: CR1 cluster-robust over the 264 sequence-aware groups; HC3 when the
cluster count is below `max(8, k+2)`. Degrees of freedom `n − k`. Two-sided t p values.
95% confidence intervals use `β ± 1.96·SE` — the normal multiplier, while the p value uses
t. The asymmetry is retained deliberately (it is the historical definition); at `dof ≈ 300`
the CI width differs by ≈0.4% and no descriptor changes side of zero.

A descriptor is `NOT_ESTIMABLE` when fewer than two informative blocks remain, the subset has
fewer than 20 rows, `n < k+2`, or the design is rank deficient. Non-estimable is never
encoded as zero.

## 5. Multiple testing

Three views, reported side by side and never merged:

| view | scope | input |
|---|---|---|
| family BH | within each of seven pre-defined families | parametric p |
| global BH (parametric) | 31 estimable numeric features | parametric p |
| global BH (permutation) | same 31 | permutation p |

`KxxD` (one informative block) is excluded from the 31-feature pool; the family of 32 and the
correction set of 31 are different quantities.

## 6. Permutation inference

Two stages. Stage 1: `B = 2000`, seed `20260928`, all estimable features. Stage 2: features
with stage-1 `p < 0.10` are rescored with `B = 5000`, seed `20260929` (11 features).

The phenotype is permuted **within** `selection_block_fine`; the model is **refitted** on
every permutation; the statistic is `|β_feature|`; the empirical p is
`(#{|null| ≥ |obs| − 1e-12} + 1)/(B + 1)`. One RNG per feature call, so feature order does
not affect results.

Reported limitation: 16 groups (60 rows, 18.9%) span more than one block, so within-block
exchangeability is an approximation; CR1 clustering and blocked permutation address
different parts of the same dependence structure.

## 7. Local descriptors

Thirteen descriptors fixed in advance, computed over P2–P10 (M1 excluded).

- **Model A**: `log2FC ~ descriptor + C(block)`, informative blocks, CR1.
- **Model B**: **full sample**, `z(descriptor) + z(global_polarity_ratio) + z(global_mean_hydro)`
  plus block dummies, **no informative-block filter**; the coefficient is converted back to
  the raw scale by dividing by `sd(descriptor)`.
- **LOBO**: leave-one-block-out on **Model A only**. Direction stability therefore refers to
  the *unadjusted* local effect and must not be described as robustness of the adjusted
  attenuation.

Family BH is applied across the 13 descriptors separately for each model. Sign reversals are
flagged rather than folded into an attenuation percentage.

## 8. Motif and position

**Exact motifs (k = 2, 3, 4).** Binary presence over P2–P10, in two definitions:
position-specific (a fixed start offset, labelled `P2`…`P10`) and position-agnostic (anywhere
in the window, labelled `ANY`). A support tier is assigned **before** any model is fitted:

- `PREFERRED` when the motif occurs in at least 8 (k=2), 6 (k=3) or 5 (k=4) constructs;
- `LOW_SUPPORT_DESCRIPTIVE_ONLY` at 3 and above;
- `INSUFFICIENT_SUPPORT` below 3.

**Only `PREFERRED` motifs are modelled.** The effect is the same block-adjusted estimator used
for the canonical features, followed by a two-stage permutation: B = 500 (seed 20260928) over
every preferred motif, then B = 2000 for the shortlist defined as
`permutation p < 0.10 OR family q < 0.10`. Four multiplicity views are reported and never
collapsed: family BH on the parametric p, family BH on the permutation p, global BH on each.
236 motifs reach `PREFERRED`; no motif passes the global permutation view.

**Class motifs.** The same scan after replacing each residue by its eight-class code
(uncharged polar · positive basic · negative acidic · hydrophobic aliphatic · aromatic ·
glycine · proline · cysteine), with floors 10 / 8 / 6 by k. Here the modelling floor is
**different and deliberately so**: class motifs are modelled from `LOW_SUPPORT_ONLY`
(support >= 4) upward, because a class motif aggregates residues and its cheap tier is still
informative. 3418 class motifs are scanned, 353 are `PREFERRED`, 379 are modelled.

**Position omnibus.** A nested F test of `log2FC ~ C(residue at position) + C(block)` against
`log2FC ~ C(block)`, restricted to blocks carrying at least two distinct residues **and at
least six rows**. That restriction is why the omnibus population is **313, not 318**:
`R3_BRIDGE_EXPLORATION` (5 constructs) cannot identify a position effect and is excluded.
The P2 result is F = 2.102923, q = 0.047207 — a boundary result, reported as boundary.

**Position–residue contrasts.** Every position x residue cell that occurs is **reported**. A
cell is modelled only when it has at least 3 treated and 5 control constructs; otherwise it is
written as `NON_ESTIMABLE` with the reason. The table therefore has 163 rows, of which 105 are
estimable and 58 are not. Each estimable cell gets a 400-permutation blocked test
(seed 20260935); BH is applied within each position over the permutation p. A three-level
support tier (`ADEQUATE` / `PARTIAL` / `LOW`) is carried alongside.

**Position-pair interactions.** Eight fixed pairs (`P2–P7`, `P2–P10`, `P7–P10`, `P4–P5`,
`P5–P6`, `P6–P7`, `P7–P8`, `P8–P9`), tested as a nested F of `cell(posA,posB) + block` against
`posA + posB + block`. A cell needs at least 5 observations and at least 4 cells must qualify.
The permutation (300, seed 20260929) shuffles cell labels inside blocks and refits the
interaction model only, holding the additive residual sum of squares at its observed value. BH
is applied across the eight tests; no pair reaches q < 0.05.

All motif and position results are exploratory. A motif that is more frequent among
high-fluorescence constructs is not promoted to a design rule.

## 9. SHAP

| component | object | scale |
|---|---|---|
| Random forest | archived canonical **OOF** fold models; TreeSHAP on the held-out fold | log2FC |
| CatBoost (FCContinuous-weighted) | same, with training-fold weights `clip(2^log2FC, 0.5, 3.0)` | log2FC |
| XGBRanker | **post hoc** SHAP on 100 deterministically reconstructed canonical OOF fold models | ranking margin |

The original V3 freeze produced no XGB SHAP — mechanism interpretation was out of scope. The
reconstruction replays the archived trainer, configuration, stored folds and seed rule, and is
validated against the archived out-of-fold predictions (6,360/6,360 rows, max |Δ| = 1.11e-16).
Additivity (`base + Σ contributions = raw margin`) is checked; the stage stops if it fails.

Each construct receives 20 repeat-level values, aggregated to a mean. Figures use the 318
construct-level values, not the 6,360 repeat-level values. Direction is
`Spearman(feature value, SHAP)`, not the sign of the mean SHAP. **The three SHAP objects are
never combined, averaged, or placed on a shared numeric axis**; cross-model comparison is
rank/percentile only, and no "V3 consensus SHAP" object exists.

## 10. Software

Python 3.12 with numpy, pandas, scipy; SHAP stage additionally needs xgboost 3.4.1,
catboost 1.2.10 and shap 0.51.0. Frozen V3 lock: Python 3.12.9, numpy 2.5.2, pandas 2.3.3,
scipy 1.17.1, scikit-learn 1.9.0. NumPy drift (2.4.6 executed) is documented and empirically
non-material.

## 11. Code correspondence

Every paragraph above maps to a stage in `docs/METHODS_TO_CODE_MAPPING.csv` (18 rows, one per
method). The mapping table also names the historical script that produced each frozen number, so a
reader can check that the formal implementation inherited the definition rather than inventing one.

## 12. What this document does not claim

- It does not claim that the exploratory motif and position results are established design rules.
- It does not claim cross-round comparability. Direction agreement across rounds is not
  replication, because batch comparability was never established.
- It does not describe the phenotype as protein abundance. Fluorescence/OD integrates expression,
  folding, maturation and turnover.
- It does not describe the three SHAP objects as comparable quantities.

