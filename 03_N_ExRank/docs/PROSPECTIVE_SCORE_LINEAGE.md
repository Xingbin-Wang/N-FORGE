# Prospective score lineage — which score, on which DNA, against which population

The same experimental batch can be scored in more than one way, and the columns look alike.
This document fixes, for each cycle, exactly what the score is. Getting this wrong is the
single easiest way to produce an incomparable number.

---

## Cycle 1 — frozen V1 → Round 2 (n = 90)

Three distinct quantities exist in the archived products.

| Layer | Column (original name) | DNA scored | Ranking population | Range observed | Used for |
|---|---|---|---|---|---|
| **L1 stage-1** | `ensemble_rank_score_initial` = `frozen_V1_consensus_initial` | **standard** (highest-frequency codons) | the whole ~2.9 M candidate library | 0.839 – 0.9999 | deciding which peptides go to synthesis |
| **L2 stage-2** | `三模型平均百分位` (codon optimiser output) | each synonymous variant | **that peptide's own variant set** | ≈ 0.9997 at the top | deciding which DNA to synthesise |
| **L3 stage-3** | `consensus_rankpct_finalDNA` = `frozen_V1_consensus_finalDNA` | **final synthesised DNA** | **inside the 90 measured constructs** | 0.074 – 0.933 | **primary prospective predictor** |

Verified relationships:

- L3 reproduces exactly (`8.3e-17`) as the mean of the three within-90 average-rank
  percentiles of the raw final-DNA predictions.
- L1 is **not** a within-90 percentile: recomputing it inside the 90 gives a maximum deviation
  of 0.85 (correlation only 0.58). It really is a full-library percentile.
- L1 and L3 are therefore **not comparable** and must never share an axis.

### Which one is the primary?

**L3.** The question a prospective evaluation asks is: *given the molecule that was actually
made, did its pre-registered score predict the phenotype?* L3 answers that. L1 answers a
different question — *did the score used to select the batch predict the outcome?*

Both are legitimate; they give different numbers:

| basis | Spearman vs Mean_FC (n = 90) |
|---|---|
| L3 — final DNA, within-90 percentile (**primary**) | **0.2102** |
| L1 — standard DNA, full-library percentile (sensitivity) | 0.2861 |
| rank correlation between the two score columns | 0.6801 |

The primary is the more conservative and the more defensible choice; it is **not** chosen
because it is smaller or larger, but because it is the score of the molecule that was
measured. The L1 value is reported as a sensitivity analysis.

### A naming trap inside the frozen package

In `Result3_UNIFIED_EVALUATION_v1.2_CANONICAL`, two different columns are both called
`frozen_model_percentile`:

- `PROSPECTIVE_CYCLES/01..03_*` (the statistics) use **L3**.
- `UNIFIED_CYCLES/cycle1_rank_novelty_phenotype.csv` (the phase-space figures) uses **L1**.

Neither is wrong, but the identical name is a hazard. Recommended rename:
`stage1_library_percentile` for the figure column. Recorded in `REMAINING_OPEN_ISSUES.md`.

---

## Cycle 2 — frozen V2 → Round 3 (n = 51 measured)

| Layer | Column | DNA scored | Ranking population | Range observed |
|---|---|---|---|---|
| **stage-1 peptide** | `Peptide_Consensus_global_PRIMARY` | standard | whole ~1.5 M library | 0.852 – 0.9997 |
| stage-2 variant | `Consensus_global_PRIMARY` | each synonymous variant | global 1.5 M reference | ≈ 0.9996 at the top |

- There is **no** within-51 re-ranking layer for Cycle 2. The canonical cycle-2
  `frozen_model_percentile` equals the stage-1 peptide consensus (max deviation 7.8e-07) —
  consistent with the Cycle-1 *figure* convention (L1), not with the Cycle-1 *statistics*
  convention (L3).
- The difference between the two cycles' prospective bases is therefore real and is preserved
  rather than harmonised: Cycle 1 asks about the synthesised molecule, Cycle 2 about the
  peptide as scored at selection time.

---

## V3

No subsequent independent batch exists. `Round 3` is inside the V3 training set, so any
"V3 → Round 3" number would be in-sample. `s09_prospective.assert_no_v3_prospective()`
raises if such a request is made, and `v3_status()` returns `NOT_AVAILABLE`.

---

## What is computed before the experiment and what is computed after

| Quantity | When | Notes |
|---|---|---|
| Raw model predictions on candidate DNA | **before** | the frozen model and the DNA exist before synthesis |
| L1 percentile, L2 percentile, codon choice | **before** | selection decisions |
| Final DNA re-scoring (L3 / Cycle-2 stage-1) | **before** | prediction only; the molecule is already fixed |
| Any percentile computed inside the measured panel | **after** | requires knowing which constructs were measured; monotone with the raw score, so it does not change Spearman/EF/HR/NDCG |
| Phenotypes, bootstrap, permutation, p-values | **after** | obviously |

The "after" re-ranking is monotone inside the panel, so it cannot inflate a ranking metric.
It does change the *absolute* percentile value, which is exactly why L1 and L3 are not on the
same axis.

---

## Scientific status of the two prospective values

Time-out-of-sample on the **selected experimental panel**. Not an unbiased estimate over the
unexplored sequence space: the panel was chosen with the help of the same model (range
restriction), and Round 3 additionally passed diversity-aware human review. The two cycles are
**parallel** evaluations with different candidate sources and objectives — never a head-to-head
model comparison.
