# Computational Methods — Result 2

Corrected description of the computation actually performed, written so that every statement
maps to a script in `src/`. Historical practice and post-hoc standardisation are kept apart
throughout.

---

## 1. System boundary

Result 2 covers: processed transcriptome and proteome → natural N-terminal coding sequences
(CDS first 30 nt) → 41 sequence features → Model-0 → two frozen one-million-candidate
libraries → candidate scoring and selection → the Round 1 design panel → the measured GFP
panel → Model-0-to-GFP transfer analysis.

Out of scope: V1 and all later GFP-trained models (Result 3), and any mechanistic claim.

---

## 2. Transcriptome × proteome integration and the TE label

**Inputs.** Transcriptome: GM condition, three biological replicates, TPM per gene.
Proteome: DIA quantitation for the same condition, three replicates, with a per-protein
q-value. CDS database: one transcript per gene.

**Matching.** Genes were matched by identifier after removing the proteome's `ncbi_` prefix.
All 4,479 quantified proteins matched a transcript.

**Filtering chain** (each step applied in this order, `src/omics/omics_te.py`):

| Step | Rule | Genes in | Removed | Genes out |
|---|---|---:|---:|---:|
| S1 | complete TPM and protein values | 4,479 | 0 | 4,479 |
| S2 | mean TPM over the 3 replicates > 1 | 4,479 | 3 | 4,476 |
| S3 | mean protein intensity > 0 | 4,476 | 12 | 4,464 |
| S4 | DIA q-value ≤ 0.01 | 4,464 | 0 | 4,464 |
| S5 | transcript CV < 0.5 | 4,464 | 8 | 4,456 |
| S6 | protein CV < 0.5 | 4,456 | 1,308 | 3,148 |
| S7 | TE within the 1st–99th percentile | 3,148 | 64 | 3,084 |
| S8 | gene present in the CDS table | 3,084 | 0 | 3,084 |

CV is the standard deviation divided by the mean across the three replicates (ddof = 1).
S6 is the largest single filter (29.4% of the genes); it was applied as specified and no
threshold sensitivity analysis was performed.

**Label.**

```
TE_GM       = (1/3) · Σ_i [ log2(protein_i) − log2(TPM_i) ]
TE_residual = TE_GM − (1.0525179295×10⁻⁴ · GM_tpm_mean + 5.6588025828)
```

The regression is ordinary least squares of `TE_GM` on the **untransformed** mean TPM, fitted
on the 3,084 retained genes (R² = 0.00174).

**Interpretation limit (must be stated).** The residual step is nearly a no-op on this
dataset: Spearman(TE_GM, TE_residual) = 0.9990, only 4.1% of genes change decile, and one
gene moves by three or more deciles. `TE_residual` is an expression-related omics proxy; it
is **not** a measured translation efficiency, and the residualisation does **not** remove the
transcript-abundance contribution in any meaningful sense. The label correlates strongly with
protein abundance (Spearman 0.762 with log2 mean protein), which follows from its definition.

**Sequence window.** `mRNA_30nt` is the first 30 nt of the CDS, beginning with the initiator
ATG and encoding the N-terminal ten residues. Reconstruction from the CDS table reproduces
the frozen values for all 3,084 genes exactly.

---

## 3. The 41 Model-0 features

Computed from the 30-nt DNA sequence (`src/features/features_model0.py`). The amino-acid
sequence is obtained by translating the 30-nt window.

| Group | Features | Definition |
|---|---|---|
| RNA structure | `MFE_15nt`, `MFE_per_nt_15`, `MFE_30nt`, `MFE_per_nt_30` | minimum free energy of the 15-nt and 30-nt windows (RNAfold CLI, default parameters), and the per-nucleotide values |
| Composition | `GC_15`, `GC_30` | (G+C)/length in the 15-nt and 30-nt windows |
| Initiator | `M_charge`, `M_cleavage` | charge of P1 (always 0); 1 if P2 ∈ {G,A,S,T,P,C} |
| Position-specific (P2–P4) | `pos{1,2,3}_{category,charge,hydro,polarity}` | `posN` refers to residue **P(N+1)**: `pos1` is P2. Category: K/R=1, D/E=2, A/V/L/I/M/F/W=3, S/T/N/Q/Y/C=4, P/G/H=5 |
| Segment | `seg5_7_*`, `seg8_10_*`, `global_*` (charge sum, mean hydrophobicity, polar fraction) | over P5–P7, P8–P10 and P1–P10 |
| Motifs | `KR_rich`, `DE_rich`, `polyK`, `KxxD`, `P_rich`, `Hydro_stretch` | ≥3 K/R; ≥3 D/E; contains KKK; K at i and D at i+3; ≥2 P; four consecutive residues from {A,I,L,M,V,F,W} |
| Codon usage | `mean_codon_freq`, `min_codon_freq`, `low_freq_ratio_q25`, `std_codon_freq` | over the ten codons, using the *P. pastoris* codon-usage table; "low" is below the table's 25th percentile (7.60 per thousand) |
| Missing flags | `MFE15_missing`, `MFE30_missing` | set before any filling, then the matrix is filled with 0 |

Physicochemical scales are charge (D/E = −1, K/R = +1), Kyte–Doolittle hydrophobicity, and a
binary polarity indicator.

**Constants and scaling.** Three features are constant in the training set: `M_charge`
(P1 is always Met, charge 0), `MFE15_missing` and `MFE30_missing` (no MFE ever failed).
The scaler receives the 38 non-categorical columns (`scaler.feature_names_in_` has 38
entries); 35 of those vary and 3 are constant. The remaining 3 of the 41 inputs
(`pos{1,2,3}_category`) are categorical and are passed to CatBoost as categorical
features, never standardised. Do not confuse "38 scaler columns" with "35 varying numeric
features".

**MFE is frequently exactly zero** — 81.1% of natural sequences for the 15-nt window and
13.7% for the 30-nt window. This is a genuine result (short sequences rarely fold), not a
missing value; the flags are all zero.

---

## 4. Model-0

### 4.1 Frozen artifacts (used for all reported results)

| Model | Specification | Fitted |
|---|---|---|
| Lasso | `LassoCV(cv=5, max_iter=5000)` on the 38 standardised numeric features | `alpha_` = 0.0265737; 17 of 41 coefficients non-zero |
| Random forest | 300 trees, max depth 8, min samples per leaf 5, `max_features='sqrt'` | — |
| CatBoost | depth 6, learning rate 0.03, L2 = 5, 2000-iteration ceiling, early stopping (50) | 222 trees in the frozen model |
| Scaler | `StandardScaler` over the 38 features excluding the three category columns | fitted on all 3,084 genes |

The four artifacts (`models/`) reproduce the stored predictions for the 200 Round 1 designs
to a maximum absolute deviation of 5.0×10⁻¹⁰, including the scikit-learn 1.8.0 → 1.9.0
version change. They are therefore the models that scored the candidates.

### 4.2 Historical training protocol

A single 80/20 hold-out; the scaler was fitted on the full dataset **before** the split; the
CatBoost hold-out also served as its early-stopping set; Lasso and random forest were then
refitted on all genes. Two consequences are documented rather than corrected: pre-split
scaling and early stopping on the evaluation split.

### 4.3 Post-hoc strict evaluation

Fixed protocol: outer 5-fold, five repeats (seeds 101/202/303/404/505), shared across models;
all fitting uses the outer training fold only (CatBoost: 80% fit / 20% early stop inside
that fold); the outer test fold is used only for prediction. For Lasso the StandardScaler is
fitted on the outer training fold **before** `LassoCV` performs its internal alpha selection:
this is outer-fold isolation, not a fully nested inner-preprocessing loop. The separate
`--compare` Pipeline control also scales the three constant columns, so it is a limited
implementation comparison rather than a clean test of inner-preprocessing placement.

Three correlation units are reported and are **not** interchangeable:

* **per-repeat complete-OOF Spearman** (primary): one correlation per repeat over the whole
  out-of-fold vector, then mean ± SD across the five repeats;
* consensus-OOF Spearman: average the predictions across repeats, then one correlation;
* fold-level mean: the mean of the 25 per-fold correlations (legacy; upward-biased because
  each fold holds ~617 samples).

| Model | per-repeat ρ | consensus ρ | fold-mean ρ |
|---|---|---|---|
| Lasso | 0.1822 ± 0.0051 | 0.1864 | 0.1842 |
| Random forest | 0.1866 ± 0.0119 | 0.1926 | 0.1889 |
| CatBoost | see the run report | 0.1917 | 0.1837 |

Spearman ρ is a rank correlation; it is never squared and reported as a regression R². RMSE,
MAE and R² are computed from the predictions. The SD across repeats is not a confidence
interval for an independent sample.

### 4.4 Effect of the two historical irregularities

Measured with identical folds:

| Configuration | Lasso | Random forest | CatBoost |
|---|---|---|---|
| Fold-internal scaler (strict) | 0.1822 | 0.1866 | 0.2017 |
| Global scaler (historical) | 0.1823 | 0.1865 | 0.2017 |
| Early stopping on the test fold (historical) | — | — | 0.2031 |
| Fixed 2,000 iterations, no early stopping | — | — | 0.1790 |

In the paired comparisons already completed, neither irregularity had more than a very small
effect (≤ 0.0002 and +0.0014); this is not a claim that the designs are statistically
indistinguishable in general. Early stopping itself contributes +0.0227, which is legitimate
regularisation rather than leakage.

### 4.5 Duplicate sequences

No 30-nt DNA sequence occurs twice among the 3,084 genes. Four ten-amino-acid peptides occur
twice (eight rows). Grouped cross-validation by peptide gives Lasso 0.1881 and random forest
0.1937, i.e. the same magnitude as the ungrouped protocol.

---

## 5. Candidate libraries

Two frozen libraries of 1,000,000 ten-peptide designs each, both starting with an invariant
Met and both encoded with one fixed high-frequency codon per residue:

| | M-version | no-M version |
|---|---|---|
| Residues after P1 | all 20, including Met | the 19 non-Met residues |
| P / C limit | ≤3 / ≤3 | ≤2 / ≤2 |
| Met limit | 2 | 1 (the initiator) |
| Extra filter | no stop codon | no stop codon and no ATG after the initiator |
| Unique DNA | 999,992 | 999,989 |
| Peptides with Met after P1 | 309,817 | 0 |
| Overlap with the other library | 19 DNA sequences | |

The generators used unseeded `random.choice` in a multiprocessing pool, so the exact
sequences cannot be regenerated. The frozen CSVs are the authoritative objects;
`src/library/generate.py` reproduces the *rules* only, and any library it produces is a new
object.

`out_of_range` is a feature-range screen: a candidate is flagged if any numeric feature falls
outside the training minimum/maximum or if a category value was not seen in training. It is
not a multivariate out-of-distribution test.

**Scoring and selection.** Each library was scored with the frozen artifacts. Percentile ranks
were computed within the library for each model, and the candidate-selection ensemble is the
unweighted mean of the three percentile ranks. After removing flagged candidates, a design was
retained in the high pool if it fell in the top 1% for all three models simultaneously (bottom
1% for the low pool). Pools were clustered with KMeans (`random_state=42`, `n_init=50`) on 34
standardised numeric features plus one-hot encoded P2–P4 categories, with the cluster count set
to `clip(n // 8, 3, 12)`. Candidates were then taken round-robin across clusters, ordered by
ensemble score (rank disagreement as tie-break), subject to a minimum pairwise Hamming distance
of 3 between peptides. `rank_disagreement` is the sample SD (pandas `std(axis=1)`, ddof=1) of
the three model `rank_pct` columns, exactly as in both historical ensemble scripts; it is not
max minus min.

**Stage 07 → Stage 08 feature hand-off (v1.0.1).** The scored-library table intentionally
contains only scores and ranks. Stage 08 re-attaches the 34 numeric + 3 categorical
clustering features from the corresponding frozen `FEATURES-100w_{M,noM}.csv` by unique
`seq_id` (`left`, one-to-one), then checks row count, column completeness, missing values and
duplicate IDs before KMeans. Formal runs must obtain K=12 for all four pools (2,232/1,412 and
2,137/1,346 candidates); missing features or a one-cluster collapse now raise an error rather
than reporting PASS. Only demo runs may explicitly allow one cluster at small n.

Reproduced intersection sizes: M-version 2,232 high / 1,412 low; no-M version 2,137 / 1,346.
These two pairs are different libraries, not a contradiction. The algorithmically re-selected
200-per-pool lists differ from the historical hand-assembled 200-design panel; the overlap is
reported in the v1.0.1 acceptance summary and the hand-picked panel is never overwritten.

**The final 200-design panel was assembled by hand** from these pools. It is not the output of
an automated rule, and no per-design selection log exists.

---

## 6. Round 1 experiment

Fluorescence of the GFP reporter was measured in three replicates per construct and is
expressed relative to the eGFP-only control (no additional P2–P10 peptide). The three
replicate values are already normalised; `FC` is their mean and `log2FC = log2(FC)`.

Constructs with no measurement at all were flagged and excluded (37 of the 200 designs); no
partial replicate was ever imputed. Two different statements must be kept apart: the
**authoritative 177-row table** has no missing replicate values, and the **pre-imputation
historical table** also had no partially missing rows, so the historical `fillna(1)` never
altered a measured value.

Design structure: 144 H, 20 M, 20 L, 16 DIY artificial designs plus 16 natural references
(16 natural reference constructs), of which 177 constructs (163 artificial + 14 natural) produced measurements. Real construct IDs are intentionally omitted from this methods package.

**Provenance of the 200 artificial designs** (DNA-level exact match): 148 are present only in
the no-M library, 36 only in the M library (26 of them in that library's high 1% pool), and 16
are DIY designs found in neither. No design is unresolved.

---

## 7. Transfer analysis

Primary population: the 163 measured artificial designs (H/M/L/DIY); natural references are
excluded because they belong to the Model-0 training set. Predictions are the frozen models'
outputs for those designs. The transfer ensemble is the mean of per-model **z-scores**
standardised within the analysed population — a different quantity from the percentile-rank
ensemble used for candidate selection, and the two are never interchanged.

Reported: Spearman (primary) and Pearson, with percentile bootstrap confidence intervals
resampled over constructs and, separately, cluster bootstrap intervals resampled over identical
DNA sequences (nine designs share a DNA with another construct).

| Model | Spearman | Pearson |
|---|---|---|
| Lasso | 0.468 | 0.448 |
| Random forest | 0.310 | 0.359 |
| CatBoost | 0.181 | 0.357 |
| z-score ensemble | 0.330 | 0.397 |

Sensitivity analyses: unique DNA only (n = 154), exclusion of the L arm (n = 147), trimming of
the extreme 1% of log2FC (n = 159), and within-group correlations. These must be read with the
main result: excluding the L arm reduces the Lasso correlation to 0.355 and the CatBoost
correlation to −0.012, so a substantial part of the overall association reflects the
between-stratum contrast created by the H/M/L design rather than fine-grained ranking within a
stratum. Within the H arm only Lasso retains a detectable association (0.323).

No comparison with random experimental design was performed, and none is claimed.

---

## 8. Permutation testing

Real and permuted labels go through the same evaluation function: single 5-fold split (seed
101), fold-internal scaling, fold-internal alpha selection, fold-internal CatBoost early
stopping. One hundred permutations per model; `p = (b + 1)/(B + 1)`, so the smallest attainable
value is 0.0099 and p is never reported as zero.

The permutation test uses one 5-fold split while the primary evaluation uses five repeats of
5-fold; the two are different statistical objects and are reported separately.

---

## 9. Out-of-fold decile structure

Reported as a **descriptive** summary of the fitted model, using the repeat-averaged OOF
predictions. The **formal descriptive definition** is equal-count `qcut` deciles: consensus
D1 n = 309, mean −0.6022; D10 n = 309, mean +0.7654; D10 − D1 = **1.3677**, with its own
95% CI and Cohen's d computed on those same samples. The earlier fixed-score contrast
(score ≥ 0.9 vs ≤ 0.1; n = 266 / 265; difference = 1.4601, d = 0.822) is retained only as a
historical supplementary analysis and is **not** the same population. Deciles are defined by
the predictions themselves, so a Mann–Whitney test between top and bottom deciles is not
external validation; the label-permutation test and the conditional permutation (fixed
ranking, shuffled labels) are descriptive consistency backgrounds only.

---

## 10. Software

| Component | Version |
|---|---|
| Python | 3.12 (verified) |
| scikit-learn | 1.9.0 (frozen artifacts were pickled with 1.8.0; predictions reproduce to 5×10⁻¹⁰) |
| CatBoost | Python package; frozen model is a `.cbm` file |
| RNAfold (ViennaRNA) | 2.7.2 in the verified environment; the historical version was not recorded. Full regression: 3,084/3,084 natural sequences match frozen MFE at both 15 nt and 30 nt, max absolute difference 0. |
| Other | numpy, pandas, scipy, joblib, openpyxl |

The historical Python and numpy/pandas versions were not recorded and are not asserted. RNAfold
is invoked as a command-line program with the sequence on standard input and default energy
parameters, exactly as historically; only program discovery, error handling and version
reporting are new. A missing executable returns an explicit failure status and is never mapped
to a numeric MFE of zero.
