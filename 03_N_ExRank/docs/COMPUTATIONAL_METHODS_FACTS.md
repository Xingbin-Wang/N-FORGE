# Computational Methods Facts — Result 3

Technical facts extracted from the real code. This is the evidence base for the Methods
section; it is not the Methods text. Each fact carries a status:

- `CODE_VERIFIED` — read from the production code
- `ARTIFACT_VERIFIED` — confirmed against a stored data product or frozen model
- `DOCUMENTED_ONLY` — appears in project documentation but the underlying code is not archived
- `OWNER_CONFIRMED` — stated by the project owner
- `UNRESOLVED` — conflicting or insufficient evidence

---

## 1. Training data and supervision

| # | Fact | Status |
|---|---|---|
| 1.1 | Statistical unit is the **construct (row)**, not the unique peptide. | CODE_VERIFIED |
| 1.2 | V1: Round 1, n = 177 (163 designed + 14 natural references). V2: +Round 2 = 267. V3: +Round 3 = 318 (Round 3 contributes 51 measured; 53 designed, 2 construction failures, 0 pending). | OWNER_CONFIRMED + ARTIFACT_VERIFIED |
| 1.3 | Round 1 has 177 constructs, **168 unique peptides, 168 unique DNA**. Nine peptides were each measured twice; each pair shares one peptide and one DNA. No peptide has two different DNA molecules. | ARTIFACT_VERIFIED |
| 1.4 | The nine duplicated pairs are retained as separate rows and are not aggregated. | CODE_VERIFIED |
| 1.5 | `log2FC = log2(Mean_FC)`, no epsilon, no clipping. All observed `Mean_FC` are strictly positive (min 0.0156). | ARTIFACT_VERIFIED (max deviation 6.2e-15) |
| 1.6 | `Strong = Mean_FC > 1.90` (strict). Round 1 Strong = 18 / 177 = 10.17 %. | ARTIFACT_VERIFIED |
| 1.7 | Four phenotype bins for the ranker: cuts at FC 0.80 / 1.35 / 1.90 (applied on the log2 scale). | CODE_VERIFIED |
| 1.8 | No missing-value imputation at the table level; the RF pipeline median-imputes numeric columns **inside** the training fold. | CODE_VERIFIED |
| 1.9 | The fluorescence normalisation that produced `Mean_FC` is **not** in the archived code and is not reconstructed here. | UNRESOLVED (out of scope) |

## 2. The 35 features

| # | Fact | Status |
|---|---|---|
| 2.1 | 35 = 33 handcrafted + 2 MFE. Authoritative definition: the frozen extractor. | CODE_VERIFIED |
| 2.2 | 27 depend on the peptide only; 8 depend on the nucleotide sequence (`MFE_15nt`, `MFE_30nt`, `GC_15`, `GC_30`, `mean_codon_freq`, `min_codon_freq`, `low_freq_ratio_q25`, `std_codon_freq`). | CODE_VERIFIED |
| 2.3 | `pos1/2/3_*` describe peptide positions **2 / 3 / 4** (`p[i]`, i = 1..3), not position 1. | CODE_VERIFIED |
| 2.4 | The initiator Met enters only via `M_cleavage` (which reads `p[1]`) and via `seg`/`global` summaries. | CODE_VERIFIED |
| 2.5 | Segments: `seg5_7 = p[4:7]`, `seg8_10 = p[7:10]`, `global = p[0:10]`. | CODE_VERIFIED |
| 2.6 | `M_cleavage = 1[p[1] ∈ {G,A,S,T,P,C}]`. The library **generator** separately allows V at position 2 as a design-space rule; the two are different and are not merged. | CODE_VERIFIED |
| 2.7 | `Hydro_stretch = 1` if any 4-residue window starting at index 0..6 lies entirely in {A,F,I,L,M,V,W}. | CODE_VERIFIED |
| 2.8 | `KR_rich = 1[#K + #R >= 3]`; `DE_rich = 1[#D + #E >= 3]`; `KxxD = 1[regex K..D]`; `P_rich = 1[#P >= 2]`. | CODE_VERIFIED |
| 2.9 | `GC_15 = GC(s[:15])/15`, `GC_30 = GC(s)/30`. | CODE_VERIFIED |
| 2.10 | MFE: `RNAfold --noPS`, sequence on stdin; `MFE_15nt` folds the first 15 nt, `MFE_30nt` the full 30 nt. DNA alphabet passed unchanged (no T→U). | CODE_VERIFIED + ARTIFACT_VERIFIED (exact parity, RNAfold 2.7.2) |
| 2.11 | Codon features use frequencies from the Pichia table; `q25 = 7.6` computed over **all 64 codons including stops**; `low_freq_ratio_q25` uses the strict `<` comparison; `std_codon_freq` is the population SD (`ddof=0`). | CODE_VERIFIED |
| 2.12 | 35 is the number of **raw fields**, not an encoded dimension. Nothing is one-hot encoded. | CODE_VERIFIED |
| 2.13 | Category columns are ordinal-coded 1–5 (1 positive, 2 negative, 3 hydrophobic, 4 polar, 5 special). | CODE_VERIFIED |
| 2.14 | The 41-feature Model-0 list is recovered from the Result 2 archive (`features_model0.py`, `Model0_Feature_Dictionary.xlsx`, `FEATURES-GM.csv`); it is the source for the natural-gene and Round-1 candidate scoring, **not** a GFP production feature set. Five fields were absent from the earliest GFP V1 training table and `polyK` was then dropped as constant, giving 35. | ARTIFACT_VERIFIED |
| 2.15 | The six removed fields are `MFE_per_nt_15`, `MFE_per_nt_30`, `M_charge`, `polyK`, `MFE15_missing`, `MFE30_missing`. Their constantness/collinearity is data-verified; the decision *motivation* is owner-confirmed rather than backed by a standalone decision record. Full table: `docs/FEATURE_HISTORY_41D_TO_35D.md`. | DATA_VERIFIED + OWNER_CONFIRMED |

## 3. The three learners

| # | Fact | Status |
|---|---|---|
| 3.1 | **RF**: `RandomForestRegressor(n_estimators=1000, max_features=sqrt, min_samples_leaf=5, min_samples_split=4, max_samples=0.7, bootstrap=True)`, target `log2FC`, **unweighted**. | CODE_VERIFIED + ARTIFACT_VERIFIED |
| 3.2 | RF preprocessing: median impute numerics, most-frequent impute + `OrdinalEncoder(unknown=-1)` for the three categories, no scaler, no one-hot. | CODE_VERIFIED |
| 3.3 | **CatBoost**: `RMSE`, `iterations=770`, `lr=0.03`, `depth=3`, `l2_leaf_reg=20`, `random_strength=8`, `rsm=0.6`, `SymmetricTree`, three native categoricals, sample weight `clip(2**log2FC, 0.5, 3.0)` from the training fold. No early stopping. | CODE_VERIFIED + ARTIFACT_VERIFIED |
| 3.4 | 770 iterations is a **fixed constant**, not determined per fit: no `eval_set`, no `od_type`, no `early_stopping_rounds` anywhere in the recorded fits. | CODE_VERIFIED |
| 3.5 | **XGBRanker**: `objective=rank:pairwise`, `n_estimators=459`, `lr=0.05552`, `depth=3`, `min_child_weight=2.94`, `subsample=0.9968`, `colsample_bytree=0.8467`, `reg_lambda=0.246`, `reg_alpha=0.995`, `gamma=0.229`, `enable_categorical=True`, `max_cat_to_onehot=1`, `tree_method=hist`. | CODE_VERIFIED |
| 3.6 | XGB training set: pairs sampled from the four phenotype bins with quotas `Strong>Low 1200`, `Strong>Neutral 900`, `Strong>Moderate 450`, `Moderate>Low 300`, `Neutral>Low 150` (3000 pairs). | CODE_VERIFIED |
| 3.7 | Each pair is **one query group of two rows**, labels 1 (high bin) and 0 (low bin). Sampling is without replacement when enough unique pairs exist, with replacement otherwise. | CODE_VERIFIED |
| 3.8 | XGB output is an unbounded ranking score, **not** a log2FC prediction; it is converted to a percentile before fusion. | CODE_VERIFIED |
| 3.9 | V2 and V3 reuse the V1 hyper-parameters unchanged; only the training data changes. | CODE_VERIFIED |
| 3.10 | Final production models are fit on the **full** training population (not a CV ensemble). | CODE_VERIFIED + ARTIFACT_VERIFIED |
| 3.11 | An early draft (`xgboost-gfp-v2.py`) built a pair table but never passed it to `fit`. It is **not** the production implementation. | CODE_VERIFIED |
| 3.12 | A later script (`train_CatBoost_v2_fixed.py`, 2026-07-01 14:05/14:25) hard-codes `Weight_TopEnriched`; it was superseded the same day by the four-weight comparison (FCContinuous Spearman 0.5474 > RankPercentile 0.5413 > TopEnriched 0.5304 > NoWeight 0.5142) plus a prediction-parity test against the historical Round-2 scores (max abs delta 1.1e-16 for FCContinuous, 0.100 for unweighted). | ARTIFACT_VERIFIED |

## 4. Consensus

| # | Fact | Status |
|---|---|---|
| 4.1 | `Consensus = (pct_RF + pct_CatBoost + pct_XGBRanker) / 3`; weights are equal and were never optimised. | CODE_VERIFIED |
| 4.2 | Percentile = average-rank percentile (`rank(method='average', pct=True)`), so ties receive fractional ranks. | CODE_VERIFIED |
| 4.3 | Consensus lies in [0, 1] and is a **relative priority**, not a fluorescence value and not a log2FC. | CODE_VERIFIED |
| 4.4 | Three percentile scopes exist and are not interchangeable: within-batch (Round 2 codon search, and one prospective sensitivity column), within-library (candidate selection), global against a frozen reference distribution (Round 3 codon search). | CODE_VERIFIED |
| 4.5 | Model disagreement = population SD (`ddof=0`) of the three percentile ranks per construct. | CODE_VERIFIED |

## 5. Candidate libraries (Evolution / Motif / De novo)

| # | Fact | Status |
|---|---|---|
| 5.1 | All three libraries enforce: 10 residues, starts with M, internal P/C/W/M count <= 1, set-based de-duplication. | CODE_VERIFIED |
| 5.2 | Evolution: 1–5 substitutions at positions 2–10, weighted site sampling without replacement, a chosen site always changes identity. | CODE_VERIFIED |
| 5.3 | Motif: recombination of short blocks taken from measured peptides. | CODE_VERIFIED |
| 5.4 | De novo: position-wise sampling from tempered empirical residue frequencies at positions 2–10. | CODE_VERIFIED |
| 5.5 | The real parent peptides, motif blocks and position-frequency table are internal assets and are not in this package. | OWNER_CONFIRMED (disclosure policy) |

## 6. Standard DNA and the two codon searches

| # | Fact | Status |
|---|---|---|
| 6.1 | Stage 1 encodes every peptide with the **highest-frequency codon** per residue (tie-break: frequency desc, then codon asc). M is always ATG. 90/90 Round-2 constructs match this encoding. | CODE_VERIFIED + ARTIFACT_VERIFIED |
| 6.2 | **Round 2 stage 2**: full enumeration when the synonymous space <= 20 000; otherwise five extreme encodings plus 4-mode adaptive sampling to 20 000; then a single-codon neighbourhood expansion from the top-50 seeds (<= 5 000 extra). | CODE_VERIFIED |
| 6.3 | Round 2 constraints: length 30, ATG start, no stop codon, translation identity, homopolymer run <= 5. The highest-frequency baseline is always retained. | CODE_VERIFIED |
| 6.4 | Round 2 percentile scope: **within the peptide's own variant set**; consensus = mean of the three within-peptide percentiles; selection = top-4 constraint-passing variants plus the baseline, primary = rank 1. | CODE_VERIFIED |
| 6.5 | **Round 3 stage 2**: full enumeration when the space <= 50 000, otherwise `min(ceil(0.80 * space), 1_500_000)` uniformly sampled indices; **no** neighbourhood expansion; **no** homopolymer constraint. | CODE_VERIFIED |
| 6.6 | Round 3 recomputes only the 8 DNA features; the 27 peptide features are copied from the frozen stage-1 scoring row. | CODE_VERIFIED |
| 6.7 | Round 3 percentile scope: **global**, against the frozen 1.5 M reference score distribution, via `searchsorted(ref, score, 'right') / len(ref)`. | CODE_VERIFIED |
| 6.8 | Round 3 selection: top-1 by global consensus, plus a low-disagreement alternative chosen among the retained top-30 within 0.005 of the best consensus. | CODE_VERIFIED |
| 6.9 | Observed scale: Round 2 explored 133 input peptides (132 unique; 63 fully enumerated, 69 sampled), median 20 000 variants ranked, max theoretical space 746 496. Round 3 explored 110 peptides, 7 484 032 theoretical variants of which 6 257 401 (83.6 %) were evaluated; 66 peptides fully enumerated. | ARTIFACT_VERIFIED |
| 6.10 | Round 2: 52/132 primary == baseline. Round 3: 48/110 primary == standard DNA; median consensus delta vs standard 0.000745, max 0.1527. | ARTIFACT_VERIFIED |
| 6.11 | Round 2 final experimental DNA equals the optimiser primary for **90/90** constructs. Round 3: 50/53 equal the optimiser primary. | ARTIFACT_VERIFIED |
| 6.12 | Three paired synonymous-control constructs (A2C / A3C / A4C) exist in the historical Round-3 record. Per the project owner's current decision they are **outside this manuscript's scope**: they are not described in Methods, not used as a demonstration, and not treated as an open issue. The historical files are retained unchanged under the internal asset policy; no data extraction or statistics were performed on them here. | ARTIFACT_VERIFIED; OUT_OF_SCOPE |

## 7. Candidate selection

| # | Fact | Status |
|---|---|---|
| 7.1 | Stage-1 filtering: model ranking, per-model top-fraction intersection (strict top 0.1 / 0.25 / 0.5 / 1.0 % sets in the archived configuration), then OOD / HD / clustering annotation, then diversity-aware shortlisting. | CODE_VERIFIED (thresholds DOCUMENTED_ONLY for the final shortlist) |
| 7.2 | Clustering deliberately excludes predictions and ranks; clusters describe sequence/feature space only. | CODE_VERIFIED |
| 7.3 | The final choice among the shortlist was made by a human reviewer. The package produces the review sheet with an empty decision column and does **not** automate it. | OWNER_CONFIRMED + CODE_VERIFIED |

## 8. Internal evaluation

| # | Fact | Status |
|---|---|---|
| 8.1 | `StratifiedGroupKFold`, 5 folds x 20 repeats, stratified on the four-tier phenotype class. | CODE_VERIFIED |
| 8.2 | `seed = 30042 + 97 * (repeat + 1)`; per-fold model seed = `seed + fold`. | CODE_VERIFIED |
| 8.3 | Groups from DSU: identical peptide OR shared Evolution parent base OR Hamming <= 1. Verified: 264 groups over 318 rows. | CODE_VERIFIED + ARTIFACT_VERIFIED |
| 8.4 | All preprocessing, weights and pair construction are fit inside the training fold. | CODE_VERIFIED |
| 8.5 | XGB and consensus percentiles are computed **within each repeat** by pooling that repeat's out-of-fold predictions before ranking. | CODE_VERIFIED |
| 8.6 | Metrics are computed on the complete out-of-fold population of each repeat, then summarised across the 20 repeats; folds are never scored separately and averaged. | CODE_VERIFIED |
| 8.7 | `k = ceil(n * q)`, primary `q = 0.20`; V1 k = 36, V2 k = 54, V3 k = 64. | CODE_VERIFIED |
| 8.8 | NDCG relevance = `clip(Mean_FC, 0)`, **linear gain**, log2 position discount, scikit-learn tie averaging. | CODE_VERIFIED |
| 8.9 | HR = (#Strong in top-k)/k; EF = HR / prevalence of the same population. | CODE_VERIFIED |
| 8.10 | The 2.5–97.5 % range across repeats is a repeat-distribution interval, **not** an iid confidence interval. | CODE_VERIFIED |
| 8.11 | The evaluation is **not nested**: hyper-parameters and weight mode were selected on the same Round-1 observations that the evaluation scores. Optimistic bias is present and is not quantified. | UNRESOLVED (magnitude) |

## 9. Prospective evaluation

| # | Fact | Status |
|---|---|---|
| 9.1 | Cycle 1: frozen V1 -> Round 2, n = 90. Cycle 2: frozen V2 -> Round 3, n = 51 measured. | CODE_VERIFIED |
| 9.2 | V3 has **no** prospective batch; Round 3 is inside its training set. The cell stays empty. | CODE_VERIFIED |
| 9.3 | Cycle 1 primary score: frozen V1 consensus on the **final synthesised DNA**, expressed as a within-90 average-rank percentile. | ARTIFACT_VERIFIED |
| 9.4 | Cycle 1 sensitivity score: frozen V1 consensus on the **standard DNA**, as a full-library percentile (0.839–0.9999). rho = 0.2861 vs 0.2102 for the primary. | ARTIFACT_VERIFIED |
| 9.5 | Cycle 2 score: stage-1 V2 consensus on the standard DNA, as a global percentile against the 1.5 M reference (0.852–0.9997). | ARTIFACT_VERIFIED |
| 9.6 | Uncertainty: 10 000 bootstrap resamples and 10 000 permutations, with the +1 correction; Spearman uses a two-sided null, EF a one-sided enrichment null. | CODE_VERIFIED |
| 9.7 | The two cycles are **parallel** prospective evaluations, not a head-to-head model comparison: different candidate sources, preselection intensity and selection objectives. No difference test is produced. | CODE_VERIFIED |
| 9.8 | Scientific status: time-out-of-sample evaluation **on the selected experimental panel**, not an unbiased estimate over the unexplored sequence space. | OWNER_CONFIRMED |

---

## Statements the evidence does NOT support

These must not appear in the manuscript:

1. "V3 > V2 > V1" or "performance improved with each iteration" — the three generations are
   trained on different populations with different Strong prevalence (10.2 % / 18.4 % / 23.3 %).
2. Any causal reading of the cross-round Strong fraction.
3. "The model predicts absolute fluorescence" — consensus is a within-scope percentile.
4. "Active learning with guaranteed improvement" — the loop is an iterative design cycle, not
   a proven optimisation algorithm.
6. Any mechanistic or motif-level claim (that is Result 4).
7. Any EF comparison across generations — EF is prevalence dependent.
