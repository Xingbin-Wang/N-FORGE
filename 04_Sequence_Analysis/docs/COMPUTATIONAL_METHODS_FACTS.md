# Result 4 — Computational Methods Facts (RC2_FINAL_CANDIDATE)

Verified from the executing code and the frozen artefacts. This is a **fact sheet**, not
manuscript prose. Status codes:

`CONFIRMED` proven by code and reproduction · `REPRODUCED` a re-run matched the frozen values ·
`COLUMN_PROVENANCE_VERIFIED` the column's origin, budget and multiplicity recomputation are
established, but the fitting step was not re-executed · `PARTIAL` reproduced with a documented
gap · `UNVERIFIED` no evidence yet · `NOT ESTIMABLE` the design cannot identify it.

---

## 1. Dataset

| Fact | Value | Status |
|---|---|---|
| Statistical unit | construct, not peptide | CONFIRMED |
| Observations | 318 | CONFIRMED |
| Round 1 / 2 / 3 | 177 / 90 / 51 | REPRODUCED |
| Distinct peptides | 306 | REPRODUCED |
| Distinct 30-nt coding sequences | 309 | REPRODUCED |
| Sequence-aware groups (CR1 unit) | 264 | REPRODUCED |
| Selection blocks (fixed-effect dimension) | 12 | REPRODUCED |
| `Strong` (Mean_FC > 1.90) | 74 | REPRODUCED |
| Phenotype | `log2FC` = log2(mean fluorescence/OD vs plate-matched WT GFP) | CONFIRMED |
| Phenotype is not protein abundance | reporter readout only | CONFIRMED |

## 2. Features

| Fact | Value | Status |
|---|---|---|
| Canonical features | 35, frozen order | CONFIRMED |
| Nominal categorical | `pos1/2/3_category` (1–5) | CONFIRMED |
| Numeric framework | 32 | CONFIRMED |
| Estimable | 31 | REPRODUCED |
| `KxxD` non-estimable | single informative block | REPRODUCED |
| Polarity set | 11 residues D,E,K,R,H,S,T,N,Q,Y,C | CONFIRMED |
| Polarity denominator | all 10 residues M1–P10 (M1 contributes 0) | CONFIRMED |
| Hydrophobicity | Kyte–Doolittle | CONFIRMED |
| MFE | RNAfold 2.7.2, `--noPS`, first 15 nt and full 30 nt of the actual coding DNA | CONFIRMED |

## 3. Estimator

| Fact | Value | Status |
|---|---|---|
| Model | `log2FC ~ feature + C(selection_block_fine)` on informative blocks | CONFIRMED |
| Coefficient extraction | by column name, never by position | CONFIRMED |
| SE | CR1 cluster-robust over `seq_aware_group` | CONFIRMED |
| SE fallback | HC3 when clusters < max(8, k+2) | CONFIRMED |
| Degrees of freedom | n − k | CONFIRMED |
| p value | two-sided t with dof | CONFIRMED |
| 95% CI | beta ± **1.96**·SE (normal) | CONFIRMED — asymmetric with the t-based p, retained deliberately |
| Informative block | n >= 4; >1 distinct value; within-SD >= 0.02 x pooled SD; (two levels with count >= 2 OR >= 3 levels) | CONFIRMED |
| 0.80 single-block share | leverage flag only, **never** an exclusion rule | CONFIRMED |

## 4. Permutation

| Fact | Value | Status |
|---|---|---|
| Design | two stage | CONFIRMED |
| Stage 1 | B = 2000, seed 20260928, all estimable features | REPRODUCED |
| Stage 2 | B = 5000, seed 20260929, features with stage-1 p < 0.10 (11 features) | REPRODUCED |
| Scope | phenotype permuted within `selection_block_fine` | CONFIRMED |
| Refit | model refitted on every permutation | CONFIRMED |
| Statistic | \|beta_feature\| | CONFIRMED |
| Empirical p | (#{\|null\| >= \|obs\| − 1e-12} + 1)/(B + 1) | CONFIRMED |
| RNG | `numpy.random.default_rng` (PCG64), one generator per feature | CONFIRMED |
| Feature-order dependence | none | REPRODUCED |
| Exchangeability limit | 16 groups / 60 rows (18.9%) straddle two blocks | DOCUMENTED |

## 5. Multiplicity

| View | Scope | q<0.05 | Status |
|---|---|---|---|
| Family BH | within 7 pre-defined families | 4 | REPRODUCED |
| Global BH (parametric) | 31 estimable | 3 | REPRODUCED |
| Global BH (permutation) | 31 estimable | 2 | REPRODUCED |

## 6. Local descriptors

| Fact | Value | Status |
|---|---|---|
| Count | 13, fixed in advance | CONFIRMED |
| Window | P2–P10, 9 residues, M1 excluded | CONFIRMED |
| Model A | local + block, informative blocks, CR1 | REPRODUCED (13/13 exact) |
| Model B | **full sample**, z-scored local + 2 global covariates + block, **no block filter**, beta recovered as beta_std/sd | REPRODUCED (13/13 exact) |
| Significant before / after | 5 / 0 | REPRODUCED |
| LOBO | **Model A only** | REPRODUCED (13/13 direction-stable) |

## 7. Motif scans

| Fact | Value | Status |
|---|---|---|
| Exact k-mers, k = 2/3/4 | 236 preferred (164/60/12) | REPRODUCED |
| Exact modelling floor | PREFERRED only (8/6/5) | REPRODUCED |
| Exact family / global / global-perm q<0.05 | 37 / 36 / 0 | REPRODUCED |
| Class k-mers | 3418 rows, 353 preferred, 379 modelled | REPRODUCED |
| Class modelling floor | LOW_SUPPORT_ONLY and above (>=4), **not** PREFERRED only | REPRODUCED |
| Class family / global q<0.05 (all rows) | 38 / 32 | REPRODUCED |
| Permutation budget | 500 screen, 2000 rescore; seed 20260928 (exact) / 30042 (class) | REPRODUCED |
| Shortlist rule | (perm p < 0.10) or (family q < 0.10) | CONFIRMED |

## 8. Position analyses

| Fact | Value | Status |
|---|---|---|
| Omnibus tests | 9, n = **313**, 11 informative blocks | REPRODUCED |
| Why 313 | blocks need >=2 residues and >=6 rows; `R3_BRIDGE_EXPLORATION` (5 rows) excluded | CONFIRMED |
| P2 omnibus | F = 2.102923, q = 0.047207 (boundary) | REPRODUCED |
| Residue contrasts | **163 rows**, of which 105 estimable and 58 NON_ESTIMABLE | REPRODUCED |
| Residue inclusion | every occurring cell is reported; modelled only when treated >= 3 and control >= 5 | REPRODUCED |
| Residue support tiers | ADEQUATE / PARTIAL / LOW; ADEQUATE needs >=2 rounds, >=3 blocks, >=2 informative blocks | REPRODUCED |
| Residue permutation | 400 permutations, seed 20260935 | COLUMN_PROVENANCE_VERIFIED — budget and `k/401` form confirmed from the stored column; the 400 fits were not re-executed |
| Residue BH | within each position, over the permutation p; independent recomputation from `perm_p` matches the stored q to 5e-07 | COLUMN_PROVENANCE_VERIFIED |
| Pair tests | 8 fixed pairs, nested F, >=5 per cell, >=4 qualifying cells | REPRODUCED |
| Pair permutation | 300, seed 20260929, cell labels shuffled within blocks | REPRODUCED |
| Pair results | no BH q < 0.05; smallest raw p = 0.117873 (P7–P10) | REPRODUCED |

## 9. SHAP

| Fact | Value | Status |
|---|---|---|
| RF | archived canonical **OOF** fold models, TreeSHAP on the held-out fold, log2FC units | REPRODUCED (source chain + hash) |
| CatBoost | same, training-fold weights `clip(2**log2FC, 0.5, 3.0)`, log2FC units | REPRODUCED |
| XGBRanker | **post hoc** SHAP on 100 deterministically reconstructed canonical OOF fold models, ranking-margin units | REPRODUCED |
| Original V3 freeze | produced **no** XGB SHAP | CONFIRMED |
| Replay gate | 6360/6360 within-fold percentiles, max \|delta\| = 1.11e-16 | REPRODUCED |
| Additivity | checked every fold, tolerance 1e-5, observed max 3.3e-06 | REPRODUCED |
| Display table | `Fig4C_XGB_FINAL_SHAP_LONG.csv` is rescaled for plotting, deviates from the ranking by up to 1.01e-01 | CONFIRMED — never used as an analysis object |
| Top-10 union / intersection | 14 / 6 | REPRODUCED |
| `global_polarity_ratio` rank | RF 7, CatBoost 7, XGBRanker 11 | REPRODUCED |
| Pooling across models | forbidden; rank/percentile only | CONFIRMED |

## 10. Software environment

| Item | Value | Status |
|---|---|---|
| Executed for RC2 | Windows 11, Python 3.12.9, numpy 2.4.6, pandas 2.3.3, scipy 1.17.1, scikit-learn 1.9.0, xgboost 3.4.1, catboost 1.2.10, shap 0.51.0 | CONFIRMED |
| Cross-platform | **no Linux/WSL run performed**; Windows 11 only | NOT TESTED — no cross-platform claim is made |
| Frozen V3 lock | Python 3.12.9, numpy **2.5.2**, pandas 2.3.3, scipy 1.17.1, sklearn 1.9.0, catboost 1.2.10, xgboost 3.4.1, RNAfold 2.7.2 | CONFIRMED |
| Only documented drift | numpy 2.4.6 executed vs 2.5.2 locked; replay still exact to 1e-16 | CONFIRMED |
| Independent-environment install | see `09_INDEPENDENT_ENV/` | see report |

## 11. Known inferential limitations

1. Constructs were not randomly sampled. Block fixed effects absorb between-block level
   differences, not within-block selection on unobserved variables.
2. 16 groups (60 rows, 18.9%) span more than one selection block, concentrated in
   `R2_Evolution` (37 of the 60). Within-block permutation therefore assumes exchangeability
   across a dependence structure that CR1 treats as clustered. The two controls are
   complementary, not equivalent.
3. The permutation resolution floor is 1/(B+1). At B = 2000 it is 5.0e-4, which is why the
   global permutation BH view is the most conservative of the three.
4. Cross-round batch comparability has not been established; direction agreement across rounds is
   not replication.
5. GFP fluorescence/OD integrates expression, folding, maturation and turnover.
6. Motif and position results are exploratory. A motif that is more frequent among
   high-fluorescence constructs is not a design rule.
