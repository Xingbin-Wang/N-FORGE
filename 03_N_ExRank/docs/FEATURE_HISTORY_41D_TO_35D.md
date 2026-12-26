# 41D → 35D feature-history reconstruction (RC2)

This document records how the early Model-0 **41-feature** scheme became the **35-feature**
scheme used by every GFP production model (V1 / V2 / V3). It is provenance background for the
Methods section, which needs only the final 35. No feature was recomputed and no model retrained.

## Evidence boundary (read first)

- **Recovered**: the complete 41-feature ordered list is preserved in the Result 2 archive and
  an external original-code directory. Earlier Result 3 documents saying 'the 41-feature list is
  not recoverable' were correct **only about the Result 3 package itself**; cross-package
  recovery is now done. No Result 1-3 frozen number changes.
- **Data-verified**: constantness of the removed columns and collinearity of the normalised MFE
  columns were checked against the frozen tables (3,084 natural genes / 200 designs / 177
  constructs).
- **Owner-confirmed**: the *design motive* for five of the six removals has no standalone
  written decision record; it is labelled `OWNER_CONFIRMED`. `polyK` is the exception — the
  deletion is written in the training code itself.
- **Not re-derived**: the motive is not inferred from the final 35-feature code alone.

## 1. Original 41-feature definition (Model-0)

Authoritative order (`features_model0.py` `FEATURE_ORDER`; independently corroborated by
`Model0_Feature_Dictionary.xlsx` F01-F41, `FEATURES-GM.csv` header, and
`model0_pipeline.md` L16-28):

 1. `MFE_15nt`
 2. `MFE_per_nt_15`  ← removed
 3. `MFE_30nt`
 4. `MFE_per_nt_30`  ← removed
 5. `GC_15`
 6. `GC_30`
 7. `M_charge`  ← removed
 8. `M_cleavage`
 9. `pos1_category`
10. `pos1_charge`
11. `pos1_hydro`
12. `pos1_polarity`
13. `pos2_category`
14. `pos2_charge`
15. `pos2_hydro`
16. `pos2_polarity`
17. `pos3_category`
18. `pos3_charge`
19. `pos3_hydro`
20. `pos3_polarity`
21. `seg5_7_total_charge`
22. `seg5_7_mean_hydro`
23. `seg5_7_polarity_ratio`
24. `seg8_10_total_charge`
25. `seg8_10_mean_hydro`
26. `seg8_10_polarity_ratio`
27. `global_total_charge`
28. `global_mean_hydro`
29. `global_polarity_ratio`
30. `KR_rich`
31. `DE_rich`
32. `polyK`  ← removed
33. `KxxD`
34. `P_rich`
35. `Hydro_stretch`
36. `mean_codon_freq`
37. `min_codon_freq`
38. `low_freq_ratio_q25`
39. `std_codon_freq`
40. `MFE15_missing`  ← removed
41. `MFE30_missing`  ← removed

Grouping in the source: RNA structure 4 + GC 2 + M/N-terminus 2 + positions 2-4 × 4 = 12 +
segment physicochemical 9 + motif 6 + codon 4 + missing indicators 2 = 41.

These 41 features belong to **Model-0** (3,084 natural genes; Round-1 candidate scoring). A
project note states explicitly: 'these 41 are Model-0 specific and are not the same set as the
Result 3 35 — do not mix them.' The 200 Round-1 design table still carried all 41.

## 2. Final 35-feature definition

Authoritative order (`v3_feature_schema.json` `feature_order`; identical to
`frozenV2_feature_extractor.py` and `canonical_unified_eval.py` L19-24):

 1. `MFE_15nt`
 2. `MFE_30nt`
 3. `GC_15`
 4. `GC_30`
 5. `M_cleavage`
 6. `pos1_category`
 7. `pos1_charge`
 8. `pos1_hydro`
 9. `pos1_polarity`
10. `pos2_category`
11. `pos2_charge`
12. `pos2_hydro`
13. `pos2_polarity`
14. `pos3_category`
15. `pos3_charge`
16. `pos3_hydro`
17. `pos3_polarity`
18. `seg5_7_total_charge`
19. `seg5_7_mean_hydro`
20. `seg5_7_polarity_ratio`
21. `seg8_10_total_charge`
22. `seg8_10_mean_hydro`
23. `seg8_10_polarity_ratio`
24. `global_total_charge`
25. `global_mean_hydro`
26. `global_polarity_ratio`
27. `KR_rich`
28. `DE_rich`
29. `KxxD`
30. `P_rich`
31. `Hydro_stretch`
32. `mean_codon_freq`
33. `min_codon_freq`
34. `low_freq_ratio_q25`
35. `std_codon_freq`

The 35 fields are raw model inputs; nothing is one-hot encoded. Position names `pos1/2/3_*`
describe peptide positions **P2/P3/P4** (P1 is the invariant initiator Met).

## 3. Six-feature change table (41 − 6 = 35)

| Feature | Original 41D | Final 35D | Round 1 variation | Removal reason | Evidence | Evidence class |
|---|---|---|---|---|---|---|
| `MFE_per_nt_15` | yes | no | Not constant (17 distinct in the 200-design table) but exactly collinear with MFE_15nt: max|MFE15nt - 15*per_nt| = 1.33e-15, r = 1.0. | Redundant with MFE_15nt (normalisation by a fixed length). | features_model0.py FEATURE_ORDER; model0_feature_dictionary.csv; model0_pipeline.md L63; FEATURES-GM.csv header; numeric collinearity re-checked in this closeout | DATA_VERIFIED (constantness/redundancy) + OWNER_CONFIRMED (decision motive) |
| `MFE_per_nt_30` | yes | no | Not constant (58 distinct) but exactly collinear with MFE_30nt: max|MFE30nt - 30*per_nt| = 2.66e-15, r = 1.0. | Redundant with MFE_30nt (normalisation by a fixed length). | features_model0.py FEATURE_ORDER; model0_feature_dictionary.csv; model0_pipeline.md L63; FEATURES-GM.csv header; numeric collinearity re-checked in this closeout | DATA_VERIFIED (constantness/redundancy) + OWNER_CONFIRMED (decision motive) |
| `M_charge` | yes | no | Constant 0 in the 3,084 natural genes and in the 200-design Round-1 table (nunique = 1); absent from the 177-construct production table. | P1 is the invariant initiator methionine, whose charge is 0; no discriminative information. | Model0_Feature_Dictionary.xlsx F07 (M=0); model0_feature_dictionary.csv; Result2_Phase1_Main_Report.md L110-112 | DATA_VERIFIED (constantness) + OWNER_CONFIRMED (decision motive) |
| `polyK` | yes | no | 177/177 constructs = 0 in the production table (nunique = 1); only 11/3,084 natural genes = 1. | Dropped by the training script's constant-column filter; explicitly named in the code comments. | train_RF_aligned_fixed.py L49/153/168; ranker_optimize_no_scaler.py L229-239 ('delete all-constant columns, e.g. polyK if all 0'); MODEL_TABLE.csv 177x39; Task01 BRIEF section 3.3 | CODE_VERIFIED + ARTIFACT_VERIFIED + DATA_VERIFIED |
| `MFE15_missing` | yes | no | Constant 0 in the 3,084 natural genes and in the 200-design Round-1 table (nunique = 1). | No RNAfold failure occurred, so the QC flag carries no information. | Model0_Feature_Dictionary.xlsx F40; Model0_Feature_Dictionary.xlsx F41 (MFE30); Result2 computational-methods facts on missing indicators | DATA_VERIFIED (constantness) + OWNER_CONFIRMED (decision motive) |
| `MFE30_missing` | yes | no | Constant 0 in the 3,084 natural genes and in the 200-design Round-1 table (nunique = 1). | No RNAfold failure occurred, so the QC flag carries no information. | Model0_Feature_Dictionary.xlsx F41; Result2 computational-methods facts on missing indicators | DATA_VERIFIED (constantness) + OWNER_CONFIRMED (decision motive) |

Two stages are visible in the record: (i) five fields were already absent from the earliest GFP
V1 training table (39 columns = 3 ID/DNA/label + 35 canonical + `polyK`), a step reconstructible
only from table-structure differencing (`DATA_INFERRED`, the exact dropping script was not
found); (ii) `polyK` was then removed by the training script's constant-column filter
(`CODE_VERIFIED`). The Result 3 archive recorded only stage (ii), which is why it reported
'36 → 35'.

Three further fields changed **definition/encoding** rather than being removed: `pos*_category`
went from strings `'3'/'4'/'5'` to integers 1-5; `KxxD` from index comparison to `K..D` regex;
`Hydro_stretch` from character set `AILMVFW` to the equivalent set `AFILMVW`. These are
semantically equivalent and remain among the 35.

## 4. Final 35-feature categories

| Category | Count | Features | Nature |
|---|---:|---|---|
| RNA structure (MFE) | 2 | MFE_15nt, MFE_30nt | continuous, RNAfold --noPS |
| GC content | 2 | GC_15, GC_30 | continuous |
| N-terminal processing | 1 | M_cleavage | binary, reads p[1] |
| Per-position AA properties (P2-P4) | 12 | pos1/2/3 x {category, charge, hydro, polarity} | ordinal category 1-5 + charge + hydropathy + binary polarity |
| Segment / global physicochemical | 9 | seg5_7_*, seg8_10_*, global_* x {total_charge, mean_hydro, polarity_ratio} | continuous / integer |
| Motif | 5 | KR_rich, DE_rich, KxxD, P_rich, Hydro_stretch | binary indicators |
| Codon usage | 4 | mean_codon_freq, min_codon_freq, low_freq_ratio_q25, std_codon_freq | DNA-derived; q25 = 7.6 fixed threshold, ddof = 0 |
| **Total** | **35** | 27 peptide-derived + 8 nucleotide-derived | |

## 5. When 35D began and whether V1/V2/V3 agree

- 41D is Model-0 only (natural genes and Round-1 candidate scoring).
- The earliest GFP V1 training table already used the 35 canonical fields plus `polyK`; with
  `polyK` filtered, **35 has been the production feature system from V1 (Round 1) onward**.
- V1, V2 and V3 use the **same 35 features in the same order**. Corroboration:
  `canonical_unified_eval.py` L19-24, `v3_feature_schema.json`, `FEATURE_PIPELINE_AUDIT.md` L30,
  `11_MODEL_AND_CYCLE_DEFINITION_AUDIT.csv` A15, and `Result3_Task01_BRIEF_CN.md` section 4.4.
  Only training population size (177 / 267 / 318) and the historical CatBoost-weighting
  reconstruction differ between generations.

## 6. Evidence index (research-archive identifiers)

Paths below are relative to the internal research archive root (the archive itself is not
part of this code package); they are listed only to let the authors locate the source
records.

41D sources:
- `文章写作/第二节/Result2_Final_Code_Release_20261126/04_Public_Package/Result2_Public_Methods_Code_v1.0.1/src/features/features_model0.py`
- `文章写作/第二节/数据回溯/Result2_FINAL_ARCHIVE_v1.0_FROZEN_20260926/03_MODEL0_FEATURES/Feature_Dictionary/Model0_Feature_Dictionary.xlsx`
- `文章写作/第二节/section2_Model0_Round1_analysis/08_tables/model0_feature_dictionary.csv`
- `文章写作/第二节/section2_Model0_Round1_analysis/02_model0_reconstruction/model0_pipeline.md`
- `文章写作/第二节/数据回溯/Result2_FINAL_ARCHIVE_v1.0_FROZEN_20260926/03_MODEL0_FEATURES/Feature_Table/FEATURES-GM.csv`

35D sources:
- `文章写作/第三节/Result3_Task01_1_Source_and_Consistency_v1/02_FEATURE_ENGINEERING/frozenV2_feature_extractor.py`
- `文章写作/第三节/Result3_Task01_1_Source_and_Consistency_v1/11_CONFIGS_AND_LOOKUP_TABLES/v3_feature_schema.json`
- `文章写作/第三节/Result3_Task01_1_Source_and_Consistency_v1/07_GROUPED_CV_METRICS/canonical_unified_eval.py`
- `文章写作/项目梳理/N端小肽梳理项目地图V8/04_迭代学习_V1V2Final_Result3.md`

Constant-filter code:
- `算法模型/GFP_二代模型训练/fixed_model_retrain_code/train_RF_aligned_fixed.py`
- `算法模型/第二轮学习-GFP-v1/GFP_COMPLETE_PIPELINE_LOCKED-预训练/ranker_optimize_no_scaler.py`

**Not recovered**: the standalone 41→35 decision record / CHANGELOG entry, and the 'Phase-1
ledger F#7' referenced by an audit. These are `NOT_RECOVERABLE_FROM_CURRENT_ARCHIVE`; the
corresponding motives remain `OWNER_CONFIRMED`.

