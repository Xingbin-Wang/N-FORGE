# 03 · N-ExRank — experiment-feedback sequence ranking (Result 3)

Computational methods for the iterative N-terminal decapeptide design: task-specific ranking
models (N-ExRank 1/2/3), consensus percentile scoring, three candidate-generation strategies,
two synonymous-codon searches, diversity/OOD selection, sequence-space analysis, grouped
cross-validation and prospective evaluation.

Correspondence: Results 2.3 · Methods 4.8, 4.12–4.15 · Figure 3 · Supplementary Fig. S4 (data
fed by Result 4) · Supplementary Tables S7–S8.

## Code modules

| Code ID | Module | Script |
|---|---|---|
| 03_01 | Training_Data_Preparation | `src/stages/s01_data.py` |
| 03_02 | Sequence_Feature_Extraction | `src/stages/s02_features.py` |
| 03_03 | Model_Training | `src/stages/s03_models.py` |
| 03_04 | Consensus_Scoring | `src/stages/s04_score.py` |
| 03_05 | Candidate_Generation | `src/stages/s05_library.py` |
| 03_06 | Codon_Optimization | `src/stages/s06_codon.py` |
| 03_07 | Candidate_Selection | `src/stages/s07_select.py` |
| 03_08 | Sequence_Space_Analysis | `src/stages/s07_select.py` (nearest Hamming), `src/common/grouping.py` (Hamming), `src/analysis/sequence_space_mds.py` (classical MDS of the 318 constructs) |
| 03_09 | Grouped_Cross_Validation | `src/stages/s08_internal_eval.py` |
| 03_10 | Prospective_Evaluation | `src/stages/s09_prospective.py` |

Shared: `src/config.py`, `src/common/{paths,validation,stats,grouping,aa_tables,rnafold_utils}.py`.
Standalone analysis helpers: `src/analysis/sequence_space_mds.py` (Figure 3B MDS coordinates
from a peptide table) and `src/analysis/predict_frozen_models.py` (frozen-model inference for
Code IDs 03_03 / 03_04; see "Frozen models" below).

## Modes

```bash
python -m pip install -r requirements.txt
python run_all.py --mode test      # unit tests, no data needed
python run_all.py --mode demo      # synthetic end-to-end run (seed-generated data)
python run_all.py --mode paper     # checks real inputs, then stage 01 (data assembly) only
python run_all.py --mode full      # same input checks; stage 01 (data assembly) only
```

| Mode | What it actually executes | Exit code |
|---|---|---|
| `test` | the public unit-test suite | 0 on success |
| `demo` | synthetic end-to-end demonstration: features → training → consensus → codon search → selection → grouped CV → prospective metrics (placeholder MFE; demo rows only) | 0 on success |
| `paper` | input check + **stage 01 (data assembly) only** — V1/V2/V3 construct tables written to `outputs/<run>/01_Data/` | 2 if inputs are missing; **3 = PARTIAL** otherwise |
| `full` | same input check plus the large frozen candidate-library check; **stage 01 only** | 2 if inputs are missing; **3 = PARTIAL** otherwise |

`run_all.py` is **not** a complete paper pipeline. `paper` and `full` exit with code **3
(PARTIAL)** after stage 01 and list the stages they did not execute (03_02–03_10: feature
recomputation, model training, consensus scoring, candidate generation, codon search,
selection, sequence-space analysis, grouped CV, prospective evaluation). No paper statistic
is produced by `run_all.py`. Those stages are Python APIs under `src/stages/`; call them
directly as shown in "Running individual stages".

Each mode writes into a fresh `outputs/<mode>_<timestamp>/` and refuses to reuse a non-empty
run directory. `--data-root` and `--data-root-big` are applied before `src/config.py` is
loaded, so the paths recorded in `run_config.json` are the ones actually used.

## Running individual stages

The snippets below are the real call signatures of the stage modules (run from `03_N_ExRank/`;
`PYTHONPATH` equivalent: prepend `src/` to `sys.path`). Inputs beyond this package are the
protected research tables (`data_availability.md`), not shipped files.

```python
import sys; sys.path.insert(0, "src")

# 03_01  data assembly
from stages import s01_data
master = s01_data.load_master_table()                 # locates MODEL_TABLE.csv under RESULT3_DATA_ROOT
v3 = s01_data.build_model_table(master, "V3")         # "V1" 177 / "V2" 267 / "V3" 318
```
`load_master_table()` maps the historical columns `library_id, peptide_10aa, mRNA_30nt, round,
Mean_FC, design_type`; pass the `*_col` keyword arguments if a table uses other names.

```python
# 03_02  features
from common import aa_tables as AA, paths
from stages import s02_features as F
_, codon_freq, _, q25 = AA.load_codon_table(paths.locate_reference("pichia_codon_usage.xlsx"))
features = F.build_feature_matrix(records, codon_freq, q25)   # records: [{"peptide": ..., "dna": ...}, ...]
```
`build_feature_matrix` needs RNAfold on `PATH` (or `RESULT3_RNAFOLD`); it raises rather than
substituting a placeholder MFE.

```python
# 03_03 / 03_04  training, scoring, consensus
from stages import s03_models as M, s04_score as S
rf = M.train_rf(train_df)                              # unweighted (production weight mode)
cb = M.train_catboost(train_df, weighted=True)         # FCContinuous weights
xgb, audit = M.train_xgbr(train_df)                    # rank:pairwise, quota pairs
raw = S.predict_raw({"RF": rf, "CatBoost": cb, "XGBRanker": xgb}, test_df)
scored = S.consensus_from_raw(raw)                     # whole frame = one declared scope
```
`train_df` carries the 35 features plus `log2FC` (and `Mean_FC` where used). `test_df` must
contain the 35 feature columns. `S.consensus_from_raw(raw)` computes a within-frame
percentile; for a frozen external reference use `S.consensus_from_reference(raw, reference)`
with sorted per-model score arrays. The three percentile scopes are documented in the
`src/stages/s04_score.py` module docstring and must not be mixed.

For the frozen **V1/V2/V3** models shipped in `models/`, use the helper described under
"Frozen models" instead of retraining.

| Code ID | Module | Entry functions (see module docstrings) |
|---|---|---|
| 03_05 | `s05_library` | `validate_design`, `evolution_library`, `motif_library`, `denovo_library`, `library_summary` |
| 03_06 | `s06_codon` | `generate_round2_candidates`, `generate_round3_candidates`, `select_round2`, `select_round3` |
| 03_07 | `s07_select` | `top_fraction`, `intersection_top`, `novelty_table`, `feature_ood_percentile`, `cluster_features`, `diversity_select`, `human_review_placeholder` |
| 03_08 | `s07_select` / `sequence_space_mds` | `nearest_hamming`, `novelty_summary`; `sequence_space_mds.py --input peptides.csv --seq-col peptide --out mds_coordinates.csv` |
| 03_09 | `s08_internal_eval` | `run_grouped_cv(df, n_splits=5, n_repeats=20)`, `summarise_repeats`, `budget_sensitivity` |
| 03_10 | `s09_prospective` | `evaluate_panel(panel, "Consensus", "Round2")`, `budget_table`, `compare_cycles` |

```python
# 03_09  grouped cross-validation over 318 constructs (df: construct_id, peptide, log2FC,
#       Mean_FC and the 35 features)
from stages import s08_internal_eval as E
metrics, oof = E.run_grouped_cv(v3_with_features, n_splits=5, n_repeats=20)

# 03_10  prospective evaluation of one experimental panel (panel: construct_id, Mean_FC,
#       log2FC and the frozen score column)
from stages import s09_prospective as P9
result = P9.evaluate_panel(panel, score_column="Consensus", cycle_label="Round2")
```

## Data roots

| Variable | Default | Holds |
|---|---|---|
| `RESULT3_DATA_ROOT` | `<package>/data` | master tables, frozen OOF, evidence panels |
| `RESULT3_DATA_ROOT_BIG` | `<package>/data_big` | frozen candidate libraries |

Other overrides: `RESULT3_RUN_DIR`, `RESULT3_MODEL_DIR` (default `<package>/models`),
`RESULT3_SEED`, `RESULT3_N_BOOT`, `RESULT3_N_PERM`, `RESULT3_RNAFOLD`, `RESULT3_THREADS`.
`--data-root` / `--data-root-big` on `run_all.py` set the two data roots before `config` is
imported. Real training tables and libraries are withheld (`data_availability.md`).

## Frozen models

`models/` contains the frozen V1 / V2 / V3 artifacts (RF, CatBoost, XGBRanker, consensus
specs) — see `models/README.md` for the file list, SHA-256 hashes, training n and provenance.
The package code retrains per `configs/v1.json`–`v3.json`; it does not require the model
binaries to run `test`/`demo`. `models/v3/V3_feature_schema.json` is the 35-feature order.

To score a 35-feature table with a frozen generation (no retraining):

```bash
python src/analysis/predict_frozen_models.py --model-version v3 \
    --features features.csv --out predictions.csv

# continue with percentiles and consensus only against an explicit ranking reference population
python src/analysis/predict_frozen_models.py --model-version v3 \
    --features features.csv --percentile-scope reference-population \
    --reference-features reference_features.csv --out predictions.csv
```

The input CSV needs the 35 canonical feature columns (extra identifier columns are kept).
Output columns: `pred_RF_log2FC`, `pred_CatBoost_log2FC`, `pred_XGB_raw` (raw mode); with a
scope also `pct_RF`, `pct_CatBoost`, `pct_XGBRanker`, `Consensus`, `rank_disagreement_sd`. A
`*.meta.json` records the model version, training n, file hashes, scoring scope and row
counts. `--percentile-scope current-batch` is a within-batch percentile only; it is not a
historical whole-library percentile.

## Validation status (carried over, not re-run here)

77/77 public tests at RC2; internal numerical regression against frozen values (prior runs).
Environment verified then: Python 3.12.9, numpy 2.4.6, pandas 2.3.3, scipy 1.17.1,
scikit-learn 1.9.0, catboost 1.2.10, xgboost 3.4.1, ViennaRNA 2.7.2 (Windows 11).
Release checks for v1.0: the frozen models were load-verified (all three learners, all three
generations, stored 35-feature names checked) and `predict_frozen_models.py` was exercised
on a handful of synthetic demo rows; no paper statistic was recomputed.

## Known limitations

- Historical software stack: only scikit-learn 1.8.0 is recovered (from the frozen pickles);
  loading frozen models under 1.9.0 raises `InconsistentVersionWarning`.
- Round 2 sampled variant sets are not bit-reproducible (optimiser attempt ordering).
- Family grouping recognises the Evolution naming pattern; Motif/De novo rely on Hamming ≤ 1.
  The frozen grouping (264 groups) is reproduced exactly.
- V1/V2 master-table assembly scripts were not recovered; the frozen tables are authoritative.
- Round 2 and Round 3 use two different synonymous-codon searches (Methods 4.13) — they must
  not be merged.
- The three model generations are not comparable as a monotone improvement claim.
- `run_all.py --mode paper/full` executes stage 01 only and exits with code 3 (PARTIAL); see
  "Modes" and "Running individual stages".
- `src/common/rnafold_utils.py` is the shared interface also present in 02_Model0 (kept
  separately in each Result package by design).

## License

The code in this directory and the frozen N-ExRank V1/V2/V3 artefacts in `models/` are
released under the MIT License (Copyright (c) 2026 Xingbin Wang); see the repository root
`LICENSE`.
