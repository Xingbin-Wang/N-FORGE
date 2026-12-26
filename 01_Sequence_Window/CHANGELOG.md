# CHANGELOG — historical code → submission code

Every change is classified as one of:

- **A. scientific/calculation correction** — changes a number
- **B. label / Methods correction** — changes wording or a display label, not the maths
- **C. path & architecture** — portability, entry point, output isolation
- **D. tests & code quality** — dead code, naming, defensive branches

No category-A change was required: every reported number is reproduced from the original
algorithms. All numerical differences in this document are zero unless stated.

| # | Cat. | File | Change | Effect on results |
|---|---|---|---|---|
| 1 | C | `src/config.py` (new) | Central `pathlib` configuration; paths derived from `Path(__file__)`; env overrides for run dir / input / iterations / seeds | none |
| 2 | C | `src/00_common.py` | Absolute Windows paths replaced by `config` values | none |
| 3 | B | `src/00_common.py` | `BLOCKS` Block-1 display label `"P1-P10"` → `"P2-P10"` (computed positions were always `range(1,10)` = P2–P10) | none (label only) |
| 4 | D | `src/00_common.py` | Unused matplotlib helpers (`setup_matplotlib`, `save_fig`, `OKABE_ITO`) removed; no analysis stage used them | none |
| 5 | C | `src/01_load_and_qc.py` | Paths from `00_common`/`config`; ASCII-only console output; docstring documents the double filter | none |
| 6 | B | `src/01_load_and_qc.py` | Exclusion reason text corrected to "non-standard residue within first 50"; the rule `length>=50 AND standard P1–P50` is now explicit | none |
| 7 | B | `src/02_frequency.py` | Notes state that the background is computed from the **5,034 primary-set** proteins (historical Methods said "all proteins") | none |
| 8 | D | `src/03_enrichment.py` | Defensive branch: if a background frequency is exactly 0, write NA instead of raising `ZeroDivisionError`. **Never triggered for GS115 (all 20 background frequencies > 0)**; required for degenerate custom inputs and synthetic fixtures | none for GS115 |
| 9 | B | `src/03_enrichment.py` | Notes state that zero-count cells are `NA` (no pseudocount, not −Inf); `Wide_Log2` writes blank/NA instead of literal `nan` | none (values unchanged) |
| 10 | B | `src/04_tv_distance.py` | Block-1 display label now `P2–P10` in both `Display_Range` and `Positions_Used_For_TV` | none |
| 11 | D | `src/05_bootstrap.py` | Removed dead code (a `np.bincount` result that was immediately overwritten by `np.zeros`); removed the unused `flat`/`M` intermediates **only where they were not used**; RNG calls unchanged | none (verified identical CIs) |
| 12 | B | `src/05_bootstrap.py` | Method sheet now states CI scope explicitly: block means and predefined contrasts, **not** per-position CI; RNG identified as PCG64 | none |
| 13 | B | `src/06_sensitivity.py` | `residual_fraction` renamed `residual_fraction_historical_definition`, with an explicit caveat that numerator and denominator use different downstream windows; not a paper claim | none |
| 14 | B | `src/06_sensitivity.py` | Added CI interpretation note ("CI including zero ≠ proof of no difference") | none |
| 15 | B | `07_js.py` → `07_supplementary_tables.py` | Renamed: the script assembles Supplementary Tables S1–S6 and **does not compute JS** (JS is in `06_sensitivity.py`). Mapping recorded here | none |
| 16 | C | `src/letter_combination_py3.py` | Hardcoded table preserved verbatim; output path made configurable; exports `historical_tetrapeptide_frequencies.csv`, top-100, bottom-20 and a key-results JSON; refuses to run on a non-default proteome unless explicitly overridden | none |
| 17 | D | `src/letter_combination_py3.py` | Sort changed to an explicit **stable** sort (`kind="mergesort"`) so tied rounded scores are deterministic. Scores, scores-before-sort, SSLS rank and all reported values unchanged | none |
| 18 | C | `src/protein_aa_stat.py` | Paths configurable; Python-2 compatibility shims removed; output to `08_Early_Protein_AA_Stat/`; docstring marks it as the early analysis, not the manuscript frequencies | none |
| 19 | C | `run_all.py` (new) | Unified entry point: ordered stages, fail-fast, per-run isolation, config/log/versions/integrity/validation artefacts | none |
| 20 | D | `tests/` (new) | 20 end-to-end tests calling the production scripts and the real scoring module on synthetic fixtures | none |
| 21 | C | `requirements.txt`, `environment.yml` | Explicit, tested versions; no `python>=` pseudo-dependency in `requirements.txt` | none |

## Explicitly NOT changed

- TV formula, JS formula, log2 formula, tetrapeptide score formula.
- P1 exclusion rule; block boundaries (P2–P10, P11–P20, P21–P30, P31–P40, P41–P50).
- Primary-set filter logic (length ≥ 50 **and** standard residues in P1–P50).
- Bootstrap: resampling unit, draw size, iteration count, seeds, RNG type, recomputation
  order, percentile levels.
- Every reported number: 5,040 / 5,034 / 2,399,064 / 23.982167 / 2.819600 /
  8.997234 / 5.647985 / 4.206888 / 3.830448 / 3.104248 / 1.843781 / 34,703.07.

## Historical file name mapping

| Historical | Submission |
|---|---|
| `00_common.py` | `src/00_common.py` (+ `src/config.py`) |
| `01_load_and_qc.py` | `src/01_load_and_qc.py` |
| `02_frequency.py` | `src/02_frequency.py` |
| `03_enrichment.py` | `src/03_enrichment.py` |
| `04_tv_distance.py` | `src/04_tv_distance.py` |
| `05_bootstrap.py` | `src/05_bootstrap.py` |
| `06_sensitivity.py` | `src/06_sensitivity.py` |
| `07_js.py` | `src/07_supplementary_tables.py` |
| `letter_combination_py3.py` | `src/letter_combination_py3.py` |
| `protein_aa_stat.py` | `src/protein_aa_stat.py` |
