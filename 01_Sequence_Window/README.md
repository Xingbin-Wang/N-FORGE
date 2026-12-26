# 01 · Sequence Window — N-terminal decapeptide design window (Result 1)

Computational code for establishing the standardized N-terminal decapeptide design window in
*Komagataella phaffii* GS115: proteome quality control, position-specific amino-acid
composition, positional enrichment, total variation distance (TV), protein-level bootstrap,
P2-exclusion sensitivity, and ranking of all 20⁴ tetrapeptides.

Correspondence: Results 2.1 · Methods 4.4–4.6 · Figure 1 · Supplementary Fig. S1 ·
Supplementary Table S3.

## Code modules

| Code ID | Module | Script | Output |
|---|---|---|---|
| 01_01 | Proteome_QC | `src/01_load_and_qc.py` | `proteome_qc.json` (5,040 → 5,034 primary set) |
| 01_02 | Amino_Acid_Frequency | `src/02_frequency.py` | `background_frequencies.csv` |
| 01_03 | Positional_Enrichment | `src/03_enrichment.py` | log₂ enrichment (P2–P50) |
| 01_04 | Total_Variation_Distance | `src/04_tv_distance.py` | `positional_TV.csv`, `TV_block_means.csv` |
| 01_05 | Bootstrap_Analysis | `src/05_bootstrap.py` | `bootstrap_contrasts.csv` |
| 01_06 | Sensitivity_Analysis | `src/06_sensitivity.py` | `sensitivity.json` |
| 01_07 | Tetrapeptide_Scoring | `src/letter_combination_py3.py` | `tetrapeptide_key.json` (160,000 peptides, ranked) |

Supplementary tables are assembled by `src/07_supplementary_tables.py` (stage 07, inside
01_04/01_05/01_06 flow; not a separate Code ID). `src/config.py` and `src/00_common.py` are
shared configuration/helpers.

## Run

```bash
python -m pip install -r requirements.txt
python run_all.py                    # full pipeline, 5,000 bootstrap iterations (paper value)
python run_all.py --core-only        # QC → frequency → enrichment → TV only
python run_all.py --bootstrap 200    # fast check, NOT the paper value
python tests/run_tests.py            # 20 tests
```

An existing non-empty output directory is refused; every run writes to a fresh
`outputs/run_<timestamp>/`.

Optional environment overrides: `RESULT1_RUN_DIR`, `RESULT1_INPUT`, `RESULT1_N_BOOT`,
`RESULT1_SEED` (default 20260920), `RESULT1_SEED_SENS` (default 20260921).

## Inputs and dependencies

- `data/genome_proteins.faa` — 5,040 *K. phaffii* GS115 proteins (RefSeq GCF_000027005.1),
  public reference proteome; SHA-256 in `data/data_provenance.md`.
- `data/historical_tetrapeptide_frequencies.csv` — frozen P2–P5 position-frequency table used
  by the historical tetrapeptide scoring program.
- Python ≥ 3.10, numpy, pandas, openpyxl. No external binary required.

## Validation status (carried over, not re-run here)

Previous acceptance run: 20/20 tests, regression against `expected_results/` 93/93, full
5,000-iteration run on the 5,034-protein proteome. Frozen anchors: TV P2 / P50 =
23.982167% / 2.819600%; block means 8.997234 / 5.647985 / 4.206888 / 3.830448 / 3.104248%;
160,000 unique tetrapeptides; SSLS rank 1 under both frequency bases.

## Known limitations

- The historical tetrapeptide frequency table reproduces the all-5,040-protein basis, not the
  5,034-protein primary set (one cell differs, P4-H); it is kept verbatim. Both bases rank
  SSLS first. See `data/data_provenance.md`.
- Experimental fluorescence normalization (RFU/OD₆₀₀ → relative fluorescence) was performed in
  the laboratory workbook and is not part of this package.
- Only Windows 11 was executed previously; the code uses `pathlib` only, no absolute paths.
- `CHANGELOG.md` and `Methods.md` are carried over from the original package; the early
  exploratory N-terminal tabulation script is not distributed and is no longer referenced.

## License

The code in this directory is released under the MIT License (Copyright (c) 2026 Xingbin
Wang); see the repository root `LICENSE`.
