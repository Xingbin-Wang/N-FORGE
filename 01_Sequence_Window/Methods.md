# Corrected Computational Methods — Result 1

Every statement below was verified against the executable code and the frozen numerical
baseline (`Verified_Computational_Baseline/`). Values quoted are the recomputed values.
Where the historical manuscript description differed, the corrected wording is given and
the difference is listed in `audit/Methods_Revision_Diff.md`.

---

## 1. Proteome dataset retrieval and preprocessing

The reference proteome of *Komagataella phaffii* GS115 was obtained from NCBI RefSeq
(assembly **GCF_000027005.1**) as `genome_proteins.faa` containing **5,040 protein
sequences**. Sequences were read as upper-case single-letter strings; blank lines were
ignored.

Two analysis sets are distinguished:

- **Primary set (used for all reported positional statistics):** proteins with
  **length ≥ 50 aa AND every residue within P1–P50 belonging to the 20 standard amino
  acids**. This yields **N = 5,034**. Six proteins were excluded, all because their
  length is below 50 aa (45, 46, 49, 45, 49, 49 aa); no protein was excluded for a
  non-standard residue.
- **Sensitivity set (QC cross-check only):** every FASTA protein contributing a standard
  residue at the position in question (maximum N = 5,040). Frequencies from the two sets
  differ by at most 0.0004 (absolute frequency units); the fixed primary set is used.

No sequence de-duplication was applied (all 5,040 headers are unique, so the
header-keyed FASTA reader does not discard any record). No non-M filter was applied:
**P1 is methionine in 5,040/5,040 entries**, so such a filter would be inert. Non-standard
symbols are excluded from counting and never enter any denominator.

`P1` denotes the initiator methionine. `P2` is the first residue after Met; `P2–P10` are
the nine variable positions; `P1–P10` is the ten-residue operational window;
`P2–P5` is the tetrapeptide definition.

## 2. Early N-terminal frequency analysis

An early exploratory tabulation of positions 1–10 (sequences starting with M, ≥ 10 aa long,
ten standard N-terminal residues) was superseded by the primary-set composition analysis
below and is **not** part of this package. **It is not the source of the manuscript position
frequencies**, which come from the primary set above. The tetrapeptide scoring stage instead
uses the frozen historical position-frequency table shipped as
`data/historical_tetrapeptide_frequencies.csv` (see `data/data_provenance.md` for the
documented difference between that table and the 5,034-protein basis).

## 3. Position-specific amino-acid composition

For position *i* (i = 1…50) and amino acid *a*:

    f_i(a) = count_i(a) / N ,   N = 5,034 (fixed denominator)

Counts are taken over the primary set; every protein contributes exactly one residue at
each of P1–P50, so all positions share the same denominator. Percentages are
`100 × f_i(a)`.

## 4. Background amino-acid composition

The background is the observed composition of **all standard residues of the 5,034
primary-set proteins** (not all 5,040), i.e.

    f_bg(a) = C(a) / Σ_a' C(a') ,   Σ_a' C(a') = 2,399,064 residues

All 20 background frequencies are strictly positive. A uniform 1/20 background is not
used anywhere.

## 5. Log2 enrichment

    fold(i,a) = f_i(a) / f_bg(a)
    log2(i,a) = log2( fold(i,a) )        if f_i(a) > 0
              = NA                        if f_i(a) = 0

**No pseudocount is applied.** A zero-count cell is reported as `NA`; it is not 0 and not
−Inf. For the GS115 data there are **19 such cells, all at invariant P1**; **P2–P50
contains no zero-count cell**. The maximum absolute log2 enrichment within P2–P10 is
**1.843781**, inside the plotted colour range of ±1.9, so no clipping occurs. P1 is
excluded from enrichment reporting.

## 6. Tetrapeptide enumeration and scoring

All **20⁴ = 160,000** tetrapeptides (repeats allowed) were enumerated and scored with an
independence model:

    Score(a₁a₂a₃a₄) = f_P2(a₁) × f_P3(a₂) × f_P4(a₃) × f_P5(a₄)

The frequencies are the **historical hardcoded design table, expressed as percentages
(0–100) with two decimals**. The product is **rounded to two decimals before sorting**;
sorting is descending on the rounded score (stable sort for ties). This is *not* an
observed tetrapeptide count and *not* a probability (0–1) model: with percentage inputs
the score is ~10⁸ larger than the corresponding probability product.

Two scoring bases exist and must not be conflated:

| Basis | SSLS score | SSLS rank |
|---|---|---|
| Historical hardcoded table (percent, 2 dp) | **34,703.07** | 1 |
| Full-precision P2–P5 frequencies of the 5,034 primary set | **34,679.57** | 1 |

The historical table reproduces the **all-5,040** frequencies in 79/80 cells and the
5,034 primary set in 29/80; **one cell (P4-H = 2.04%) cannot be reproduced** (recomputed
2.00% / 2.01%). The historical value is preserved verbatim. SSLS = TP1 is rank 1 on both
bases; secondary ranks are also stable (SSLL 2, SSSS 3).

## 7. Positional total variation

    TV(i) = 0.5 × Σ_a | f_i(a) − f_bg(a) | ,   TV_percent(i) = 100 × TV(i)

P1 is excluded from all TV calculations and from the reported P2–P50 table.

Blocks and mean TV (arithmetic mean of the per-position TV percentages):

| Block | Positions | n | Mean TV (%) |
|---|---|---|---|
| 1 | **P2–P10** | 9 | **8.997234** |
| 2 | P11–P20 | 10 | **5.647985** |
| 3 | P21–P30 | 10 | **4.206888** |
| 4 | P31–P40 | 10 | **3.830448** |
| 5 | P41–P50 | 10 | **3.104248** |

The first block was historically **labelled** “P1–P10”; the computed range was always
P2–P10. All corrected outputs now use the P2–P10 label. Positions are not replicates and
are never used as *n* in any test.

## 8. Protein-level bootstrap

Uncertainty was estimated by resampling **whole proteins with replacement**:

- unit: protein; draws per iteration: *N* = 5,034 (same size as the primary set);
- iterations: **5,000**; generator: `numpy.random.default_rng` (PCG64);
- seed: **20260920** (primary), **20260921** (sensitivity analysis);
- each iteration recomputes the whole-proteome background, all P1–P50 position
  frequencies, per-position TV and the block mean TV;
- confidence interval: **95% percentile interval** (2.5th and 97.5th percentiles).

CIs are produced for **block mean TV** and for **predefined contrasts only**
(P2–P10 vs P11–P50; P2–P10 vs P11–P20; P2–P10 vs P11–P19). No per-position CI and no
block-vs-block pairwise significance stars are generated. A CI excluding zero indicates a
direction-consistent difference; a CI including zero is not proof of no difference.

Primary contrast: ΔTV(P2–P10 − P11–P50) = **0.047998** (4.80 percentage points),
95% CI **[0.040699, 0.050097]**.

## 9. Sensitivity analysis excluding P2

Repeating the bootstrap with P2 removed:

- mean TV(P3–P10) = **7.1239%**;
- ΔTV(P3–P10 − P11–P18) = **0.013262**, 95% CI excluding zero;
- ΔTV(P3–P10 − P11–P50) = **0.029267**, 95% CI excluding zero;
- ΔTV(P2–P10 − P3–P10) = **0.018731**, 95% CI excluding zero.

**Conclusion:** P2 is the largest single contributor, but P3–P10 retains a
direction-consistent proximal bias. The historical `residual_fraction` (0.2763) divides a
P3–P10-vs-P11–P18 numerator by a P2–P10-vs-P11–P50 denominator; because the reference
windows differ it is **not** a clean “fraction of bias retained” and is not used as a
paper claim.

## 10. Additional computational analyses

**Jensen–Shannon divergence** (computed in `06_sensitivity.py`, not in `07_js.py`):

    JSD(p‖q) = 0.5 · Σ_a p_a log₂(p_a/m_a) + 0.5 · Σ_a q_a log₂(q_a/m_a),  m = (p+q)/2

units: bits. It is a **supporting robustness check**, not independent biological
evidence. Spearman rank correlation between JSD and TV across P2–P50 is **0.9752**, and
both metrics rank P2 first.

**Supplementary tables S1–S6** are assembled by `07_supplementary_tables.py` (historical
file name `07_js.py` was misleading: that script never computed JS).

## 11. Software and reproducibility

Python 3.12.9; numpy 2.4.6; pandas 2.3.3; openpyxl 3.1.5. All paths are resolved with
`pathlib` from the package root; no absolute or user-specific paths are used. The pipeline
is executed by `python run_all.py`, which runs each stage with the same interpreter and run
directory, stops on the first failure, writes `run_config.json`, `run_log.txt`,
`software_versions.json`, `input_integrity.json` and `validation_report.json`, and
compares results with `expected_results/`.

Discrete results (counts, sequences, indices) are required to match exactly; floating
point comparisons use absolute tolerance 1e-6 (1e-9 for raw frequencies) and relative
tolerance 1e-9.
