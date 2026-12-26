# Data dictionary — construct-level analysis table

One row per experimentally measured construct (n = 318 in the study; the demo generator writes
a smaller synthetic table with the same schema).

| column | type | description |
|---|---|---|
| `construct_id` | string | construct identifier, unique |
| `round` | string | `Round1` / `Round2` / `Round3` |
| `design_type` | string | Round 1 stratum, or the Round 2/3 library name |
| `selection_block_fine` | string | 12-level selection block (derived, see below) |
| `seq_aware_group` | int | sequence-aware group id (264 groups) |
| `peptide_10aa` | string | 10 residues, M1 + P2–P10 |
| `mRNA_30nt` | string | 30-nt coding DNA of the N-terminal window |
| `Mean_FC` | float | mean fluorescence/OD relative to the plate-matched WT GFP control |
| `log2FC` | float | log2(`Mean_FC`); the modelled outcome |
| `Strong` | bool | `Mean_FC > 1.90` |
| `Category` | string | phenotype tier used for CV stratification |
| features 1–35 | float/int | canonical descriptors, see `FEATURE_DEFINITIONS.md` |
| `local_*`, `p24_*`, `p57_*`, `p810_*` | int | the 13 pre-specified local descriptors |

## Selection blocks (12)

`R1_H` 121 · `R1_L` 16 · `R1_M` 14 · `R1_G` 14 · `R1_DIY` 12 · `R2_Evolution` 40 ·
`R2_Motif` 35 · `R2_De novo` 15 · `R3_HC_EXPLOIT` 33 · `R3_AMBIGUOUS_EXPLORATION` 7 ·
`R3_BRIDGE_EXPLORATION` 5 · `R3_NOVEL_GENERALIZATION` 6

Derived as: Round 1 → `R1_DIY` when the identifier starts with `DIY`, otherwise `R1_{H,L,M,G}`;
Round 2/3 → `R{n}_{design_type}`.

## Counts that must not be conflated

| quantity | value |
|---|---:|
| measured constructs (row count, statistical unit) | 318 |
| by round | 177 / 90 / 51 |
| distinct peptides | 306 |
| distinct coding DNA sequences | 309 |
| sequence-aware groups (clustering unit) | 264 |
| selection blocks (fixed-effect dimension) | 12 |
| `Strong` constructs | 74 |

## Populations that differ by analysis

| analysis | n | reason |
|---|---|---|
| association model | per-feature `n_model` | four-criterion informative-block filter |
| position omnibus | **313** | blocks need ≥2 residues and ≥6 rows; `R3_BRIDGE_EXPLORATION` (5 rows) excluded |
| residue contrasts | 318 (cells with <3 treated / <5 control recorded as NON_ESTIMABLE) | reported, not dropped |
| motif scans | 318 | binary presence over P2–P10 |

## Phenotype definition

`Mean_FC` is the mean over biological replicates of construct fluorescence divided by OD,
normalised to the plate-matched wild-type GFP control from the same batch. `log2FC` is its
base-2 logarithm. This is a **reporter phenotype**: it is not a measurement of intracellular
protein abundance and is never described as one.
