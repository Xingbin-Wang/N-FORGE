# Data interface

`RESULT4_DATA_ROOT` must contain these six files (protected; not shipped):

| file | rows | content | sensitivity |
|---|---|---|---|
| `Round1_final_measured.csv` | 177 | construct_id, round, peptide, DNA, Mean_FC, log2FC, Strong, design_type_or_library | HIGH — real sequences |
| `Round2_final_measured.csv` | 90 | same | HIGH |
| `Round3_final_51_measured.csv` | 51 | same | HIGH |
| `V3_FEATURE_MATRIX_318.csv` | 318 | 35 canonical features, **no identifier column** | MEDIUM — high-dimensional, may permit reconstruction |
| `GROUP_ASSIGNMENTS_318.csv` | 318 | construct_id, group_id | MEDIUM |
| `V3_MASTER_TABLE_318.csv` | 318 | row order + peptide + DNA + Mean_FC + log2FC | HIGH |

Required columns for the round tables: `construct_id, round, peptide, DNA, Mean_FC, log2FC,
Strong, design_type_or_library`. The loader renames `peptide→peptide_10aa` and `DNA→mRNA_30nt`.

The feature matrix is positionally aligned; the loader asserts row-count equality and
row-level agreement of peptide / DNA / Mean_FC against the master. If you reorder the master,
the alignment breaks by design rather than silently.

`demo/data/` contains a synthetic substitute with the same schema (120 rows, random sequences,
simulated phenotype). It exists only so that `--mode demo` can run without research data.
