# Reference tables

## pichia_codon_usage.xlsx — PUBLIC

Codon usage table for *Komagataella phaffii* (Pichia pastoris): 67 rows including blank
separators, 64 valid codons, columns `codon`, `aa`, `frequency_per_thousand`.

- sha256 `2c635131b45c...` (identical to all 30 historical copies found across the project)
- the 25th percentile over **all 64 codons including the three stops** is **7.6000**;
  the code asserts this and refuses a table that does not match
- stop codons are used only for the q25 threshold and are never part of the synonymous
  generation space

This is a published species-level reference table, not a study asset.

## position_frequency_SYNTHETIC_DEMO_ONLY.csv — PUBLIC-DEMO

A synthetic 20 x 9 residue-frequency table (positions 2–10) generated with a fixed seed for
the demonstration only. It is **not** the study's positional frequency table; that table is an
internal research asset.

The de-novo generator takes the table as an argument, so substituting the real one requires no
code change:

```python
from stages import s05_library as LIB
import pandas as pd
df = pd.read_csv("position_frequency.xlsx")
dist = {int(c): dict(zip(df["aa"], df[c])) for c in df.columns if c != "aa"}
seqs = LIB.denovo_library(dist, n_target=1000, temperature=1.0)
```
