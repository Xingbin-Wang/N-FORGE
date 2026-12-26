# Remaining open issues — RC2_FINAL_CANDIDATE

| ID | Issue | Class | Impact | Status |
|---|---|---|---|---|
| O1 | RF and CatBoost SHAP are verified against the archive, not recomputed | scope | their SHAP is defined on the archived OOF fold models; retraining would be a new analysis | BY DESIGN |
| O2 | Position-residue permutation column: provenance verified, permutations not re-executed | reproduction | column origin, budget and multiplicity recomputation confirmed to 5e-07; the 400 fits were not re-run | COLUMN_PROVENANCE_VERIFIED |
| O3 | 16 sequence groups (60 rows, 18.9%) straddle two selection blocks, 37 rows in `R2_Evolution` | inference | within-block exchangeability is approximate for those rows | DOCUMENTED |
| O4 | CI uses 1.96 (normal) while p uses t(dof) | inference | about 0.4% CI width difference; no decision changes | DOCUMENTED |
| O5 | Raw plate-level fluorescence readings are not archived with the analysis data | data | `Mean_FC` cannot be recomputed from raw wells; whether raw plate files still exist or can be shared is not confirmed, so availability must not be promised | AUTHOR TO CONFIRM |
| O6 | Cross-round batch comparability not established | inference | cross-round direction agreement is not replication | DOCUMENTED |
| O7 | Model artefacts publication | disclosure | no longer blocks release | OWNER DECISION 2026-12-25: frozen model files released with the Supplementary Code under `02_Model0/models/` and `03_N_ExRank/models/`; this package keeps `models/README.md` only |
| O8 | No Linux/WSL run; verification is Windows 11 only | portability | no cross-platform claim is made | DOCUMENTED — decided in the final integration: not performed |

Nothing in this list changes a reported number. O2 limits the *scope* of what was independently
re-executed; O1, O7 and O8 are scope decisions rather than gaps.

## O2 in detail

`position_residue.csv` (163 rows, 105 estimable) carries `perm_p` and `BH_FDR_q`. The audit
established:

- the key set (`design_position` × `residue`) is identical to the frozen table, no orphan rows;
- every estimable `perm_p` equals `k/401` within the 2.01e-04 bound imposed by six-decimal
  storage, consistent with a 400-permutation budget and the add-one estimator;
- an independent BH recomputation from `perm_p` alone, grouped within `design_position`,
  reproduces the stored `BH_FDR_q` with a maximum deviation of **5e-07**, i.e. six-decimal
  rounding;
- no row carries a q value without a `perm_p`.

That is a provenance and internal-consistency proof. It is **not** a re-execution: the
per-pair `k/401` pattern is consistent with the budget and the estimator, but a value pattern
alone cannot prove that every one of the 400 refits converged and produced a usable statistic.
The 58 non-estimable cells are explicit rather than zero-filled.

The earlier RC1 items are all closed:

- class motifs ported and reproduced (3418/3418);
- residue table restored to 163 rows with the real rule;
- eight pair tests ported (F and p exact);
- exact motif multiplicity completed to four views;
- three-model SHAP chain with input hashing and a replay gate (6360/6360, 1.11e-16);
- traceability extended to every retained module.
