# Remaining open issues

Ordered by what actually blocks progress. Items marked **pending scientific discussion** or
**owner confirmation** are deliberately *not* treated as code-release blockers: the methods
package is complete without them, and they belong to the manuscript stage.

---

## Blocking for code release

**None.**

All public tests pass, the demo runs end-to-end in a clean directory, and the internal
numerical regression reproduces every frozen value within a documented tolerance.

---

## Blocking for full reproducibility

### R-1. Round-2 sampled variant sets are not bit-reproducible
The archived optimiser's draw sequence depends on its internal attempt ordering. This package
reproduces the method (space, constraints, sampling regimes, percentile scope, selection rule)
but not the exact sampled set. Reproducing the exact set requires running the archived script.

*Impact*: no frozen statistic is affected — the Round-2 design decisions are verified against
the experimental record (`final_DNA == primary` for 90/90).
*Mitigation*: the archived script is preserved in the internal source archive.

### R-2. Historical software environment is only partially recorded
scikit-learn 1.8.0 is inferred from the frozen pickle metadata; the rest of the historical
stack is unrecorded. The package states what was verified rather than guessing.

*Impact*: frozen models load with an `InconsistentVersionWarning`. A prediction-parity value
was recorded in an earlier internal test run, but that record is not part of this acceptance
run and no numeric parity threshold is claimed here. No frozen number changes in this package.

### R-3. Family grouping only recognises the Evolution naming pattern
`H<digits>-<id>` → base `H<digits>`. Motif and De-novo families have no explicit identifier
family and rely on the peptide-similarity rule (Hamming <= 1) alone.

*Impact*: a Motif family whose members differ at 2+ positions would not be merged. The frozen
V3 group count (264) is reproduced exactly, so the historical behaviour matches.

---

## Pending scientific discussion (not code blockers)

### S-1. The three synonymous-control pairs — OUT OF SCOPE
Per the project owner's current decision, the A2/A2C, A3/A3C and A4/A4C paired constructs are
excluded from this manuscript: they are not traced, analysed, described in Methods, used as a
demonstration, or listed as a blocking/pending item. The historical files are retained
unchanged under the internal research-asset policy and left to a separate study. No data
extraction or statistics were performed on them for RC2.

### S-2. How to describe the two different codon searches
Round 2 and Round 3 implement stage 2 differently (search regime, percentile scope, feature
recomputation, constraints, selection rule). Writing them as one procedure would be inaccurate;
writing them as two procedures needs a sentence justifying the change.

### S-3. The nine repeated Round-1 measurements
177 constructs / 168 peptides: nine peptides were each measured twice. Whether those are
technical replicates, biological replicates, or repeated cloning runs is an experimental-record
question.

*Impact on code*: none. Rows are retained, and the grouped CV puts each pair in one group.

---

## Owner confirmation

### O-1. Composition of the 177 (163 designed + 14 natural references)
Confirmed by the owner and used in Result 2. The current Round-1 table has no column that
records the split, so the code derives a `is_natural_reference` flag heuristically and uses it
**only** for descriptive breakdowns. It never changes the training population (all 177 rows are
used).

If the manuscript quotes "163 + 14", the source should be the experimental design record, not
this flag.

### O-2. Whether the frozen model artefacts may be published — RESOLVED
A tree ensemble does not store training rows, but with n = 177 and 1000 trees a partial
memorisation argument is possible. **Owner decision (2026-12-25): the frozen V1/V2/V3 model
files are released with this package under `models/`** (`models/README.md` lists the files,
training n and provenance).

---

## Non-blocking historical limitations

### L-1. Non-nested internal evaluation
Hyper-parameters and the RF weight mode were selected on the same Round-1 observations used by
the internal evaluation, and V3's 318 rows include those 177. Optimistic bias is present; its
magnitude is unknown and is not estimated here. Internal metrics support "the framework retains
ranking utility at each data state", not "generalisation performance".

### L-2. Round-2 stage-2 explored a small fraction of large spaces
The 20 000 cap means a peptide with a 746 496-member synonymous space had ~2.7 % explored.
Round 3 explored 83.6 % overall. Methods must not describe both as "exhaustive optimisation".

### L-3. Two columns in the frozen package share the name `frozen_model_percentile`
Cycle-1 statistics use the final-DNA within-panel percentile; the phase-space figure uses the
stage-1 full-library percentile. Both are documented; the rename to
`stage1_library_percentile` is recommended for the figure column.

### L-4. `k` rounding differs between the historical evaluator and the protocol
`round` vs `ceil` at the top-q boundary. The canonical values are the `ceil` ones.

### L-5. Frozen repeat-level metrics reproduce to ~2e-6
Spearman/NDCG differ in the 6th decimal because the frozen OOF column has ties that a CSV
round-trip can flip; HR and EF (integer-driven) reproduce exactly. Tolerance is stated in the
regression script, not silently widened.

### L-6. 41 → 35 feature reduction: contents recovered, motivation owner-confirmed
The 41-feature Model-0 list is recovered from the Result 2 archive and cross-checked against
the external feature table; the six dropped fields and their constantness/collinearity are
data-verified (`docs/FEATURE_HISTORY_41D_TO_35D.md`). No standalone written decision record
for the removal was found, so the design motivation is labelled `OWNER_CONFIRMED`. Writing
needs only the final 35; this is background provenance.
