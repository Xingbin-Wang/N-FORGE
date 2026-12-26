# Methods — Result 3

Computational methods for the iterative N-terminal decapeptide screening study. Historical
practice and later normalisation are stated separately wherever they differ. Every rule below
has a code location; see `METHODS_TO_CODE_MAPPING.csv`.

---

## 1. Scope and statistical unit

The unit of analysis is the **experimental construct**. Round 1 contributes 177 constructs
(163 designed + 14 natural N-terminal references), Round 2 adds 90, Round 3 adds 51 measured
constructs (from 53 designed; two failed construction). The three accumulated states are
therefore n = 177 (V1), 267 (V2) and 318 (V3).

Round 1's 177 constructs correspond to 168 unique peptides and 168 unique DNA molecules: nine
peptides were each measured twice. Those pairs are retained as separate rows and share a
group in cross-validation.

The fluorescence normalisation that yields `Mean_FC` is part of the experimental protocol and
is not reproduced by this code.

## 2. Outcome and supervision

`log2FC = log2(Mean_FC)` with no offset or clipping; all observed values are strictly positive.
Two related labels are used, and their roles must not be conflated. The **binary `Strong`
label** (`Mean_FC > 1.90`, strict) is an evaluation label: it defines the HR and EF metrics.
The **four-tier phenotype class** (Low / Neutral / Moderate / Strong, cut points listed below)
is a different label used to construct the XGBRanker's pairwise training examples. `Strong`
is therefore also the top tier of that four-tier class, but the pairwise supervision is not
the same object as the binary evaluation label.

The three learners use three different supervision signals:

| Learner | Target | Weighting / pairing |
|---|---|---|
| Random forest | continuous `log2FC` | none (production weight mode `Weight_NoWeight`) |
| CatBoost | continuous `log2FC` | sample weight `clip(2**log2FC, 0.5, 3.0)`, computed from the training fold |
| XGBRanker | pairwise preference | 3000 quota-sampled pairs over four phenotype bins, `rank:pairwise` |

Phenotype bins for pairing use FC cut points 0.80 / 1.35 / 1.90 (applied on the log2 scale),
giving Low / Neutral / Moderate / Strong. Pair quotas are Strong>Low 1200, Strong>Neutral 900,
Strong>Moderate 450, Moderate>Low 300, Neutral>Low 150. Each pair forms one query group with
labels 1 (higher bin) and 0 (lower bin).

An earlier RF selection stage compared four weight modes on n = 177; the mode that was frozen
into the production artefact is `Weight_NoWeight`. Only CatBoost carries continuous weights.
The consensus fusion weights (below) are a third, unrelated quantity.

## 3. Features

Thirty-five features (33 handcrafted + 2 RNA-structure) are computed per construct.

**Peptide-derived (27).** `M_cleavage = 1[p₂ ∈ {G,A,S,T,P,C}]`. Positional descriptors for
residues **2, 3 and 4** — ordinal physicochemical category (1 positive, 2 negative,
3 hydrophobic, 4 polar, 5 special), formal charge (K/R +1, D/E −1, else 0), Kyte–Doolittle
hydropathy, and a binary polarity flag — four descriptors × three positions. Segment summaries
(total charge, mean hydropathy, polar fraction) for residues 5–7, 8–10 and the whole peptide.
Four motif indicators: KR-rich (≥3 K/R), DE-rich (≥3 D/E), a `KxxD` pattern, and P-rich (≥2 P).
One hydrophobicity-run indicator: any four consecutive residues inside {A,F,I,L,M,V,W}.

**Nucleotide-derived (8).** `GC_15`, `GC_30`; `MFE_15nt` and `MFE_30nt` from RNAfold
(`--noPS`, sequence on stdin; the 15-nt prefix and the full 30 nt); and four codon-usage
summaries over the ten codons — mean frequency, minimum frequency, fraction of codons below the
25th percentile of the Pichia table (strict `<`, threshold 7.6 computed over all 64 codons
including stops), and the population standard deviation of the frequencies.

The 35 fields are the raw model inputs; nothing is one-hot encoded. Class imbalance is handled
by the ranker's pair construction, not by resampling the regression learners.

## 4. Candidate generation

Three complementary libraries are generated under a common design space: exactly ten residues,
initiator M, and at most one internal P/C/W/M, with set-based de-duplication.

- **Evolution** — 1–5 substitutions at positions 2–10, sites sampled without replacement with
  position weights, each chosen site changing residue identity.
- **Motif** — recombination of short blocks taken from measured peptides.
- **De novo** — position-wise sampling from tempered empirical residue frequencies at
  positions 2–10.

Stage-1 scoring applies the frozen model generation to every candidate and converts each model
output to a percentile inside a declared ranking scope. Filtering combines per-model top-fraction
sets, an out-of-distribution annotation over the feature space, Hamming-distance novelty against
the previously measured peptides, and clustering performed **without** predictions or ranks.
A diversity-aware shortlist is produced, and the final selection among the shortlist is made by
a human reviewer. This code produces the review sheet; it does not automate the decision.

## 5. Standard DNA and the two synonymous-codon searches

Every peptide is first encoded with the highest-frequency codon of each residue
(tie-break: frequency descending, then codon ascending). Because M has a single codon, each
standard sequence begins with ATG.

A second stage then searches the synonymous space of the selected peptides and chooses one
encoding per peptide. **The two experimental rounds implement this search differently, and the
difference is retained.**

| | Round 2 | Round 3 |
|---|---|---|
| Enumeration | full if the space ≤ 20 000 | full if the space ≤ 50 000 |
| Sampling | five extreme encodings + 4-mode adaptive sampling to 20 000 | uniform `min(ceil(0.80·space), 1 500 000)` |
| Neighbourhood | single-codon swaps from the top-50 seeds, ≤ 5 000 | none |
| Constraints | length, ATG, no stop, translation identity, homopolymer run ≤ 5 | length, ATG, no stop, translation identity |
| Baseline | always retained | forced into the sample |
| Features recomputed | all 35 | 8 DNA features only; 27 peptide features copied |
| Percentile scope | the peptide's own variant set | global, against the frozen 1.5 M reference |
| Selection | top-4 constraint-passing variants + baseline; primary = rank 1 | top-1 by global consensus + low-disagreement alternative within 0.005 of the best, searched among the retained top-30 |

Consequences that must be respected when reading the numbers: the two rounds' codon-stage scores
are not on the same scale; the Round-2 cap means large spaces were only partly explored
(a 746 496-member space had ~2.7 % evaluated), whereas Round 3 evaluated 83.6 % of its total
space; and "highest model score" means the best **explored** candidate, not a global or
theoretical optimum.

## 6. Consensus ranking

The three learners produce incompatible scales — two predicted log2FC values and one unbounded
ranking score — so they are fused only after percentile conversion:

```
pct_x     = average-rank percentile of model x inside the declared scope
Consensus = (pct_RF + pct_CatBoost + pct_XGBRanker) / 3
```

The weights are equal and were never optimised. Ties receive average ranks. Consensus lies in
[0, 1] and is a **relative priority**, not a fluorescence value and not a predicted log2FC.

Three scopes are used and are never mixed: within-batch (a peptide's synonymous variants, and
one prospective sensitivity column), within-library (candidate selection), and global against a
frozen reference distribution (the Round-3 codon search).

## 7. Internal evaluation

Repeated sequence-aware grouped cross-validation: `StratifiedGroupKFold`, five folds, twenty
repeats, stratified on the four-tier phenotype class, with per-repeat seed
`30042 + 97·(repeat + 1)` and per-fold model seed `seed + fold`.

Groups are the connected components of three relations: identical peptide, shared Evolution
parent base (`H84-*` → `H84`), and Hamming distance ≤ 1 between ten-residue peptides. On the
318-construct table this yields 264 groups, reproduced exactly.

All preprocessing, sample weights and pair construction are fitted inside the training fold.
XGB and consensus percentiles are computed by pooling each repeat's out-of-fold predictions
before ranking. Metrics are therefore computed on one complete out-of-fold population per
repeat and then summarised across the twenty repeats — folds are never scored separately and
averaged.

Metrics at budget q, with `k = ceil(n·q)` and primary q = 0.20:

- **Spearman ρ** between the score and `log2FC`.
- **NDCG@q** with relevance `clip(Mean_FC, 0)`, **linear gain**, logarithmic position discount,
  and scikit-learn's tie averaging.
- **HR@q** = fraction of Strong among the top k, with ties broken by construct ID ascending.
- **EF@q** = HR@q divided by the Strong prevalence of the same population.

EF is prevalence-dependent and is therefore never used to compare populations with different
Strong rates. The 2.5–97.5 % range across repeats is a repeat-distribution interval, not an
iid confidence interval.

The evaluation is **not nested**: hyper-parameters and the RF weight mode were selected on the
same Round-1 observations that are scored, and the V3 population includes them. Internal values
support "the framework retains ranking utility at each accumulated-data state"; they do not
support a comparison between generations, whose training populations, phenotype distributions
and Strong prevalences all differ.

## 8. Prospective evaluation

Two cycles are evaluated with the frozen model of their generation:

- Cycle 1: frozen V1 scored the Round-2 batch (n = 90).
- Cycle 2: frozen V2 scored the Round-3 batch (n = 51 measured).

V3 has no subsequent independent batch, so no prospective value exists and none is reported.

Cycle 1's primary score is the frozen V1 consensus on the **final synthesised DNA**, expressed
as a within-panel average-rank percentile; Cycle 2 uses the **stage-1** global percentile on the
standard DNA. The two bases differ and are documented rather than harmonised. A sensitivity
analysis of Cycle 1 on the standard-DNA full-library percentile is reported alongside.

Uncertainty uses 10 000 bootstrap resamples and 10 000 permutations with the +1 correction;
Spearman uses a two-sided null, EF a one-sided enrichment null. The two cycles are **parallel**
prospective evaluations, not a head-to-head comparison, because their candidate sources,
preselection intensity and selection objectives differ; no difference test is produced.

The scientific status is a time-out-of-sample evaluation on the selected experimental panel.
It is not an unbiased estimate over the unexplored sequence space, because the panel was chosen
with the help of the same model and, in Round 3, further filtered by diversity-aware review.

## 9. Software

Python 3.12; scikit-learn 1.9.0 (models were fitted under 1.8.0, recorded in the frozen pickle
metadata); CatBoost 1.2.10; XGBoost 3.4.1; ViennaRNA 2.7.2 for RNAfold. Random forest,
gradient boosting and ranking are used as implemented by their libraries; no custom loss is
defined. Code: `03_N_ExRank/` of the N-FORGE Supplementary Code v1.0.
