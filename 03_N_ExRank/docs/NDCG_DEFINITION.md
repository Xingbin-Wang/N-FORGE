# NDCG definition (frozen)

## The rule

```
relevance  = clip(Mean_FC, 0, None)
k          = ceil(n * q)                      # q = 0.20 primary
NDCG@q     = sklearn.metrics.ndcg_score(relevance, score, k=k)
gain       = relevance           (LINEAR)
discount   = 1 / log2(rank + 1)
ties       = averaged over the tied block (ignore_ties=False, the default)
```

Three independent implementations in the project call the same scikit-learn function with the
same relevance: `s4_metrics.ndcg_at_q`, `unified_compute.ndcg_q`, and
`canonical_unified_eval.metric_row`. This package consolidates them into
`common.stats.ndcg_at_q`.

## Why "linear gain" needs saying out loud

scikit-learn's NDCG does **not** apply the information-retrieval convention `2**rel - 1`.
It uses the supplied relevance value directly as the gain. An earlier internal report
described the gain as exponential; that was wrong, and the size of the error is not small:

| gain convention | V3 Consensus, repeat 1, k = 64 |
|---|---|
| linear (`sklearn`) | **0.810087** |
| exponential `2**rel - 1` | 0.699491 |

A difference of 0.11 would contradict the reported value outright. This is why the
convention is stated in the module docstring, in `COMPUTATIONAL_METHODS_FACTS.md` and in
Methods.

## `clip(Mean_FC, 0)` versus `2**log2FC`

Mathematically identical whenever `Mean_FC > 0`, and all 318 observed values are strictly
positive (minimum 0.015617). The measured maximum deviation across the three rounds is
**2.78e-17**. There is no definitional conflict between the two spellings; the only real
difference between the historical scripts was the top-k rounding rule (see below).

## The three genuine sources of small differences

| Source | Magnitude | How it is handled |
|---|---|---|
| Tie averaging. The frozen V3 consensus has 218 distinct values over 318 rows, so ties are frequent. `ignore_ties=True` shifts the value by ~5e-05, an arbitrary stable sort by ~3e-04. | 1e-05 … 3e-04 | Keep the default (tie averaging). Documented, not "fixed". |
| `k`: historical `unified_eval.py` used `round(0.2n)` (V1 35, V2 53); the protocol uses `ceil` (36, 54, 64). | one sample at the boundary | `ceil` is canonical; the historical value is recorded in CHANGELOG C6. |
| CSV 1-ULP round-trip: pandas and the `csv` module can differ in the last bit, which flips a tie and changes NDCG through tie averaging. | up to 5.6e-04 on a 20-repeat mean | Recorded in the frozen verification table with a per-metric tolerance. |

## Asymmetry with HR / EF

HR and EF use a **deterministic** top-k rule: score descending, ties broken by construct ID
ascending (ED-4). NDCG does **not** use that rule; it uses tie averaging.

This asymmetry is deliberate and must be stated in Methods. Writing "all metrics break ties
by construct ID" would be false for NDCG.

## What not to write

- "exponential gain" or "`2**rel - 1`"
- "linear gain" implying a linear *discount* — the discount is logarithmic
- "NDCG@20% of the whole library" — it is computed inside the declared population
