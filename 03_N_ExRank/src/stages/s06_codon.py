# -*- coding: utf-8 -*-
"""Module 6 — standard DNA and the two-stage synonymous-codon search.

Research design (owner-confirmed, code-verified)
------------------------------------------------
Stage 1 encodes every amino-acid candidate with the highest-frequency codon, scores it
with the frozen model generation, and selects which peptides go forward.

Stage 2 takes the selected peptides and searches their synonymous codon space, scores
every explored DNA variant with the same frozen models, and picks one encoding per
peptide. **The two rounds implement stage 2 differently** — this is a real methodological
difference and is preserved rather than unified:

==========================  =====================================  =====================================
                            Round 2 (``codon_optimizer.py``)       Round 3 (``codon_optimize_80pct``)
==========================  =====================================  =====================================
search space                <= 20 000  -> full enumeration         <= 50 000 -> full enumeration
                            else 5 extreme sequences + 4-mode        else uniform sample of
                            adaptive sampling to 20 000             ``ceil(0.8 * space)``, cap 1.5 M
local neighbourhood         yes: single-codon swaps from the       no
                            top-50 seeds, <= 5 000 extra
synthesis constraint        homopolymer run <= 5                   none (only valid sense codons)
standard-DNA baseline       always retained                        always forced into the sample
feature cost                all 35 recomputed                      8 DNA features only; 27 peptide
                                                                   features copied from stage 1
percentile population       **within the peptide's own variants**   **global frozen reference**
selection                   within-peptide consensus, top-4 plus   global consensus, top-1 plus
                            the baseline                            low-disagreement alternative
==========================  =====================================  =====================================

Consequence for reading results: the absolute number is not comparable between the two
rounds. Round 2's top-1 typically sits near 0.9999 simply because it is the best of a few
thousand variants ranked against each other; Round 3's top-1 is expressed on the 0–1
scale of the whole 1.5 M universe.
"""
from __future__ import annotations

import hashlib
import itertools
import math
import random
import re
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

import config as CFG
from common import aa_tables as AA
from common import stats


# --------------------------------------------------------------------------- settings
@dataclass(frozen=True)
class Round2Settings:
    """Historical Round 2 constants (``DEFAULT_SETTINGS`` of codon_optimizer.py v4.0.0)."""
    max_candidates_per_peptide: int = 20000
    exhaustive_limit: int = 20000
    local_top_seeds: int = 50
    local_neighbor_limit: int = 5000
    homopolymer_max_run: int = CFG.HOMOPOLYMER_MAX
    random_seed: int = 20260713
    top_rows_saved_per_peptide: int = 50


@dataclass(frozen=True)
class Round3Settings:
    """Historical Round 3 constants (config.json of Round3_Codon_Optimization_80pct_V6)."""
    target_fraction: float = 0.80
    enumerate_all_if_total_le: int = 50000
    max_variants_per_peptide: int = 1500000
    top_variants_to_keep_per_peptide: int = 30
    robust_consensus_gap: float = 0.005
    random_seed: int = 20260903


# --------------------------------------------------------------------------- space
def codon_options(codon_frame: pd.DataFrame) -> Dict[str, List[Tuple[str, float]]]:
    """amino acid -> [(codon, frequency_per_thousand)] sorted by codon ascending."""
    sense = codon_frame[~codon_frame["aa"].isin(["Stop", "*"])]
    out: Dict[str, List[Tuple[str, float]]] = {}
    for aa, g in sense.groupby("aa"):
        pairs = [(str(r["codon"]), float(r["frequency_per_thousand"])) for _, r in g.iterrows()]
        out[str(aa)] = sorted(pairs, key=lambda x: x[0])
    missing = sorted(set(AA.AA) - set(out))
    if missing:
        raise AA.CodonTableError("codon table missing amino acids: %s" % missing)
    return out


def theoretical_space(peptide: str, options: Mapping[str, Sequence[Tuple[str, float]]]) -> Tuple[int, List[int]]:
    """Number of synonymous combinations and the per-position radix."""
    radices = [len(options[aa]) for aa in str(peptide)]
    return int(math.prod(radices)), radices


def decode_indices(indices: Sequence[int], peptide: str,
                   options: Mapping[str, Sequence[Tuple[str, float]]]) -> List[str]:
    """Mixed-radix decode of integer indices into 30 nt DNA strings."""
    pep = str(peptide)
    lists = [[c for c, _ in options[aa]] for aa in pep]
    radices = [len(x) for x in lists]
    out: List[str] = []
    for raw in indices:
        tmp = int(raw)
        digits = [0] * len(radices)
        for j in range(len(radices) - 1, -1, -1):
            digits[j] = tmp % radices[j]
            tmp //= radices[j]
        out.append("".join(lists[j][digits[j]] for j in range(len(radices))))
    return out


def highest_frequency_baseline(peptide: str,
                               options: Mapping[str, Sequence[Tuple[str, float]]]) -> str:
    """The standard DNA: highest-frequency codon per residue (M -> ATG)."""
    chosen = []
    for aa in str(peptide):
        codon, _ = sorted(options[aa], key=lambda x: (-x[1], x[0]))[0]
        chosen.append(codon)
    return "".join(chosen)


# --------------------------------------------------------------------------- constraints
def homopolymer_ok(dna: str, max_run: int = CFG.HOMOPOLYMER_MAX) -> bool:
    return not re.search(r"(A{%d,}|C{%d,}|G{%d,}|T{%d,})" % ((max_run + 1,) * 4), dna)


def constraint_ok(dna: str, peptide: str, max_run: Optional[int] = CFG.HOMOPOLYMER_MAX) -> Tuple[bool, str]:
    """Validate one synonymous DNA. ``max_run=None`` disables the homopolymer rule (Round 3)."""
    if len(dna) != 30:
        return False, "length != 30"
    if set(dna) - AA.VALID_DNA:
        return False, "illegal base"
    if dna[:3] != "ATG":
        return False, "does not start with ATG"
    try:
        translated = AA.translate(dna)
    except ValueError as exc:
        return False, str(exc)
    if translated != str(peptide):
        return False, "translation mismatch (%s)" % translated
    if max_run is not None and not homopolymer_ok(dna, max_run):
        return False, "homopolymer run > %d" % max_run
    return True, "ok"


# --------------------------------------------------------------------------- Round 2
def _stable_seed(global_seed: int, peptide: str) -> int:
    digest = hashlib.sha256(str(peptide).encode("ascii")).hexdigest()[:12]
    return (int(digest, 16) + int(global_seed)) % (2 ** 32 - 1)


def _extreme_sequences(peptide: str,
                       options: Mapping[str, Sequence[Tuple[str, float]]]) -> List[str]:
    """Five deliberately extreme encodings: highest / lowest freq, highest / lowest GC, alternating."""
    high, low, high_gc, low_gc, alternate = [], [], [], [], []
    for i, aa in enumerate(str(peptide)):
        opts = list(options[aa])
        high.append(sorted(opts, key=lambda x: (-x[1], x[0]))[0][0])
        low.append(sorted(opts, key=lambda x: (x[1], x[0]))[0][0])
        high_gc.append(sorted(opts, key=lambda x: (-(x[0].count("G") + x[0].count("C")), -x[1], x[0]))[0][0])
        low_gc.append(sorted(opts, key=lambda x: ((x[0].count("G") + x[0].count("C")), -x[1], x[0]))[0][0])
        ranked = sorted(opts, key=lambda x: (-x[1], x[0]))
        alternate.append(ranked[i % len(ranked)][0])
    return ["".join(x) for x in (high, low, high_gc, low_gc, alternate)]


def _sample_one(peptide: str, options: Mapping[str, Sequence[Tuple[str, float]]],
                baseline: str, rng: random.Random, mode: int) -> str:
    """One draw in the historical 4-mode cycle (frequency-weighted / uniform / mutate-from-baseline / anti-frequency)."""
    if mode == 0:
        parts = []
        for aa in str(peptide):
            opts = list(options[aa])
            parts.append(rng.choices([c for c, _ in opts], weights=[max(f, 1e-6) for _, f in opts], k=1)[0])
        return "".join(parts)
    if mode == 1:
        return "".join(rng.choice([c for c, _ in options[aa]]) for aa in str(peptide))
    if mode == 2:
        codons = [baseline[i:i + 3] for i in range(0, 30, 3)]
        mutable = [i for i, aa in enumerate(str(peptide)) if len(options[aa]) > 1]
        if mutable:
            k = rng.randint(1, min(5, len(mutable)))
            for pos in rng.sample(mutable, k=k):
                alts = [c for c, _ in options[str(peptide)[pos]] if c != codons[pos]]
                if alts:
                    codons[pos] = rng.choice(alts)
        return "".join(codons)
    parts = []
    for aa in str(peptide):
        opts = list(options[aa])
        max_f = max(f for _, f in opts)
        parts.append(rng.choices([c for c, _ in opts],
                                 weights=[max(max_f - f + 0.1, 0.1) for _, f in opts], k=1)[0])
    return "".join(parts)


def generate_round2_candidates(peptide: str,
                               options: Mapping[str, Sequence[Tuple[str, float]]],
                               settings: Round2Settings = Round2Settings()) -> Tuple[List[str], dict]:
    """Initial candidate set for Round 2 (before the local-neighbour expansion).

    Two regimes, exactly as historically:

    * ``total <= exhaustive_limit`` -> enumerate every synonymous combination and drop the
      ones that violate the synthesis constraints;
    * otherwise -> the five extreme encodings plus adaptive sampling from the four-mode
      cycle until ``max_candidates_per_peptide`` distinct valid sequences exist or the
      attempt budget (100x the target) is exhausted.

    The highest-frequency baseline is **always** added, even if it violates the
    homopolymer rule, because it is the reference point for every comparison.
    """
    pep = str(peptide)
    total, _ = theoretical_space(pep, options)
    baseline = highest_frequency_baseline(pep, options)
    rejected = 0
    cands: set = set()

    if total <= settings.exhaustive_limit:
        mode = "full_enumeration"
        lists = [[c for c, _ in options[aa]] for aa in pep]
        for combo in itertools.product(*lists):
            dna = "".join(combo)
            ok, _ = constraint_ok(dna, pep, settings.homopolymer_max_run)
            if ok:
                cands.add(dna)
            else:
                rejected += 1
    else:
        mode = "adaptive_sampling"
        for dna in _extreme_sequences(pep, options):
            ok, _ = constraint_ok(dna, pep, settings.homopolymer_max_run)
            if ok:
                cands.add(dna)
            else:
                rejected += 1
        rng = random.Random(_stable_seed(settings.random_seed, pep))
        attempts, max_attempts = 0, settings.max_candidates_per_peptide * 100
        while len(cands) < settings.max_candidates_per_peptide and attempts < max_attempts:
            dna = _sample_one(pep, options, baseline, rng, attempts % 4)
            ok, _ = constraint_ok(dna, pep, settings.homopolymer_max_run)
            if ok:
                cands.add(dna)
            else:
                rejected += 1
            attempts += 1

    cands.add(baseline)
    info = {
        "peptide": pep,
        "theoretical_space": total,
        "generation_mode": mode,
        "n_initial_valid": len(cands),
        "n_rejected_by_constraints": rejected,
        "baseline": baseline,
    }
    return sorted(cands), info


def generate_round2_neighbours(peptide: str,
                               seeds: Sequence[str],
                               options: Mapping[str, Sequence[Tuple[str, float]]],
                               existing: Iterable[str],
                               settings: Round2Settings = Round2Settings()) -> List[str]:
    """Single-codon substitutions around the best seeds (the Round 2 local expansion).

    This is why 20 000 is *not* a hard ceiling on the number of candidates that are
    finally ranked: up to 5 000 further sequences can be appended after the initial set.
    """
    pep = str(peptide)
    seen = set(existing)
    out: List[str] = []
    for seed in list(seeds)[: settings.local_top_seeds]:
        codons = [seed[i:i + 3] for i in range(0, 30, 3)]
        for pos, aa in enumerate(pep):
            for alt, _f in options[aa]:
                if alt == codons[pos]:
                    continue
                new = codons.copy()
                new[pos] = alt
                dna = "".join(new)
                if dna in seen:
                    continue
                ok, _ = constraint_ok(dna, pep, settings.homopolymer_max_run)
                if ok:
                    seen.add(dna)
                    out.append(dna)
                    if len(out) >= settings.local_neighbor_limit:
                        return out
    return out


# --------------------------------------------------------------------------- Round 3
def round3_target(total: int, settings: Round3Settings = Round3Settings()) -> int:
    """Number of variants to evaluate: full space if small, else ``ceil(0.8 * total)``, capped."""
    if total <= settings.enumerate_all_if_total_le:
        return total
    return min(int(math.ceil(settings.target_fraction * total)), settings.max_variants_per_peptide)


def generate_round3_candidates(peptide: str,
                               options: Mapping[str, Sequence[Tuple[str, float]]],
                               settings: Round3Settings = Round3Settings(),
                               candidate_id: str = "") -> Tuple[List[str], dict]:
    """Uniform sample of the synonymous space, standard DNA forced in.

    Unlike Round 2 there is **no local neighbourhood** and **no homopolymer constraint**;
    the target is 80 % of the whole space (capped at 1.5 M per peptide). The RNG seed is
    derived from the candidate ID, so a peptide always receives the same sample.
    """
    pep = str(peptide)
    total, radices = theoretical_space(pep, options)
    target = round3_target(total, settings)
    baseline = highest_frequency_baseline(pep, options)

    label = candidate_id or pep
    seed = (settings.random_seed + int(hashlib.sha256(label.encode("utf-8")).hexdigest()[:8], 16)) % (2 ** 32 - 1)
    rng = np.random.default_rng(seed)

    if target >= total:
        idx = np.arange(total, dtype=np.int64)
        mode = "full_enumeration"
    else:
        idx = rng.choice(total, size=target, replace=False).astype(np.int64)
        mode = "uniform_sampling"
        base_idx = _dna_to_index(baseline, pep, options)
        if base_idx is not None and not np.any(idx == base_idx):
            idx[0] = base_idx
        idx.sort()

    seqs = decode_indices(idx.tolist(), pep, options)
    kept = []
    for dna in seqs:
        ok, _ = constraint_ok(dna, pep, None)     # no homopolymer rule in Round 3
        if ok:
            kept.append(dna)
    if baseline not in kept:
        kept.append(baseline)

    info = {
        "peptide": pep,
        "candidate_id": label,
        "theoretical_space": total,
        "codon_radices": "x".join(str(r) for r in radices),
        "target_variants": target,
        "n_valid_after_constraints": len(kept),
        "coverage": (len(kept) / total) if total else 0.0,
        "generation_mode": mode,
        "baseline": baseline,
        "seed": seed,
    }
    return kept, info


def _dna_to_index(dna: str, peptide: str,
                  options: Mapping[str, Sequence[Tuple[str, float]]]) -> Optional[int]:
    idx = 0
    for j, aa in enumerate(str(peptide)):
        opts = [c for c, _ in options[aa]]
        codon = dna[3 * j:3 * j + 3]
        if codon not in opts:
            return None
        idx = idx * len(opts) + opts.index(codon)
    return idx


# --------------------------------------------------------------------------- selection
def select_round2(scored: pd.DataFrame, top_n: int = 4) -> dict:
    """Round 2 rule: keep the top-N *constraint-passing* variants, plus the baseline row.

    The primary is rank 1 by consensus. Ties are broken by (consensus desc, minimum
    percentile desc, percentile SD asc, CatBoost prediction desc, DNA asc) — the frozen
    order. ``scored`` must already contain ``Consensus``, the three percentile columns
    and a ``constraint_pass`` flag.
    """
    eligible = scored[scored["constraint_pass"]].copy()
    eligible = eligible.sort_values(
        ["Consensus", "pct_min", "rank_disagreement_sd", "pred_CatBoost_log2FC", "dna"],
        ascending=[False, False, True, False, True])
    chosen = eligible.head(top_n)
    baseline = scored[scored["is_baseline"]]
    return {
        "primary_dna": str(chosen.iloc[0]["dna"]),
        "primary_consensus": float(chosen.iloc[0]["Consensus"]),
        "alternatives": [str(x) for x in chosen.iloc[1:]["dna"]],
        "baseline_dna": str(baseline.iloc[0]["dna"]) if len(baseline) else None,
        "baseline_consensus": float(baseline.iloc[0]["Consensus"]) if len(baseline) else None,
        "n_eligible": int(len(eligible)),
        "primary_equals_baseline": bool(len(baseline) and str(chosen.iloc[0]["dna"]) == str(baseline.iloc[0]["dna"])),
    }


def select_round3(scored: pd.DataFrame, keep_n: int = 30,
                  gap: float = 0.005) -> dict:
    """Round 3 rule: global-consensus top-1 plus a low-disagreement alternative.

    The alternative is searched **only inside the retained top-``keep_n``** and must be
    within ``gap`` of the best consensus. ``ROBUST_ALTERNATIVE`` is a code label for
    "least model disagreement inside the near-optimal window"; it does not assert
    experimentally demonstrated robustness, and the top model score is only the best
    *explored* candidate — never a global or theoretical optimum.
    """
    ranked = scored.sort_values(["Consensus", "rank_disagreement_sd"],
                                ascending=[False, True]).reset_index(drop=True)
    best = ranked.iloc[0]
    window = ranked.head(keep_n)
    window = window[window["Consensus"] >= float(best["Consensus"]) - float(gap)]
    alt = window.sort_values(["rank_disagreement_sd", "Consensus"],
                             ascending=[True, False]).iloc[0]
    return {
        "primary_dna": str(best["dna"]),
        "primary_consensus": float(best["Consensus"]),
        "primary_disagreement": float(best["rank_disagreement_sd"]),
        "alternative_dna": str(alt["dna"]),
        "alternative_consensus": float(alt["Consensus"]),
        "alternative_disagreement": float(alt["rank_disagreement_sd"]),
        "alternative_equals_primary": bool(str(alt["dna"]) == str(best["dna"])),
        "primary_is_baseline": bool(best.get("is_baseline", False)),
        "n_ranked": int(len(ranked)),
    }
