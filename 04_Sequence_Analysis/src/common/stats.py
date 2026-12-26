# -*- coding: utf-8 -*-
"""Canonical Result 4 statistical core.

Every rule here was verified against the archived implementation that produced the
frozen outputs (see docs/COMPUTATIONAL_METHODS_FACTS.md). Nothing is a redesign.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as st

MIN_INFORMATIVE_BLOCKS = 2
MIN_SUPPORT_PER_BLOCK = 4
MIN_MINORITY_PER_BLOCK = 2
MIN_WITHIN_SD_FRAC = 0.02
LEVERAGE_SHARE = 0.80
Z95 = 1.96


def bh_fdr(p):
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    if len(pv) == 0:
        return out
    order = np.argsort(pv)
    q = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    tmp = np.empty(len(pv))
    tmp[order] = np.clip(q, 0, 1)
    out[ok] = tmp
    return out


def t_pvalue(beta, se, dof):
    if not np.isfinite(beta) or not np.isfinite(se) or se <= 0:
        return float("nan")
    return float(2 * st.t.sf(abs(beta / se), max(int(dof), 1)))


def informative_blocks(df, feat, block):
    """Four inclusion criteria. The 80% share is NOT one of them (leverage only)."""
    v = pd.to_numeric(df[feat], errors="coerce")
    pooled = float(v.std(ddof=1))
    floor = MIN_WITHIN_SD_FRAC * pooled if np.isfinite(pooled) and pooled > 0 else 0.0
    info, dead = [], []
    for b, idx in df.groupby(block).groups.items():
        sub = v.loc[idx]
        nu = int(sub.nunique())
        if nu <= 1 or len(sub) < MIN_SUPPORT_PER_BLOCK:
            dead.append(b)
            continue
        sd = float(sub.std(ddof=1))
        if not np.isfinite(sd) or sd < floor:
            dead.append(b)
            continue
        vc = sub.value_counts()
        if int((vc >= MIN_MINORITY_PER_BLOCK).sum()) >= 2 or nu >= 3:
            info.append(b)
        else:
            dead.append(b)
    return info, dead, floor


def fit_block_adjusted(df, feat, outcome="log2FC", block="selection_block_fine",
                       cluster="seq_aware_group", outcome_col=None):
    """log2FC ~ feature + C(block) on informative blocks, CR1 (HC3 fallback).

    `outcome_col` lets the permutation loop pass a pre-permuted column; without it
    the function would rebuild the outcome from the original column and silently
    discard the permutation (a defect found and fixed during this build).
    """
    d = df.copy()
    d["_x"] = pd.to_numeric(d[feat], errors="coerce")
    d["_y"] = pd.to_numeric(d[outcome_col] if outcome_col else d[outcome], errors="coerce")
    d = d[d["_x"].notna() & d["_y"].notna()]
    res = dict(estimable=False, beta=np.nan, se=np.nan, dof=0, se_type="",
               n_total=len(df), n_model=0, blocks_informative=0, blocks_excluded=0,
               n_clusters=0, dominant_block_share=np.nan, leverage_suspected=False,
               rank_deficient=False, note="")
    info, dead, _ = informative_blocks(d, "_x", block)
    res["blocks_informative"] = len(info)
    res["blocks_excluded"] = len(dead)
    if len(info) < MIN_INFORMATIVE_BLOCKS:
        res["note"] = "informative_blocks<2"
        return res
    sub = d[d[block].isin(info)]
    res["n_model"] = len(sub)
    if len(sub) < 20:
        res["note"] = "n_model<20"
        return res
    dum = pd.get_dummies(sub[block].astype(str), drop_first=True, dtype=float).values
    X = np.column_stack([np.ones(len(sub)), sub["_x"].values, dum])
    y = sub["_y"].values
    n, k = X.shape
    if n < k + 2:
        res["note"] = "n<k+2"
        return res
    sv = np.linalg.svd(X, compute_uv=False)
    tol = max(X.shape) * np.finfo(float).eps * (sv[0] if len(sv) else 1.0)
    if (sv < tol).sum() > 0:
        res["rank_deficient"] = True
        res["note"] = "rank_deficient"
        return res
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta
    dof = n - k
    cl = sub[cluster].astype(str).values
    uc = np.unique(cl)
    res["n_clusters"] = len(uc)
    if len(uc) >= max(8, k + 2):
        meat = np.zeros((k, k))
        for c in uc:
            m = cl == c
            sg = X[m].T @ resid[m]
            meat += np.outer(sg, sg)
        scale = (len(uc) / (len(uc) - 1.0)) * ((n - 1.0) / max(n - k, 1))
        V = XtX_inv @ (meat * scale) @ XtX_inv
        res["se_type"] = "CR1"
    else:
        meat = (X * resid[:, None]).T @ (X * resid[:, None])
        V = XtX_inv @ meat @ XtX_inv * (n / max(dof, 1))
        res["se_type"] = "HC3"
    contrib = {b: float(np.var(g["_x"].values) * len(g)) for b, g in sub.groupby(block)}
    tot = sum(contrib.values()) or 1.0
    res.update(estimable=True, beta=float(beta[1]), se=float(np.sqrt(max(V[1, 1], 0))),
               dof=int(dof), dominant_block_share=max(contrib.values()) / tot)
    res["leverage_suspected"] = bool(res["dominant_block_share"] > LEVERAGE_SHARE)
    res["note"] = "leverage_suspected" if res["leverage_suspected"] else ""
    return res


def ci95(fit):
    if not fit["estimable"]:
        return np.nan, np.nan
    return fit["beta"] - Z95 * fit["se"], fit["beta"] + Z95 * fit["se"]


def blocked_permutation(df, feat, n_perm, seed, outcome="log2FC",
                        block="selection_block_fine", cluster="seq_aware_group"):
    """Two-sided blocked permutation; statistic = |beta|; refit on every permutation."""
    rng = np.random.default_rng(seed)
    d = df.copy()
    d["_x"] = pd.to_numeric(d[feat], errors="coerce")
    d["_y"] = pd.to_numeric(d[outcome], errors="coerce")
    d = d[d["_x"].notna() & d["_y"].notna()].copy()
    obs = fit_block_adjusted(d, feat, outcome, block, cluster)
    if not obs["estimable"]:
        return np.nan, 0
    blocks = d[block].astype(str).values
    idx_by_block = [np.flatnonzero(blocks == b) for b in np.unique(blocks)]
    y0 = d["_y"].values.copy()
    null = []
    for _ in range(n_perm):
        yv = y0.copy()
        for ix in idx_by_block:
            yv[ix] = yv[ix][rng.permutation(len(ix))]
        dd = d.copy()
        dd["_perm_y"] = yv
        r = fit_block_adjusted(dd, feat, outcome, block, cluster, outcome_col="_perm_y")
        if r["estimable"] and np.isfinite(r["beta"]):
            null.append(r["beta"])
    if not null:
        return np.nan, 0
    null = np.asarray(null)
    b = int(np.sum(np.abs(null) >= abs(obs["beta"]) - 1e-12))
    return (b + 1) / (len(null) + 1), len(null)


def two_stage_permutation(df, feat, cfg, outcome="log2FC"):
    p1, n1 = blocked_permutation(df, feat, cfg["n_perm_screen"], cfg["seed_screen"],
                                 outcome, cfg["block"], cfg["cluster"])
    if not np.isfinite(p1) or p1 >= cfg["shortlist_threshold"]:
        return dict(perm_p_screen=p1, perm_n_screen=n1, perm_p_final=p1,
                    perm_n_final=n1, rescreened=False)
    p2, n2 = blocked_permutation(df, feat, cfg["n_perm_short"], cfg["seed_short"],
                                 outcome, cfg["block"], cfg["cluster"])
    return dict(perm_p_screen=p1, perm_n_screen=n1, perm_p_final=p2,
                perm_n_final=n2, rescreened=True)


def fit_model_b(df, feat, outcome="log2FC", block="selection_block_fine",
                cluster="seq_aware_group",
                focal=("global_polarity_ratio", "global_mean_hydro")):
    """FULL-SAMPLE z-scored regression (no informative-block filter). Frozen definition."""
    cols = [feat, outcome, *focal, block, cluster]
    d = df[cols].copy()
    for c in (feat, outcome, *focal):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=[feat, outcome, *focal])
    if len(d) < 30:
        return dict(estimable=False)
    xs = {}
    for c in (feat, *focal):
        s = float(d[c].std(ddof=1))
        xs[c] = (d[c] - d[c].mean()) / s if s > 0 else d[c] * 0.0
    sd_f = float(d[feat].std(ddof=1))
    dum = pd.get_dummies(d[block].astype(str), drop_first=True, dtype=float).values
    X = np.column_stack([np.ones(len(d)), xs[feat].values, xs[focal[0]].values,
                         xs[focal[1]].values, dum])
    y = d[outcome].values
    n, k = X.shape
    if n < k + 2:
        return dict(estimable=False)
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta
    dof = n - k
    cl = d[cluster].astype(str).values
    uc = np.unique(cl)
    if len(uc) >= max(8, k + 2):
        meat = np.zeros((k, k))
        for c in uc:
            m = cl == c
            sg = X[m].T @ resid[m]
            meat += np.outer(sg, sg)
        scale = (len(uc) / (len(uc) - 1.0)) * ((n - 1.0) / max(n - k, 1))
        V = XtX_inv @ (meat * scale) @ XtX_inv
        se_type = "CR1"
    else:
        meat = (X * resid[:, None]).T @ (X * resid[:, None])
        V = XtX_inv @ meat @ XtX_inv * (n / max(dof, 1))
        se_type = "HC3"
    b_std = float(beta[1])
    s_std = float(np.sqrt(max(V[1, 1], 0)))
    return dict(estimable=True, beta=b_std / sd_f, se=s_std / sd_f,
                ci_low=(b_std - Z95 * s_std) / sd_f,
                ci_high=(b_std + Z95 * s_std) / sd_f,
                p=t_pvalue(b_std, s_std, dof), std_beta=b_std, n_model=n,
                dof=dof, se_type=se_type)


def lobo_model_a(df, feat, outcome="log2FC", block="selection_block_fine",
                 cluster="seq_aware_group"):
    """Leave-one-block-out on Model A only (no global covariates)."""
    full = fit_block_adjusted(df, feat, outcome, block, cluster)
    recs = []
    for b in sorted(df[block].astype(str).unique()):
        sub = df[df[block].astype(str) != b]
        if sub[block].nunique() < 2:
            continue
        r = fit_block_adjusted(sub, feat, outcome, block, cluster)
        recs.append((b, r["beta"], r["estimable"]))
    est = [(b, x) for b, x, e in recs if e and np.isfinite(x)]
    out = dict(full_beta=full["beta"], n_lobo_estimable=len(est), n_lobo_total=len(recs))
    if len(est) < 2:
        out.update(classification="NON_ESTIMABLE_AFTER_REMOVAL", sign_consistent=False)
        return out
    signs = {np.sign(x) for _, x in est}
    ok = len(signs) == 1
    vals = [x for _, x in est]
    chg = max(abs(x - full["beta"]) for x in vals)
    rel = chg / abs(full["beta"]) if full["beta"] not in (0,) and np.isfinite(full["beta"]) else np.nan
    cls = ("STABLE_ACROSS_BLOCK_REMOVAL" if ok and np.isfinite(rel) and rel < 0.5
           else ("DIRECTIONALLY_STABLE_BUT_ATTENUATED" if ok else "DOMINANT_BLOCK_SENSITIVE"))
    out.update(sign_consistent=bool(ok), min_beta=min(vals), max_beta=max(vals),
               max_abs_change=chg, relative_change=rel, classification=cls)
    return out


# ============================================================================ motif / position helpers
def mask_permutation(df, mask, n_perm, seed, outcome="log2FC",
                     block="selection_block_fine", cluster="seq_aware_group",
                     min_within_sd_frac=MIN_WITHIN_SD_FRAC):
    """Blocked permutation for a boolean motif indicator.

    Same statistic and same refit-on-every-permutation rule as the feature-level
    permutation; the indicator is passed as a temporary column so a single
    implementation serves features, motifs, residues and class motifs.
    """
    d = df.copy()
    d["_mask_ind"] = np.asarray(mask, dtype=float)
    return blocked_permutation(d, "_mask_ind", n_perm, seed, outcome, block, cluster)


def support_tier(by_round: dict, by_block: dict, informative_blocks: int,
                 min_round_n=3, min_block_n=3, min_rounds=2, min_blocks=3) -> str:
    """The archived three-level support tier for position x residue cells."""
    n_rounds = sum(1 for v in by_round.values() if v >= min_round_n)
    n_blocks = sum(1 for v in by_block.values() if v >= min_block_n)
    if n_rounds >= min_rounds and n_blocks >= min_blocks and informative_blocks >= 2:
        return "ADEQUATE"
    if n_rounds >= min_rounds or n_blocks >= 2:
        return "PARTIAL"
    return "LOW"


def _rss_design(frame, columns, y):
    X = pd.get_dummies(frame[columns].astype(str), drop_first=True, dtype=float)
    X.insert(0, "const", 1.0)
    Xv = X.values.astype(float)
    beta, *_ = np.linalg.lstsq(Xv, y, rcond=None)
    resid = y - Xv @ beta
    return float(resid @ resid), X.shape[1]


def pair_interaction(df, pos_a: str, pos_b: str, outcome="log2FC",
                     block="selection_block_fine", seq_col="peptide_10aa",
                     min_cell=5, min_cells=4, n_perm=300, seed=20260929):
    """Nested F test: does the residue-pair cell add anything over the two mains?

    H0 : log2FC ~ posA + posB + block      (additive)
    H1 : log2FC ~ cell(posA,posB) + block  (interaction)
    The permutation shuffles cell labels inside blocks and refits H1 only; the H0
    residual sum of squares is held at its observed value, matching the archive.
    """
    region = df[seq_col].astype(str).str.upper().str[1:10]

    def residues(pos):
        idx = int(pos[1:]) - 2
        return np.array([s[idx] if (len(s) == 9 and idx < len(s)) else "?" for s in region],
                        dtype=object)

    d = df.copy()
    d["_A"] = residues(pos_a)
    d["_B"] = residues(pos_b)
    d["_cell"] = d["_A"].astype(str) + "_" + d["_B"].astype(str)
    vc = d["_cell"].value_counts()
    good = [c for c, n in vc.items() if n >= min_cell and "?" not in c]
    base = dict(posA=pos_a, posB=pos_b, n_cells=int(len(vc)), n_cells_ge5=len(good),
                n=int(len(d)), F=np.nan, dfn=0, dfd=0, p=np.nan, perm_p=np.nan)
    if len(good) < min_cells:
        base["note"] = "INSUFFICIENT_CELLS (need >=%d cells with n>=%d)" % (min_cells, min_cell)
        return base

    d = d[d["log2FC"].notna()] if outcome in d.columns else d
    y = pd.to_numeric(d[outcome], errors="coerce").astype(float).values
    rss_add, k_add = _rss_design(d, ["_A", "_B", block], y)
    rss_int, k_int = _rss_design(d, ["_cell", block], y)
    dfn, dfd = k_int - k_add, len(d) - k_int
    if dfn <= 0 or dfd <= 0 or rss_int <= 0:
        base.update(dfn=int(dfn), dfd=int(dfd), note="DEGENERATE")
        return base
    F = ((rss_add - rss_int) / dfn) / (rss_int / dfd)
    p = float(st.f.sf(F, dfn, dfd))

    rng = np.random.default_rng(seed)
    blocks = d[block].astype(str).values
    cells = d["_cell"].values
    hit = used = 0
    for _ in range(n_perm):
        perm = cells.copy()
        for b in np.unique(blocks):
            ix = np.where(blocks == b)[0]
            perm[ix] = perm[rng.permutation(ix)]
        d2 = d.copy()
        d2["_cell"] = perm
        r2, _ = _rss_design(d2, ["_cell", block], y)
        used += 1
        if r2 > 0:
            Fn = ((rss_add - r2) / dfn) / (r2 / dfd)
            if np.isfinite(Fn) and Fn >= F:
                hit += 1
    base.update(F=float(F), dfn=int(dfn), dfd=int(dfd), p=p,
                perm_p=(hit + 1) / (used + 1),
                note=("INTERACTION_CANDIDATE" if p < 0.05 else "ADDITIVE_ONLY"))
    return base
