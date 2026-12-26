#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 03 — retrain Model-0 with the historical recipe (optional, gated).

This stage exists so that the historical training procedure is reproducible from the
package. It is NOT part of paper reproduction and it NEVER overwrites `models/`:

* the frozen artifacts in `models/` are the ones that scored the Round 1 candidates;
* a model trained here is a *re-implementation* with the same hyper-parameters and the
  same data, and is written to the run directory only;
* disabling this stage is the default (`RESULT2_ALLOW_TRAIN` unset), because retraining
  is not needed to reproduce any reported number.

Historical protocol reproduced
------------------------------
80/20 hold-out for evaluation; StandardScaler fitted on the full data before the split
(the documented pre-split scaling); CatBoost early stopping on the 20% hold-out;
Lasso/RF then refitted on all 3,084 genes before being saved.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from catboost import Pool
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from scipy.stats import pearsonr, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P
from features.features_model0 import CATEGORICAL, FEATURE_ORDER
from model0.models import make_model


def main() -> int:
    if not CFG.ALLOW_TRAIN:
        print("SKIPPED: retraining is disabled by default.")
        print("The frozen artifacts in models/ are the ones used for all reported results.")
        print("Set RESULT2_ALLOW_TRAIN=1 to retrain a re-implementation into the run directory.")
        return 0

    CFG.ensure_run_dirs()
    out = CFG.stage_dir("03_Model0")

    df = pd.read_csv(P.locate("model0_training_master.csv"))
    df.columns = [c.lstrip("\ufeff") for c in df.columns]
    target = "TE_residual" if "TE_residual" in df.columns else "historical_TE_residual"
    y = df[target].values.astype(float)
    X = df[FEATURE_ORDER]
    num = [c for c in FEATURE_ORDER if c not in CATEGORICAL]

    Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.2, random_state=42)
    sc = StandardScaler().fit(X[num])          # historical: fitted before the split
    Xtr_s, Xte_s = Xtr.copy(), Xte.copy()
    Xtr_s[num] = sc.transform(Xtr[num])
    Xte_s[num] = sc.transform(Xte[num])
    joblib.dump(sc, out / "scaler_features.pkl")

    metrics = []
    for name in ("lasso", "rf"):
        md = make_model(name, 42).fit(Xtr_s, ytr)
        p = md.predict(Xte_s)
        metrics.append({"model": name, "holdout_spearman": float(spearmanr(yte, p)[0]),
                        "holdout_pearson": float(pearsonr(yte, p)[0]),
                        "holdout_rmse": float(np.sqrt(mean_squared_error(yte, p))),
                        "holdout_mae": float(mean_absolute_error(yte, p)),
                        "holdout_r2": float(r2_score(yte, p))})
        X_all = pd.concat([Xtr_s, Xte_s], axis=0)
        md_full = make_model(name, 42).fit(X_all, np.concatenate([ytr, yte]))
        joblib.dump(md_full, out / ("%s_model-GM.pkl" % name))
        print("[%s] holdout rho=%.4f" % (name, metrics[-1]["holdout_spearman"]))

    md = make_model("catboost", 42)
    ci = [FEATURE_ORDER.index(c) for c in CATEGORICAL]
    md.fit(Pool(Xtr_s, ytr, cat_features=ci), eval_set=Pool(Xte_s, yte, cat_features=ci))
    p = md.predict(Pool(Xte_s, cat_features=ci))
    metrics.append({"model": "catboost", "holdout_spearman": float(spearmanr(yte, p)[0]),
                    "holdout_pearson": float(pearsonr(yte, p)[0]),
                    "holdout_rmse": float(np.sqrt(mean_squared_error(yte, p))),
                    "holdout_mae": float(mean_absolute_error(yte, p)),
                    "holdout_r2": float(r2_score(yte, p)),
                    "best_iteration": int(md.get_best_iteration() or 0)})
    md.save_model(str(out / "catboost_model-v2-GM.cbm"))
    print("[catboost] holdout rho=%.4f best_iter=%s" % (metrics[-1]["holdout_spearman"],
                                                       metrics[-1].get("best_iteration")))

    pd.DataFrame(metrics).to_csv(out / "retrained_holdout_metrics.csv", index=False,
                                 encoding="utf-8-sig")
    (out / "TRAINING_NOTICE.txt").write_text(
        "These models were retrained by stage 03 from the frozen training table using the\n"
        "historical hyper-parameters. They are a re-implementation, NOT the frozen artifacts\n"
        "in models/, and they must not be used to replace the models that scored Round 1.\n",
        encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
