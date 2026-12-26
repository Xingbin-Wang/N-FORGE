#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Stage 11 — dual-library provenance of the Round 1 design panel.

The Round 1 panel used **both** frozen libraries. DNA-level matching shows:
  148 designs only in the no-M library, 36 only in the M library, 16 DIY (in neither),
  16 natural references (from the Model-0 training set).
The 36 "unknown" H designs of the earlier audit are therefore fully explained.

Inputs: pichia_100w_M.csv, pichia_100w_noM.csv (large data package),
        round1_200_designs_with_pred.csv, Round1_177_fluorescence.xlsx
Outputs: 11_Provenance/provenance_216.csv, provenance_crosstab.csv, pool_flow.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import config as CFG
from common import paths as P

LIB = {"M": "pichia_100w_M.csv", "noM": "pichia_100w_noM.csv"}


def arm(eid: str) -> str:
    s = str(eid).upper()
    if s.startswith("DIY"):
        return "DIY"
    if s.startswith("G") and not s.startswith("H"):
        return "G"
    return s[0]


def main() -> int:
    CFG.ensure_run_dirs()
    out = CFG.stage_dir("11_Provenance")

    libsets = {}
    for k, name in LIB.items():
        d = pd.read_csv(P.locate(name), usecols=["seq_id", "peptide", "mRNA_30nt"])
        d["mRNA_30nt"] = d["mRNA_30nt"].astype(str).str.upper()
        d["peptide"] = d["peptide"].astype(str)
        libsets[k] = {"dna": set(d.mRNA_30nt), "pep": set(d.peptide)}
        m_after = int(d.peptide.str[1:].str.contains("M").sum())
        print("[%s] n=%d  unique DNA=%d  peptides with M after P1=%d"
              % (k, len(d), d.mRNA_30nt.nunique(), m_after))

    d200 = pd.read_csv(P.locate("round1_200_designs_with_pred.csv"))
    d200.columns = [str(c).strip().lstrip("\ufeff") for c in d200.columns]
    d200["DNA"] = d200["mRNA_30nt"].astype(str).str.upper()

    fl = pd.read_excel(P.locate("Round1_177_fluorescence.xlsx"))
    fl.columns = [str(c).strip().lstrip("\ufeff") for c in fl.columns]
    fl["Mean_FC"] = fl[["RF1", "RF2", "RF3"]].mean(axis=1)
    measured = set(fl["Experiment-ID"].astype(str))
    fc = dict(zip(fl["Experiment-ID"].astype(str), fl["Mean_FC"]))

    # Design roster: the authoritative 216-construct master (200 artificial + 16 natural
    # references, two of which were never measured) when available. The 177-row fluorescence
    # table alone contains only 14 natural refs and would under-count attempted constructs.
    master_path = P.locate("Round1_Master_Provenance.xlsx", required=False)
    if master_path is not None:
        master = pd.read_excel(master_path)
        master.columns = [str(c).strip().lstrip("\ufeff") for c in master.columns]
        roster = []
        for r in master.itertuples():
            eid = str(r.Experiment_ID).strip()
            grp = str(r.Design_group).strip()
            dna = "" if pd.isna(r.DNA_sequence) else str(r.DNA_sequence).strip().upper()
            roster.append((eid, grp, dna))
        attempted_basis = "authoritative_216_master_provenance"
    else:
        roster = []
        for r in d200.itertuples():
            roster.append((str(r._1), arm(r._1), r.DNA))
        for eid in sorted(measured):
            if arm(eid) == "G":
                roster.append((eid, "G", ""))
        attempted_basis = "measured_roster_only_214 (master provenance unavailable)"

    # attach the natural-reference sequences from the authoritative table
    dna_by_id = dict(zip(fl["Experiment-ID"].astype(str),
                         fl["mRNA_30nt"].astype(str).str.upper()))
    rows = []
    for eid, grp, dna in roster:
        dna = dna or dna_by_id.get(eid, "")
        if grp == "G":
            source, detail = "natural_reference", "natural_reference"
        elif grp == "DIY":
            source, detail = "manual_knowledge_driven", "DIY_owner_confirmed"
        else:
            inM, inN = dna in libsets["M"]["dna"], dna in libsets["noM"]["dna"]
            if inM and inN:
                source, detail = "both_libraries", "both_libraries"
            elif inM:
                source, detail = "M_only", "M_only"
            elif inN:
                source, detail = "noM_only", "noM_only"
            else:
                source, detail = ("group_confirmed_detailed_source_not_required",
                                  "not_in_either_library")
        rows.append({"Experiment-ID": eid, "Group": grp, "DNA": dna,
                     "Measured_status": "measured" if eid in measured else "not_measured",
                     "Mean_FC": fc.get(eid, np.nan),
                     "Source_status": source, "Dual_library_match_detail": detail})

    prov = pd.DataFrame(rows)
    prov.to_csv(out / "provenance_216.csv", index=False, encoding="utf-8-sig")
    tab = pd.crosstab(prov["Group"], prov["Dual_library_match_detail"], margins=True)
    tab.to_csv(out / "provenance_crosstab.csv", encoding="utf-8-sig")
    print("\nprovenance crosstab:")
    print(tab.to_string())

    # pool flow (uses stage 08 pools when available)
    flow = (prov.groupby("Group")
            .agg(n=("Experiment-ID", "size"),
                 in_M_library=("Dual_library_match_detail", lambda s: int((s == "M_only").sum())),
                 in_noM_library=("Dual_library_match_detail", lambda s: int((s == "noM_only").sum())),
                 manual=("Dual_library_match_detail", lambda s: int((s == "DIY_owner_confirmed").sum())),
                 natural_ref=("Dual_library_match_detail", lambda s: int((s == "natural_reference").sum())))
            .reset_index())
    for ver, mode, col in (("M", "high", "in_M_high_pool"), ("noM", "high", "in_noM_high_pool"),
                           ("noM", "low", "in_noM_low_pool")):
        f = CFG.RUN_DIR / "08_Selection" / ("%s_%s_pool.csv" % (ver, mode))
        if f.is_file():
            pool_dna = set(pd.read_csv(f)["mRNA_30nt"].astype(str).str.upper())
            flow[col] = flow["Group"].map(
                lambda g: int(prov[(prov.Group == g)]["DNA"].isin(pool_dna).sum()))
    flow.to_csv(out / "pool_flow.csv", index=False, encoding="utf-8-sig")
    print("\npool flow:")
    print(flow.to_string(index=False))

    art = prov[prov.Group != "G"]
    summary = {"n_attempted": int(len(prov)),
               "n_attempted_basis": attempted_basis,
               "n_measured": int((prov.Measured_status == "measured").sum()),
               "n_artificial": int(len(art)),
               "matched_to_a_library": int(art.Dual_library_match_detail.isin(
                   ["M_only", "noM_only", "both_libraries"]).sum()),
               "manual": int((art.Dual_library_match_detail == "DIY_owner_confirmed").sum()),
               "unresolved": int((art.Dual_library_match_detail == "not_in_either_library").sum())}
    (out / "provenance_summary.json").write_text(
        __import__("json").dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print("\n", summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
