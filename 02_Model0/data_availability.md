# Data availability

This Supplementary Code package is a **methods package**. It contains portable source, the
frozen Model-0 artifacts (`models/`), non-sensitive synthetic demo data and a public subset of
aggregate regression anchors.

Release status (N-FORGE Supplementary Code v1.0, 2026-12-25):

* the Supplementary Code is released;
* the frozen Model-0 artifacts (`02_Model0/models/`) and the frozen N-ExRank V1/V2/V3
  artifacts (`03_N_ExRank/models/`) are released with it by the author's decision;
* real research data (omics matrices, construct-level tables, measured phenotypes) are
  organised separately from this code package;
* the million-scale candidate libraries and the full OOF SHAP archive are not part of this
  code package.

Licence: the code and the released frozen Model-0 / N-ExRank artefacts are covered by the
repository MIT License (root `LICENSE`, Copyright (c) 2026 Xingbin Wang). It does not extend
to the research data that are not included here or to third-party data.

It does **not** contain:

* the two frozen one-million-candidate libraries or their per-candidate feature/prediction tables;
* any real artificial peptide/DNA design, including the 200-design Round 1 panel and DIY designs;
* the authoritative 177-construct fluorescence table or any per-construct phenotype;
* real Experiment-ID-to-sequence mappings, high-score pools, cluster/selection lists;
* historical source archives containing real sequences, internal paths or legacy constants.

`--mode demo` reproduces the *software workflow* only; it cannot and does not claim to
reproduce the historical candidate counts or any wet-lab result. `test` and `paper` require
the separately organised research data supplied under controlled access.
