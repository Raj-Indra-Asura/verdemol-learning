# VerdeMol Technical Glossary

- **SMILES:** Simplified Molecular Input Line Entry System — 1D text representation of a 2D molecular graph.
- **InChIKey:** Fixed-length 27-character hash of a molecule's canonical chemical structure used for exact deduplication.
- **Tanimoto Similarity:** Set overlap `|A ∩ B| / |A ∪ B|` between binary molecular fingerprints (0 = disjoint, 1 = identical).
- **Bemis–Murcko Scaffold:** Core ring system and linkers of a molecule; scaffold splitting prevents structurally similar series from leaking across train and test sets.
- **D-MPNN (Chemprop v2):** Directed Message-Passing Neural Network operating on directed bond edges of molecular graphs.
- **CheMeleon:** 12.9M-parameter D-MPNN pretrained on ~1M PubChem molecules to predict 1,613 deterministic Mordred descriptors.
- **Conformal Prediction (MAPIE v1):** Distribution-free framework producing calibrated prediction sets/intervals with finite-sample coverage guarantees.
- **Applicability Domain (AD):** Region of chemical space where a model has sufficient training support to make reliable predictions; queries outside AD trigger `LOW_CONFIDENCE_OOD`.
- **CLD (Compact Letter Display):** Statistical grouping notation from Paired Bootstrap + Holm–Bonferroni tests indicating which models are statistically indistinguishable.
- **Provenance:** The documented origin trail of a dataset or artifact—exact source URL, release version/commit or DOI, raw byte length, checksum, and preparation rules.
- **Checksum (`MD5` / `SHA-256`):** Fixed-length cryptographic digest computed from a file's raw bytes to detect truncation, download errors, or tampering.
- **License Firewall:** Policy separating source-code licenses (such as `MIT` or `Apache-2.0`) from dataset/weights terms (such as `CC-BY-NC-4.0` vs. `CC-BY-4.0`) so restricted assets are never leaked or redistributed without review.
- **Apache Parquet:** Columnar, strongly typed, compressed binary table format that preserves exact integers, floats, booleans, nulls, and schemas across runs.
- **Quarantine Ledger:** Explicit table (`rejected_rows.parquet`) and manifest record isolating unparseable SMILES or missing-target rows with line numbers and reasons so raw counts always reconcile (`retained + rejected == raw`).
