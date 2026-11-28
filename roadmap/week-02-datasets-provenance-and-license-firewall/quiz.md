# Week 02 closed-book quiz: datasets, provenance & License Firewall

Close the notes first. Pass is **8/10**. Write your score only after checking the key.

## Questions

1. What is the difference between a software code license (such as PyTDC's `MIT` license) and a dataset license?
2. Which of the four VerdeMol source groups carries a strict `CC-BY-NC-4.0` non-commercial restriction, and where must its raw and derived files **never** be committed?
3. Why does a file verification manifest store both byte length and a cryptographic hash (`MD5` or `SHA-256`)?
4. Look at the six fixed TDC endpoints: `DILI`, `hERG`, `AMES`, `LD50_Zhu`, `Lipophilicity_AZ`, and `Solubility_AqSolDB`. Why is it scientifically wrong to describe all six as "human clinical outcomes"?
5. Compare the target direction of `LD50_Zhu` (`-log10(mol/kg)`) with `ADORE` (`log10(mg/L)`): in each dataset, does a **larger** number mean higher or lower acute toxicity?
6. When `prepare_tdc_task` encounters an unparseable SMILES string in `solubility_aqsoldb.csv`, what two explicit behaviors are allowed, and why is silently skipping the row forbidden?
7. Why do we keep duplicate standardized InChIKey rows with conflicting labels in Week 02 Parquet tables instead of dropping or averaging them immediately?
8. In the LOTUS frozen metadata release (`260413_frozen_metadata.csv.gz`), which column and value define the plant inclusion rule, and why must occurrence rows not be equated with unique molecules?
9. Why does `prepare_adore` read members directly from `adore_dataset.zip` and drop precomputed `chem_mordred_*` / `chem_mol2vec*` columns?
10. After `write_parquet_verified` writes a Parquet table, what final check confirms the saved artifact is valid before handing it to Week 03?

## Answer key

1. A code license governs source code execution and redistribution (for example, PyTDC's loader script), not ownership or redistribution terms of the underlying experimental dataset. See [Enforce the License Firewall and provenance manifest](learning-notes.md#3-enforce-the-license-firewall-and-provenance-manifest).
2. **ApisTox** carries the authors' `CC-BY-NC-4.0` terms. Never commit its raw CSVs, derived Parquet tables, or unreviewed model checkpoints to Git; keep them in ignored local folders (`datasets/raw/` and `artifacts/`). See [Enforce the License Firewall and provenance manifest](learning-notes.md#3-enforce-the-license-firewall-and-provenance-manifest).
3. Byte length catches truncated or appended downloads immediately, while `MD5` / `SHA-256` verifies that the exact byte contents match the pinned upstream release without tampering or silent corruption. See [Verify and fetch raw inputs from sources.tsv](learning-notes.md#2-verify-and-fetch-raw-inputs-from-sourcestsv).
4. Only `DILI` reflects human liver injury risk; `hERG` is an *in vitro* ion-channel assay, `AMES` is a bacterial mutagenicity assay, `LD50_Zhu` is a rat oral acute toxicity assay, and `Lipophilicity_AZ` (`logD`) and `Solubility_AqSolDB` (`logS`) are physicochemical properties. See [Understand the fixed benchmark panel](learning-notes.md#understand-the-fixed-benchmark-panel).
5. In `LD50_Zhu` (`-log10(mol/kg)`), a **larger** number means higher acute toxicity (a smaller lethal dose). In `ADORE` (`log10(mg/L)`), a **smaller (more negative)** number means higher acute toxicity (lethal at a lower concentration). See [Understand the fixed benchmark panel](learning-notes.md#understand-the-fixed-benchmark-panel).
6. Either fail strictly with `ValueError` and write no Parquet output (`quarantine_invalid=False`), or quarantine the bad row to `rejected_rows.parquet` with its line number, ID, raw SMILES, and reason (`quarantine_invalid=True`) so `retained + rejected == raw`. Silently skipping hides lost data. See [Standardize and reconcile each source table into Parquet](learning-notes.md#4-standardize-and-reconcile-each-source-table-into-parquet).
7. Resolving conflicting labels requires task-aware rules tied to Week 03 grouped splitting (so duplicate molecules never leak across train, calibration, and test). Flagging `is_duplicate_inchikey` and `has_label_conflict` preserves full evidence for Week 03. See [Standardize and reconcile each source table into Parquet](learning-notes.md#4-standardize-and-reconcile-each-source-table-into-parquet).
8. `organism_taxonomy_02kingdom == "Archaeplastida"` selects plant occurrences (`558,566` rows). One unique molecule can appear in multiple plant species and papers, so occurrence rows (`558,566`) are much larger than unique chemical structures (`~152k`). See [Standardize and reconcile each source table into Parquet](learning-notes.md#4-standardize-and-reconcile-each-source-table-into-parquet).
9. Reading directly from `adore_dataset.zip` avoids extracting 2.75 GB on an 8 GB / 16–32 GB Codespace, and dropping precomputed features keeps Week 02 Parquet tables small (< 150 MB total) so Week 04 computes VerdeMol's own features from `canonical_smiles`. See [Standardize and reconcile each source table into Parquet](learning-notes.md#4-standardize-and-reconcile-each-source-table-into-parquet).
10. Re-read the Parquet file from disk, check that its row count and schema match what was written, and verify its `SHA-256` digest against `provenance_manifest.json` (`--verify-only`). See [Re-read Parquet tables, reconcile counts, and verify checksums](learning-notes.md#5-re-read-parquet-tables-reconcile-counts-and-verify-checksums).

---

**Previous:** [Checklist](validation-checklist.md) · **Next:** [Reflection](reflection.md) · [Contents](../../LEARNING_PATH.md)
