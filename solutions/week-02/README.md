# Week 02 worked answers: datasets, provenance & License Firewall

Try [the six practice questions](../../roadmap/week-02-datasets-provenance-and-license-firewall/exercises.md) first.

1. **Code license vs. data/weights license, and opposite toxicity directions:**
   - PyTDC's `MIT` license only governs the Python loader code; five of the six TDC task cards (`DILI`, `hERG`, `AMES`, `LD50_Zhu`, `Lipophilicity_AZ`) list data terms as `"Not Specified"` alongside a CC-BY link, and `ApisTox` enforces **CC-BY-NC-4.0** (non-commercial, no redistribution of raw files or unreviewed checkpoints). Under the [License Firewall](../../LICENSE_FIREWALL.md), sharing model weights or downstream prediction tables carries the restrictions of all upstream training data and model inputs unless cleared separately.
   - **Opposite directions:** In `LD50_Zhu`, the unit is `-log10(mol/kg)`, so a **higher** value means a smaller lethal dose and **higher** acute toxicity (e.g. TCDD = `10.207`). In `ADORE`, `result_conc1_mean_log` is `log10(mg/L)` (and `result_conc1_mean_mol_log` is `log10(mol/L)`), so a **more negative (lower)** value means a lower lethal concentration and **higher** acute toxicity. Confusing these signs reverses what "more toxic" means.

2. **Plan reference numbers vs. observed snapshots, and never dropping invalid rows silently:**
   - The plan numbers (`29,945` for TDC and `95,191` for LOTUS Plantae) were pre-snapshot estimates, not targets to force by deleting valid molecules. Silently deleting rows to match a table count introduces undocumented bias and breaks auditability. Instead, record both `plan_reference_rows` and exact observed counts in `provenance_manifest.json`.
   - Silently dropping the two invalid SMILES in `Solubility_AqSolDB` would make `raw_row_count` (`9,982`) disagree with `retained_row_count` (`9,980`) with no trace of which molecules vanished. Quarantining them in `rejected_rows.parquet` preserves the source line, ID, raw SMILES, and RDKit error so `9,980 + 2 == 9,982` always reconciles.

3. **Three bugs in the `hERG` snippet:**
   - **Silent overwrite of duplicates & label conflicts:** `deduped[std.inchikey] = ...` silently overwrites earlier records whenever two spellings (`CCO` and `OCC`) or salt forms neutralize to the same InChIKey—erasing 33 duplicate groups and hiding 8 label conflicts in `herg.csv`. Fix: retain all valid rows and compute `inchikey_group_size`, `is_duplicate_inchikey`, and `has_label_conflict`.
   - **Missing provenance & schema fields:** It drops `Drug_ID`, `input_smiles`, `row_id`, `target_unit`, `is_mixture`, `formal_charge_*`, and `license_terms`, and writes to `datasets/herg_clean.parquet` (risking Git exposure under a shared folder instead of `artifacts/week-02/`).
   - **Unverified write & unparsed check:** It skips atomic temp-file writing and post-write re-read verification (`write_parquet_verified`), and assumes `row["Y"]` is finite and binary without validation.

4. **Three bugs in the LOTUS snippet:**
   - **Wrong taxonomic column and value:** `structure_taxonomy_classyfire_01kingdom` is a *chemical* ontology column (`Organic compounds`), not the biological organism kingdom. The biological organism kingdom column is `organism_taxonomy_02kingdom`, and its plant kingdom value in this release is `"Archaeplastida"`, not `"Plantae"`.
   - **Equating occurrence rows with unique structures & omitting counts:** `plant_rows.append(row)` keeps literature/organism occurrence rows rather than collapsing to unique standardized `inchikey` structures (and loses counts of excluded `Fungi`, `Metazoa`, and missing-kingdom rows).
   - **No atomic write, no SMILES standardization, and no re-read verification:** `pq.write_table` does not prove the file on disk is readable or uncorrupted. Use `write_parquet_verified` to write atomically via `.tmp`, re-read the Parquet table, verify `re_read.num_rows`, and record the `sha256` digest in `provenance_manifest.json`.

5. **Expected CPU lab observations (`notebooks/week-02-lab.ipynb`):**
   - `apistox`: `commercial=False`, `redist_raw=False`, `redist_derived=False`.
   - `adore`: `commercial=True`, `redist_raw=True`, `redist_derived=True`.
   - `solubility_aqsoldb`: `commercial=True`, `redist_raw=True`, `redist_derived=True`; `dili`/`herg`/`ames`/`ld50_zhu`/`lipophilicity_az`: `False`.
   - `lotus_plantae`: `target_column=None`, `commercial=True`, `redist_raw=True`, `redist_derived=False`.
   - With `quarantine_invalid=False`, `prepare_tdc_task` raises `ValueError` on `C1CC` and writes no Parquet file. With `quarantine_invalid=True`, it retains 12 rows, quarantines 1 row (`12 + 1 == 13`), and retains both `synthetic_ethanol_a` (`CCO`, `-0.10`) and `synthetic_ethanol_b` (`OCC`, `-1.90`) with `has_label_conflict=True` so Week 03 can resolve them explicitly before splitting.

6. **Parquet tamper detection and strict no-partial-output tests:**
   - Compare with `test_prepare_datasets_manifest_license_firewall_and_tamper_detection` and `test_prepare_tdc_flags_label_conflicts_and_quarantines_invalid_smiles` in [fetchers tests](../../reference-implementation/tests/test_fetchers.py) and [fetchers.py](../../reference-implementation/src/verdemol/data/fetchers.py).
   - Tampering check: writing `b"corrupted"` to `dili.parquet` after `prepare_datasets` causes `verify_prepared_outputs` to raise `ValueError` (byte size / SHA-256 mismatch).
   - Strict check: `prepare_tdc_task("solubility_aqsoldb", ..., quarantine_invalid=False)` raises `ValueError("... Invalid SMILES ...")` before `write_parquet_verified` runs, leaving no output Parquet file on disk.

**Return to:** [Week 02 practice](../../roadmap/week-02-datasets-provenance-and-license-firewall/exercises.md)
