# Week 02 build task: Datasets, Provenance & License Firewall

The author implements and checks these steps in the book's [reference project](../../reference-implementation/README.md). Build your own version in your separate `verdemol` repository following the same steps and contracts.

- **Target:** `src/verdemol/data/fetchers.py` (in `verdemol/`, verified against `reference-implementation/src/verdemol/data/fetchers.py`)
- **Bring:** Week 01 cleaner (`standardize_smiles`, `canonical_smiles`, `inchikey`, `fragment_count`, `is_mixture`, `formal_charge_before`, `formal_charge_after`) and locked Python 3.11 environment.
- **Scope:** Reproducible acquisition and preparation of ApisTox, ADORE, six TDC tasks and LOTUS. Use the [verified full-input register](../../datasets/README.md) for exact versions, observed sizes and terms.
- **Hand on:** Fetch instructions, source/checksum/rights manifest (`provenance_manifest.json`), rejection ledger (`rejected_rows.parquet`), and standardized local Parquet tables. Specify each task, label, unit, missing-value rule, row ID and fields needed for splitting. Re-read every table, reconcile row counts and verify its checksum.

## Benchmark choices already made

Use this panel from the original project plan. Week 03 uses its split rules; Weeks 04–11 use its tasks and measures. The sizes are **reference figures from the plan**, not counts observed in this repository. Do not silently drop records to make a snapshot match them.

| Source | What the model predicts | How the plan checks it |
|---|---|---|
| ApisTox · 1,035 records | A yes/no honeybee toxicity label | Use the published MaxMin and Time splits. Record the label definition, class counts and which snapshot supplied them. |
| ADORE · 33,448 entries | A number: log10 LC50/EC50 | Use occurrence, scaffold and cross-taxa (AC2F) comparisons; confirm the source's `t-F2F` split used in Week 07. Keep the endpoint, species and units with every row. |
| TDC · binary | `DILI`, `hERG`, `AMES` | Predict a class; measure AUROC using a Bemis–Murcko scaffold split. |
| TDC · regression | `LD50_Zhu`, `Lipophilicity_AZ`, `Solubility_AqSolDB` | Predict a number; report MAE and Spearman rank correlation using a Bemis–Murcko scaffold split. |
| LOTUS Plantae · 95,191 structures in the plan | No measured target; a planned screening subset of 10,000–25,000 structures | Report scores, uncertainty and flags, not accuracy or measured safety. Keep source IDs for the neem and karanja examples. |

The six TDC tasks together account for 29,945 records **in the plan**. The panel includes properties and assay results; the book must explain what each endpoint measures, not describe all six as human clinical outcomes. Verify loader IDs, source versions, label direction, units, row counts, split fields, attribution and [rights](../../LICENSE_FIREWALL.md) against each source. A discrepancy belongs in the manifest, not in an unannounced replacement task.

## 1. Add table dependencies and verify the environment

- **Working folder:** `verdemol/` (reference check: `reference-implementation/`).
- **Input:** Week 01 `pyproject.toml`; use the connected project constraint `rdkit>=2024.3.1,<=2025.3.6`.
- **Action:** Add `pandas>=2.2,<3` and `pyarrow>=17.0,<27` to `[project].dependencies`, add CLI entrypoints `verdemol-fetch = "verdemol.data.fetchers:fetch_main"` and `verdemol-prepare = "verdemol.data.fetchers:prepare_main"`, update `uv.lock`, and sync the environment.
- **Output:** Environment with Python 3.11, `rdkit`, `pandas`, `pyarrow`, and `pytest`.
- **Failure case:** Installing `pyarrow` outside the project `.venv` or leaving `uv.lock` stale without recording the lock status.
- **Check:** Import `rdkit`, `pandas`, and `pyarrow` inside the project environment and print their versions.
- **Taught in:** [1. Update project dependencies and lockfile](learning-notes.md#1-update-project-dependencies-and-lockfile).

## 2. Implement manifest parsing, checksum verification, and atomic fetch

- **Working folder:** `verdemol/` (reading `datasets/sources.tsv` and writing raw files to local ignored cache `datasets/raw/`).
- **Input:** A tab-separated manifest (`path`, `bytes`, `publisher_checksum`, `url`) with 18 pinned files across `apistox`, `adore`, `tdc`, and `lotus`.
- **Action:** Implement `parse_checksum`, `compute_file_digest`, `verify_file`, `load_sources_manifest`, `fetch_sources`, and CLI `fetch_main` (`verdemol-fetch`). Enforce relative paths inside `cache_dir` (reject `..` traversal and absolute paths), require `https://` URLs, support `md5:` and `sha256:`, verify existing files on `--check` without network calls, and download missing files to a temporary file before verifying bytes/digest and atomically replacing the destination.
- **Output:** Verified files under `datasets/raw/` (or clear error before moving any temp file).
- **Failure case:** Modified existing file on disk, corrupted download, mismatched byte count, or path traversal in manifest; never silently overwrite an existing altered file.
- **Check:** `verdemol-fetch all --manifest datasets/sources.tsv --cache-dir datasets/raw --check` prints all 18 verified files and exits `0`; corrupting one fixture file exits `1` without touching the file.
- **Taught in:** [2. Verify and fetch raw inputs from sources.tsv](learning-notes.md#2-verify-and-fetch-raw-inputs-from-sourcestsv).

## 3. Encode per-task metadata, units, directions, and the License Firewall

- **Working folder:** `verdemol/` (`src/verdemol/data/fetchers.py`).
- **Input:** Verified source documentation, task cards, and [sharing policy](../../LICENSE_FIREWALL.md).
- **Action:** Define `TaskSpec` and `TASK_SPECS` covering all nine assets (`apistox`, `adore`, `dili`, `herg`, `ames`, `ld50_zhu`, `lipophilicity_az`, `solubility_aqsoldb`, `lotus_plantae`). Record `source_loader_id`, `source_version`, `source_url`, `raw_relpaths`, `task_type` (`binary`, `regression`, `unlabeled_catalog`), accurate `endpoint_description`, `target_column`, `target_unit`, `target_direction`, `plan_reference_rows`, `split_fields`, `missing_value_rule`, `duplicate_rule`, `license_terms`, `attribution`, `commercial_use_allowed`, `redistribute_raw_allowed`, and `redistribute_derived_allowed`.
- **Output:** Structured `TASK_SPECS` registry serialized into `provenance_manifest.json` alongside every prepared dataset.
- **Failure case:** Treating PyTDC's MIT code license as permission to redistribute TDC data, labeling all six TDC tasks as human clinical outcomes, or treating ApisTox (`CC-BY-NC-4.0`) as commercially clear.
- **Check:** Inspect `TASK_SPECS` flags in tests and the lab (`apistox` commercial/redistribution `False`, `adore` `True`, `lotus_plantae` `target_column=None` and `redistribute_derived_allowed=False`).
- **Taught in:** [3. Enforce the License Firewall and provenance manifest](learning-notes.md#3-enforce-the-license-firewall-and-provenance-manifest).

## 4. Standardize and reconcile each source table into compressed Parquet

- **Working folder:** `verdemol/` (writing outputs only to ignored local folder such as `artifacts/week-02/`).
- **Input:** Verified raw inputs in `datasets/raw/` and Week 01 `standardize_smiles`.
- **Action:** Implement `prepare_apistox`, `prepare_adore`, `prepare_tdc_task`, `prepare_lotus_plantae`, and `prepare_datasets` (`verdemol-prepare`).
  - Include common columns on every table: `row_id`, `task_id`, `source_group`, `source_row_index`, `source_record_id`, `input_smiles`, `canonical_smiles`, `inchikey`, `fragment_count`, `is_mixture`, `formal_charge_before`, `formal_charge_after`, `inchikey_group_size`, `is_duplicate_inchikey`, `has_label_conflict`, and `license_terms`.
  - **ApisTox:** join `split_maxmin`, `split_time`, and `split_random` (`"train"`/`"test"`) from the six official split CSVs; keep `year`, `toxicity_type`, `source_db`, `ppdb_level`, and `target` (`0`/`1`). Reject split overlap or missing rows.
  - **ADORE:** stream directly from `adore_dataset.zip` without extracting 2.75 GB; drop precomputed Mordred/mol2vec/fingerprint columns; keep `target` (`result_conc1_mean_log` in `log10(mg/L)`), `target_mol_log` (`log10(mol/L)`), `conc1_mean_mg_l`, `conc1_mean_mol_l`, `target_binary`, `result_endpoint`, `result_effect`, `result_obs_duration_mean`, `tax_group`, `tax_gs`, `species_number`, `source_inchikey`, and joined `t-F2F` (`split_tf2f_*`) and `a-CA2F-same`/`a-CA2F-diff` (`split_aca2f_*`) columns.
  - **Six TDC tasks:** map `Drug_ID,Drug,Y` (and `ID,X,Y` for `ld50_zhu`); preserve all valid rows and flag duplicate InChIKeys and label conflicts without deleting them.
  - **LOTUS Plantae:** stream `260413_frozen_metadata.csv.gz`, count every kingdom bucket (`Archaeplastida`, missing, `Fungi`, `Metazoa`), filter `organism_taxonomy_02kingdom == "Archaeplastida"`, collapse occurrences by standardized `inchikey` while keeping `occurrence_count`, `unique_organism_count`, `structure_wikidata`, `primary_organism_name`, `primary_organism_wikidata`, `primary_reference_doi`, `is_neem`, `is_karanja`, `neem_organism_wikidata`, and `karanja_organism_wikidata`.
  - **Invalid/missing-target policy:** support `quarantine_invalid=False` (strict raise `ValueError`, write nothing) and `quarantine_invalid=True` (record exact `RejectedRow` details into `rejected_rows.parquet` and `provenance_manifest.json` so `retained + rejected == raw` always reconciles).
- **Output:** Nine Zstd-compressed Parquet files (`apistox.parquet`, `adore.parquet`, `dili.parquet`, `herg.parquet`, `ames.parquet`, `ld50_zhu.parquet`, `lipophilicity_az.parquet`, `solubility_aqsoldb.parquet`, `lotus_plantae.parquet`), `rejected_rows.parquet`, and `provenance_manifest.json` totaling under 150 MB.
- **Failure case:** Silently dropping invalid rows (such as the two explicit-valence nitrogen strings in `solubility_aqsoldb.csv`), silently overwriting duplicate InChIKeys with conflicting targets, or committing ApisTox/raw data to Git.
- **Check:** Run `verdemol-prepare` on synthetic fixtures first, then on local `datasets/raw/`; confirm `retained + rejected == raw` for every task and verify `provenance_manifest.json`.
- **Taught in:** [4. Standardize and reconcile each source table into Parquet](learning-notes.md#4-standardize-and-reconcile-each-source-table-into-parquet).

## 5. Re-read every Parquet table and verify checksums

- **Working folder:** `verdemol/`.
- **Input:** Generated Parquet tables and `provenance_manifest.json`.
- **Action:** Implement atomic `write_parquet_verified` (write `.tmp`, replace, immediately re-read via `pyarrow.parquet.read_table`, assert row count and expected columns, compute SHA-256) and `verify_prepared_outputs` (`verdemol-prepare --verify-only`).
- **Output:** Confirmed row counts and SHA-256 digests matching `provenance_manifest.json`.
- **Failure case:** Truncated or tampered Parquet file, missing column, or count mismatch between manifest and disk.
- **Check:** Run `verdemol-prepare --verify-only --output-dir <artifacts>` (exits `0`); corrupting one byte in a test Parquet file causes `verify_prepared_outputs` to raise `ValueError` and `--verify-only` to exit `1`.
- **Taught in:** [5. Re-read Parquet tables, reconcile counts, and verify checksums](learning-notes.md#5-re-read-parquet-tables-reconcile-counts-and-verify-checksums).

The notes also define the five typed record shapes, exact target parsers, duplicate/conflict threshold, Arrow column types, and every CLI switch. Implementing from this build task must not require reading the reference source as a hidden solution.

## 6. Test on fixtures and run the CPU lab before full inputs

- **Working folder:** `verdemol/` (reference check: `reference-implementation/`).
- **Action:** Add focused `pytest` unit and fixture tests covering checksums, manifest validation, path traversal, atomic download failure recovery, ApisTox split joining and overlap rejection, ADORE ZIP streaming, TDC duplicate conflicts and invalid SMILES strict/quarantine modes, LOTUS plant filtering, License Firewall flags, and Parquet tamper detection. Run [Week 02 lab](../../notebooks/week-02-lab.ipynb) from a fresh kernel and record wall time and peak RAM before running full `datasets/raw/`.
- **Wait for later weeks:** Deduplicating or resolving label conflicts across tasks (Week 03), computing Bemis–Murcko splits and Tanimoto audits (Week 03), calculating fingerprints/descriptors (Week 04), training any model (Weeks 04–08), and selecting the 10k–25k LOTUS screening subset (Week 13).

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
