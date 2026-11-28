# Week 02 Learning Notes: Datasets, Provenance & License Firewall

In Week 01 you turned one SMILES string at a time into a repeatable canonical spelling and InChIKey. This week you learn how to verify where whole datasets came from, what every column and unit actually measures, what you are legally allowed to share, and how to save clean local Parquet tables ready for splitting in Week 03.

## What you already have

From Week 01 you already have a locked Python 3.11 environment and `verdemol.data.standardize.standardize_smiles`, which checks molecule text, keeps all fragments (`is_mixture`), counts formal charges before and after `Uncharger`, and computes deterministic `canonical_smiles` and `inchikey` identifiers.

**Read back:** [Week 01 checklist](../week-01-project-understanding-and-smiles/validation-checklist.md)

Confirm before starting that you are in the repository root and your Week 01 cleaner works:

```sh
reference-implementation/.venv/bin/python -c "from verdemol.data.standardize import standardize_smiles; print(standardize_smiles('OCC'))"
```

You should see `StandardizedMolecule(input_smiles='OCC', canonical_smiles='CCO', inchikey='LFQSCWFLJHTTHZ-UHFFFAOYSA-N', ...)`. Do **not** skip this check: Week 02 feeds every dataset row through this exact cleaner.

## The question and the words you need

Suppose someone emails you a folder of chemistry spreadsheets and says, "Train a safety model and post the results on GitHub." Before touching a model, you need to answer three questions: **Did every byte arrive unchanged? What physical or biological outcome does each number measure? And what are we allowed to share?**

Here are the words we use to answer those questions:

- **Provenance:** The complete origin trail of a file or table—the exact download URL, release version or commit/DOI, byte length, checksum, and every rule used to transform raw rows into prepared tables.
- **Checksum (`MD5` and `SHA-256`):** A fixed-length digital fingerprint calculated from a file's raw bytes. Changing even a single character—or losing the last byte of a download—changes the fingerprint completely.
- **License Firewall:** The project boundary separating **source-code licenses** (such as `Apache-2.0` or `MIT`) from **data and weight rights** (such as `CC-BY-4.0`, `CC-BY-NC-4.0`, or `"Not Specified"`). Running someone's open-source loader script does **not** grant you permission to redistribute the underlying data or trained weights.
- **Classification vs. Regression:** A **classification** task predicts a discrete category (here binary `0` or `1`, such as `1 = toxic`, `0 = non-toxic`). A **regression** task predicts a continuous real number paired with a **unit** (such as `log10(mg/L)` or `-log10(mol/kg)`).
- **Target direction:** Which end of a number scale means *more* toxicity, solubility, or lipophilicity. Two toxicity endpoints can point in opposite directions!
- **Apache Parquet:** A compressed, column-oriented, strongly typed binary table format. Unlike a CSV (where `"0"` could be read as text, an integer, or a float), Parquet stores exact `int32`, `float64`, `bool`, `string`, and nullable types inside the file header and shrinks large datasets dramatically.
- **Quarantine ledger (`rejected_rows.parquet`):** An explicit table recording any unparseable or missing-target rows with their exact file, line number, input text, and error reason so `retained + rejected == raw` always reconciles.

## Walk through one small example

Imagine a tiny 4-row raw CSV representing a regression endpoint in `log10(mol/L)`:

| Line | `Drug_ID` | `Drug` | `Y` |
|---:|---|---|---|
| 2 | `sample_a` | `CCO` | `-0.10` |
| 3 | `sample_b` | `OCC` | `-1.90` |
| 4 | `sample_mix` | `CCO.Cl` | `-0.50` |
| 5 | `sample_bad` | `C1CC` | `0.00` |

Watch what happens step by step when Week 02 processes this small table:

1. **Verify the raw file:** Compute byte count and checksum (`SHA-256` or `MD5`) before parsing. If the file was truncated or modified, stop immediately.
2. **Standardize every row with Week 01's cleaner:**
   - Lines 2 (`CCO`) and 3 (`OCC`) both produce `inchikey = LFQSCWFLJHTTHZ-UHFFFAOYSA-N`.
   - Line 4 (`CCO.Cl`) parses with `fragment_count = 2` and `is_mixture = True`—no fragment is removed.
   - Line 5 (`C1CC`) fails RDKit parsing (`Invalid SMILES: 'C1CC'`).
3. **Apply the invalid-row rule (strict vs. quarantine):**
   - In **strict mode** (`quarantine_invalid=False`), the run stops with `ValueError` and writes **no** partial Parquet file.
   - In **quarantine mode** (`quarantine_invalid=True`), line 5 is written to `rejected_rows.parquet` with `source_line=5`, `source_record_id='sample_bad'`, and `reason="Invalid SMILES: 'C1CC'"`. Nothing vanishes silently.
4. **Flag duplicates and label conflicts without erasing rows:** Lines 2 and 3 share the same standardized InChIKey (`inchikey_group_size = 2`, `is_duplicate_inchikey = True`), and their targets differ (`-0.10` vs. `-1.90`), so both rows are retained and marked `has_label_conflict = True`. Week 03 will decide how to resolve conflicts before splitting so the two rows never leak across train and test.
5. **Save and re-read Parquet:** Write to a `.tmp` file, atomically rename to `solubility_aqsoldb.parquet`, immediately re-read the Parquet file to confirm `3` valid rows (`3 + 1 == 4` raw rows), and record its `SHA-256` digest in `provenance_manifest.json`.

**Common mistake to spot:** Writing `by_key[std.inchikey] = row` silently throws away `sample_a` (`-0.10`) and keeps only `sample_b` (`-1.90`), hiding a `1.8` log-unit measurement conflict.

## Understand the fixed benchmark panel

VerdeMol evaluates models across **four** pinned source groups containing eight labelled prediction tasks plus one unlabelled natural-product catalog. Keep every source's endpoint meaning, unit, target direction, and count discrepancy explicit in `provenance_manifest.json`.

| Asset | Task type | Endpoint & what it measures | Unit & target direction | License firewall |
|---|---|---|---|---|
| `apistox` | Binary | Honeybee (*Apis mellifera*) acute contact/oral toxicity (`ECOTOX`/`PPDB`/`BPDB`) | `binary_class`: `1 = toxic`, `0 = non-toxic` | **CC-BY-NC-4.0** (author terms override archive CC-BY; local non-commercial only; never commit raw or derived tables) |
| `adore` | Regression (plus `target_binary`) | Acute aquatic mortality (`LC50` or `EC50`) across fish, crustaceans, and algae (`Eawag ERIC`) | `log10(mg/L)` and `log10(mol/L)`: **smaller (more negative) = higher toxicity**. `target_binary = 1` when `<= 1.0 mg/L`. | **CC-BY-4.0** (commercial-safe with full Eawag attribution) |
| `dili` | Binary | Human drug-induced liver injury risk (Xu et al.) | `binary_class`: `1 = DILI positive`, `0 = negative` | TDC card: `"Not Specified"` + CC-BY link (PyTDC MIT is loader code only; do not redistribute by default) |
| `herg` | Binary | *In vitro* hERG potassium channel blockade (Wang et al.) | `binary_class`: `1 = hERG blocker`, `0 = non-blocker` | TDC card: `"Not Specified"` + CC-BY link (do not redistribute by default) |
| `ames` | Binary | *Salmonella* reverse-mutation Ames mutagenicity assay (Xu et al.) | `binary_class`: `1 = mutagenic`, `0 = non-mutagenic` | TDC card: `"Not Specified"` + CC-BY link (do not redistribute by default) |
| `ld50_zhu` | Regression | Rat oral acute median lethal dose (preclinical rodent assay, Zhu et al.) | `-log10(mol/kg)`: **larger = higher toxicity** (opposite sign from ADORE!) | TDC card: `"Not Specified"` + CC-BY link (do not redistribute by default) |
| `lipophilicity_az` | Regression | Experimental octanol–water distribution `logD` at pH 7.4 (AstraZeneca; TDC loader `lipophilicity_astrazeneca`) | `logD` (dimensionless): larger = more lipophilic | TDC card: `"Not Specified"` + CC-BY link (do not redistribute by default) |
| `solubility_aqsoldb` | Regression | Experimental aqueous solubility `logS` (AqSolDB, Sorkun et al.) | `log10(mol/L)`: larger (less negative) = more soluble | **CC-BY-4.0** listed on TDC card (verify upstream AqSolDB attribution) |
| `lotus_plantae` | Unlabeled catalog | Natural-product occurrences filtered to `organism_taxonomy_02kingdom == "Archaeplastida"` (Zenodo `19360665`) | **No measured target** (`target_column = None`) | **CC-BY-4.0** for frozen structures; sharing model scores requires separate model/input rights review |

**Two critical scientific cautions:**

1. **The six TDC tasks are not all "human clinical outcomes."** Only `DILI` measures human liver injury; `hERG` is an *in vitro* cardiac channel assay, `AMES` is a bacterial mutagenesis assay, `LD50_Zhu` is a rat oral lethality assay, and `Lipophilicity_AZ` / `Solubility_AqSolDB` are physicochemical properties.
2. **Watch opposite toxicity signs and plan-vs.-raw discrepancies.** Higher `LD50_Zhu` (`-log10(mol/kg)`) means *more* toxic, whereas higher `ADORE` (`log10(mg/L)`) means *less* toxic. Likewise, the plan's `29,945` TDC count and `95,191` LOTUS Plantae count were pre-snapshot estimates—never delete valid molecules to match them. Record both the plan figure and the actual reconciled snapshot counts (`29,975` raw TDC rows; `558,566` LOTUS `Archaeplastida` occurrences collapsing to `152,396` unique standardized structures).

## How to do this week's work

### 1. Update project dependencies and lockfile

**Where:** Your `verdemol/` repository (checked in `reference-implementation/`).

Parquet reading and writing require `pyarrow` and `pandas` alongside `rdkit`:

```toml
dependencies = [
    "rdkit>=2024.3.1,<=2025.3.6",
    "pandas>=2.2,<3",
    "pyarrow>=17.0,<27",
]
```

Also expose two console scripts in `[project.scripts]` alongside `verdemol-standardize`:

```toml
verdemol-fetch = "verdemol.data.fetchers:fetch_main"
verdemol-prepare = "verdemol.data.fetchers:prepare_main"
```

After editing `pyproject.toml`, update `uv.lock` and sync the `.venv`:

```sh
uv lock --project reference-implementation
uv sync --project reference-implementation --extra test --extra notebook --frozen
```

Verify the environment imports all three libraries cleanly:

```sh
reference-implementation/.venv/bin/python -c "import rdkit, pandas, pyarrow; print(rdkit.__version__, pandas.__version__, pyarrow.__version__)"
```

**Edge case & recovery:** A network timeout is a real failure, not permission to edit the lockfile by hand. Save the exact resolver error, fix the network/proxy/index path, rerun `uv lock`, and only then run `uv sync --frozen`. The checked lock and frozen sync must resolve the same project metadata.

### 2. Verify and fetch raw inputs from sources.tsv

**Where:** Repository root, reading [sources.tsv](../../datasets/sources.tsv) and caching raw bytes under the Git-ignored `datasets/raw/`.

Every upstream file in `sources.tsv` lists four tab-separated fields: `path`, `bytes`, `publisher_checksum` (`md5:<hex>` or `sha256:<hex>`), and `url` (`https://` only). In `src/verdemol/data/fetchers.py`, `load_sources_manifest` and `fetch_sources` enforce:

1. **Path containment:** Reject absolute paths or `..` segments (`destination.resolve().is_relative_to(cache_dir.resolve())`).
2. **Offline verification (`--check`):** Check that each file exists, matches `expected_bytes`, and matches its `MD5` or `SHA-256` digest via `hashlib.file_digest`.
3. **Refusal to overwrite corrupted cache:** If a local file already exists and fails size or checksum verification, raise `ValueError` rather than replacing it silently.
4. **Atomic downloads:** Stream missing files into a temporary file in `destination.parent`, verify bytes and digest first, and call `partial.replace(destination)` only after verification succeeds.

`parse_checksum` splits and validates `md5:`/`sha256:` records. `compute_file_digest` streams the raw bytes instead of loading a large archive. `verify_file` applies the expected byte count and checksum and returns `VerifiedSourceFile`. The fetch CLI `fetch_main` calls these helpers; the preparation CLI `prepare_main` is separate so raw-data checks and table preparation can be tested alone.

Run the offline check across all 18 files (`517,940,910` bytes total):

```sh
reference-implementation/.venv/bin/verdemol-fetch all --manifest datasets/sources.tsv --cache-dir datasets/raw --check
```

**Expected observation:** 18 `Verified ...` lines (7 ApisTox CSVs, 3 ADORE files including `adore_dataset.zip`, 6 TDC CSVs, 2 LOTUS `.csv.gz` archives) and exit code `0`.

**Edge case & recovery:** If one file was truncated or edited, `verdemol-fetch` exits `1` and prints the exact path, expected bytes/digest, and found bytes/digest. Delete only that broken cache file and re-run `python datasets/fetch.py <group>` to restore a verified copy.

### 3. Enforce the License Firewall and provenance manifest

**Where:** `src/verdemol/data/fetchers.py` (`TaskSpec` and `TASK_SPECS`) and [LICENSE_FIREWALL.md](../../LICENSE_FIREWALL.md).

Define one immutable `TaskSpec` entry for each of the nine assets (`apistox`, `adore`, `dili`, `herg`, `ames`, `ld50_zhu`, `lipophilicity_az`, `solubility_aqsoldb`, `lotus_plantae`). Every record explicitly tracks:

- `source_loader_id`, `source_version`, `source_url`, and `raw_relpaths`
- `task_type`, `endpoint_description`, `target_column`, `target_unit`, `target_direction`, and `plan_reference_rows`
- `split_fields`, `missing_value_rule`, and `duplicate_rule`
- `license_terms`, `attribution`, `commercial_use_allowed`, `redistribute_raw_allowed`, and `redistribute_derived_allowed`

When `prepare_datasets` builds Parquet tables, it serializes every `TaskSpec` into `provenance_manifest.json` next to the output files so downstream modeling and Week 16 publishing checks never lose track of data rights.

**Failure mode:** Never run `git add -f` on `datasets/raw/` or `artifacts/`. Confirm `python validation/validate_repo.py` reports zero License Firewall errors after every run.

### 4. Standardize and reconcile each source table into Parquet

**Where:** `src/verdemol/data/fetchers.py` (`prepare_apistox`, `prepare_adore`, `prepare_tdc_task`, `prepare_lotus_plantae`, and `prepare_datasets`), writing only to `reference-implementation/artifacts/week-02/` (or your local ignored `artifacts/` folder).

Every prepared Parquet table starts with the same 16 common columns: `row_id`, `task_id`, `source_group`, `source_row_index`, `source_record_id`, `input_smiles`, `canonical_smiles`, `inchikey`, `fragment_count`, `is_mixture`, `formal_charge_before`, `formal_charge_after`, `inchikey_group_size`, `is_duplicate_inchikey`, `has_label_conflict`, and `license_terms`.

Implement the data shapes before the loops:

- `SourceFileSpec` is the validated row from `sources.tsv`: relative path, expected bytes, publisher checksum and URL. `group` is its first path part.
- `VerifiedSourceFile` records the relative path, actual bytes and digest after a check.
- `TaskSpec` is immutable metadata for one task. Its fields are the scientific and rights contract listed in section 3.
- `RejectedRow` records `task_id`, source file, one-based CSV line, source ID, raw SMILES, raw target and reason.
- `PreparedTableReport` records raw/retained/rejected counts, duplicate/conflict groups, mixtures, output bytes, digest, re-read status and source-specific counts.

Use typed Arrow schemas rather than letting pandas guess. Mark IDs and source fields as strings, indexes as `int64`, fragment/charge counts as `int32`, flags as `bool`, binary targets as `int32`, and regression targets as `float64`. A non-null field must not accept `None`.

Apply each source's exact structural and schema rules:

- **ApisTox (`apistox.parquet`):** Standardize `dataset_final.csv` (`1,035` rows, `141` mixtures, `0` invalid, `0` duplicate InChIKeys) and join `split_maxmin`, `split_time`, and `split_random` (`"train"`/`"test"`) from the six split CSVs alongside `year`, `toxicity_type`, `source_db`, and `ppdb_level`. Fail immediately if any split file overlaps across train/test or omits a row.
- **ADORE (`adore.parquet`):** Stream `processed/ecotox_mortality_filtered.csv` (`33,448` rows) directly from `adore_dataset.zip` without unpacking the 2.75 GB archive. Drop the 1,020+ precomputed Mordred, mol2vec, and fingerprint columns (Week 04 computes VerdeMol's own features from `canonical_smiles`), keep `target` (`result_conc1_mean_log`, `log10(mg/L)`), `target_mol_log` (`log10(mol/L)`), `conc1_mean_mg_l`, `conc1_mean_mol_l`, `target_binary`, `result_endpoint` (`LC50`/`EC50`), `result_effect`, `result_obs_duration_mean`, `tax_group` (`fish`/`crusta`/`algae`), `tax_gs`, `species_number`, and `source_inchikey`. Join the challenge split columns from `t-F2F_mortality.csv`, `a-CA2F-same_mortality.csv`, and `a-CA2F-diff_mortality.csv` (using nullable strings so crustacean/algae rows stay `null` in `split_tf2f_*`). Notice that `32,757` rows share an InChIKey across different species, endpoints, or exposure durations—that is multi-species experimental diversity, not data corruption!
- **Six TDC tasks (`dili.parquet`, `herg.parquet`, `ames.parquet`, `ld50_zhu.parquet`, `lipophilicity_az.parquet`, `solubility_aqsoldb.parquet`):** Map both `Drug_ID,Drug,Y` and `ld50_zhu`'s `ID,X,Y`. Retain every valid row and annotate duplicates/conflicts (`herg` has 33 duplicate standardized InChIKey groups with 8 label conflicts; `ames` has 30 with 2 conflicts; `ld50_zhu` has 37 with 30 conflicts; `solubility_aqsoldb` has 7 with 7 conflicts). In `solubility_aqsoldb.csv` (`9,982` raw rows), two raw SMILES fail RDKit valence rules (`line 4794` and `line 5045`): quarantine them explicitly into `rejected_rows.parquet` when `quarantine_invalid=True`, or abort cleanly with zero output when `--strict` (`quarantine_invalid=False`) is passed.
- **LOTUS Plantae (`lotus_plantae.parquet`):** Stream `260413_frozen_metadata.csv.gz` (`709,740` total rows), count all kingdom buckets (`558,566` `Archaeplastida`, `59,594` missing, `57,029` `Fungi`, `34,551` `Metazoa`), retain only `organism_taxonomy_02kingdom == "Archaeplastida"` (using the biological taxonomy column `organism_taxonomy_02kingdom` and `"Archaeplastida"`, **not** the chemical ontology column `structure_taxonomy_classyfire_01kingdom` and not `"Plantae"`), and collapse plant occurrence rows by standardized `inchikey` (`152,396` unique plant structures) while preserving `occurrence_count`, `unique_organism_count`, `structure_wikidata`, `primary_organism_name`, `primary_organism_wikidata`, `primary_reference_doi`, `is_neem`, `is_karanja`, `neem_organism_wikidata`, and `karanja_organism_wikidata`.

The duplicate algorithm is the same for all labelled tables. Group retained row indexes by `inchikey`; set the group size and duplicate flag on every row. For binary data, a conflict exists when the group has more than one distinct target. For regression, one label is treated as different when the maximum minus minimum is greater than `1e-6`. This flag records uncertainty—it does not delete, average or round the original targets. `_SmilesCache` may remember standardization for an identical trimmed input string inside one preparation run; that saves time but does not cross from one run to another.

The target parsers reject blank text, non-numbers and non-finite `NaN`/infinity. Binary data accepts only numeric `0` or `1`. Regression requires a finite float. In strict mode, the first bad row raises a `ValueError` and preparation stops. In quarantine mode, append a complete `RejectedRow` and continue. Build the output Parquet only from retained records, then write `rejected_rows.parquet`, and check `retained + rejected == raw` before writing success evidence.

Run preparation after passing unit tests and the CPU lab:

```sh
reference-implementation/.venv/bin/verdemol-prepare \
  --group all \
  --raw-dir datasets/raw \
  --output-dir reference-implementation/artifacts/week-02 \
  --sources-manifest datasets/sources.tsv
```

### 5. Re-read Parquet tables, reconcile counts, and verify checksums

**Where:** `write_parquet_verified` and `verify_prepared_outputs` in `src/verdemol/data/fetchers.py`.

Never treat `pq.write_table(...)` returning without an exception as proof of a valid artifact. `write_parquet_verified` writes to `<file>.tmp`, atomically replaces `<file>`, immediately re-reads the Parquet file from disk with `pq.read_table`, verifies `re_read.num_rows == written_rows` and required columns, and records `parquet_bytes` and `sha256` in `provenance_manifest.json`.

Re-verify every saved Parquet file independently:

```sh
reference-implementation/.venv/bin/verdemol-prepare \
  --verify-only \
  --output-dir reference-implementation/artifacts/week-02
```

**Expected observation:** Nine `Verified <task_id>: <rows> rows (sha256:...)` lines, `retained + rejected == raw` for every task, and exit code `0`.

The CLI options form part of the teaching contract:

| Command option | Meaning |
|---|---|
| `--group` | `all`, `apistox`, `adore`, `tdc`, or `lotus` |
| `--raw-dir` | local verified source directory |
| `--output-dir` | ignored Week 02 artifact directory |
| `--sources-manifest` | pins paths, bytes, checksums and HTTPS URLs |
| `--skip-raw-check` | for controlled synthetic fixtures only; it is not a full-data shortcut |
| `--strict` | stop on first bad SMILES/target rather than quarantine |
| `--verify-only` | do no preparation; re-read saved outputs and compare manifest hashes/counts |

Keep `--strict` as a proof that failure is visible. Use normal quarantine for the two known TDC rows so every raw line is reconciled.

**Failure mode & recovery:** If any `.parquet` file is truncated or altered even by one byte, `verify_prepared_outputs` exits `1` with a size or `sha256` mismatch. Re-run `verdemol-prepare` for the affected `--group` from verified `datasets/raw/` rather than patching the Parquet file manually.

## Check it and hand it on

- **Self-check:** Can you explain why `MIT` code permission on PyTDC does not clear dataset redistribution? Can you state which direction means *higher toxicity* in `LD50_Zhu` vs. `ADORE`? Can you reconcile `9,982` raw rows in `Solubility_AqSolDB` into `9,980` retained + `2` quarantined?
- **Hand on to Week 03:** Nine verified compressed Parquet tables (`apistox`, `adore`, six TDC tasks, `lotus_plantae`), `rejected_rows.parquet`, and `provenance_manifest.json`—carrying deterministic `row_id`, `canonical_smiles`, `inchikey`, `is_mixture`, `has_label_conflict`, split/taxonomy columns, and License Firewall terms.

## Sources and course connections

- [Apache PyArrow Parquet documentation (v26.0.1 tested)](https://arrow.apache.org/docs/python/parquet.html) — typed columnar reading, Zstd compression, and schema verification.
- [ApisTox release (`commit 57c2c05`, Zenodo `11062077`)](https://doi.org/10.5281/zenodo.11062077) — honeybee acute toxicity and MaxMin/Time/Random splits under author `CC-BY-NC-4.0` terms.
- [ADORE Eawag ERIC deposit (`doi:10.25678/0008C9`)](https://doi.org/10.25678/0008C9) — aquatic ecotoxicology dataset (`CC-BY-4.0`) and `t-F2F` / `a-CA2F` challenges.
- [TDC Harvard Dataverse (`doi:10.7910/DVN/21LKWG`)](https://doi.org/10.7910/DVN/21LKWG) and [TDC ADME/Tox cards](https://tdcommons.ai/single_pred_tasks/tox/) — six fixed ADMET/toxicity endpoints.
- [LOTUS Wikidata frozen export (`2026-04-13`, Zenodo `19360665`)](https://doi.org/10.5281/zenodo.19360665) — plant natural-product occurrences (`CC-BY-4.0`).
- [CSTU curriculum map](../../SYLLABUS_MAPPING.md) — connects data lineage schemas and automated QA (`CSE 3101/3102`) with molar concentration and solubility units (`CHEM 1221/1222`).

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · **Contents:** [Contents](../../LEARNING_PATH.md)
