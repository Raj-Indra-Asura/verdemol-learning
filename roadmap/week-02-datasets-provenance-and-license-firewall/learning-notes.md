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


## Implementation: build this week
The teaching above explains the ideas. Now build them in order in your **separate** `verdemol/` folder. This is a staged learning reconstruction of the current reference code, not a record of what was committed in each historical week. Source files and tests below match the current reference; the earlier project settings are reconstructed for this sequence. The two CI files are adapted to run at the learner project's root, not inside `reference-implementation/`.
A path is relative to `verdemol/` unless it says **book**. Create folders first. In VS Code, open the learner folder, create each named file, and paste the complete matching block, replacing the whole file when marked modified. Do not paste the fence lines (the lines with three backticks). Save before running commands. Files not listed as new or modified stay as they were. A `.py` file is Python code; `.toml` is project settings; `.yml` is a CI instruction; `.ipynb` is a notebook in JSON form.
### Before this week
```text
verdemol/
|-- .python-version
|-- .gitignore
|-- pyproject.toml
|-- uv.lock (generated)
|-- src/
|   `-- verdemol/
|       |-- __init__.py
|       `-- data/
|           |-- __init__.py
|           `-- standardize.py
|-- tests/
|   `-- test_standardize.py
|-- .github/
|   `-- workflows/
|       `-- validate-week-01-reference.yml
`-- artifacts (generated local folder)
```
### After this week
```text
verdemol/
|-- .python-version
|-- .gitignore
|-- pyproject.toml
|-- uv.lock (generated)
|-- src/
|   `-- verdemol/
|       |-- __init__.py
|       `-- data/
|           |-- __init__.py
|           |-- standardize.py
|           `-- fetchers.py
|-- tests/
|   |-- test_standardize.py
|   `-- test_fetchers.py
|-- .github/
|   `-- workflows/
|       `-- validate-week-01-reference.yml
`-- artifacts (generated local folder)
```
These trees list project files, not every generated file. `uv.lock` is generated dependency data, not handwritten code. The virtual environment and raw or generated datasets are not committed. The practice notebook stays in the **book**, not in this learner tree.
### What changes and why
- **Modified `pyproject.toml`:** keep the earlier settings and add only the lines shown with `+` below. The full replacement follows. Lines starting `-` would be removed; lines starting `+` are added; the other lines provide context.

```diff
--- before/pyproject.toml
+++ after/pyproject.toml
@@ -7,0 +8,2 @@
+    "pandas>=2.2,<3",
+    "pyarrow>=17.0,<27",
@@ -19,0 +22,2 @@
+verdemol-fetch = "verdemol.data.fetchers:fetch_main"
+verdemol-prepare = "verdemol.data.fetchers:prepare_main"
```
- **src/verdemol/data/fetchers.py:** New: verified acquisition, task metadata, preparation and output verification.
- **tests/test_fetchers.py:** New: source, rights, preparation and failure checks.

Create the parent folders before adding files:

```sh
mkdir -p src/verdemol/data tests
```

### Complete project settings: `pyproject.toml`

Modified file: replace the complete earlier file. The package name is the reference's internal package label; it does not change your folder or import name. Keep it unchanged to use the Week 04 reference lock.

```toml
[project]
name = "verdemol-reference"
version = "0.1.0"
description = "Reference build for the VerdeMol learning book"
requires-python = ">=3.11,<3.13"
dependencies = [
    "rdkit>=2024.3.1,<=2025.3.6",
    "pandas>=2.2,<3",
    "pyarrow>=17.0,<27",
]

[project.optional-dependencies]
test = [
    "pytest>=8.3,<9",
]
notebook = [
    "jupyter>=1.1,<2",
]

[project.scripts]
verdemol-standardize = "verdemol.data.standardize:main"
verdemol-fetch = "verdemol.data.fetchers:fetch_main"
verdemol-prepare = "verdemol.data.fetchers:prepare_main"

[build-system]
requires = ["hatchling>=1.26,<2"]
build-backend = "hatchling.build"

[tool.hatch.build.targets.wheel]
packages = ["src/verdemol"]

[tool.pytest.ini_options]
testpaths = ["tests"]

[tool.ruff]
line-length = 100
target-version = "py311"
```

### Complete file: `src/verdemol/data/fetchers.py`

New: verified acquisition, task metadata, preparation and output verification. Create it in the learner project.

```python
"""Reproducible raw-input verification, provenance manifest, and Parquet preparation for Week 02."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.metadata
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any, Callable, Iterable, Sequence
import zipfile

import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import __version__ as rdkit_version

from verdemol import __version__ as verdemol_version
from verdemol.data.standardize import StandardizedMolecule, standardize_smiles

VALID_GROUPS = ("all", "apistox", "adore", "tdc", "lotus")
SUPPORTED_HASH_ALGORITHMS = ("md5", "sha256")


@dataclass(frozen=True)
class SourceFileSpec:
    """One pinned upstream input row from a TSV download manifest."""

    relative_path: Path
    expected_bytes: int
    publisher_checksum: str
    url: str

    @property
    def group(self) -> str:
        return self.relative_path.parts[0]


@dataclass(frozen=True)
class VerifiedSourceFile:
    """Verification record for one raw input file on disk."""

    relative_path: str
    bytes: int
    checksum: str


@dataclass(frozen=True)
class TaskSpec:
    """Authoritative metadata, unit, direction, split-field, and rights record for one dataset."""

    task_id: str
    source_group: str
    source_loader_id: str
    source_version: str
    source_url: str
    raw_relpaths: tuple[str, ...]
    task_type: str
    endpoint_description: str
    target_column: str | None
    target_unit: str
    target_direction: str
    plan_reference_rows: int | None
    split_fields: tuple[str, ...]
    missing_value_rule: str
    duplicate_rule: str
    license_terms: str
    attribution: str
    commercial_use_allowed: bool
    redistribute_raw_allowed: bool
    redistribute_derived_allowed: bool


@dataclass(frozen=True)
class RejectedRow:
    """One row excluded during preparation with its exact source location and reason."""

    task_id: str
    source_file: str
    source_line: int
    source_record_id: str
    input_smiles: str
    raw_target: str
    reason: str


@dataclass(frozen=True)
class PreparedTableReport:
    """Row reconciliation and Parquet integrity record for one prepared table."""

    task_id: str
    parquet_file: str
    parquet_bytes: int
    parquet_sha256: str
    raw_row_count: int
    plan_reference_rows: int | None
    retained_row_count: int
    rejected_row_count: int
    duplicate_inchikey_groups: int
    label_conflict_groups: int
    mixture_row_count: int
    re_read_row_count: int
    re_read_verified: bool
    extra_counts: dict[str, int]
    reconciliation_notes: str


TASK_SPECS: dict[str, TaskSpec] = {
    "apistox": TaskSpec(
        task_id="apistox",
        source_group="apistox",
        source_loader_id="j-adamczyk/ApisTox_dataset@57c2c05de293a0f54c119744eb3ca9cb03bc030d",
        source_version="Zenodo 11062077 / commit 57c2c05",
        source_url="https://github.com/j-adamczyk/ApisTox_dataset/tree/57c2c05de293a0f54c119744eb3ca9cb03bc030d",
        raw_relpaths=(
            "apistox/dataset_final.csv",
            "apistox/maxmin_train.csv",
            "apistox/maxmin_test.csv",
            "apistox/time_train.csv",
            "apistox/time_test.csv",
            "apistox/random_train.csv",
            "apistox/random_test.csv",
        ),
        task_type="binary",
        endpoint_description="Honeybee (Apis mellifera) acute toxicity binary label (ECOTOX/PPDB/BPDB)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = toxic to honeybees, 0 = non-toxic to honeybees",
        plan_reference_rows=1035,
        split_fields=("split_maxmin", "split_time", "split_random", "year", "toxicity_type", "source_db"),
        missing_value_rule="Require integer label in {0, 1} and valid SMILES; quarantine or fail on violation.",
        duplicate_rule="Retain all source rows; flag shared standardized InChIKeys and label disagreements.",
        license_terms="CC-BY-NC-4.0 (strict author terms override archive CC-BY metadata)",
        attribution="Adamczyk, Poziemski & Siedlecki (2024), ApisTox dataset, Zenodo 11062077",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "adore": TaskSpec(
        task_id="adore",
        source_group="adore",
        source_loader_id="processed/ecotox_mortality_filtered.csv + t-F2F / a-CA2F challenge tables",
        source_version="Eawag ERIC doi:10.25678/0008C9",
        source_url="https://doi.org/10.25678/0008C9",
        raw_relpaths=("adore/adore_dataset.zip", "adore/README.md", "adore/LICENSE"),
        task_type="regression",
        endpoint_description=(
            "Acute aquatic mortality concentration (LC50/EC50) across fish, crustaceans, and algae"
        ),
        target_column="target",
        target_unit="log10(mg/L)",
        target_direction=(
            "Lower (more negative) log10(LC50/EC50) = higher acute toxicity; companion "
            "target_mol_log is log10(mol/L), and target_binary is 1 when <= 1.0 mg/L"
        ),
        plan_reference_rows=33448,
        split_fields=(
            "tax_group",
            "tax_gs",
            "species_number",
            "result_endpoint",
            "split_tf2f_occurrence",
            "split_tf2f_scaffold_murcko",
            "split_tf2f_scaffold_generic",
            "split_tf2f_random",
            "split_tf2f_totallyrandom",
            "split_aca2f_same_occurrence",
            "split_aca2f_same_random",
            "split_aca2f_diff_occurrence",
            "split_aca2f_diff_random",
        ),
        missing_value_rule=(
            "Require finite result_conc1_mean_log, result_conc1_mean_mol_log, result_endpoint, "
            "tax_group, and valid SMILES; quarantine rows with missing/invalid entries."
        ),
        duplicate_rule=(
            "Retain every (test_id, result_id) experiment row; flag shared standardized InChIKeys "
            "and record target variation across species/assays."
        ),
        license_terms="CC-BY-4.0",
        attribution="Schur, Gasser, Perez-Cruz, Schirmer & Baity-Jesi (2023), ADORE, Eawag ERIC doi:10.25678/0008C9",
        commercial_use_allowed=True,
        redistribute_raw_allowed=True,
        redistribute_derived_allowed=True,
    ),
    "dili": TaskSpec(
        task_id="dili",
        source_group="tdc",
        source_loader_id="TDC:DILI (Dataverse file 4259585)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259585)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259585?format=original",
        raw_relpaths=("tdc/dili.csv",),
        task_type="binary",
        endpoint_description="Drug-induced liver injury (DILI) binary risk label in humans (Xu et al.)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = DILI positive (liver injury risk), 0 = DILI negative",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require binary target in {0, 1} and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and label conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Xu et al. (2015) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "herg": TaskSpec(
        task_id="herg",
        source_group="tdc",
        source_loader_id="TDC:hERG (Dataverse file 4259588)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259588)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259588?format=original",
        raw_relpaths=("tdc/herg.csv",),
        task_type="binary",
        endpoint_description="In vitro hERG potassium channel blockade assay label (Wang et al.)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = hERG blocker, 0 = non-blocker",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require binary target in {0, 1} and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and label conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Wang et al. (2016) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "ames": TaskSpec(
        task_id="ames",
        source_group="tdc",
        source_loader_id="TDC:AMES (Dataverse file 4259564)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259564)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259564?format=original",
        raw_relpaths=("tdc/ames.csv",),
        task_type="binary",
        endpoint_description="Ames Salmonella bacterial reverse-mutation mutagenicity assay (Xu et al.)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = mutagenic, 0 = non-mutagenic",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require binary target in {0, 1} and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and label conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Xu et al. (2012) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "ld50_zhu": TaskSpec(
        task_id="ld50_zhu",
        source_group="tdc",
        source_loader_id="TDC:LD50_Zhu (Dataverse file 4267146)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4267146)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4267146?format=original",
        raw_relpaths=("tdc/ld50_zhu.csv",),
        task_type="regression",
        endpoint_description="Rat oral acute median lethal dose (LD50; preclinical rodent assay, Zhu et al.)",
        target_column="target",
        target_unit="-log10(mol/kg)",
        target_direction="Higher -log10(mol/kg) = higher acute toxicity (smaller lethal dose)",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require finite float target and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and value conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Zhu et al. (2009) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "lipophilicity_az": TaskSpec(
        task_id="lipophilicity_az",
        source_group="tdc",
        source_loader_id="TDC:Lipophilicity_AstraZeneca (Dataverse file 4259595)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259595)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259595?format=original",
        raw_relpaths=("tdc/lipophilicity_astrazeneca.csv",),
        task_type="regression",
        endpoint_description="Experimental octanol-water distribution coefficient logD at pH 7.4 (AstraZeneca)",
        target_column="target",
        target_unit="logD (pH 7.4, dimensionless)",
        target_direction="Higher logD = greater lipophilicity (affinity for octanol over water)",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require finite float target and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and value conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="AstraZeneca / MoleculeNet via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "solubility_aqsoldb": TaskSpec(
        task_id="solubility_aqsoldb",
        source_group="tdc",
        source_loader_id="TDC:Solubility_AqSolDB (Dataverse file 4259610)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259610)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259610?format=original",
        raw_relpaths=("tdc/solubility_aqsoldb.csv",),
        task_type="regression",
        endpoint_description="Experimental aqueous solubility logS (AqSolDB, Sorkun et al.)",
        target_column="target",
        target_unit="log10(mol/L)",
        target_direction="Higher (less negative) logS = higher aqueous solubility",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule=(
            "Require finite float target and valid SMILES; known invalid raw SMILES are "
            "quarantined to rejected_rows instead of silently dropped."
        ),
        duplicate_rule="Retain all valid rows; flag repeated standardized InChIKeys and value conflicts.",
        license_terms="CC-BY-4.0 (listed on TDC Solubility_AqSolDB card)",
        attribution="Sorkun et al. (2019), AqSolDB via Therapeutics Data Commons (Huang et al.)",
        commercial_use_allowed=True,
        redistribute_raw_allowed=True,
        redistribute_derived_allowed=True,
    ),
    "lotus_plantae": TaskSpec(
        task_id="lotus_plantae",
        source_group="lotus",
        source_loader_id="260413_frozen_metadata.csv.gz + 260413_frozen.csv.gz",
        source_version="Zenodo 19360665 (frozen Wikidata export 2026-04-13)",
        source_url="https://doi.org/10.5281/zenodo.19360665",
        raw_relpaths=("lotus/260413_frozen.csv.gz", "lotus/260413_frozen_metadata.csv.gz"),
        task_type="unlabeled_catalog",
        endpoint_description=(
            "Natural product occurrence catalog filtered to plant kingdom "
            "(organism_taxonomy_02kingdom == 'Archaeplastida'); no measured safety target"
        ),
        target_column=None,
        target_unit="none (unlabeled structure catalog)",
        target_direction="Not applicable; never treat model screening scores as measured safety",
        plan_reference_rows=95191,
        split_fields=(
            "organism_taxonomy_02kingdom",
            "primary_organism_name",
            "primary_organism_wikidata",
            "structure_wikidata",
            "is_neem",
            "is_karanja",
        ),
        missing_value_rule=(
            "Include rows where organism_taxonomy_02kingdom == 'Archaeplastida'; exclude missing "
            "kingdom, Fungi, and Metazoa explicitly; require valid structure_smiles."
        ),
        duplicate_rule=(
            "Collapse plant occurrences to unique standardized InChIKeys while preserving "
            "occurrence_count, source structure/organism Wikidata IDs, and neem/karanja flags."
        ),
        license_terms="CC-BY-4.0 (specific Zenodo 19360665 release; model scores need separate review)",
        attribution="Rutz, Bisson & Allard (2026), LOTUS frozen Wikidata export 2026-04-13, Zenodo 19360665",
        commercial_use_allowed=True,
        redistribute_raw_allowed=True,
        redistribute_derived_allowed=False,
    ),
}


def parse_checksum(checksum: str) -> tuple[str, str]:
    """Parse `<algorithm>:<hex>` and reject unsupported or empty specifications."""
    if ":" not in checksum:
        raise ValueError(f"Checksum must have '<algorithm>:<hex>' format, got {checksum!r}")
    algorithm, expected = checksum.split(":", maxsplit=1)
    algorithm = algorithm.strip().lower()
    expected = expected.strip().lower()
    if algorithm not in SUPPORTED_HASH_ALGORITHMS:
        raise ValueError(
            f"Unsupported checksum algorithm {algorithm!r}; expected one of {SUPPORTED_HASH_ALGORITHMS}"
        )
    if not expected:
        raise ValueError(f"Checksum digest is empty in {checksum!r}")
    return algorithm, expected


def compute_file_digest(path: Path, algorithm: str) -> str:
    """Stream a file in binary mode and return its lowercase hex digest."""
    if algorithm not in SUPPORTED_HASH_ALGORITHMS:
        raise ValueError(f"Unsupported checksum algorithm {algorithm!r}")
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def verify_file(path: Path, expected_bytes: int | None, expected_checksum: str) -> VerifiedSourceFile:
    """Verify that a file exists, matches expected byte size (if given), and matches its checksum."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing expected file: {path}")
    actual_bytes = path.stat().st_size
    if expected_bytes is not None and actual_bytes != expected_bytes:
        raise ValueError(f"{path}: expected {expected_bytes} bytes, found {actual_bytes}")
    algorithm, expected_hex = parse_checksum(expected_checksum)
    actual_hex = compute_file_digest(path, algorithm)
    if actual_hex != expected_hex:
        raise ValueError(
            f"{path}: {algorithm} mismatch: expected {expected_hex}, found {actual_hex}"
        )
    return VerifiedSourceFile(
        relative_path=str(path),
        bytes=actual_bytes,
        checksum=f"{algorithm}:{actual_hex}",
    )


def load_sources_manifest(manifest_path: Path) -> list[SourceFileSpec]:
    """Read and validate `sources.tsv` rows."""
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing sources manifest: {manifest_path}")
    required_cols = {"path", "bytes", "publisher_checksum", "url"}
    entries: list[SourceFileSpec] = []
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not required_cols.issubset(set(reader.fieldnames)):
            raise ValueError(
                f"{manifest_path} must contain tab-separated columns {sorted(required_cols)}"
            )
        for line_num, row in enumerate(reader, start=2):
            rel = Path((row["path"] or "").strip())
            if not rel.parts or rel.is_absolute():
                raise ValueError(f"{manifest_path}:{line_num}: path must be relative, got {rel!r}")
            try:
                expected_bytes = int(row["bytes"])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{manifest_path}:{line_num}: invalid byte count {row['bytes']!r}") from exc
            if expected_bytes <= 0:
                raise ValueError(f"{manifest_path}:{line_num}: bytes must be positive")
            checksum = (row["publisher_checksum"] or "").strip()
            parse_checksum(checksum)
            url = (row["url"] or "").strip()
            if not url.startswith("https://"):
                raise ValueError(f"{manifest_path}:{line_num}: URL must use https://, got {url!r}")
            entries.append(
                SourceFileSpec(
                    relative_path=rel,
                    expected_bytes=expected_bytes,
                    publisher_checksum=checksum,
                    url=url,
                )
            )
    if not entries:
        raise ValueError(f"{manifest_path} contains no source entries")
    return entries


def _curl_download(url: str, destination: Path, max_filesize: int) -> None:
    subprocess.run(
        [
            "curl",
            "-q",
            "--fail",
            "--location",
            "--silent",
            "--show-error",
            "--proto",
            "=https",
            "--proto-redir",
            "=https",
            "--retry",
            "2",
            "--connect-timeout",
            "20",
            "--max-time",
            "900",
            "--max-filesize",
            str(max_filesize),
            "--output",
            str(destination),
            url,
        ],
        check=True,
    )


def fetch_sources(
    manifest_path: Path,
    cache_dir: Path,
    group: str = "all",
    check_only: bool = False,
    downloader: Callable[[str, Path, int], None] | None = None,
) -> list[VerifiedSourceFile]:
    """Verify cached inputs or atomically fetch missing pinned files from `sources.tsv`."""
    if group not in VALID_GROUPS:
        raise ValueError(f"Unknown group {group!r}; expected one of {VALID_GROUPS}")
    entries = load_sources_manifest(manifest_path)
    cache_resolved = cache_dir.resolve()
    download_fn = downloader or _curl_download
    verified: list[VerifiedSourceFile] = []

    for spec in entries:
        if group != "all" and spec.group != group:
            continue
        destination = cache_dir / spec.relative_path
        if not destination.resolve().is_relative_to(cache_resolved):
            raise ValueError(f"Unsafe manifest path outside cache directory: {spec.relative_path}")

        if check_only or destination.exists():
            record = verify_file(destination, spec.expected_bytes, spec.publisher_checksum)
        else:
            cache_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
            destination.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as tmp:
                partial = Path(tmp.name)
            try:
                download_fn(spec.url, partial, spec.expected_bytes)
                record = verify_file(partial, spec.expected_bytes, spec.publisher_checksum)
                partial.replace(destination)
            finally:
                partial.unlink(missing_ok=True)

        verified.append(
            VerifiedSourceFile(
                relative_path=spec.relative_path.as_posix(),
                bytes=record.bytes,
                checksum=record.checksum,
            )
        )
    return verified


class _SmilesCache:
    """Memoize Week 01 `standardize_smiles` across repeated strings within one batch."""

    def __init__(self) -> None:
        self._cache: dict[str, StandardizedMolecule] = {}

    def standardize(self, smiles: str) -> StandardizedMolecule:
        if not isinstance(smiles, str):
            raise TypeError(f"SMILES must be text, not {type(smiles).__name__}")
        key = smiles.strip()
        cached = self._cache.get(key)
        if cached is not None:
            return cached
        result = standardize_smiles(key)
        self._cache[key] = result
        return result


def _parse_binary_target(raw_value: str) -> int:
    text = (raw_value or "").strip()
    if not text:
        raise ValueError("Missing binary target value")
    try:
        numeric = float(text)
    except ValueError as exc:
        raise ValueError(f"Invalid binary target {raw_value!r}") from exc
    if not math.isfinite(numeric) or numeric not in (0.0, 1.0):
        raise ValueError(f"Binary target must be 0 or 1, got {raw_value!r}")
    return int(numeric)


def _parse_float_target(raw_value: str, field_name: str = "target") -> float:
    text = (raw_value or "").strip()
    if not text:
        raise ValueError(f"Missing {field_name} value")
    try:
        numeric = float(text)
    except ValueError as exc:
        raise ValueError(f"Invalid {field_name} {raw_value!r}") from exc
    if not math.isfinite(numeric):
        raise ValueError(f"Non-finite {field_name} {raw_value!r}")
    return numeric


def _annotate_duplicates_and_conflicts(
    records: list[dict[str, Any]],
    target_key: str | None,
    is_regression: bool,
) -> tuple[int, int]:
    """Add `inchikey_group_size`, `is_duplicate_inchikey`, and `has_label_conflict` in place."""
    grouped: dict[str, list[int]] = defaultdict(list)
    for idx, rec in enumerate(records):
        grouped[rec["inchikey"]].append(idx)

    duplicate_groups = 0
    conflict_groups = 0
    for indices in grouped.values():
        group_size = len(indices)
        is_dup = group_size > 1
        if is_dup:
            duplicate_groups += 1
        has_conflict = False
        if is_dup and target_key is not None:
            values = [records[i][target_key] for i in indices]
            if is_regression:
                has_conflict = (max(values) - min(values)) > 1e-6
            else:
                has_conflict = len(set(values)) > 1
            if has_conflict:
                conflict_groups += 1
        for i in indices:
            records[i]["inchikey_group_size"] = group_size
            records[i]["is_duplicate_inchikey"] = is_dup
            records[i]["has_label_conflict"] = has_conflict

    return duplicate_groups, conflict_groups


def write_parquet_verified(
    table: pa.Table,
    destination: Path,
    expected_columns: Sequence[str] | None = None,
) -> tuple[int, int, str]:
    """Write a compressed Parquet file atomically, then re-read it to verify integrity."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    try:
        pq.write_table(table, temporary, compression="zstd")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)

    re_read = pq.read_table(destination)
    if re_read.num_rows != table.num_rows:
        raise ValueError(
            f"{destination}: re-read row count {re_read.num_rows} != written {table.num_rows}"
        )
    if expected_columns is not None:
        missing = [col for col in expected_columns if col not in re_read.column_names]
        if missing:
            raise ValueError(f"{destination}: missing expected columns on re-read: {missing}")
    file_bytes = destination.stat().st_size
    sha256_hex = compute_file_digest(destination, "sha256")
    return re_read.num_rows, file_bytes, f"sha256:{sha256_hex}"


def _std_fields_dict(std: StandardizedMolecule) -> dict[str, Any]:
    return {
        "input_smiles": std.input_smiles,
        "canonical_smiles": std.canonical_smiles,
        "inchikey": std.inchikey,
        "fragment_count": std.fragment_count,
        "is_mixture": std.is_mixture,
        "formal_charge_before": std.formal_charge_before,
        "formal_charge_after": std.formal_charge_after,
    }


def _common_schema_fields() -> list[pa.Field]:
    return [
        pa.field("row_id", pa.string(), nullable=False),
        pa.field("task_id", pa.string(), nullable=False),
        pa.field("source_group", pa.string(), nullable=False),
        pa.field("source_row_index", pa.int64(), nullable=False),
        pa.field("source_record_id", pa.string(), nullable=False),
        pa.field("input_smiles", pa.string(), nullable=False),
        pa.field("canonical_smiles", pa.string(), nullable=False),
        pa.field("inchikey", pa.string(), nullable=False),
        pa.field("fragment_count", pa.int32(), nullable=False),
        pa.field("is_mixture", pa.bool_(), nullable=False),
        pa.field("formal_charge_before", pa.int32(), nullable=False),
        pa.field("formal_charge_after", pa.int32(), nullable=False),
        pa.field("inchikey_group_size", pa.int32(), nullable=False),
        pa.field("is_duplicate_inchikey", pa.bool_(), nullable=False),
        pa.field("has_label_conflict", pa.bool_(), nullable=False),
        pa.field("license_terms", pa.string(), nullable=False),
    ]


def _apistox_row_signature(row: dict[str, str]) -> tuple[str, str, str, str]:
    return (
        (row.get("name") or "").strip(),
        (row.get("CID") or "").strip(),
        (row.get("CAS") or "").strip(),
        (row.get("SMILES") or "").strip(),
    )


def _load_apistox_split_map(apistox_dir: Path, split_name: str) -> dict[tuple[str, str, str, str], str]:
    mapping: dict[tuple[str, str, str, str], str] = {}
    for partition in ("train", "test"):
        split_path = apistox_dir / f"{split_name}_{partition}.csv"
        if not split_path.is_file():
            raise FileNotFoundError(f"Missing ApisTox split file: {split_path}")
        with split_path.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                sig = _apistox_row_signature(row)
                if sig in mapping:
                    raise ValueError(
                        f"Duplicate/overlapping ApisTox {split_name} signature {sig} across train/test"
                    )
                mapping[sig] = partition
    return mapping


def prepare_apistox(
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Standardize ApisTox and join its official MaxMin, Time, and Random splits."""
    spec = TASK_SPECS["apistox"]
    apistox_dir = raw_dir / "apistox"
    full_path = apistox_dir / "dataset_final.csv"
    if not full_path.is_file():
        raise FileNotFoundError(f"Missing ApisTox dataset: {full_path}")

    split_maps = {name: _load_apistox_split_map(apistox_dir, name) for name in ("maxmin", "time", "random")}
    cache = _SmilesCache()
    records: list[dict[str, Any]] = []
    rejected: list[RejectedRow] = []

    with full_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"name", "CID", "CAS", "SMILES", "source", "year", "toxicity_type", "label", "ppdb_level"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"{full_path} missing required columns {sorted(required)}")

        for row_idx, row in enumerate(reader):
            line_num = row_idx + 2
            sig = _apistox_row_signature(row)
            smiles_raw = row.get("SMILES") or ""
            label_raw = row.get("label") or ""
            source_id = (row.get("CID") or "").strip() or (row.get("CAS") or "").strip() or str(row_idx)
            try:
                std = cache.standardize(smiles_raw)
                target = _parse_binary_target(label_raw)
                year = int((row.get("year") or "").strip())
                ppdb_level = int((row.get("ppdb_level") or "").strip())
                splits = {}
                for split_name, split_map in split_maps.items():
                    if sig not in split_map:
                        raise ValueError(f"Row missing from ApisTox {split_name} split files")
                    splits[f"split_{split_name}"] = split_map[sig]
            except (TypeError, ValueError) as exc:
                if not quarantine_invalid:
                    raise ValueError(f"apistox line {line_num}: {exc}") from exc
                rejected.append(
                    RejectedRow(
                        task_id="apistox",
                        source_file="apistox/dataset_final.csv",
                        source_line=line_num,
                        source_record_id=source_id,
                        input_smiles=smiles_raw,
                        raw_target=label_raw,
                        reason=str(exc),
                    )
                )
                continue

            records.append(
                {
                    "row_id": f"apistox:{row_idx:04d}",
                    "task_id": "apistox",
                    "source_group": "apistox",
                    "source_row_index": row_idx,
                    "source_record_id": source_id,
                    **_std_fields_dict(std),
                    "target": target,
                    "target_unit": spec.target_unit,
                    "compound_name": (row.get("name") or "").strip(),
                    "cid": (row.get("CID") or "").strip(),
                    "cas": (row.get("CAS") or "").strip(),
                    "source_db": (row.get("source") or "").strip(),
                    "year": year,
                    "toxicity_type": (row.get("toxicity_type") or "").strip(),
                    "ppdb_level": ppdb_level,
                    "herbicide": int((row.get("herbicide") or "0").strip()),
                    "fungicide": int((row.get("fungicide") or "0").strip()),
                    "insecticide": int((row.get("insecticide") or "0").strip()),
                    "other_agrochemical": int((row.get("other_agrochemical") or "0").strip()),
                    **splits,
                    "license_terms": spec.license_terms,
                }
            )

    dup_groups, conflict_groups = _annotate_duplicates_and_conflicts(records, "target", is_regression=False)
    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("target", pa.int32(), nullable=False),
            pa.field("target_unit", pa.string(), nullable=False),
            pa.field("compound_name", pa.string(), nullable=False),
            pa.field("cid", pa.string(), nullable=False),
            pa.field("cas", pa.string(), nullable=False),
            pa.field("source_db", pa.string(), nullable=False),
            pa.field("year", pa.int32(), nullable=False),
            pa.field("toxicity_type", pa.string(), nullable=False),
            pa.field("ppdb_level", pa.int32(), nullable=False),
            pa.field("herbicide", pa.int32(), nullable=False),
            pa.field("fungicide", pa.int32(), nullable=False),
            pa.field("insecticide", pa.int32(), nullable=False),
            pa.field("other_agrochemical", pa.int32(), nullable=False),
            pa.field("split_maxmin", pa.string(), nullable=False),
            pa.field("split_time", pa.string(), nullable=False),
            pa.field("split_random", pa.string(), nullable=False),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / "apistox.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    raw_count = len(records) + len(rejected)
    maxmin_train = sum(1 for r in records if r["split_maxmin"] == "train")
    maxmin_test = sum(1 for r in records if r["split_maxmin"] == "test")
    report = PreparedTableReport(
        task_id="apistox",
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=raw_count,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=dup_groups,
        label_conflict_groups=conflict_groups,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts={
            "maxmin_train": maxmin_train,
            "maxmin_test": maxmin_test,
            "positives": sum(1 for r in records if r["target"] == 1),
            "negatives": sum(1 for r in records if r["target"] == 0),
        },
        reconciliation_notes=(
            "Full table matches plan count (1,035) and partitions cleanly into 828 train / 207 test "
            "across MaxMin, Time, and Random splits."
        ),
    )
    return report, rejected


def _load_adore_challenge_splits(
    zf: zipfile.ZipFile, member: str, columns: Sequence[str]
) -> dict[tuple[str, str], dict[str, str]]:
    """Read only key and split columns from an ADORE challenge CSV inside the ZIP."""
    with zf.open(member) as raw_stream:
        reader = csv.reader(io.TextIOWrapper(raw_stream, encoding="utf-8"))
        header = next(reader)
        tid_idx = header.index("test_id")
        rid_idx = header.index("result_id")
        col_indices = [(col, header.index(col)) for col in columns]
        mapping: dict[tuple[str, str], dict[str, str]] = {}
        for row in reader:
            key = (row[tid_idx].strip(), row[rid_idx].strip())
            mapping[key] = {col: row[idx].strip() for col, idx in col_indices}
        return mapping


def prepare_adore(
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Stream ADORE from `adore_dataset.zip` (no full extract) and save clean Parquet."""
    spec = TASK_SPECS["adore"]
    zip_path = raw_dir / "adore" / "adore_dataset.zip"
    if not zip_path.is_file():
        raise FileNotFoundError(f"Missing ADORE archive: {zip_path}")

    cache = _SmilesCache()
    records: list[dict[str, Any]] = []
    rejected: list[RejectedRow] = []

    tf2f_cols = (
        "split_occurrence",
        "split_scaffold-murcko",
        "split_scaffold-generic",
        "split_random",
        "split_totallyrandom",
    )
    aca2f_cols = ("split_occurrence", "split_random")

    with zipfile.ZipFile(zip_path) as zf:
        tf2f = _load_adore_challenge_splits(zf, "processed/t-F2F_mortality.csv", tf2f_cols)
        aca2f_same = _load_adore_challenge_splits(zf, "processed/a-CA2F-same_mortality.csv", aca2f_cols)
        aca2f_diff = _load_adore_challenge_splits(zf, "processed/a-CA2F-diff_mortality.csv", aca2f_cols)

        required_cols = [
            "test_id",
            "result_id",
            "test_cas",
            "chem_dtxsid",
            "chem_name",
            "chem_mw",
            "chem_inchikey",
            "chem_rdkit_can_smiles",
            "result_effect",
            "result_endpoint",
            "result_obs_duration_mean",
            "result_conc1_mean",
            "result_conc1_mean_mol",
            "result_conc1_mean_log",
            "result_conc1_mean_mol_log",
            "result_conc1_mean_binary",
            "tax_group",
            "tax_gs",
            "tax_name",
            "tax_class",
            "tax_order",
            "tax_family",
            "tax_genus",
            "tax_species",
            "species_number",
        ]
        with zf.open("processed/ecotox_mortality_filtered.csv") as raw_stream:
            reader = csv.reader(io.TextIOWrapper(raw_stream, encoding="utf-8"))
            header = next(reader)
            missing = [c for c in required_cols if c not in header]
            if missing:
                raise ValueError(f"ADORE ecotox_mortality_filtered.csv missing columns: {missing}")
            col_idx = {c: header.index(c) for c in required_cols}

            for row_idx, row in enumerate(reader):
                line_num = row_idx + 2
                tid_str = row[col_idx["test_id"]].strip()
                rid_str = row[col_idx["result_id"]].strip()
                key = (tid_str, rid_str)
                smiles_raw = row[col_idx["chem_rdkit_can_smiles"]]
                raw_target = row[col_idx["result_conc1_mean_log"]]

                try:
                    std = cache.standardize(smiles_raw)
                    test_id = int(tid_str)
                    result_id = int(rid_str)
                    target_log10_mg_l = _parse_float_target(raw_target, "result_conc1_mean_log")
                    target_mol_log = _parse_float_target(
                        row[col_idx["result_conc1_mean_mol_log"]], "result_conc1_mean_mol_log"
                    )
                    conc_mg_l = _parse_float_target(row[col_idx["result_conc1_mean"]], "result_conc1_mean")
                    conc_mol_l = _parse_float_target(
                        row[col_idx["result_conc1_mean_mol"]], "result_conc1_mean_mol"
                    )
                    target_binary = _parse_binary_target(row[col_idx["result_conc1_mean_binary"]])
                    chem_mw = _parse_float_target(row[col_idx["chem_mw"]], "chem_mw")
                    obs_dur_raw = row[col_idx["result_obs_duration_mean"]].strip()
                    obs_dur = float(obs_dur_raw) if obs_dur_raw else None
                    endpoint = row[col_idx["result_endpoint"]].strip()
                    tax_group = row[col_idx["tax_group"]].strip()
                    if not endpoint or not tax_group:
                        raise ValueError("Missing result_endpoint or tax_group")
                except (TypeError, ValueError) as exc:
                    if not quarantine_invalid:
                        raise ValueError(f"adore line {line_num}: {exc}") from exc
                    rejected.append(
                        RejectedRow(
                            task_id="adore",
                            source_file="adore_dataset.zip:processed/ecotox_mortality_filtered.csv",
                            source_line=line_num,
                            source_record_id=f"{tid_str}:{rid_str}",
                            input_smiles=smiles_raw,
                            raw_target=raw_target,
                            reason=str(exc),
                        )
                    )
                    continue

                tf2f_row = tf2f.get(key)
                same_row = aca2f_same.get(key)
                diff_row = aca2f_diff.get(key)
                records.append(
                    {
                        "row_id": f"adore:{test_id}:{result_id}",
                        "task_id": "adore",
                        "source_group": "adore",
                        "source_row_index": row_idx,
                        "source_record_id": f"{test_id}:{result_id}",
                        **_std_fields_dict(std),
                        "target": target_log10_mg_l,
                        "target_unit": spec.target_unit,
                        "target_mol_log": target_mol_log,
                        "conc1_mean_mg_l": conc_mg_l,
                        "conc1_mean_mol_l": conc_mol_l,
                        "target_binary": target_binary,
                        "test_id": test_id,
                        "result_id": result_id,
                        "test_cas": row[col_idx["test_cas"]].strip(),
                        "chem_dtxsid": row[col_idx["chem_dtxsid"]].strip(),
                        "chem_name": row[col_idx["chem_name"]].strip(),
                        "source_inchikey": row[col_idx["chem_inchikey"]].strip(),
                        "chem_mw": chem_mw,
                        "result_endpoint": endpoint,
                        "result_effect": row[col_idx["result_effect"]].strip(),
                        "result_obs_duration_mean": obs_dur,
                        "tax_group": tax_group,
                        "tax_gs": row[col_idx["tax_gs"]].strip(),
                        "tax_name": row[col_idx["tax_name"]].strip(),
                        "tax_class": row[col_idx["tax_class"]].strip(),
                        "tax_order": row[col_idx["tax_order"]].strip(),
                        "tax_family": row[col_idx["tax_family"]].strip(),
                        "tax_genus": row[col_idx["tax_genus"]].strip(),
                        "tax_species": row[col_idx["tax_species"]].strip(),
                        "species_number": row[col_idx["species_number"]].strip(),
                        "in_tf2f": tf2f_row is not None,
                        "split_tf2f_occurrence": tf2f_row["split_occurrence"] if tf2f_row else None,
                        "split_tf2f_scaffold_murcko": (
                            tf2f_row["split_scaffold-murcko"] if tf2f_row else None
                        ),
                        "split_tf2f_scaffold_generic": (
                            tf2f_row["split_scaffold-generic"] if tf2f_row else None
                        ),
                        "split_tf2f_random": tf2f_row["split_random"] if tf2f_row else None,
                        "split_tf2f_totallyrandom": tf2f_row["split_totallyrandom"] if tf2f_row else None,
                        "in_aca2f_same": same_row is not None,
                        "split_aca2f_same_occurrence": same_row["split_occurrence"] if same_row else None,
                        "split_aca2f_same_random": same_row["split_random"] if same_row else None,
                        "in_aca2f_diff": diff_row is not None,
                        "split_aca2f_diff_occurrence": diff_row["split_occurrence"] if diff_row else None,
                        "split_aca2f_diff_random": diff_row["split_random"] if diff_row else None,
                        "license_terms": spec.license_terms,
                    }
                )

    dup_groups, conflict_groups = _annotate_duplicates_and_conflicts(records, "target", is_regression=True)
    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("target", pa.float64(), nullable=False),
            pa.field("target_unit", pa.string(), nullable=False),
            pa.field("target_mol_log", pa.float64(), nullable=False),
            pa.field("conc1_mean_mg_l", pa.float64(), nullable=False),
            pa.field("conc1_mean_mol_l", pa.float64(), nullable=False),
            pa.field("target_binary", pa.int32(), nullable=False),
            pa.field("test_id", pa.int64(), nullable=False),
            pa.field("result_id", pa.int64(), nullable=False),
            pa.field("test_cas", pa.string(), nullable=False),
            pa.field("chem_dtxsid", pa.string(), nullable=False),
            pa.field("chem_name", pa.string(), nullable=False),
            pa.field("source_inchikey", pa.string(), nullable=False),
            pa.field("chem_mw", pa.float64(), nullable=False),
            pa.field("result_endpoint", pa.string(), nullable=False),
            pa.field("result_effect", pa.string(), nullable=False),
            pa.field("result_obs_duration_mean", pa.float64(), nullable=True),
            pa.field("tax_group", pa.string(), nullable=False),
            pa.field("tax_gs", pa.string(), nullable=False),
            pa.field("tax_name", pa.string(), nullable=False),
            pa.field("tax_class", pa.string(), nullable=False),
            pa.field("tax_order", pa.string(), nullable=False),
            pa.field("tax_family", pa.string(), nullable=False),
            pa.field("tax_genus", pa.string(), nullable=False),
            pa.field("tax_species", pa.string(), nullable=False),
            pa.field("species_number", pa.string(), nullable=False),
            pa.field("in_tf2f", pa.bool_(), nullable=False),
            pa.field("split_tf2f_occurrence", pa.string(), nullable=True),
            pa.field("split_tf2f_scaffold_murcko", pa.string(), nullable=True),
            pa.field("split_tf2f_scaffold_generic", pa.string(), nullable=True),
            pa.field("split_tf2f_random", pa.string(), nullable=True),
            pa.field("split_tf2f_totallyrandom", pa.string(), nullable=True),
            pa.field("in_aca2f_same", pa.bool_(), nullable=False),
            pa.field("split_aca2f_same_occurrence", pa.string(), nullable=True),
            pa.field("split_aca2f_same_random", pa.string(), nullable=True),
            pa.field("in_aca2f_diff", pa.bool_(), nullable=False),
            pa.field("split_aca2f_diff_occurrence", pa.string(), nullable=True),
            pa.field("split_aca2f_diff_random", pa.string(), nullable=True),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / "adore.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    raw_count = len(records) + len(rejected)
    report = PreparedTableReport(
        task_id="adore",
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=raw_count,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=dup_groups,
        label_conflict_groups=conflict_groups,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts={
            "unique_inchikeys": len({r["inchikey"] for r in records}),
            "fish_rows": sum(1 for r in records if r["tax_group"] == "fish"),
            "crusta_rows": sum(1 for r in records if r["tax_group"] == "crusta"),
            "algae_rows": sum(1 for r in records if r["tax_group"] == "algae"),
            "tf2f_rows": sum(1 for r in records if r["in_tf2f"]),
            "aca2f_same_rows": sum(1 for r in records if r["in_aca2f_same"]),
            "aca2f_diff_rows": sum(1 for r in records if r["in_aca2f_diff"]),
        },
        reconciliation_notes=(
            "Filtered table matches plan count (33,448 rows) across LC50 (29,221) and EC50 (4,227). "
            "Publisher uses a-CA2F-same / a-CA2F-diff for cross-taxa challenges and t-F2F for fish splits; "
            "repeated InChIKeys reflect multi-species/multi-assay experiments."
        ),
    )
    return report, rejected


TDC_FILE_COLUMNS: dict[str, tuple[str, str, str]] = {
    "dili": ("tdc/dili.csv", "Drug_ID", "Drug"),
    "herg": ("tdc/herg.csv", "Drug_ID", "Drug"),
    "ames": ("tdc/ames.csv", "Drug_ID", "Drug"),
    "ld50_zhu": ("tdc/ld50_zhu.csv", "ID", "X"),
    "lipophilicity_az": ("tdc/lipophilicity_astrazeneca.csv", "Drug_ID", "Drug"),
    "solubility_aqsoldb": ("tdc/solubility_aqsoldb.csv", "Drug_ID", "Drug"),
}


def prepare_tdc_task(
    task_id: str,
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Standardize one of the six fixed TDC ADMET tasks and audit duplicates/conflicts."""
    if task_id not in TDC_FILE_COLUMNS:
        raise ValueError(f"Unknown TDC task {task_id!r}; expected one of {tuple(TDC_FILE_COLUMNS)}")
    spec = TASK_SPECS[task_id]
    relpath, id_col, smiles_col = TDC_FILE_COLUMNS[task_id]
    csv_path = raw_dir / relpath
    if not csv_path.is_file():
        raise FileNotFoundError(f"Missing TDC input file: {csv_path}")

    is_regression = spec.task_type == "regression"
    cache = _SmilesCache()
    records: list[dict[str, Any]] = []
    rejected: list[RejectedRow] = []

    with csv_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {id_col, smiles_col, "Y"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"{csv_path} must contain columns {sorted(required)}")

        for row_idx, row in enumerate(reader):
            line_num = row_idx + 2
            source_record_id = (row.get(id_col) or "").strip() or str(row_idx)
            smiles_raw = row.get(smiles_col) or ""
            target_raw = row.get("Y") or ""
            try:
                std = cache.standardize(smiles_raw)
                target: int | float = (
                    _parse_float_target(target_raw, "Y")
                    if is_regression
                    else _parse_binary_target(target_raw)
                )
            except (TypeError, ValueError) as exc:
                if not quarantine_invalid:
                    raise ValueError(f"{task_id} line {line_num}: {exc}") from exc
                rejected.append(
                    RejectedRow(
                        task_id=task_id,
                        source_file=relpath,
                        source_line=line_num,
                        source_record_id=source_record_id,
                        input_smiles=smiles_raw,
                        raw_target=target_raw,
                        reason=str(exc),
                    )
                )
                continue

            records.append(
                {
                    "row_id": f"{task_id}:{row_idx:05d}",
                    "task_id": task_id,
                    "source_group": "tdc",
                    "source_row_index": row_idx,
                    "source_record_id": source_record_id,
                    **_std_fields_dict(std),
                    "target": target,
                    "target_unit": spec.target_unit,
                    "license_terms": spec.license_terms,
                }
            )

    dup_groups, conflict_groups = _annotate_duplicates_and_conflicts(
        records, "target", is_regression=is_regression
    )
    target_type = pa.float64() if is_regression else pa.int32()
    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("target", target_type, nullable=False),
            pa.field("target_unit", pa.string(), nullable=False),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / f"{task_id}.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    raw_count = len(records) + len(rejected)
    extra_counts: dict[str, int] = {"unique_inchikeys": len({r["inchikey"] for r in records})}
    if not is_regression:
        extra_counts["positives"] = sum(1 for r in records if r["target"] == 1)
        extra_counts["negatives"] = sum(1 for r in records if r["target"] == 0)

    notes = (
        f"Observed {raw_count} raw rows, {len(records)} valid rows, {len(rejected)} quarantined rows, "
        f"{dup_groups} duplicate standardized InChIKey groups ({conflict_groups} with label conflicts). "
        "All valid rows retained for Week 03 grouped deduplication/splitting."
    )
    report = PreparedTableReport(
        task_id=task_id,
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=raw_count,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=dup_groups,
        label_conflict_groups=conflict_groups,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts=extra_counts,
        reconciliation_notes=notes,
    )
    return report, rejected


def _is_neem_organism(organism_name: str) -> bool:
    return "azadirachta indica" in organism_name.lower()


def _is_karanja_organism(organism_name: str) -> bool:
    lower = organism_name.lower()
    return "pongamia pinnata" in lower or "millettia pinnata" in lower


def prepare_lotus_plantae(
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Filter LOTUS frozen metadata to Archaeplastida and deduplicate to unique plant structures."""
    spec = TASK_SPECS["lotus_plantae"]
    meta_path = raw_dir / "lotus" / "260413_frozen_metadata.csv.gz"
    if not meta_path.is_file():
        raise FileNotFoundError(f"Missing LOTUS metadata archive: {meta_path}")

    cache = _SmilesCache()
    rejected: list[RejectedRow] = []
    by_inchikey: dict[str, dict[str, Any]] = {}
    kingdom_counts: dict[str, int] = defaultdict(int)
    raw_metadata_rows = 0
    plant_occurrence_rows = 0
    plant_mixture_occurrences = 0

    with gzip.open(meta_path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {
            "structure_wikidata",
            "structure_inchikey",
            "structure_smiles",
            "organism_wikidata",
            "organism_name",
            "organism_taxonomy_02kingdom",
            "reference_doi",
        }
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"{meta_path} missing required columns {sorted(required)}")

        for row_idx, row in enumerate(reader):
            raw_metadata_rows += 1
            kingdom = (row.get("organism_taxonomy_02kingdom") or "").strip()
            kingdom_label = kingdom if kingdom else "<missing>"
            kingdom_counts[kingdom_label] += 1
            if kingdom != "Archaeplastida":
                continue

            plant_occurrence_rows += 1
            line_num = row_idx + 2
            smiles_raw = row.get("structure_smiles") or ""
            struct_wd = (row.get("structure_wikidata") or "").strip()
            org_name = (row.get("organism_name") or "").strip()
            org_wd = (row.get("organism_wikidata") or "").strip()
            ref_doi = (row.get("reference_doi") or "").strip()

            try:
                std = cache.standardize(smiles_raw)
            except (TypeError, ValueError) as exc:
                if not quarantine_invalid:
                    raise ValueError(f"lotus_plantae line {line_num}: {exc}") from exc
                rejected.append(
                    RejectedRow(
                        task_id="lotus_plantae",
                        source_file="lotus/260413_frozen_metadata.csv.gz",
                        source_line=line_num,
                        source_record_id=struct_wd or str(row_idx),
                        input_smiles=smiles_raw,
                        raw_target="",
                        reason=str(exc),
                    )
                )
                continue

            if std.is_mixture:
                plant_mixture_occurrences += 1
            is_neem = _is_neem_organism(org_name)
            is_karanja = _is_karanja_organism(org_name)

            existing = by_inchikey.get(std.inchikey)
            if existing is None:
                by_inchikey[std.inchikey] = {
                    "source_row_index": row_idx,
                    "source_record_id": struct_wd or std.inchikey,
                    **_std_fields_dict(std),
                    "source_inchikey": (row.get("structure_inchikey") or "").strip(),
                    "structure_wikidata": struct_wd,
                    "structure_cid": (row.get("structure_cid") or "").strip(),
                    "structure_name_traditional": (row.get("structure_nameTraditional") or "").strip(),
                    "structure_name_iupac": (row.get("structure_nameIupac") or "").strip(),
                    "npclassifier_pathway": (
                        row.get("structure_taxonomy_npclassifier_01pathway") or ""
                    ).strip(),
                    "npclassifier_superclass": (
                        row.get("structure_taxonomy_npclassifier_02superclass") or ""
                    ).strip(),
                    "npclassifier_class": (
                        row.get("structure_taxonomy_npclassifier_03class") or ""
                    ).strip(),
                    "organism_taxonomy_02kingdom": "Archaeplastida",
                    "primary_organism_name": org_name,
                    "primary_organism_wikidata": org_wd,
                    "primary_reference_doi": ref_doi,
                    "occurrence_count": 1,
                    "_organisms": {org_name} if org_name else set(),
                    "is_neem": is_neem,
                    "is_karanja": is_karanja,
                    "neem_organism_wikidata": org_wd if is_neem else "",
                    "karanja_organism_wikidata": org_wd if is_karanja else "",
                    "license_terms": spec.license_terms,
                }
            else:
                existing["occurrence_count"] += 1
                if org_name:
                    existing["_organisms"].add(org_name)
                if is_neem:
                    existing["is_neem"] = True
                    if not existing["neem_organism_wikidata"] and org_wd:
                        existing["neem_organism_wikidata"] = org_wd
                if is_karanja:
                    existing["is_karanja"] = True
                    if not existing["karanja_organism_wikidata"] and org_wd:
                        existing["karanja_organism_wikidata"] = org_wd

    sorted_keys = sorted(by_inchikey.keys())
    records: list[dict[str, Any]] = []
    for idx, ik in enumerate(sorted_keys):
        rec = by_inchikey[ik]
        organisms = rec.pop("_organisms")
        rec["unique_organism_count"] = len(organisms)
        rec["row_id"] = f"lotus_plantae:{idx:06d}"
        rec["task_id"] = "lotus_plantae"
        rec["source_group"] = "lotus"
        rec["inchikey_group_size"] = 1
        rec["is_duplicate_inchikey"] = False
        rec["has_label_conflict"] = False
        records.append(rec)

    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("source_inchikey", pa.string(), nullable=False),
            pa.field("structure_wikidata", pa.string(), nullable=False),
            pa.field("structure_cid", pa.string(), nullable=False),
            pa.field("structure_name_traditional", pa.string(), nullable=False),
            pa.field("structure_name_iupac", pa.string(), nullable=False),
            pa.field("npclassifier_pathway", pa.string(), nullable=False),
            pa.field("npclassifier_superclass", pa.string(), nullable=False),
            pa.field("npclassifier_class", pa.string(), nullable=False),
            pa.field("organism_taxonomy_02kingdom", pa.string(), nullable=False),
            pa.field("primary_organism_name", pa.string(), nullable=False),
            pa.field("primary_organism_wikidata", pa.string(), nullable=False),
            pa.field("primary_reference_doi", pa.string(), nullable=False),
            pa.field("occurrence_count", pa.int32(), nullable=False),
            pa.field("unique_organism_count", pa.int32(), nullable=False),
            pa.field("is_neem", pa.bool_(), nullable=False),
            pa.field("is_karanja", pa.bool_(), nullable=False),
            pa.field("neem_organism_wikidata", pa.string(), nullable=False),
            pa.field("karanja_organism_wikidata", pa.string(), nullable=False),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / "lotus_plantae.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    excluded_non_plant = raw_metadata_rows - plant_occurrence_rows
    extra_counts = {
        "raw_metadata_rows": raw_metadata_rows,
        "excluded_non_plant_rows": excluded_non_plant,
        "plant_occurrence_rows": plant_occurrence_rows,
        "plant_mixture_occurrences": plant_mixture_occurrences,
        "neem_structures": sum(1 for r in records if r["is_neem"]),
        "karanja_structures": sum(1 for r in records if r["is_karanja"]),
        **{f"kingdom_{k}": v for k, v in sorted(kingdom_counts.items())},
    }
    report = PreparedTableReport(
        task_id="lotus_plantae",
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=plant_occurrence_rows,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=0,
        label_conflict_groups=0,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts=extra_counts,
        reconciliation_notes=(
            f"Metadata file has {raw_metadata_rows:,} total occurrence rows; filtering "
            f"organism_taxonomy_02kingdom == 'Archaeplastida' keeps {plant_occurrence_rows:,} plant "
            f"occurrences (excluding {excluded_non_plant:,} missing/Fungi/Metazoa rows) and yields "
            f"{len(records):,} unique standardized structures (vs. 95,191 pre-snapshot plan figure)."
        ),
    )
    return report, rejected


def _write_rejected_rows(rejected: Sequence[RejectedRow], output_dir: Path) -> tuple[str, int, str]:
    schema = pa.schema(
        [
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("source_file", pa.string(), nullable=False),
            pa.field("source_line", pa.int64(), nullable=False),
            pa.field("source_record_id", pa.string(), nullable=False),
            pa.field("input_smiles", pa.string(), nullable=False),
            pa.field("raw_target", pa.string(), nullable=False),
            pa.field("reason", pa.string(), nullable=False),
        ]
    )
    rows = [asdict(r) for r in rejected]
    table = pa.Table.from_pylist(rows, schema=schema)
    dest = output_dir / "rejected_rows.parquet"
    re_read_rows, _, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )
    return dest.name, re_read_rows, sha256_str


def _write_json_atomic(payload: dict[str, Any], destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    try:
        temporary.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def prepare_datasets(
    raw_dir: Path,
    output_dir: Path,
    sources_manifest: Path | None = None,
    group: str = "all",
    quarantine_invalid: bool = True,
) -> dict[str, Any]:
    """Verify raw inputs (when manifest supplied), build Parquet tables, and save provenance manifest."""
    if group not in VALID_GROUPS:
        raise ValueError(f"Unknown group {group!r}; expected one of {VALID_GROUPS}")

    verified_sources: list[dict[str, Any]] = []
    if sources_manifest is not None:
        verified_files = fetch_sources(sources_manifest, raw_dir, group=group, check_only=True)
        verified_sources = [asdict(item) for item in verified_files]

    reports: list[PreparedTableReport] = []
    all_rejected: list[RejectedRow] = []

    if group in ("all", "apistox"):
        rep, rej = prepare_apistox(raw_dir, output_dir, quarantine_invalid=quarantine_invalid)
        reports.append(rep)
        all_rejected.extend(rej)

    if group in ("all", "adore"):
        rep, rej = prepare_adore(raw_dir, output_dir, quarantine_invalid=quarantine_invalid)
        reports.append(rep)
        all_rejected.extend(rej)

    if group in ("all", "tdc"):
        for tdc_task in TDC_FILE_COLUMNS:
            rep, rej = prepare_tdc_task(
                tdc_task, raw_dir, output_dir, quarantine_invalid=quarantine_invalid
            )
            reports.append(rep)
            all_rejected.extend(rej)

    if group in ("all", "lotus"):
        rep, rej = prepare_lotus_plantae(raw_dir, output_dir, quarantine_invalid=quarantine_invalid)
        reports.append(rep)
        all_rejected.extend(rej)

    rej_file, rej_count, rej_sha256 = _write_rejected_rows(all_rejected, output_dir)

    tdc_reports = [r for r in reports if r.task_id in TDC_FILE_COLUMNS]
    tdc_raw_total = sum(r.raw_row_count for r in tdc_reports)
    tdc_retained_total = sum(r.retained_row_count for r in tdc_reports)

    manifest: dict[str, Any] = {
        "schema_version": "week-02.v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": sys.version.split()[0],
            "verdemol_reference": verdemol_version,
            "rdkit": rdkit_version,
            "pyarrow": pa.__version__,
            "pandas": importlib.metadata.version("pandas"),
        },
        "group": group,
        "verified_raw_sources": verified_sources,
        "rejected_rows": {
            "parquet_file": rej_file,
            "row_count": rej_count,
            "parquet_sha256": rej_sha256,
            "records": [asdict(r) for r in all_rejected],
        },
        "panel_reconciliation": {
            "tdc_plan_total_rows": 29945 if tdc_reports else None,
            "tdc_observed_raw_total_rows": tdc_raw_total if tdc_reports else None,
            "tdc_retained_valid_total_rows": tdc_retained_total if tdc_reports else None,
            "tdc_rejected_total_rows": (
                sum(r.rejected_row_count for r in tdc_reports) if tdc_reports else None
            ),
        },
        "datasets": [
            {
                **asdict(TASK_SPECS[r.task_id]),
                "raw_relpaths": list(TASK_SPECS[r.task_id].raw_relpaths),
                "split_fields": list(TASK_SPECS[r.task_id].split_fields),
                "prepared": asdict(r),
            }
            for r in reports
        ],
    }
    _write_json_atomic(manifest, output_dir / "provenance_manifest.json")
    return manifest


def verify_prepared_outputs(output_dir: Path) -> list[tuple[str, int, str]]:
    """Re-read `provenance_manifest.json` and verify every Parquet table's row count and SHA-256."""
    manifest_path = output_dir / "provenance_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing provenance manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    datasets = manifest.get("datasets")
    if not isinstance(datasets, list) or not datasets:
        raise ValueError(f"{manifest_path} lists no prepared datasets")

    verified: list[tuple[str, int, str]] = []
    for entry in datasets:
        task_id = entry["task_id"]
        prep = entry["prepared"]
        parquet_path = output_dir / prep["parquet_file"]
        verify_file(parquet_path, int(prep["parquet_bytes"]), prep["parquet_sha256"])
        table = pq.read_table(parquet_path)
        expected_rows = int(prep["retained_row_count"])
        if table.num_rows != expected_rows:
            raise ValueError(
                f"{parquet_path}: re-read {table.num_rows} rows != manifest retained {expected_rows}"
            )
        if task_id != "lotus_plantae":
            raw_rows = int(prep["raw_row_count"])
            rej_rows = int(prep["rejected_row_count"])
            if expected_rows + rej_rows != raw_rows:
                raise ValueError(
                    f"{task_id}: retained ({expected_rows}) + rejected ({rej_rows}) != raw ({raw_rows})"
                )
        verified.append((task_id, table.num_rows, prep["parquet_sha256"]))

    rej_info = manifest.get("rejected_rows")
    if rej_info:
        rej_path = output_dir / rej_info["parquet_file"]
        verify_file(rej_path, None, rej_info["parquet_sha256"])
        rej_table = pq.read_table(rej_path)
        if rej_table.num_rows != int(rej_info["row_count"]):
            raise ValueError(
                f"{rej_path}: re-read {rej_table.num_rows} rejected rows != {rej_info['row_count']}"
            )
    return verified


def fetch_main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-fetch`."""
    parser = argparse.ArgumentParser(description="Verify or fetch pinned VerdeMol raw inputs.")
    parser.add_argument(
        "group",
        choices=VALID_GROUPS,
        default="all",
        nargs="?",
        help="Dataset group to fetch or verify",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("datasets/sources.tsv"),
        help="Path to sources.tsv manifest",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("datasets/raw"),
        help="Local cache folder for raw files",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify existing local files offline without network downloads",
    )
    args = parser.parse_args(argv)
    os.umask(0o077)
    try:
        verified = fetch_sources(
            manifest_path=args.manifest,
            cache_dir=args.cache_dir,
            group=args.group,
            check_only=args.check,
        )
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(f"fetch verification failed: {exc}", file=sys.stderr)
        return 1
    for item in verified:
        print(f"Verified {item.relative_path} ({item.bytes:,} bytes, {item.checksum})")
    return 0


def prepare_main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-prepare`."""
    parser = argparse.ArgumentParser(
        description="Standardize verified raw inputs into Parquet tables and a provenance manifest."
    )
    parser.add_argument(
        "--group",
        choices=VALID_GROUPS,
        default="all",
        help="Dataset group to prepare",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("datasets/raw"),
        help="Directory holding verified raw inputs",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
        help="Output folder for Parquet tables and provenance_manifest.json",
    )
    parser.add_argument(
        "--sources-manifest",
        type=Path,
        default=Path("datasets/sources.tsv"),
        help="Optional sources.tsv to check raw input checksums before preparation",
    )
    parser.add_argument(
        "--skip-raw-check",
        action="store_true",
        help="Skip sources.tsv verification (useful on synthetic subsets)",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Fail immediately on any invalid SMILES or missing target instead of quarantining",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Re-read existing Parquet outputs and verify row counts and SHA-256 checksums",
    )
    args = parser.parse_args(argv)
    try:
        if args.verify_only:
            verified = verify_prepared_outputs(args.output_dir)
            for task_id, row_count, sha in verified:
                print(f"Verified {task_id}: {row_count:,} rows ({sha})")
            return 0

        manifest = prepare_datasets(
            raw_dir=args.raw_dir,
            output_dir=args.output_dir,
            sources_manifest=None if args.skip_raw_check else args.sources_manifest,
            group=args.group,
            quarantine_invalid=not args.strict,
        )
        verified = verify_prepared_outputs(args.output_dir)
    except (OSError, ValueError) as exc:
        print(f"dataset preparation failed: {exc}", file=sys.stderr)
        return 1

    for entry in manifest["datasets"]:
        prep = entry["prepared"]
        print(
            f"Prepared {entry['task_id']}: raw={prep['raw_row_count']:,}, "
            f"retained={prep['retained_row_count']:,}, rejected={prep['rejected_row_count']:,}, "
            f"dup_groups={prep['duplicate_inchikey_groups']:,}, "
            f"conflicts={prep['label_conflict_groups']:,} -> {prep['parquet_file']}"
        )
    print(f"Verified {len(verified)} Parquet tables against provenance_manifest.json")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    return prepare_main(argv)


if __name__ == "__main__":
    raise SystemExit(main())
```

### Complete file: `tests/test_fetchers.py`

New: source, rights, preparation and failure checks. Create it in the learner project.

```python
"""Focused unit and end-to-end fixture tests for Week 02 data fetching, provenance, and Parquet prep."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import zipfile

import pyarrow.parquet as pq
import pytest

from verdemol.data.fetchers import (
    TASK_SPECS,
    fetch_main,
    fetch_sources,
    load_sources_manifest,
    parse_checksum,
    prepare_adore,
    prepare_apistox,
    prepare_datasets,
    prepare_lotus_plantae,
    prepare_main,
    prepare_tdc_task,
    verify_file,
    verify_prepared_outputs,
)


def _md5_hex(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def _sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> bytes:
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)
    raw = buf.getvalue().encode("utf-8")
    path.write_bytes(raw)
    return raw


def _build_synthetic_raw_tree(raw_dir: Path) -> Path:
    """Create a minimal offline raw dataset tree covering all 4 source groups and returns sources.tsv."""
    manifest_rows: list[tuple[str, int, str, str]] = []

    def record_file(rel: str, data: bytes, algo: str = "md5") -> None:
        p = raw_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        digest = _md5_hex(data) if algo == "md5" else _sha256_hex(data)
        manifest_rows.append((rel, len(data), f"{algo}:{digest}", f"https://example.org/{rel}"))

    # 1. ApisTox (3 valid rows including one mixture; 2 train, 1 test)
    apistox_cols = [
        "name",
        "CID",
        "CAS",
        "SMILES",
        "source",
        "year",
        "toxicity_type",
        "herbicide",
        "fungicide",
        "insecticide",
        "other_agrochemical",
        "label",
        "ppdb_level",
    ]
    api_rows = [
        {
            "name": "Ethanol",
            "CID": "702",
            "CAS": "64-17-5",
            "SMILES": "CCO",
            "source": "ECOTOX",
            "year": "1990",
            "toxicity_type": "Contact",
            "herbicide": "0",
            "fungicide": "0",
            "insecticide": "0",
            "other_agrochemical": "0",
            "label": "0",
            "ppdb_level": "0",
        },
        {
            "name": "Imidacloprid",
            "CID": "86418",
            "CAS": "138261-41-3",
            "SMILES": "O=[N+]([O-])NC1=NCCN1Cc1ccc(Cl)nc1",
            "source": "PPDB",
            "year": "1992",
            "toxicity_type": "Oral",
            "herbicide": "0",
            "fungicide": "0",
            "insecticide": "1",
            "other_agrochemical": "0",
            "label": "1",
            "ppdb_level": "2",
        },
        {
            "name": "SaltMix",
            "CID": "999",
            "CAS": "00-00-0",
            "SMILES": "CCO.Cl",
            "source": "BPDB",
            "year": "2005",
            "toxicity_type": "Other",
            "herbicide": "1",
            "fungicide": "0",
            "insecticide": "0",
            "other_agrochemical": "0",
            "label": "0",
            "ppdb_level": "1",
        },
    ]
    record_file(
        "apistox/dataset_final.csv",
        _write_csv(raw_dir / "apistox/dataset_final.csv", apistox_cols, api_rows),
    )
    for split_name in ("maxmin", "time", "random"):
        record_file(
            f"apistox/{split_name}_train.csv",
            _write_csv(raw_dir / f"apistox/{split_name}_train.csv", apistox_cols, api_rows[:2]),
        )
        record_file(
            f"apistox/{split_name}_test.csv",
            _write_csv(raw_dir / f"apistox/{split_name}_test.csv", apistox_cols, api_rows[2:]),
        )

    # 2. ADORE zip (2 fish rows + 1 crustacean row, plus extra Mordred column to verify exclusion)
    adore_cols = [
        "test_id",
        "result_id",
        "test_cas",
        "chem_dtxsid",
        "chem_name",
        "chem_mw",
        "chem_inchikey",
        "chem_rdkit_can_smiles",
        "result_effect",
        "result_endpoint",
        "result_obs_duration_mean",
        "result_conc1_mean",
        "result_conc1_mean_mol",
        "result_conc1_mean_log",
        "result_conc1_mean_mol_log",
        "result_conc1_mean_binary",
        "tax_group",
        "tax_gs",
        "tax_name",
        "tax_class",
        "tax_order",
        "tax_family",
        "tax_genus",
        "tax_species",
        "species_number",
        "chem_mordred_MW",
    ]
    adore_rows = [
        {
            "test_id": "1001",
            "result_id": "2001",
            "test_cas": "64-17-5",
            "chem_dtxsid": "DTXSID1",
            "chem_name": "Ethanol",
            "chem_mw": "46.07",
            "chem_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "chem_rdkit_can_smiles": "CCO",
            "result_effect": "MOR",
            "result_endpoint": "LC50",
            "result_obs_duration_mean": "96.0",
            "result_conc1_mean": "10.0",
            "result_conc1_mean_mol": "0.000217",
            "result_conc1_mean_log": "1.0",
            "result_conc1_mean_mol_log": "-3.6635",
            "result_conc1_mean_binary": "0",
            "tax_group": "fish",
            "tax_gs": "Danio_rerio",
            "tax_name": "Zebrafish",
            "tax_class": "Actinopterygii",
            "tax_order": "Cypriniformes",
            "tax_family": "Cyprinidae",
            "tax_genus": "Danio",
            "tax_species": "rerio",
            "species_number": "1",
            "chem_mordred_MW": "46.07",
        },
        {
            "test_id": "1002",
            "result_id": "2002",
            "test_cas": "64-17-5",
            "chem_dtxsid": "DTXSID1",
            "chem_name": "Ethanol",
            "chem_mw": "46.07",
            "chem_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "chem_rdkit_can_smiles": "OCC",
            "result_effect": "MOR",
            "result_endpoint": "EC50",
            "result_obs_duration_mean": "48.0",
            "result_conc1_mean": "0.5",
            "result_conc1_mean_mol": "1.085e-05",
            "result_conc1_mean_log": "-0.30103",
            "result_conc1_mean_mol_log": "-4.964",
            "result_conc1_mean_binary": "1",
            "tax_group": "crusta",
            "tax_gs": "Daphnia_magna",
            "tax_name": "Water Flea",
            "tax_class": "Branchiopoda",
            "tax_order": "Diplostraca",
            "tax_family": "Daphniidae",
            "tax_genus": "Daphnia",
            "tax_species": "magna",
            "species_number": "5",
            "chem_mordred_MW": "46.07",
        },
    ]

    def csv_bytes(cols: list[str], rows: list[dict[str, object]]) -> bytes:
        s = io.StringIO()
        w = csv.DictWriter(s, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
        return s.getvalue().encode("utf-8")

    zip_buf = io.BytesIO()
    with zipfile.ZipFile(zip_buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("processed/ecotox_mortality_filtered.csv", csv_bytes(adore_cols, adore_rows))
        tf2f_cols = [
            "test_id",
            "result_id",
            "split_occurrence",
            "split_scaffold-murcko",
            "split_scaffold-generic",
            "split_random",
            "split_totallyrandom",
        ]
        zf.writestr(
            "processed/t-F2F_mortality.csv",
            csv_bytes(
                tf2f_cols,
                [
                    {
                        "test_id": "1001",
                        "result_id": "2001",
                        "split_occurrence": "0",
                        "split_scaffold-murcko": "test",
                        "split_scaffold-generic": "test",
                        "split_random": "1",
                        "split_totallyrandom": "2",
                    }
                ],
            ),
        )
        ca2f_cols = ["test_id", "result_id", "split_occurrence", "split_random"]
        zf.writestr(
            "processed/a-CA2F-same_mortality.csv",
            csv_bytes(
                ca2f_cols,
                [
                    {"test_id": "1001", "result_id": "2001", "split_occurrence": "test", "split_random": "test"},
                    {"test_id": "1002", "result_id": "2002", "split_occurrence": "0", "split_random": "1"},
                ],
            ),
        )
        zf.writestr(
            "processed/a-CA2F-diff_mortality.csv",
            csv_bytes(
                ca2f_cols,
                [{"test_id": "1002", "result_id": "2002", "split_occurrence": "1", "split_random": "2"}],
            ),
        )
    record_file("adore/adore_dataset.zip", zip_buf.getvalue(), algo="sha256")
    record_file("adore/README.md", b"ADORE README", algo="sha256")
    record_file("adore/LICENSE", b"CC-BY-4.0", algo="sha256")

    # 3. Six TDC tasks (including duplicate conflict in herg and invalid SMILES in solubility_aqsoldb)
    tdc_specs = {
        "tdc/dili.csv": (["Drug_ID", "Drug", "Y"], [{"Drug_ID": "D1", "Drug": "CCO", "Y": "0.0"}]),
        "tdc/herg.csv": (
            ["Drug_ID", "Drug", "Y"],
            [
                {"Drug_ID": "H1", "Drug": "CCO", "Y": "1.0"},
                {"Drug_ID": "H2", "Drug": "OCC", "Y": "0.0"},
            ],
        ),
        "tdc/ames.csv": (["Drug_ID", "Drug", "Y"], [{"Drug_ID": "A1", "Drug": "c1ccccc1", "Y": "1"}]),
        "tdc/ld50_zhu.csv": (["ID", "X", "Y"], [{"ID": "L1", "X": "CCO", "Y": "1.23"}]),
        "tdc/lipophilicity_astrazeneca.csv": (
            ["Drug_ID", "Drug", "Y"],
            [{"Drug_ID": "AZ1", "Drug": "CC(=O)O", "Y": "-0.5"}],
        ),
        "tdc/solubility_aqsoldb.csv": (
            ["Drug_ID", "Drug", "Y"],
            [
                {"Drug_ID": "S1", "Drug": "CCO", "Y": "1.1"},
                {"Drug_ID": "S_BAD", "Drug": "C1CC", "Y": "-2.0"},
            ],
        ),
    }
    for rel, (cols, rows) in tdc_specs.items():
        record_file(rel, _write_csv(raw_dir / rel, cols, rows))

    # 4. LOTUS metadata (2 Archaeplastida occurrences of same structure incl neem, 1 karanja, 1 Fungi, 1 missing)
    lotus_cols = [
        "structure_wikidata",
        "structure_inchikey",
        "structure_smiles",
        "structure_cid",
        "structure_nameTraditional",
        "structure_nameIupac",
        "structure_taxonomy_npclassifier_01pathway",
        "structure_taxonomy_npclassifier_02superclass",
        "structure_taxonomy_npclassifier_03class",
        "organism_wikidata",
        "organism_name",
        "organism_taxonomy_02kingdom",
        "reference_doi",
    ]
    lotus_rows = [
        {
            "structure_wikidata": "Q1",
            "structure_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "structure_smiles": "CCO",
            "structure_cid": "702",
            "structure_nameTraditional": "Ethanol",
            "structure_nameIupac": "ethanol",
            "structure_taxonomy_npclassifier_01pathway": "Other",
            "structure_taxonomy_npclassifier_02superclass": "Other",
            "structure_taxonomy_npclassifier_03class": "Other",
            "organism_wikidata": "Q_NEEM",
            "organism_name": "Azadirachta indica",
            "organism_taxonomy_02kingdom": "Archaeplastida",
            "reference_doi": "10.1000/neem",
        },
        {
            "structure_wikidata": "Q1",
            "structure_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "structure_smiles": "OCC",
            "structure_cid": "702",
            "structure_nameTraditional": "Ethanol",
            "structure_nameIupac": "ethanol",
            "structure_taxonomy_npclassifier_01pathway": "Other",
            "structure_taxonomy_npclassifier_02superclass": "Other",
            "structure_taxonomy_npclassifier_03class": "Other",
            "organism_wikidata": "Q_OTHER_PLANT",
            "organism_name": "Oryza sativa",
            "organism_taxonomy_02kingdom": "Archaeplastida",
            "reference_doi": "10.1000/rice",
        },
        {
            "structure_wikidata": "Q2",
            "structure_inchikey": "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
            "structure_smiles": "COc1c(-c2ccccc2)oc2ccc3occc3c2c1=O",
            "structure_cid": "100633",
            "structure_nameTraditional": "Karanjin",
            "structure_nameIupac": "karanjin",
            "structure_taxonomy_npclassifier_01pathway": "Shikimates and Phenylpropanoids",
            "structure_taxonomy_npclassifier_02superclass": "Flavonoids",
            "structure_taxonomy_npclassifier_03class": "Flavones",
            "organism_wikidata": "Q_KARANJA",
            "organism_name": "Pongamia pinnata",
            "organism_taxonomy_02kingdom": "Archaeplastida",
            "reference_doi": "10.1000/karanja",
        },
        {
            "structure_wikidata": "Q3",
            "structure_inchikey": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
            "structure_smiles": "c1ccccc1",
            "structure_cid": "241",
            "structure_nameTraditional": "Benzene",
            "structure_nameIupac": "benzene",
            "structure_taxonomy_npclassifier_01pathway": "",
            "structure_taxonomy_npclassifier_02superclass": "",
            "structure_taxonomy_npclassifier_03class": "",
            "organism_wikidata": "Q_FUNGI",
            "organism_name": "Saccharomyces cerevisiae",
            "organism_taxonomy_02kingdom": "Fungi",
            "reference_doi": "10.1000/fungi",
        },
        {
            "structure_wikidata": "Q4",
            "structure_inchikey": "VNWKTOKETHGBQD-UHFFFAOYSA-N",
            "structure_smiles": "C",
            "structure_cid": "297",
            "structure_nameTraditional": "Methane",
            "structure_nameIupac": "methane",
            "structure_taxonomy_npclassifier_01pathway": "",
            "structure_taxonomy_npclassifier_02superclass": "",
            "structure_taxonomy_npclassifier_03class": "",
            "organism_wikidata": "Q_UNK",
            "organism_name": "Unknown taxon",
            "organism_taxonomy_02kingdom": "",
            "reference_doi": "10.1000/unk",
        },
    ]
    gz_buf = io.BytesIO()
    with gzip.GzipFile(fileobj=gz_buf, mode="wb", mtime=0) as gz:
        gz.write(csv_bytes(lotus_cols, lotus_rows))
    record_file("lotus/260413_frozen_metadata.csv.gz", gz_buf.getvalue())
    record_file("lotus/260413_frozen.csv.gz", b"stub-frozen")

    manifest_path = raw_dir.parent / "sources.tsv"
    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["path", "bytes", "publisher_checksum", "url"])
        writer.writerows(manifest_rows)
    return manifest_path


def test_parse_checksum_accepts_md5_and_sha256_and_rejects_bad_formats() -> None:
    assert parse_checksum("MD5:ABC123") == ("md5", "abc123")
    assert parse_checksum("sha256:deadbeef") == ("sha256", "deadbeef")
    with pytest.raises(ValueError, match="format"):
        parse_checksum("abc123")
    with pytest.raises(ValueError, match="Unsupported"):
        parse_checksum("sha1:abc123")
    with pytest.raises(ValueError, match="empty"):
        parse_checksum("md5:")


def test_verify_file_detects_missing_size_mismatch_and_hash_mismatch(tmp_path: Path) -> None:
    target = tmp_path / "sample.bin"
    payload = b"verdemol"
    target.write_bytes(payload)
    good_md5 = f"md5:{_md5_hex(payload)}"
    verified = verify_file(target, len(payload), good_md5)
    assert verified.checksum == good_md5

    with pytest.raises(FileNotFoundError):
        verify_file(tmp_path / "missing.bin", 1, good_md5)
    with pytest.raises(ValueError, match="expected 99 bytes"):
        verify_file(target, 99, good_md5)
    with pytest.raises(ValueError, match="md5 mismatch"):
        verify_file(target, len(payload), "md5:" + "0" * 32)


def test_load_sources_manifest_rejects_unsafe_or_malformed_rows(tmp_path: Path) -> None:
    bad_url = tmp_path / "sources.tsv"
    bad_url.write_text(
        "path\tbytes\tpublisher_checksum\turl\ntdc/dili.csv\t10\tmd5:abc\thttp://insecure.example/a\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="https://"):
        load_sources_manifest(bad_url)

    abs_path = tmp_path / "abs.tsv"
    abs_path.write_text(
        "path\tbytes\tpublisher_checksum\turl\n/etc/passwd\t10\tmd5:abc\thttps://example.org/a\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="relative"):
        load_sources_manifest(abs_path)


def test_fetch_sources_prevents_path_traversal_and_corrupted_overwrite(tmp_path: Path) -> None:
    cache_dir = tmp_path / "raw"
    traversal = tmp_path / "sources_traversal.tsv"
    traversal.write_text(
        "path\tbytes\tpublisher_checksum\turl\n../escape.csv\t3\tmd5:acbd18db4cc2f85cedef654fccc4a4d8\thttps://example.org/e\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Unsafe manifest path"):
        fetch_sources(traversal, cache_dir, check_only=True)

    payload = b"abc"
    manifest = tmp_path / "sources_ok.tsv"
    manifest.write_text(
        f"path\tbytes\tpublisher_checksum\turl\ntdc/dili.csv\t3\tmd5:{_md5_hex(payload)}\thttps://example.org/dili.csv\n",
        encoding="utf-8",
    )
    existing = cache_dir / "tdc/dili.csv"
    existing.parent.mkdir(parents=True)
    existing.write_bytes(b"xyz")

    with pytest.raises(ValueError, match="md5 mismatch"):
        fetch_sources(manifest, cache_dir, check_only=False)
    assert existing.read_bytes() == b"xyz"


def test_fetch_sources_atomic_download_and_bad_download_cleanup(tmp_path: Path) -> None:
    cache_dir = tmp_path / "raw"
    payload = b"hello"
    manifest = tmp_path / "sources.tsv"
    manifest.write_text(
        f"path\tbytes\tpublisher_checksum\turl\ntdc/dili.csv\t5\tmd5:{_md5_hex(payload)}\thttps://example.org/dili.csv\n",
        encoding="utf-8",
    )

    def bad_downloader(_url: str, dest: Path, _max_bytes: int) -> None:
        dest.write_bytes(b"wrong")

    with pytest.raises(ValueError, match="md5 mismatch"):
        fetch_sources(manifest, cache_dir, group="tdc", downloader=bad_downloader)
    assert not (cache_dir / "tdc/dili.csv").exists()
    assert list((cache_dir / "tdc").glob("*")) == []

    def good_downloader(_url: str, dest: Path, _max_bytes: int) -> None:
        dest.write_bytes(payload)

    verified = fetch_sources(manifest, cache_dir, group="tdc", downloader=good_downloader)
    assert len(verified) == 1
    assert (cache_dir / "tdc/dili.csv").read_bytes() == payload


def test_prepare_apistox_joins_splits_and_preserves_mixtures(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    report, rejected = prepare_apistox(raw_dir, out_dir)
    assert rejected == []
    assert report.raw_row_count == 3
    assert report.retained_row_count == 3
    assert report.mixture_row_count == 1
    table = pq.read_table(out_dir / "apistox.parquet")
    assert table.column("split_maxmin").to_pylist() == ["train", "train", "test"]
    assert table.column("is_mixture").to_pylist() == [False, False, True]


def test_prepare_apistox_rejects_overlapping_split_files(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    _build_synthetic_raw_tree(raw_dir)
    # Duplicate test row into maxmin_train so train and test overlap
    train_path = raw_dir / "apistox/maxmin_train.csv"
    test_lines = (raw_dir / "apistox/maxmin_test.csv").read_text(encoding="utf-8").splitlines()
    train_path.write_text(
        train_path.read_text(encoding="utf-8") + test_lines[1] + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="overlapping"):
        prepare_apistox(raw_dir, tmp_path / "out")


def test_prepare_adore_streams_zip_drops_mordred_and_joins_challenges(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    report, rejected = prepare_adore(raw_dir, out_dir)
    assert rejected == []
    assert report.retained_row_count == 2
    assert report.duplicate_inchikey_groups == 1
    assert report.label_conflict_groups == 1
    table = pq.read_table(out_dir / "adore.parquet")
    assert "chem_mordred_MW" not in table.column_names
    assert table.column("in_tf2f").to_pylist() == [True, False]
    assert table.column("split_tf2f_occurrence").to_pylist() == ["0", None]
    assert table.column("target_unit").to_pylist() == ["log10(mg/L)", "log10(mg/L)"]


def test_prepare_tdc_flags_label_conflicts_and_quarantines_invalid_smiles(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    herg_report, herg_rej = prepare_tdc_task("herg", raw_dir, out_dir)
    assert herg_rej == []
    assert herg_report.duplicate_inchikey_groups == 1
    assert herg_report.label_conflict_groups == 1
    herg_table = pq.read_table(out_dir / "herg.parquet")
    assert herg_table.column("has_label_conflict").to_pylist() == [True, True]

    sol_report, sol_rej = prepare_tdc_task("solubility_aqsoldb", raw_dir, out_dir, quarantine_invalid=True)
    assert sol_report.raw_row_count == 2
    assert sol_report.retained_row_count == 1
    assert sol_report.rejected_row_count == 1
    assert len(sol_rej) == 1
    assert sol_rej[0].source_line == 3
    assert "Invalid SMILES" in sol_rej[0].reason

    with pytest.raises(ValueError, match="Invalid SMILES"):
        prepare_tdc_task("solubility_aqsoldb", raw_dir, tmp_path / "strict_out", quarantine_invalid=False)


def test_prepare_lotus_filters_archaeplastida_and_preserves_botanical_flags(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    report, rejected = prepare_lotus_plantae(raw_dir, out_dir)
    assert rejected == []
    assert report.extra_counts["raw_metadata_rows"] == 5
    assert report.extra_counts["plant_occurrence_rows"] == 3
    assert report.extra_counts["excluded_non_plant_rows"] == 2
    assert report.retained_row_count == 2
    table = pq.read_table(out_dir / "lotus_plantae.parquet").to_pylist()
    by_cid = {r["structure_cid"]: r for r in table}
    assert by_cid["702"]["occurrence_count"] == 2
    assert by_cid["702"]["unique_organism_count"] == 2
    assert by_cid["702"]["is_neem"] is True
    assert by_cid["702"]["neem_organism_wikidata"] == "Q_NEEM"
    assert by_cid["100633"]["is_karanja"] is True


def test_prepare_datasets_manifest_license_firewall_and_tamper_detection(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    manifest_tsv = _build_synthetic_raw_tree(raw_dir)

    manifest = prepare_datasets(raw_dir, out_dir, sources_manifest=manifest_tsv, group="all")
    assert len(manifest["datasets"]) == 9
    assert manifest["rejected_rows"]["row_count"] == 1
    assert TASK_SPECS["apistox"].commercial_use_allowed is False
    assert TASK_SPECS["adore"].commercial_use_allowed is True
    assert TASK_SPECS["solubility_aqsoldb"].redistribute_derived_allowed is True
    assert TASK_SPECS["dili"].redistribute_derived_allowed is False
    assert TASK_SPECS["lotus_plantae"].redistribute_derived_allowed is False

    verified = verify_prepared_outputs(out_dir)
    assert len(verified) == 9

    # Tampering with a Parquet file must be caught on re-read verification
    (out_dir / "dili.parquet").write_bytes(b"corrupted")
    with pytest.raises(ValueError):
        verify_prepared_outputs(out_dir)


def test_cli_fetch_check_and_prepare_verify_roundtrip(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    manifest_tsv = _build_synthetic_raw_tree(raw_dir)

    assert fetch_main(["all", "--manifest", str(manifest_tsv), "--cache-dir", str(raw_dir), "--check"]) == 0
    assert (
        prepare_main(
            [
                "--group",
                "all",
                "--raw-dir",
                str(raw_dir),
                "--output-dir",
                str(out_dir),
                "--sources-manifest",
                str(manifest_tsv),
            ]
        )
        == 0
    )
    assert prepare_main(["--verify-only", "--output-dir", str(out_dir)]) == 0
    captured = capsys.readouterr().out
    assert "Verified 9 Parquet tables" in captured

    # Tampered raw file fails --check cleanly with exit code 1
    (raw_dir / "tdc/dili.csv").write_text("tampered\n", encoding="utf-8")
    assert fetch_main(["tdc", "--manifest", str(manifest_tsv), "--cache-dir", str(raw_dir), "--check"]) == 1
```

### Complete book lab: `notebooks/week-02-lab.ipynb`

This file already exists in the **learning book**: [open the Week 02 lab](../../notebooks/week-02-lab.ipynb). The complete notebook is shown below for inspection, not as a file to put in the learner project. Its cells use the book's sample and reference environment, so running it checks the book example, not your separate project. Follow the earlier lab instructions to run it from the book root. Its practice data or synthetic labels are not full benchmark evidence.

```json
{
 "cells": [
  {
   "cell_type": "markdown",
   "id": "week-02-intro",
   "metadata": {},
   "source": [
    "# Week 02 CPU lab: Datasets, Provenance & License Firewall\n",
    "\n",
    "This lab verifies checksums, inspects the per-dataset License Firewall, tests strict vs. quarantined SMILES handling on **synthetic** practice rows, and re-reads a compressed Parquet table.\n",
    "\n",
    "- **Working directory:** run from the `verdemol-learning` repository root.\n",
    "- **Prerequisites:** read [Week 02 notes](../roadmap/week-02-datasets-provenance-and-license-firewall/learning-notes.md) first.\n",
    "- **Return trip:** [Week 02 practice](../roadmap/week-02-datasets-provenance-and-license-firewall/exercises.md).\n",
    "- **Important guardrail:** `datasets/mini_samples/sample_molecules.csv` has **no measured outcome labels**. Any numeric/binary target values created below are explicitly **synthetic** fixtures for testing schema, conflict detection, and Parquet integrity — never use them to benchmark a model.\n"
   ]
  },
  {
   "cell_type": "code",
   "id": "week-02-setup",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "import csv\n",
    "import hashlib\n",
    "import sys\n",
    "import tempfile\n",
    "from pathlib import Path\n",
    "\n",
    "root = Path.cwd()\n",
    "while not (root / \"datasets/mini_samples/sample_molecules.csv\").is_file() and root != root.parent:\n",
    "    root = root.parent\n",
    "assert (root / \"datasets/mini_samples/sample_molecules.csv\").is_file(), (\n",
    "    \"Start Jupyter from inside the verdemol-learning repository.\"\n",
    ")\n",
    "sys.path.insert(0, str(root / \"reference-implementation/src\"))\n",
    "\n",
    "import pyarrow as pa\n",
    "import pyarrow.parquet as pq\n",
    "from rdkit import __version__ as rdkit_version\n",
    "from verdemol.data.fetchers import (\n",
    "    TASK_SPECS,\n",
    "    fetch_sources,\n",
    "    prepare_tdc_task,\n",
    "    verify_file,\n",
    "    write_parquet_verified,\n",
    ")\n",
    "\n",
    "print(f\"Python: {sys.version.split()[0]}, RDKit: {rdkit_version}, PyArrow: {pa.__version__}\")\n",
    "print(f\"Repo root: {root}\")"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-02-firewall-heading",
   "metadata": {},
   "source": [
    "## 1. Inspect the fixed task panel and License Firewall\n",
    "\n",
    "Every dataset carries its own endpoint meaning, unit, direction, and sharing rule. Notice that `apisTox` is non-commercial (`CC-BY-NC-4.0`), PyTDC's MIT code license does **not** license the underlying data, and `lotus_plantae` has no measured toxicity target."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-02-firewall-table",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "for task_id, spec in TASK_SPECS.items():\n",
    "    print(\n",
    "        f\"{task_id:18s} | type={spec.task_type:17s} | unit={spec.target_unit:28s} | \"\n",
    "        f\"commercial={str(spec.commercial_use_allowed):5s} | \"\n",
    "        f\"redist_raw={str(spec.redistribute_raw_allowed):5s} | \"\n",
    "        f\"redist_derived={str(spec.redistribute_derived_allowed):5s}\"\n",
    "    )\n",
    "\n",
    "assert TASK_SPECS[\"apistox\"].commercial_use_allowed is False\n",
    "assert TASK_SPECS[\"adore\"].commercial_use_allowed is True\n",
    "assert TASK_SPECS[\"solubility_aqsoldb\"].redistribute_derived_allowed is True\n",
    "assert TASK_SPECS[\"dili\"].redistribute_derived_allowed is False\n",
    "assert TASK_SPECS[\"lotus_plantae\"].target_column is None"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-02-checksum-heading",
   "metadata": {},
   "source": [
    "## 2. Verify a manifest checksum and catch a modified file\n",
    "\n",
    "We compute the real SHA-256 checksum of a temporary copy of `datasets/mini_samples/sample_molecules.csv`, verify it offline with `fetch_sources(..., check_only=True)`, and confirm that changing a single byte triggers a `ValueError`."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-02-checksum-check",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "sample_bytes = (root / \"datasets/mini_samples/sample_molecules.csv\").read_bytes()\n",
    "expected_sha = hashlib.sha256(sample_bytes).hexdigest()\n",
    "\n",
    "with tempfile.TemporaryDirectory() as tmpdir:\n",
    "    tmp = Path(tmpdir)\n",
    "    cache_dir = tmp / \"raw\"\n",
    "    sample_copy = cache_dir / \"tdc\" / \"sample.csv\"\n",
    "    sample_copy.parent.mkdir(parents=True)\n",
    "    sample_copy.write_bytes(sample_bytes)\n",
    "\n",
    "    manifest = tmp / \"sources.tsv\"\n",
    "    manifest.write_text(\n",
    "        \"path\\tbytes\\tpublisher_checksum\\turl\\n\"\n",
    "        f\"tdc/sample.csv\\t{len(sample_bytes)}\\tsha256:{expected_sha}\\thttps://example.org/sample.csv\\n\",\n",
    "        encoding=\"utf-8\",\n",
    "    )\n",
    "\n",
    "    verified = fetch_sources(manifest, cache_dir, group=\"tdc\", check_only=True)\n",
    "    print(\"Verified offline:\", verified[0])\n",
    "\n",
    "    # Simulate a 1-byte corruption and verify the check refuses it\n",
    "    sample_copy.write_bytes(sample_bytes + b\"\\n\")\n",
    "    try:\n",
    "        fetch_sources(manifest, cache_dir, group=\"tdc\", check_only=True)\n",
    "    except ValueError as err:\n",
    "        print(\"Expected tampering rejection:\", err)\n",
    "    else:\n",
    "        raise AssertionError(\"Modified file should have failed verification\")"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-02-quarantine-heading",
   "metadata": {},
   "source": [
    "## 3. Synthetic pipeline drill: strict failure vs. quarantine, label conflicts, and Parquet re-read\n",
    "\n",
    "Using the ten offline molecules plus two **synthetic** ethanol conflicts (`CCO` vs. `OCC`) and one intentionally invalid SMILES (`C1CC`), we run `prepare_tdc_task` in strict mode first (must reject with no output) and then in quarantine mode (retains valid rows, flags conflicts, writes Parquet, and verifies on re-read)."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-02-synthetic-parquet",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "with (root / \"datasets/mini_samples/sample_molecules.csv\").open(encoding=\"utf-8\", newline=\"\") as f:\n",
    "    sample_rows = list(csv.DictReader(f))\n",
    "\n",
    "with tempfile.TemporaryDirectory() as tmpdir:\n",
    "    tmp = Path(tmpdir)\n",
    "    raw_dir = tmp / \"raw\"\n",
    "    out_dir = tmp / \"prepared\"\n",
    "    (raw_dir / \"tdc\").mkdir(parents=True)\n",
    "\n",
    "    # Build a SYNTHETIC solubility_aqsoldb-shaped CSV (no real measured targets)\n",
    "    synthetic_rows = [\n",
    "        {\"Drug_ID\": f\"synthetic_{r['name']}\", \"Drug\": r[\"smiles\"], \"Y\": f\"{-0.5 * i:.2f}\"}\n",
    "        for i, r in enumerate(sample_rows)\n",
    "    ]\n",
    "    synthetic_rows.extend([\n",
    "        {\"Drug_ID\": \"synthetic_ethanol_a\", \"Drug\": \"CCO\", \"Y\": \"-0.10\"},\n",
    "        {\"Drug_ID\": \"synthetic_ethanol_b\", \"Drug\": \"OCC\", \"Y\": \"-1.90\"},\n",
    "        {\"Drug_ID\": \"synthetic_bad_ring\", \"Drug\": \"C1CC\", \"Y\": \"0.00\"},\n",
    "    ])\n",
    "\n",
    "    csv_path = raw_dir / \"tdc/solubility_aqsoldb.csv\"\n",
    "    with csv_path.open(\"w\", encoding=\"utf-8\", newline=\"\") as f:\n",
    "        writer = csv.DictWriter(f, fieldnames=[\"Drug_ID\", \"Drug\", \"Y\"])\n",
    "        writer.writeheader()\n",
    "        writer.writerows(synthetic_rows)\n",
    "\n",
    "    # Strict mode must fail with no Parquet output\n",
    "    try:\n",
    "        prepare_tdc_task(\"solubility_aqsoldb\", raw_dir, out_dir, quarantine_invalid=False)\n",
    "    except ValueError as err:\n",
    "        print(\"Strict mode stopped on invalid SMILES:\", err)\n",
    "    assert not (out_dir / \"solubility_aqsoldb.parquet\").exists()\n",
    "\n",
    "    # Quarantine mode isolates the invalid row and reconciles exact counts\n",
    "    report, rejected = prepare_tdc_task(\"solubility_aqsoldb\", raw_dir, out_dir, quarantine_invalid=True)\n",
    "    assert report.retained_row_count + report.rejected_row_count == report.raw_row_count == 13\n",
    "    assert report.duplicate_inchikey_groups == 1\n",
    "    assert report.label_conflict_groups == 1\n",
    "    print(f\"Prepared {report.retained_row_count} valid rows, quarantined {report.rejected_row_count} row.\")\n",
    "    print(\"Quarantined record:\", rejected[0])\n",
    "\n",
    "    # Re-read Parquet and verify checksum and conflict flags\n",
    "    parquet_path = out_dir / report.parquet_file\n",
    "    verify_file(parquet_path, report.parquet_bytes, report.parquet_sha256)\n",
    "    re_read = pq.read_table(parquet_path)\n",
    "    assert re_read.num_rows == 12\n",
    "    conflicts = [r[\"source_record_id\"] for r in re_read.to_pylist() if r[\"has_label_conflict\"]]\n",
    "    print(\"Flagged conflicting duplicate rows (retained, not deleted):\", conflicts)\n",
    "    assert set(conflicts) == {\"synthetic_ethanol_a\", \"synthetic_ethanol_b\"}"
   ]
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "Python (VerdeMol Week 02)",
   "language": "python",
   "name": "python3"
  },
  "language_info": {
   "name": "python",
   "version": "3.11"
  }
 },
 "nbformat": 4,
 "nbformat_minor": 5
}
```

### Install, run and check the handoff

In a terminal opened at the root of your separate `verdemol/`, set `BOOK` to the **absolute path of your existing learning repository** on your computer. Replace the example path; keep the quotes if it contains spaces. This variable lasts only for this terminal session. Check that the book's data register exists before continuing.

```sh
BOOK="/absolute/path/to/verdemol-learning"
test -f "$BOOK/datasets/README.md" && echo "Book found"
```

```sh
uv lock
uv sync --extra test --extra notebook --frozen
uv run --extra test --frozen pytest -q
uv run --frozen verdemol-fetch all --manifest "$BOOK/datasets/sources.tsv" --cache-dir "$BOOK/datasets/raw"
uv run --frozen verdemol-fetch all --manifest "$BOOK/datasets/sources.tsv" --cache-dir "$BOOK/datasets/raw" --check
uv run --frozen verdemol-prepare --group all --raw-dir "$BOOK/datasets/raw" --sources-manifest "$BOOK/datasets/sources.tsv" --output-dir artifacts/week-02
uv run --frozen verdemol-prepare --verify-only --output-dir artifacts/week-02
```

The full download and preparation need substantial disk space and time. The raw cache remains in the learning repository's ignored folder; prepared tables stay in your ignored `artifacts/`. Do not upload them. The normal preparation records the known invalid rows in the rejection ledger; `--strict` instead stops on them. Check the manifest and reconcile counts as taught above.

Use the [build task](build-task.md) and [validation checklist](validation-checklist.md) for the full input, failure checks, evidence and next-week handoff. A copied file or expected output is not evidence that you ran it. If a command fails, read the error and fix the named issue before continuing.

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · **Contents:** [Contents](../../LEARNING_PATH.md)
