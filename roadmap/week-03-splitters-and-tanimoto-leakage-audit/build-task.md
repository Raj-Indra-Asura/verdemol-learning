# Week 03 build task: Splitters & Tanimoto Leakage Audit Gate

The author implements and verifies these steps in the book's [reference project](../../reference-implementation/README.md). Build your own version in your separate `verdemol` repository following the same contracts and checks.

- **Target:** `src/verdemol/splits/` (`__init__.py`, `splitters.py`, `audit.py` in `verdemol/`, verified against `reference-implementation/src/verdemol/splits/`).
- **Bring:** Week 02 prepared Parquet tables (`apistox.parquet`, `adore.parquet`, six TDC task Parquets, `lotus_plantae.parquet`), `row_id`, `inchikey`, `canonical_smiles`, `has_label_conflict`, `year`, `tax_group`, and official source split columns.
- **Scope:** Scaffold, MaxMin, Time, Occurrence, Cross-Taxa (AC2F) splitters + pairwise Tanimoto Leakage Audit Gate (`verdemol-split` and `verdemol-audit-splits` / Week 14 `verdemol audit`).
- **Hand on:** Versioned row-to-split and training-fold Parquet assignments (`SPLIT_VERSION = "week-03.v1"`) shared by all models, reserving separate `calibration` and final `test` rows; `split_manifest.json`; `audit-splits` JSON (`split_audit_report.json`) and Markdown (`split_audit_report.md`) reports; and `held_out_tanimoto_similarities.parquet`.

## 1. Group duplicates and resolve label conflicts before splitting

- **Working folder:** `verdemol/` (reference check: `reference-implementation/`).
- **Input:** Week 02 Parquet tables (`row_id`, `canonical_smiles`, `inchikey`, `has_label_conflict`).
- **Action:** Group rows by standardized `inchikey` before assigning partitions. For single-endpoint datasets (`apistox`, six TDC tasks), exclude conflicting InChIKey groups (`partition="excluded_conflict"`, `fold=-1`) and retain one canonical representative for agreed duplicates (`partition="excluded_duplicate"` for extra rows). For multi-assay `adore`, keep all `(species, endpoint)` rows active and group them by `inchikey`.
- **Output:** Active molecule groups plus explicit excluded rows so `sum(all partitions) == Week 02 row count`.
- **Failure case:** Splitting raw rows before grouping (causing duplicate InChIKeys across `train` and `test`) or deleting conflicting rows silently without recording `excluded_conflict`.
- **Check:** Verify total split table rows equal input Week 02 rows and all excluded rows have `fold == -1`.
- **Taught in:** [1. Group duplicates and resolve label conflicts before splitting](learning-notes.md#1-group-duplicates-and-resolve-label-conflicts-before-splitting).

## 2. Implement Bemis–Murcko scaffold and MaxMin splitters

- **Working folder:** `verdemol/` (`src/verdemol/splits/splitters.py`).
- **Input:** Active grouped rows.
- **Action:**
  - Implement `scaffold_murcko_split` using `MurckoScaffold.MurckoScaffoldSmiles` on `canonical_smiles`, mapping acyclic molecules (`""`) to per-molecule `f"acyclic:{inchikey}"` buckets so acyclic chains do not collapse into one giant group, and filling largest scaffold groups into `train` (`5` grouped CV folds `0..4`), then `calibration`, then `test`.
  - Implement `maxmin_split` using Morgan radius-3, 2048-bit fingerprints and `rdSimDivPickers.MaxMinPicker().LazyBitVectorPick(..., seed=42)` to choose diverse held-out `test` and `calibration` groups.
- **Output:** Typed Arrow/Parquet split tables (`row_id`, `task_id`, `inchikey`, `canonical_smiles`, `scaffold_smiles`, `split_strategy`, `split_version`, `partition`, `fold`, `group_id`, `dedup_action`).
- **Failure case:** Placing two molecules with the same ring scaffold into different partitions, or dropping `calibration` reservation.
- **Check:** Assert `0` InChIKey overlap and `0` non-empty scaffold overlap in `scaffold_murcko_split`, plus `train` folds `{0, 1, 2, 3, 4}`.
- **Taught in:** [2. Build Bemis–Murcko scaffold and MaxMin splits](learning-notes.md#2-build-bemismurcko-scaffold-and-maxmin-splits).

## 3. Implement Time, Occurrence, Cross-Taxa (AC2F), and Official split wrappers

- **Working folder:** `verdemol/` (`src/verdemol/splits/splitters.py`).
- **Input:** Week 02 Parquet tables with `year` (`apistox`), `tax_group` (`adore`), or official split columns.
- **Action:**
  - Implement `time_split` sorting molecule groups by `max(year)` so no molecule crosses the temporal boundary; raise `SplitNotPossibleError` when `year` is missing or has `< 2` distinct years.
  - Implement `occurrence_split` keeping all observations of each `inchikey` in one partition.
  - Implement `cross_taxa_split` (`mode="diff"` vs. `"same"`): require `tax_group` with both target (`fish`) and source (`crusta`/`algae`) taxa, raising `SplitNotPossibleError` otherwise; in `"diff"`, mark shared InChIKeys `excluded_cross_taxa_overlap` so `0` exact molecule overlap holds.
  - Implement `official_split` preserving published `test` rows unchanged (ApisTox MaxMin/Time/Random; ADORE `t-F2F` and `a-CA2F`) while reserving `calibration` from development groups.
- **Output:** Versioned split Parquet tables plus clear `SplitNotPossibleError` when fields are missing.
- **Failure case:** Silently falling back to a random split when `year` or `tax_group` is missing, or mutating official source `test` partitions.
- **Check:** Verify `time_split` and `cross_taxa_split` raise `SplitNotPossibleError` on TDC-like rows lacking `year`/`tax_group`.
- **Taught in:** [3. Build Time, Occurrence, and Cross-Taxa (AC2F) splits — and fail when fields are missing](learning-notes.md#3-build-time-occurrence-and-cross-taxa-ac2f-splits--and-fail-when-fields-are-missing).

## 4. Implement the Tanimoto Leakage Audit Gate and `audit-splits` reports

- **Working folder:** `verdemol/` (`src/verdemol/splits/audit.py`, CLI `verdemol-audit-splits` / Week 14 `verdemol audit`).
- **Input:** Split Parquet table(s) containing `train`, optional `calibration`, and `test`.
- **Action:** Implement `audit_partition_pair`, `audit_split_table`, `write_audit_reports`, `run_split_audit`, and CLI `main` (`verdemol-audit-splits`):
  - Compute Morgan fingerprints (**radius 3, 2048 bits**) via `GetMorganGenerator(radius=3, fpSize=2048)` and `BulkTanimotoSimilarity`.
  - Audit `train_vs_test`, `train_vs_calibration`, `calibration_vs_test`, and internal 5-fold CV InChIKey overlap.
  - Check Gate 1 ([no-leakage release gate](../../release-records/README.md#six-checks-for-v100)): `exact_inchikey_overlap_count == 0` across partitions and folds.
  - Report how many held-out rows meet `< 0.60`; set `novel_slice_empty = True` and log a warning when `0` rows meet `< 0.60` (never treat an empty subset as a passing score).
  - Emit structured JSON (`split_audit_report.json`), Markdown summary table (`split_audit_report.md`), and optional per-row similarity table (`held_out_tanimoto_similarities.parquet`). Support `--fail-on-leakage` (exit `1` on overlap). Week 14's `verdemol audit` command must call `run_split_audit` directly.
- **Output:** JSON and Markdown audit reports plus exit status.
- **Failure case:** Using radius 2 / 1024 bits, ignoring internal CV fold overlap, or passing when `exact_inchikey_overlap_count > 0` or `novel_slice_count == 0` without warning.
- **Check:** Run `verdemol-audit-splits` on clean splits (passes) and on an intentional overlap fixture with `--fail-on-leakage` (exits `1`).
- **Taught in:** [4. Run the Tanimoto Leakage Audit Gate (verdemol-audit-splits)](learning-notes.md#4-run-the-tanimoto-leakage-audit-gate-verdemol-audit-splits).

## 5. Run end-to-end splits on prepared tables, test, and execute the CPU lab

- **Working folder:** `verdemol/` (reference check: `reference-implementation/`).
- **Action:** Add focused `pytest` coverage (`tests/test_splits.py`), run [Week 03 lab](../../notebooks/week-03-lab.ipynb) from a fresh kernel, and run `verdemol-split` across the Week 02 Parquet tables into `artifacts/week-03/` (keep `lotus_plantae.parquet` unsplit in `unsplit_catalogs`). Keep official ADORE splits (`t-F2F` / `a-CA2F-same`) audited separately alongside the corrected `0`-overlap `corrected_tf2f_occurrence`, `scaffold_murcko`, and `cross_taxa_ac2f_diff` splits.
- **Wait for later weeks:** Fitting molecular featurizers or Tier-0 baselines (Week 04), training GBDT/Chemprop/CheMeleon models on training folds (Weeks 05–07), stacking (Week 08), calibrating MAPIE on `calibration` rows (Week 09), and scoring `lotus_plantae` (Weeks 10 and 13).

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
