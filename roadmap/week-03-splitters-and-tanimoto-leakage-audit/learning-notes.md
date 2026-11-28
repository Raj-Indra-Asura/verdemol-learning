# Week 03 Learning Notes: Splitters & Tanimoto Leakage Audit Gate

A model that sees a molecule—or a close structural twin—during training and then sees it again during testing can score near 100% by memorizing instead of generalizing. This week you build grouped splitters that separate training folds, calibration rows, and final test rows, plus an automated leakage gate that catches overlaps and empty novel slices before any model trains.

## What you already have

From Weeks 01 and 02 you already have deterministic `canonical_smiles` and `inchikey` identifiers, nine verified local Parquet tables under `artifacts/week-02/`, `row_id` keys, `has_label_conflict` flags, and source split/metadata columns (`year` in ApisTox, `tax_group` and `t-F2F`/`a-CA2F` columns in ADORE).

**Read back:** [Week 01 checklist](../week-01-project-understanding-and-smiles/validation-checklist.md) · [Week 02 checklist](../week-02-datasets-provenance-and-license-firewall/validation-checklist.md)

Confirm that your Week 02 Parquet tables pass re-read verification before splitting:

```sh
reference-implementation/.venv/bin/verdemol-prepare --verify-only --output-dir reference-implementation/artifacts/week-02
```

Expect all nine tables to report `Verified ...` and exit `0`.

Use the same connected Python environment throughout:

```sh
uv sync --project reference-implementation --extra test --extra notebook --frozen
```

## The question and the words you need

Suppose a random split puts row `CCO` (ethanol) in training and `OCC` (also ethanol) in test, or puts 4-chlorobenzene in training and 4-bromobenzene on the same core ring in test. Why does a random row split flatter a weak model, and how do we enforce and audit a fair boundary?

Here are the words we need:

- **Data leakage:** Any path where information about held-out molecules—whether an exact duplicate structure, an ungrouped multi-assay repeat, or a shared chemical series—enters training or model selection.
- **Train folds, calibration set, and final test set:** Three strictly disjoint molecule groups:
  - **`train` (`fold` `0..4`):** Five cross-validation folds used in Weeks 04–08 to fit and compare models.
  - **`calibration` (`fold = -1`):** Held unseen during training and stacking, reserved strictly for conformal uncertainty calibration in Week 09.
  - **`test` (`fold = -1`):** Untouched final held-out evaluation rows.
- **Bemis–Murcko scaffold:** The core ring systems and inter-ring linkers of a molecule with side chains removed. For example, aspirin, ibuprofen, and acetaminophen all reduce to the benzene scaffold `c1ccccc1`. Acyclic molecules with no rings (such as `CCO`) return an empty scaffold string `""`.
- **Morgan fingerprint (radius 3, 2048 bits):** A fixed-length 2048-bit binary vector summarizing atom neighborhoods up to bond radius 3 around every atom.
- **Tanimoto similarity:** For two binary bit sets $A$ and $B$, the overlap ratio $T(A, B) = |A \cap B| / |A \cup B| \in [0, 1]$, where `0.0` means zero shared fingerprint bits and `1.0` means identical bit vectors.
- **MaxMin diversity split:** Selecting held-out molecules greedily so each newly picked molecule maximizes its minimum fingerprint distance from all previously chosen molecules.
- **Time, occurrence, and cross-taxa (`AC2F`) splits:** Domain-aware splits that hold out newer years (`year`), keep all experimental occurrences of one chemical together, or train on source taxa (crustaceans + algae) to predict a target taxon (fish). When required columns like `year` or `tax_group` are absent, a splitter must raise `SplitNotPossibleError` instead of faking a split.
- **Novel slice (`< 0.60`):** Held-out rows whose maximum Tanimoto similarity (Morgan radius 3, 2048 bits) to every training molecule is strictly below `0.60` (Gate 1 in [release records](../../release-records/README.md#six-checks-for-v100)). If `0` held-out rows meet `< 0.60`, report an **empty novel slice** rather than treating `0/0` as a score.

All generated splitters use version `week-03.v1`, seed `42`, and five train folds unless the command overrides them. The normal target is approximately 20% test, 10% calibration and the remaining 70% train. Percentages refer to row counts but partitions are assigned whole molecule groups, so the saved count can differ from an exact 80/10/10 cut. Cross-taxa and official wrappers reserve about 12% of their development rows for calibration. Group size always wins over an exact row target.

## Walk through one small example

Imagine a tiny 6-row table:

| `row_id` | Molecule | Canonical SMILES | Scaffold | Target |
|---|---|---|---|---|
| `r0` | Benzene | `c1ccccc1` | `c1ccccc1` | `0` |
| `r1` | Toluene | `Cc1ccccc1` | `c1ccccc1` | `0` |
| `r2` | Pyridine | `c1ccncc1` | `c1ccncc1` | `1` |
| `r3` | Ethanol A | `CCO` | `""` (acyclic) | `0` |
| `r4` | Ethanol B | `OCC` | `""` (acyclic) | `0` |
| `r5` | Cyclopropane A/B (conflict) | `C1CC1` | `C1CC1` | `0` & `1` |

1. **Group and resolve duplicates first:**
   - The cyclopropane rows share an `inchikey` and disagree (`0` vs. `1`), so under single-endpoint deduplication both rows move to `partition = "excluded_conflict"` (`fold = -1`). They remain traceable in the split table and never leak into training or testing.
   - Ethanol A (`CCO`) and Ethanol B (`OCC`) agree (`0`), so one canonical representative (`r3`) stays active and `r4` becomes `partition = "excluded_duplicate"`.
2. **Group by scaffold so related analogs stay together:** Benzene (`r0`) and toluene (`r1`) share `c1ccccc1`, so both enter the same partition (`train`). Pyridine (`r2`) and ethanol (`r3`) carry distinct scaffolds (`c1ccncc1` and `acyclic:<inchikey>`), so they can go into `calibration` or `test` with **zero** shared InChIKeys and **zero** shared ring scaffolds.
3. **Audit the split:** Compute Morgan radius-3 2048-bit Tanimoto similarity of every held-out molecule against `train`. Check that `exact_inchikey_overlap_count == 0`, count how many held-out rows fall in `< 0.60`, and fail the gate immediately if any InChIKey appears in both `train` and `test` (or across two different CV folds).

**Common mistake to spot:** Splitting rows first and removing duplicates afterward, or splitting `r0` and `r1` randomly so benzene trains while toluene tests—and then reporting high accuracy as generalization to unseen chemistry.

## How to do this week's work

### 1. Group duplicates and resolve label conflicts before splitting

**Where:** `reference-implementation/src/verdemol/splits/splitters.py` (`_prepare_groups`).

Never split raw rows independently when repeated standardized InChIKeys exist:

- **Single-endpoint datasets (`apistox`, six TDC tasks):** Exclude `has_label_conflict == True` InChIKey groups (`partition = "excluded_conflict"`, `fold = -1`) and keep one deterministic representative for agreed duplicate InChIKeys (`partition = "excluded_duplicate"` for the extra copies). Every Week 02 `row_id` stays accounted for in the output Parquet table.
- **Multi-species / multi-assay datasets (`adore`):** Repeated InChIKeys represent distinct species or endpoints (`LC50` vs. `EC50`), not errors. Keep all rows active (`deduplicate_agreed=False`, `conflict_policy="keep_grouped"`), and assign all rows sharing an `inchikey` to the **same** partition and CV fold in molecule-grouped splits.

### 2. Build Bemis–Murcko scaffold and MaxMin splits

**Where:** `scaffold_murcko_split` and `maxmin_split` in `splitters.py`.

1. **Bemis–Murcko scaffold split:** Compute `compute_bemis_murcko_scaffold(canonical_smiles)`. Notice that acyclic chains return `""`—map those to `f"acyclic:{inchikey}"` so thousands of acyclic molecules do not collapse into one giant group, while all ring-bearing molecules sharing a core ring system stay strictly grouped together. Fill largest scaffold groups into `train` (balanced across 5 grouped CV folds `0..4`), then `calibration`, then `test`.
2. **MaxMin diversity split:** Compute 2048-bit Morgan radius-3 fingerprints for unique InChIKey groups, run `rdSimDivPickers.MaxMinPicker().LazyBitVectorPick(..., seed=42)` to select diverse held-out `test` and `calibration` molecule groups, and assign remaining groups across the 5 `train` folds.

The deterministic allocation recipe is:

1. Sort molecule groups first by the required rule; for scaffold splitting, order buckets by largest row count then scaffold text.
2. Fill held-out groups in the strategy order until the 20% test and 10% calibration row targets are covered. Scaffold splitting fills train groups first while keeping enough buckets for all five folds and both held-out parts.
3. Assign training buckets to five folds by row load. Shuffle bucket order with seed 42, sort largest first, and place each bucket into the currently lightest fold.
4. Sort the final table by `row_id`. This means a repeated run is byte-repeatable for the same input, versions and seed.

Validate `0 < test_fraction < 1`, `0 <= calibration_fraction < 1`, and their sum below 1. Each split also needs at least enough groups for five training folds, one calibration bucket, and one test bucket. Raise `SplitNotPossibleError` with the reason rather than reducing the number of folds silently.

### 3. Build Time, Occurrence, and Cross-Taxa (AC2F) splits — and fail when fields are missing

**Where:** `time_split`, `occurrence_split`, `cross_taxa_split`, and `official_split` in `splitters.py`.

1. **Time split:** Requires a non-null `year` column. Sort molecule groups chronologically by `max(year)` per `inchikey` so no molecule straddles the cutoff year, placing newest molecules in `test`, next newest in `calibration`, and earliest in `train`. If `year` is missing or constant (as in TDC, ADORE, and LOTUS), raise `SplitNotPossibleError` clearly.
2. **Occurrence split:** Keeps all observations of a molecule (`inchikey`) in the same partition. Separately load ADORE's official `split_tf2f_*` splits unchanged via `official_split` so the audit report measures their exact overlap alongside our corrected `corrected_tf2f_occurrence` (`0` overlap).
3. **Cross-Taxa (`AC2F`) split:** Requires `tax_group` (`fish`, `crusta`, `algae` in ADORE; raises `SplitNotPossibleError` on ApisTox, TDC, and LOTUS).
   - `mode="diff"` (`cross_taxa_ac2f_diff`): Trains/calibrates on non-target taxa (`crusta` + `algae`) and tests on `fish`, excluding molecules whose standardized `inchikey` appears on both sides (`partition = "excluded_cross_taxa_overlap"`).
   - `mode="same"` / official `a-CA2F-same`: Intentionally tests cross-taxa prediction on the **same** chemicals across taxa (`972` shared InChIKeys across raw dev `train + calibration` vs. `test`, meaning `0 / 22,538` test rows fall `< 0.60` relative to full dev! After reserving `128` dev InChIKeys into `calibration`, `train_vs_test` still shows `844` overlapping InChIKeys and `2,412 / 22,538` below `0.60` relative to `train` alone, while `calibration_vs_test` shares the other `128` InChIKeys).

`official_split` does not “repair” a publisher's test assignment. It keeps every published `test` row in test, then groups development InChIKeys for a seeded calibration reserve and folds. If a publisher assigned one molecule to several train folds, keep its rows on those published fold numbers so the later audit can expose that overlap. Subset files use explicit `excluded_subset` rows so every filtered source row remains traceable.

### 4. Run the Tanimoto Leakage Audit Gate (verdemol-audit-splits)

**Where:** `reference-implementation/src/verdemol/splits/audit.py` (`audit_partition_pair`, `audit_split_table`, `run_split_audit`, `verdemol-audit-splits`).

For every split Parquet file, audit `train_vs_test` (plus `train_vs_calibration`, `calibration_vs_test`, and cross-fold CV overlap):

1. Check `exact_inchikey_overlap_count == 0` (Gate 1 fails immediately if any InChIKey overlaps!).
2. Compute Morgan radius-3, 2048-bit Tanimoto similarity of every held-out molecule against all unique training fingerprints using `DataStructs.BulkTanimotoSimilarity`.
3. Count held-out rows with `max_tanimoto_to_train < 0.60`, compute min/median/mean/p90/max similarity, and set `novel_slice_empty = (novel_slice_count == 0)` with an explicit warning when empty.
4. Save both JSON (`split_audit_report.json`) and Markdown (`split_audit_report.md`) reports, plus per-row similarities (`held_out_tanimoto_similarities.parquet`). Pass `--fail-on-leakage` when auditing production splits so CI exits `1` on overlap. Week 14's `verdemol audit` command reuses `run_split_audit` directly on the same contract.

The audit returns one summary per comparison. It records row and unique-InChIKey counts, exact InChIKey/SMILES/scaffold overlaps, novel count/fraction, identical-fingerprint count, minimum/median/mean/p90/maximum similarity, gate result and notes. Empty train or held-out partitions fail. The hard release gate is exact InChIKey overlap; scaffold and similarity values explain the chemical risk but do not silently turn a zero-overlap split into a strong generalization claim.

The named implementation pieces are `compute_morgan_fingerprint`, `compute_bemis_murcko_scaffold`, `audit_partition_pair`, `audit_split_table`, `write_audit_reports` and `run_split_audit`. One immutable `PairwiseAuditSummary` contains every measured field, so JSON and Markdown are generated from the same result rather than recomputed separately.

Internal CV folds are checked separately. If any InChIKey appears in two train folds, the train-versus-test summary is marked failed even when test itself has no exact overlap. The optional per-row table contains `row_id`, task/split, comparison, partition, InChIKey, max similarity and the `<0.60` flag.

### 5. Build, verify, and audit all benchmark split tables

**Where:** `build_all_splits` (`verdemol-split`), writing to ignored `reference-implementation/artifacts/week-03/`.

```sh
reference-implementation/.venv/bin/verdemol-split \
  --prepared-dir reference-implementation/artifacts/week-02 \
  --output-dir reference-implementation/artifacts/week-03
```

`verdemol-split` emits 19 files with this exact row schema: `row_id`, `task_id`, `inchikey`, `canonical_smiles`, `scaffold_smiles`, `split_strategy`, `split_version`, `partition`, `fold`, `group_id`, `dedup_action`. Each file is verified with the Week 02 Parquet writer. `split_manifest.json` records the seed, fold count, each file's byte size and SHA-256, the audit summary, and why LOTUS stays unsplit.

Keep official source splits unchanged for reporting (`apisTox` MaxMin/Time/Random; `ADORE` `t-F2F` and `a-CA2F`) while auditing them openly: our audit shows ADORE's official `t-F2F` `totallyrandom` (`800` overlapping InChIKeys across train/cal vs. test), `random` (`8`), `occurrence` (`10`), `a-CA2F-same` (`972` across train/cal vs. test; `0 / 22,538` `< 0.60` against dev), and `a-CA2F-diff` (`12` standardized-InChIKey collisions) fail Gate 1—while our corrected molecule-grouped splits (`corrected_tf2f_occurrence`, `scaffold_murcko`, `cross_taxa_ac2f_diff`), `official_tf2f_scaffold_murcko`, and all four ApisTox / six TDC splits achieve `0` exact overlap across train folds, calibration, and test. Leave `lotus_plantae.parquet` unsplit (it is an unlabeled screening catalog for Weeks 10 and 13).

## Check it and hand it on

- **Self-check:** Why must duplicates be grouped by standardized `inchikey` before splitting? What does `SplitNotPossibleError` prevent? Why does `a-CA2F-same` produce an empty `< 0.60` novel slice, and why is that not a passing benchmark?
- **Hand on to Week 04 (and Weeks 05, 08, 09, 14):** Versioned split Parquet files (`<task>__<strategy>.parquet` with `row_id`, `partition`, `fold`, `scaffold_smiles`, `group_id`, `dedup_action`), `split_manifest.json`, `split_audit_report.json`, `split_audit_report.md`, and `held_out_tanimoto_similarities.parquet`.

## Sources and course connections

- [RDKit `MurckoScaffold` & `rdFingerprintGenerator` docs (`v2025.03.6` verified)](https://www.rdkit.org/docs/source/rdkit.Chem.Scaffolds.MurckoScaffold.html) — Bemis–Murcko scaffolds and non-deprecated Morgan fingerprint generation.
- [RDKit `MaxMinPicker` docs (`v2025.03.6` verified)](https://www.rdkit.org/docs/source/rdkit.SimDivFilters.rdSimDivPickers.html) — diversity-based test/calibration selection.
- [Release Gate 1: No data leakage](../../release-records/README.md#six-checks-for-v100) — zero exact InChIKey overlap, radius-3 2048-bit Morgan Tanimoto `< 0.60` novel slice, and preserving official splits separately from corrected ones.
- [CSTU curriculum map](../../SYLLABUS_MAPPING.md) — connects set-similarity metrics (`MATH 2121 / 2221`) with automated QA gates (`CSE 3101/3102`).

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · [Contents](../../LEARNING_PATH.md)
