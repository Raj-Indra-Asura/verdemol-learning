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
|       |-- data/
|       |   |-- __init__.py
|       |   |-- standardize.py
|       |   `-- fetchers.py
|       `-- splits/
|           |-- __init__.py
|           |-- audit.py
|           `-- splitters.py
|-- tests/
|   |-- test_standardize.py
|   |-- test_fetchers.py
|   `-- test_splits.py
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
@@ -23,0 +24,2 @@
+verdemol-split = "verdemol.splits.splitters:main"
+verdemol-audit-splits = "verdemol.splits.audit:main"
```
- **src/verdemol/splits/__init__.py:** New: expose the split and audit API.
- **src/verdemol/splits/audit.py:** New: audit molecule overlap and fingerprint similarity.
- **src/verdemol/splits/splitters.py:** New: grouped split assignments and their saved manifest.
- **tests/test_splits.py:** New: splitter, audit, missing-field and overlap checks.

Create the parent folders before adding files:

```sh
mkdir -p src/verdemol/splits tests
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
verdemol-split = "verdemol.splits.splitters:main"
verdemol-audit-splits = "verdemol.splits.audit:main"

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

### Complete file: `src/verdemol/splits/__init__.py`

New: expose the split and audit API. Create it in the learner project.

```python
"""Dataset splitting and Tanimoto leakage audit gate for Week 03."""

from verdemol.splits.audit import (
    MORGAN_NBITS,
    MORGAN_RADIUS,
    NOVEL_TANIMOTO_THRESHOLD,
    PairwiseAuditSummary,
    audit_partition_pair,
    audit_split_table,
    compute_bemis_murcko_scaffold,
    compute_morgan_fingerprint,
    write_audit_reports,
)
from verdemol.splits.splitters import (
    SPLIT_VERSION,
    SplitNotPossibleError,
    build_all_splits,
    cross_taxa_split,
    maxmin_split,
    occurrence_split,
    official_split,
    scaffold_murcko_split,
    time_split,
)

__all__ = [
    "MORGAN_NBITS",
    "MORGAN_RADIUS",
    "NOVEL_TANIMOTO_THRESHOLD",
    "PairwiseAuditSummary",
    "SPLIT_VERSION",
    "SplitNotPossibleError",
    "audit_partition_pair",
    "audit_split_table",
    "build_all_splits",
    "compute_bemis_murcko_scaffold",
    "compute_morgan_fingerprint",
    "cross_taxa_split",
    "maxmin_split",
    "occurrence_split",
    "official_split",
    "scaffold_murcko_split",
    "time_split",
    "write_audit_reports",
]
```

### Complete file: `src/verdemol/splits/audit.py`

New: audit molecule overlap and fingerprint similarity. Create it in the learner project.

```python
"""Pairwise Tanimoto leakage audit gate for Week 03 (reused by Week 14 `verdemol audit`)."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

MORGAN_RADIUS = 3
MORGAN_NBITS = 2048
NOVEL_TANIMOTO_THRESHOLD = 0.60

_MORGAN_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    radius=MORGAN_RADIUS, fpSize=MORGAN_NBITS
)


@dataclass(frozen=True)
class PairwiseAuditSummary:
    """Leakage and similarity distribution summary between training and held-out rows."""

    task_id: str
    split_strategy: str
    split_version: str
    comparison: str
    train_row_count: int
    train_unique_inchikeys: int
    held_out_row_count: int
    held_out_unique_inchikeys: int
    exact_inchikey_overlap_count: int
    overlapping_inchikeys_sample: tuple[str, ...]
    exact_canonical_smiles_overlap_count: int
    nonempty_scaffold_overlap_count: int
    novel_threshold: float
    novel_slice_count: int
    novel_slice_fraction: float
    novel_slice_empty: bool
    identical_fingerprint_count: int
    similarity_min: float | None
    similarity_median: float | None
    similarity_mean: float | None
    similarity_p90: float | None
    similarity_max: float | None
    gate_passed: bool
    notes: str


def compute_morgan_fingerprint(smiles: str) -> DataStructs.ExplicitBitVect:
    """Compute a Morgan fingerprint (radius 3, 2048 bits) from a SMILES string."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for fingerprint calculation: {smiles!r}")
    return _MORGAN_GENERATOR.GetFingerprint(mol)


def compute_bemis_murcko_scaffold(smiles: str) -> str:
    """Return canonical Bemis–Murcko scaffold SMILES, or empty string for acyclic molecules."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for scaffold calculation: {smiles!r}")
    return MurckoScaffold.MurckoScaffoldSmiles(mol=mol)


def _cached_fingerprints(
    rows: Sequence[Mapping[str, Any]],
    fp_cache: dict[str, DataStructs.ExplicitBitVect],
) -> list[DataStructs.ExplicitBitVect]:
    fps: list[DataStructs.ExplicitBitVect] = []
    for row in rows:
        sm = str(row["canonical_smiles"])
        key = str(row.get("inchikey") or sm)
        fp = fp_cache.get(key)
        if fp is None:
            fp = compute_morgan_fingerprint(sm)
            fp_cache[key] = fp
        fps.append(fp)
    return fps


def _cached_scaffolds(
    rows: Sequence[Mapping[str, Any]],
    scaffold_cache: dict[str, str],
) -> set[str]:
    scaffolds: set[str] = set()
    for row in rows:
        existing = row.get("scaffold_smiles")
        if isinstance(existing, str) and not existing.startswith("acyclic:"):
            scaf = existing
        else:
            sm = str(row["canonical_smiles"])
            key = str(row.get("inchikey") or sm)
            scaf = scaffold_cache.get(key)
            if scaf is None:
                scaf = compute_bemis_murcko_scaffold(sm)
                scaffold_cache[key] = scaf
        if scaf:
            scaffolds.add(scaf)
    return scaffolds


def audit_partition_pair(
    train_rows: Sequence[Mapping[str, Any]],
    held_out_rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    split_strategy: str,
    split_version: str = "week-03.v1",
    comparison: str = "train_vs_test",
    novel_threshold: float = NOVEL_TANIMOTO_THRESHOLD,
    fp_cache: dict[str, DataStructs.ExplicitBitVect] | None = None,
    scaffold_cache: dict[str, str] | None = None,
) -> tuple[PairwiseAuditSummary, list[dict[str, Any]]]:
    """Audit exact molecule overlap and max-Tanimoto similarity against `train_rows`."""
    if not (0.0 < novel_threshold <= 1.0):
        raise ValueError(f"novel_threshold must be in (0, 1], got {novel_threshold}")
    fp_cache = fp_cache if fp_cache is not None else {}
    scaffold_cache = scaffold_cache if scaffold_cache is not None else {}

    train_iks = {str(r["inchikey"]) for r in train_rows}
    held_iks = {str(r["inchikey"]) for r in held_out_rows}
    overlap_iks = sorted(train_iks & held_iks)

    train_smiles = {str(r["canonical_smiles"]) for r in train_rows}
    held_smiles = {str(r["canonical_smiles"]) for r in held_out_rows}
    smiles_overlap = len(train_smiles & held_smiles)

    train_scaffolds = _cached_scaffolds(train_rows, scaffold_cache)
    held_scaffolds = _cached_scaffolds(held_out_rows, scaffold_cache)
    scaffold_overlap = len(train_scaffolds & held_scaffolds)

    if not train_rows or not held_out_rows:
        summary = PairwiseAuditSummary(
            task_id=task_id,
            split_strategy=split_strategy,
            split_version=split_version,
            comparison=comparison,
            train_row_count=len(train_rows),
            train_unique_inchikeys=len(train_iks),
            held_out_row_count=len(held_out_rows),
            held_out_unique_inchikeys=len(held_iks),
            exact_inchikey_overlap_count=len(overlap_iks),
            overlapping_inchikeys_sample=tuple(overlap_iks[:10]),
            exact_canonical_smiles_overlap_count=smiles_overlap,
            nonempty_scaffold_overlap_count=scaffold_overlap,
            novel_threshold=novel_threshold,
            novel_slice_count=0,
            novel_slice_fraction=0.0,
            novel_slice_empty=True,
            identical_fingerprint_count=0,
            similarity_min=None,
            similarity_median=None,
            similarity_mean=None,
            similarity_p90=None,
            similarity_max=None,
            gate_passed=False,
            notes="Empty train or held-out partition; cannot pass leakage gate.",
        )
        return summary, []

    # Deduplicate reference training fingerprints by InChIKey for fast bulk comparison
    train_unique_fps: list[DataStructs.ExplicitBitVect] = []
    seen_tr_keys: set[str] = set()
    for row in train_rows:
        sm = str(row["canonical_smiles"])
        key = str(row.get("inchikey") or sm)
        if key in seen_tr_keys:
            continue
        seen_tr_keys.add(key)
        fp = fp_cache.get(key)
        if fp is None:
            fp = compute_morgan_fingerprint(sm)
            fp_cache[key] = fp
        train_unique_fps.append(fp)

    held_fps = _cached_fingerprints(held_out_rows, fp_cache)
    max_sims: list[float] = []
    per_row_sims: list[dict[str, Any]] = []
    for row, h_fp in zip(held_out_rows, held_fps, strict=True):
        sims = DataStructs.BulkTanimotoSimilarity(h_fp, train_unique_fps)
        max_sim = float(max(sims)) if sims else 0.0
        max_sims.append(max_sim)
        per_row_sims.append(
            {
                "row_id": str(row.get("row_id", "")),
                "task_id": task_id,
                "split_strategy": split_strategy,
                "comparison": comparison,
                "partition": str(row.get("partition", "")),
                "inchikey": str(row["inchikey"]),
                "max_tanimoto_to_train": max_sim,
                "in_novel_slice_lt_060": max_sim < novel_threshold,
            }
        )

    arr = np.asarray(max_sims, dtype=np.float64)
    novel_count = int(np.sum(arr < novel_threshold))
    identical_fp_count = int(np.sum(arr >= 1.0 - 1e-9))
    novel_fraction = novel_count / len(held_out_rows)
    novel_empty = novel_count == 0
    gate_passed = len(overlap_iks) == 0

    note_parts: list[str] = []
    if gate_passed:
        note_parts.append("Zero exact InChIKey overlap.")
    else:
        note_parts.append(
            f"LEAKAGE DETECTED: {len(overlap_iks)} exact InChIKey(s) appear in both partitions."
        )
    if novel_empty:
        note_parts.append(
            f"Held-out novel slice (< {novel_threshold:.2f}) has 0 rows; do not report an empty subset as a score."
        )

    summary = PairwiseAuditSummary(
        task_id=task_id,
        split_strategy=split_strategy,
        split_version=split_version,
        comparison=comparison,
        train_row_count=len(train_rows),
        train_unique_inchikeys=len(train_iks),
        held_out_row_count=len(held_out_rows),
        held_out_unique_inchikeys=len(held_iks),
        exact_inchikey_overlap_count=len(overlap_iks),
        overlapping_inchikeys_sample=tuple(overlap_iks[:10]),
        exact_canonical_smiles_overlap_count=smiles_overlap,
        nonempty_scaffold_overlap_count=scaffold_overlap,
        novel_threshold=novel_threshold,
        novel_slice_count=novel_count,
        novel_slice_fraction=novel_fraction,
        novel_slice_empty=novel_empty,
        identical_fingerprint_count=identical_fp_count,
        similarity_min=float(np.min(arr)),
        similarity_median=float(np.median(arr)),
        similarity_mean=float(np.mean(arr)),
        similarity_p90=float(np.percentile(arr, 90)),
        similarity_max=float(np.max(arr)),
        gate_passed=gate_passed,
        notes=" ".join(note_parts),
    )
    return summary, per_row_sims


def audit_split_table(
    source: Path | Sequence[Mapping[str, Any]],
    *,
    include_calibration_checks: bool = True,
    novel_threshold: float = NOVEL_TANIMOTO_THRESHOLD,
    fp_cache: dict[str, DataStructs.ExplicitBitVect] | None = None,
    scaffold_cache: dict[str, str] | None = None,
) -> tuple[list[PairwiseAuditSummary], list[dict[str, Any]]]:
    """Audit all active partitions (`train` vs `test`, plus `calibration` if present) of a split table."""
    if isinstance(source, Path):
        rows = pq.read_table(source).to_pylist()
    else:
        rows = list(source)
    if not rows:
        raise ValueError("Split table contains no rows")

    task_id = str(rows[0]["task_id"])
    split_strategy = str(rows[0]["split_strategy"])
    split_version = str(rows[0].get("split_version", "week-03.v1"))

    train_rows = [r for r in rows if r["partition"] == "train"]
    cal_rows = [r for r in rows if r["partition"] == "calibration"]
    test_rows = [r for r in rows if r["partition"] == "test"]

    fp_cache = fp_cache if fp_cache is not None else {}
    scaffold_cache = scaffold_cache if scaffold_cache is not None else {}

    summaries: list[PairwiseAuditSummary] = []
    sim_rows: list[dict[str, Any]] = []

    test_summary, test_sims = audit_partition_pair(
        train_rows,
        test_rows,
        task_id=task_id,
        split_strategy=split_strategy,
        split_version=split_version,
        comparison="train_vs_test",
        novel_threshold=novel_threshold,
        fp_cache=fp_cache,
        scaffold_cache=scaffold_cache,
    )
    summaries.append(test_summary)
    sim_rows.extend(test_sims)

    if include_calibration_checks and cal_rows:
        cal_summary, cal_sims = audit_partition_pair(
            train_rows,
            cal_rows,
            task_id=task_id,
            split_strategy=split_strategy,
            split_version=split_version,
            comparison="train_vs_calibration",
            novel_threshold=novel_threshold,
            fp_cache=fp_cache,
            scaffold_cache=scaffold_cache,
        )
        summaries.append(cal_summary)
        sim_rows.extend(cal_sims)

        cal_test_summary, _ = audit_partition_pair(
            cal_rows,
            test_rows,
            task_id=task_id,
            split_strategy=split_strategy,
            split_version=split_version,
            comparison="calibration_vs_test",
            novel_threshold=novel_threshold,
            fp_cache=fp_cache,
            scaffold_cache=scaffold_cache,
        )
        summaries.append(cal_test_summary)

    # Check internal 5-fold InChIKey leakage among training rows
    folds = sorted({int(r["fold"]) for r in train_rows if int(r["fold"]) >= 0})
    if len(folds) > 1:
        fold_sets = [
            {str(r["inchikey"]) for r in train_rows if int(r["fold"]) == f}
            for f in folds
        ]
        seen_fold_iks: set[str] = set()
        cross_fold_overlap = 0
        for fs in fold_sets:
            cross_fold_overlap += len(seen_fold_iks & fs)
            seen_fold_iks |= fs
        if cross_fold_overlap > 0:
            # Mark train_vs_test summary failed if internal CV folds share InChIKeys
            first = summaries[0]
            summaries[0] = PairwiseAuditSummary(
                **{
                    **asdict(first),
                    "gate_passed": False,
                    "notes": f"{first.notes} CV FOLD LEAKAGE: {cross_fold_overlap} overlapping InChIKeys across folds.",
                }
            )

    return summaries, sim_rows


def _write_text_atomic(content: str, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    try:
        temporary.write_text(content, encoding="utf-8")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def write_audit_reports(
    summaries: Sequence[PairwiseAuditSummary],
    output_json: Path,
    output_md: Path,
    *,
    per_row_sims: Sequence[Mapping[str, Any]] | None = None,
    output_sims_parquet: Path | None = None,
) -> dict[str, Any]:
    """Write `audit-splits` JSON and Markdown reports (and optional per-row similarity Parquet)."""
    passed_count = sum(1 for s in summaries if s.gate_passed)
    failed_count = len(summaries) - passed_count
    empty_novel_count = sum(1 for s in summaries if s.novel_slice_empty)

    payload: dict[str, Any] = {
        "schema_version": "week-03-audit.v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "morgan_radius": MORGAN_RADIUS,
        "morgan_nbits": MORGAN_NBITS,
        "novel_tanimoto_threshold": NOVEL_TANIMOTO_THRESHOLD,
        "total_checks": len(summaries),
        "passed_checks": passed_count,
        "failed_checks": failed_count,
        "empty_novel_slices": empty_novel_count,
        "results": [
            {
                **asdict(s),
                "overlapping_inchikeys_sample": list(s.overlapping_inchikeys_sample),
            }
            for s in summaries
        ],
    }
    _write_text_atomic(json.dumps(payload, indent=2) + "\n", output_json)

    lines = [
        "# Split Leakage & Tanimoto Novelty Audit Report",
        "",
        f"- **Generated (UTC):** `{payload['generated_at_utc']}`",
        f"- **Fingerprint:** Morgan radius `{MORGAN_RADIUS}`, `{MORGAN_NBITS}` bits (Tanimoto similarity)",
        f"- **Novel slice threshold:** max similarity to training `< {NOVEL_TANIMOTO_THRESHOLD:.2f}`",
        f"- **Checks run:** `{len(summaries)}` (`{passed_count}` passed zero-overlap gate, `{failed_count}` failed, `{empty_novel_count}` empty novel slices)",
        "",
        "| Task | Strategy | Comparison | Train (uniq IK) | Held-out | IK overlap | Scaffold overlap | Novel `<0.60` | Median sim | Max sim | Gate |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for s in summaries:
        med = f"{s.similarity_median:.3f}" if s.similarity_median is not None else "n/a"
        mx = f"{s.similarity_max:.3f}" if s.similarity_max is not None else "n/a"
        novel_str = f"{s.novel_slice_count}/{s.held_out_row_count} ({100*s.novel_slice_fraction:.1f}%)"
        if s.novel_slice_empty:
            novel_str += " [EMPTY]"
        gate_str = "PASS" if s.gate_passed else "FAIL"
        lines.append(
            f"| `{s.task_id}` | `{s.split_strategy}` | `{s.comparison}` | "
            f"{s.train_row_count:,} ({s.train_unique_inchikeys:,}) | {s.held_out_row_count:,} | "
            f"{s.exact_inchikey_overlap_count:,} | {s.nonempty_scaffold_overlap_count:,} | "
            f"{novel_str} | {med} | {mx} | **{gate_str}** |"
        )
    lines.append("")
    failing = [s for s in summaries if not s.gate_passed or s.novel_slice_empty]
    if failing:
        lines.append("## Findings & Warnings")
        for s in failing:
            lines.append(f"- **`{s.task_id}` (`{s.split_strategy}`, `{s.comparison}`):** {s.notes}")
        lines.append("")

    _write_text_atomic("\n".join(lines), output_md)

    if output_sims_parquet is not None and per_row_sims is not None:
        schema = pa.schema(
            [
                pa.field("row_id", pa.string(), nullable=False),
                pa.field("task_id", pa.string(), nullable=False),
                pa.field("split_strategy", pa.string(), nullable=False),
                pa.field("comparison", pa.string(), nullable=False),
                pa.field("partition", pa.string(), nullable=False),
                pa.field("inchikey", pa.string(), nullable=False),
                pa.field("max_tanimoto_to_train", pa.float64(), nullable=False),
                pa.field("in_novel_slice_lt_060", pa.bool_(), nullable=False),
            ]
        )
        table = pa.Table.from_pylist(list(per_row_sims), schema=schema)
        output_sims_parquet.parent.mkdir(parents=True, exist_ok=True)
        tmp = output_sims_parquet.with_name(output_sims_parquet.name + ".tmp")
        try:
            pq.write_table(table, tmp, compression="zstd")
            tmp.replace(output_sims_parquet)
        finally:
            tmp.unlink(missing_ok=True)

    return payload


def run_split_audit(
    split_files: Sequence[Path],
    output_json: Path,
    output_md: Path,
    *,
    include_calibration_checks: bool = True,
    novel_threshold: float = NOVEL_TANIMOTO_THRESHOLD,
    output_sims_parquet: Path | None = None,
) -> dict[str, Any]:
    """Audit one or more split Parquet files and save JSON + Markdown reports."""
    if not split_files:
        raise ValueError("No split Parquet files supplied to audit")
    fp_cache: dict[str, DataStructs.ExplicitBitVect] = {}
    scaffold_cache: dict[str, str] = {}
    all_summaries: list[PairwiseAuditSummary] = []
    all_sims: list[dict[str, Any]] = []

    for split_path in sorted(split_files):
        summaries, sims = audit_split_table(
            split_path,
            include_calibration_checks=include_calibration_checks,
            novel_threshold=novel_threshold,
            fp_cache=fp_cache,
            scaffold_cache=scaffold_cache,
        )
        all_summaries.extend(summaries)
        all_sims.extend(sims)

    return write_audit_reports(
        all_summaries,
        output_json,
        output_md,
        per_row_sims=all_sims if output_sims_parquet is not None else None,
        output_sims_parquet=output_sims_parquet,
    )


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-audit-splits` (reused by `verdemol audit`)."""
    parser = argparse.ArgumentParser(
        description="Audit row-to-split Parquet tables for exact InChIKey leakage and Tanimoto novelty."
    )
    parser.add_argument(
        "--splits-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/splits"),
        help="Directory containing split assignment *.parquet files",
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/split_audit_report.json"),
        help="Output JSON report path",
    )
    parser.add_argument(
        "--output-md",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/split_audit_report.md"),
        help="Output Markdown summary path",
    )
    parser.add_argument(
        "--output-sims-parquet",
        type=Path,
        default=None,
        help="Optional Parquet output recording per-row max Tanimoto similarity to training",
    )
    parser.add_argument(
        "--fail-on-leakage",
        action="store_true",
        help="Exit with code 1 if any audited split fails the zero-InChIKey-overlap gate",
    )
    args = parser.parse_args(argv)
    try:
        split_files = sorted(args.splits_dir.glob("*.parquet"))
        payload = run_split_audit(
            split_files,
            args.output_json,
            args.output_md,
            output_sims_parquet=args.output_sims_parquet,
        )
    except (OSError, ValueError) as exc:
        print(f"split audit failed: {exc}", file=sys.stderr)
        return 1

    print(
        f"Audited {payload['total_checks']} split comparisons: "
        f"{payload['passed_checks']} passed, {payload['failed_checks']} failed, "
        f"{payload['empty_novel_slices']} empty novel slices."
    )
    if args.fail_on_leakage and payload["failed_checks"] > 0:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

### Complete file: `src/verdemol/splits/splitters.py`

New: grouped split assignments and their saved manifest. Create it in the learner project.

```python
"""Leakage-free grouped splitters (Scaffold, MaxMin, Time, Occurrence, Cross-Taxa) for Week 03."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
import json
from pathlib import Path
import random
import sys
from typing import Any, Mapping, Sequence

import pyarrow as pa
import pyarrow.parquet as pq
from rdkit.SimDivFilters import rdSimDivPickers

from verdemol.data.fetchers import write_parquet_verified
from verdemol.splits.audit import (
    compute_bemis_murcko_scaffold,
    compute_morgan_fingerprint,
    run_split_audit,
)

SPLIT_VERSION = "week-03.v1"
DEFAULT_SEED = 42
DEFAULT_N_FOLDS = 5


class SplitNotPossibleError(ValueError):
    """Raised when a split strategy cannot be applied using the available table fields."""


@dataclass(frozen=True)
class _MoleculeGroup:
    """One grouped unit (typically one unique standardized InChIKey) kept together across splits."""

    group_key: str
    inchikey: str
    canonical_smiles: str
    scaffold_smiles: str
    rows: tuple[dict[str, Any], ...]
    sort_target: float
    max_year: int | None
    tax_groups: frozenset[str]


def _validate_fractions(test_fraction: float, calibration_fraction: float) -> None:
    if not (0.0 < test_fraction < 1.0):
        raise ValueError(f"test_fraction must be in (0, 1), got {test_fraction}")
    if not (0.0 <= calibration_fraction < 1.0):
        raise ValueError(f"calibration_fraction must be in [0, 1), got {calibration_fraction}")
    if test_fraction + calibration_fraction >= 1.0:
        raise ValueError(
            f"test_fraction ({test_fraction}) + calibration_fraction ({calibration_fraction}) must be < 1.0"
        )


def _validate_input_rows(rows: Sequence[Mapping[str, Any]], task_id: str) -> list[dict[str, Any]]:
    if not rows:
        raise ValueError(f"Task {task_id!r} has no rows to split")
    required = {"row_id", "canonical_smiles", "inchikey"}
    missing = required - set(rows[0].keys())
    if missing:
        raise ValueError(f"Task {task_id!r} rows missing required columns: {sorted(missing)}")
    return [dict(r) for r in rows]


def _prepare_groups(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    deduplicate_agreed: bool,
    conflict_policy: str,
) -> tuple[list[_MoleculeGroup], list[dict[str, Any]]]:
    """Group rows by standardized InChIKey and apply explicit duplicate/conflict rules."""
    if conflict_policy not in ("exclude_conflicting", "keep_grouped"):
        raise ValueError(f"Unknown conflict_policy {conflict_policy!r}")

    clean_rows = _validate_input_rows(rows, task_id)
    by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in clean_rows:
        by_ik[str(row["inchikey"])].append(row)

    active_groups: list[_MoleculeGroup] = []
    excluded_rows: list[dict[str, Any]] = []
    scaffold_cache: dict[str, str] = {}

    for ik in sorted(by_ik.keys()):
        grp_rows = sorted(by_ik[ik], key=lambda r: int(r.get("source_row_index", 0)))
        has_conflict = any(bool(r.get("has_label_conflict", False)) for r in grp_rows)

        if has_conflict and conflict_policy == "exclude_conflicting":
            for r in grp_rows:
                excluded_rows.append(
                    {
                        **r,
                        "_partition": "excluded_conflict",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_label_conflict",
                    }
                )
            continue

        if deduplicate_agreed and len(grp_rows) > 1:
            kept = grp_rows[0]
            for extra in grp_rows[1:]:
                excluded_rows.append(
                    {
                        **extra,
                        "_partition": "excluded_duplicate",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_agreed_duplicate",
                    }
                )
            selected_rows = (kept,)
            dedup_action = "kept_agreed_duplicate_rep"
        else:
            selected_rows = tuple(grp_rows)
            dedup_action = "kept"

        sm = str(selected_rows[0]["canonical_smiles"])
        scaf = scaffold_cache.get(ik)
        if scaf is None:
            scaf = compute_bemis_murcko_scaffold(sm)
            scaffold_cache[ik] = scaf
        scaffold_group = scaf if scaf else f"acyclic:{ik}"

        years = [int(r["year"]) for r in selected_rows if r.get("year") is not None]
        tax_groups = frozenset(str(r["tax_group"]) for r in selected_rows if r.get("tax_group"))
        targets = [float(r["target"]) for r in selected_rows if r.get("target") is not None]
        mean_target = sum(targets) / len(targets) if targets else 0.0

        for r in selected_rows:
            r["_dedup_action"] = dedup_action
        active_groups.append(
            _MoleculeGroup(
                group_key=ik,
                inchikey=ik,
                canonical_smiles=sm,
                scaffold_smiles=scaffold_group,
                rows=selected_rows,
                sort_target=mean_target,
                max_year=max(years) if years else None,
                tax_groups=tax_groups,
            )
        )

    if not active_groups:
        raise SplitNotPossibleError(f"Task {task_id!r} has zero active groups after conflict filtering")
    return active_groups, excluded_rows


def _assign_folds(
    train_buckets: Sequence[Sequence[_MoleculeGroup]],
    n_folds: int,
    seed: int,
) -> dict[str, int]:
    """Assign each training group bucket deterministically to one CV fold in `0..n_folds-1`."""
    if n_folds < 2:
        raise ValueError(f"n_folds must be >= 2, got {n_folds}")
    if len(train_buckets) < n_folds:
        raise SplitNotPossibleError(
            f"Need at least {n_folds} training groups for {n_folds}-fold CV, found {len(train_buckets)}"
        )
    rng = random.Random(seed)
    ordered = [list(b) for b in train_buckets]
    rng.shuffle(ordered)
    ordered.sort(key=lambda b: (-sum(len(g.rows) for g in b), b[0].group_key))

    fold_loads = [0] * n_folds
    group_to_fold: dict[str, int] = {}
    for bucket in ordered:
        best_fold = min(range(n_folds), key=lambda f: (fold_loads[f], f))
        bucket_rows = sum(len(g.rows) for g in bucket)
        fold_loads[best_fold] += bucket_rows
        for g in bucket:
            group_to_fold[g.group_key] = best_fold
    return group_to_fold


def _partition_buckets(
    ordered_buckets: Sequence[Sequence[_MoleculeGroup]],
    *,
    total_active_rows: int,
    test_fraction: float,
    calibration_fraction: float,
    n_folds: int,
    seed: int,
    assign_test_first: bool = False,
) -> tuple[list[tuple[_MoleculeGroup, str, int]], dict[str, int]]:
    """Allocate disjoint group buckets into `train` (folds), `calibration`, and `test`."""
    _validate_fractions(test_fraction, calibration_fraction)
    if len(ordered_buckets) < (n_folds + (1 if calibration_fraction > 0 else 0) + 1):
        raise SplitNotPossibleError(
            f"Not enough distinct molecule/scaffold groups ({len(ordered_buckets)}) "
            f"to create {n_folds} train folds plus calibration and test sets."
        )

    target_test = max(1, round(total_active_rows * test_fraction))
    target_cal = max(1, round(total_active_rows * calibration_fraction)) if calibration_fraction > 0 else 0

    train_b: list[Sequence[_MoleculeGroup]] = []
    cal_b: list[Sequence[_MoleculeGroup]] = []
    test_b: list[Sequence[_MoleculeGroup]] = []

    if assign_test_first:
        # e.g., chronological or MaxMin ordered where held-out buckets come from the start/end
        test_count = 0
        cal_count = 0
        idx = 0
        while idx < len(ordered_buckets) and test_count < target_test:
            b = ordered_buckets[idx]
            test_b.append(b)
            test_count += sum(len(g.rows) for g in b)
            idx += 1
        while idx < len(ordered_buckets) and cal_count < target_cal:
            b = ordered_buckets[idx]
            cal_b.append(b)
            cal_count += sum(len(g.rows) for g in b)
            idx += 1
        train_b.extend(ordered_buckets[idx:])
    else:
        # Fill largest groups into train first, then calibration, then test (classic scaffold split)
        target_train = total_active_rows - target_test - target_cal
        train_count = 0
        cal_count = 0
        for i, b in enumerate(ordered_buckets):
            remaining_buckets = len(ordered_buckets) - i
            needed_for_heldout = (1 if cal_b == [] and target_cal > 0 else 0) + (1 if test_b == [] else 0)
            b_size = sum(len(g.rows) for g in b)
            if (
                len(train_b) < n_folds or train_count + b_size <= target_train
            ) and remaining_buckets > needed_for_heldout:
                train_b.append(b)
                train_count += b_size
            elif target_cal > 0 and (not cal_b or cal_count + b_size <= target_cal) and remaining_buckets > 1:
                cal_b.append(b)
                cal_count += b_size
            else:
                test_b.append(b)

    if len(train_b) < n_folds or not test_b or (target_cal > 0 and not cal_b):
        raise SplitNotPossibleError(
            f"Insufficient distinct groups ({len(ordered_buckets)}) after reserving "
            f"{len(train_b)} train, {len(cal_b)} calibration, and {len(test_b)} test buckets."
        )

    fold_map = _assign_folds(train_b, n_folds=n_folds, seed=seed)
    assignments: list[tuple[_MoleculeGroup, str, int]] = []
    for b in train_b:
        for g in b:
            assignments.append((g, "train", fold_map[g.group_key]))
    for b in cal_b:
        for g in b:
            assignments.append((g, "calibration", -1))
    for b in test_b:
        for g in b:
            assignments.append((g, "test", -1))
    return assignments, fold_map


def _build_split_table(
    *,
    task_id: str,
    split_strategy: str,
    assignments: Sequence[tuple[_MoleculeGroup, str, int, str]],
    excluded_rows: Sequence[Mapping[str, Any]],
) -> pa.Table:
    records: list[dict[str, Any]] = []
    for group, partition, fold, group_id in assignments:
        for row in group.rows:
            records.append(
                {
                    "row_id": str(row["row_id"]),
                    "task_id": task_id,
                    "inchikey": group.inchikey,
                    "canonical_smiles": group.canonical_smiles,
                    "scaffold_smiles": group.scaffold_smiles,
                    "split_strategy": split_strategy,
                    "split_version": SPLIT_VERSION,
                    "partition": partition,
                    "fold": int(fold),
                    "group_id": group_id,
                    "dedup_action": str(row.get("_dedup_action", "kept")),
                }
            )
    for ex in excluded_rows:
        records.append(
            {
                "row_id": str(ex["row_id"]),
                "task_id": task_id,
                "inchikey": str(ex["inchikey"]),
                "canonical_smiles": str(ex["canonical_smiles"]),
                "scaffold_smiles": str(ex.get("_scaffold", "")),
                "split_strategy": split_strategy,
                "split_version": SPLIT_VERSION,
                "partition": str(ex["_partition"]),
                "fold": int(ex["_fold"]),
                "group_id": str(ex["_group_id"]),
                "dedup_action": str(ex["_dedup_action"]),
            }
        )

    records.sort(key=lambda r: r["row_id"])
    schema = pa.schema(
        [
            pa.field("row_id", pa.string(), nullable=False),
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("inchikey", pa.string(), nullable=False),
            pa.field("canonical_smiles", pa.string(), nullable=False),
            pa.field("scaffold_smiles", pa.string(), nullable=False),
            pa.field("split_strategy", pa.string(), nullable=False),
            pa.field("split_version", pa.string(), nullable=False),
            pa.field("partition", pa.string(), nullable=False),
            pa.field("fold", pa.int32(), nullable=False),
            pa.field("group_id", pa.string(), nullable=False),
            pa.field("dedup_action", pa.string(), nullable=False),
        ]
    )
    return pa.Table.from_pylist(records, schema=schema)


def scaffold_murcko_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = True,
    conflict_policy: str = "exclude_conflicting",
) -> pa.Table:
    """Group by Bemis–Murcko scaffold (and InChIKey) before splitting into train/cal/test."""
    groups, excluded = _prepare_groups(
        rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    by_scaffold: dict[str, list[_MoleculeGroup]] = defaultdict(list)
    for g in groups:
        by_scaffold[g.scaffold_smiles].append(g)

    ordered_buckets = sorted(
        by_scaffold.values(),
        key=lambda b: (-sum(len(g.rows) for g in b), b[0].scaffold_smiles),
    )
    total_active = sum(len(g.rows) for g in groups)
    raw_assignments, _ = _partition_buckets(
        ordered_buckets,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=False,
    )
    assignments = [(g, part, fold, g.scaffold_smiles) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy="scaffold_murcko",
        assignments=assignments,
        excluded_rows=excluded,
    )


def maxmin_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = True,
    conflict_policy: str = "exclude_conflicting",
) -> pa.Table:
    """Select maximally diverse held-out molecule groups via RDKit MaxMinPicker."""
    groups, excluded = _prepare_groups(
        rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    _validate_fractions(test_fraction, calibration_fraction)
    total_active = sum(len(g.rows) for g in groups)
    target_heldout = max(2 if calibration_fraction > 0 else 1, round(total_active * (test_fraction + calibration_fraction)))
    n_picks = min(len(groups) - n_folds, max(1, round(len(groups) * (test_fraction + calibration_fraction))))
    if n_picks < (2 if calibration_fraction > 0 else 1) or len(groups) - n_picks < n_folds:
        raise SplitNotPossibleError(
            f"Task {task_id!r} lacks enough groups ({len(groups)}) for MaxMin {n_folds}-fold + held-out split."
        )

    fps = [compute_morgan_fingerprint(g.canonical_smiles) for g in groups]
    picker = rdSimDivPickers.MaxMinPicker()
    picked_indices = list(picker.LazyBitVectorPick(fps, len(fps), n_picks, seed=seed))
    picked_set = set(picked_indices)

    held_buckets = [[groups[i]] for i in picked_indices]
    train_buckets = [[g] for i, g in enumerate(groups) if i not in picked_set]
    ordered_buckets = held_buckets + train_buckets

    raw_assignments, _ = _partition_buckets(
        ordered_buckets,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=True,
    )
    assignments = [(g, part, fold, g.group_key) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy="maxmin",
        assignments=assignments,
        excluded_rows=excluded,
    )


def time_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = True,
    conflict_policy: str = "exclude_conflicting",
) -> pa.Table:
    """Chronological molecule-grouped split using `year`; fails clearly when `year` is absent."""
    clean_rows = _validate_input_rows(rows, task_id)
    if "year" not in clean_rows[0] or any(r.get("year") is None for r in clean_rows):
        raise SplitNotPossibleError(
            f"Time split is not possible for {task_id!r}: required 'year' column is missing or incomplete."
        )
    groups, excluded = _prepare_groups(
        clean_rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    if len({g.max_year for g in groups}) < 2:
        raise SplitNotPossibleError(f"Time split is not possible for {task_id!r}: all rows share one year.")

    ordered_newest_first = [[g] for g in sorted(groups, key=lambda g: (-(g.max_year or 0), g.group_key))]
    total_active = sum(len(g.rows) for g in groups)
    raw_assignments, _ = _partition_buckets(
        ordered_newest_first,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=True,
    )
    assignments = [(g, part, fold, g.group_key) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy="time",
        assignments=assignments,
        excluded_rows=excluded,
    )


def occurrence_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    strategy_name: str = "occurrence_grouped",
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = False,
    conflict_policy: str = "keep_grouped",
) -> pa.Table:
    """Molecule-grouped occurrence split keeping all assays of one InChIKey in one partition."""
    groups, excluded = _prepare_groups(
        rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    rng = random.Random(seed)
    shuffled = [[g] for g in groups]
    rng.shuffle(shuffled)
    total_active = sum(len(g.rows) for g in groups)
    raw_assignments, _ = _partition_buckets(
        shuffled,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=True,
    )
    assignments = [(g, part, fold, g.group_key) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy=strategy_name,
        assignments=assignments,
        excluded_rows=excluded,
    )


def cross_taxa_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    target_taxon: str = "fish",
    mode: str = "diff",
    calibration_fraction: float = 0.12,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
) -> pa.Table:
    """Cross-taxa AC2F split (`source taxa -> target_taxon`); requires `tax_group` column."""
    if mode not in ("diff", "same"):
        raise ValueError(f"cross_taxa mode must be 'diff' or 'same', got {mode!r}")
    clean_rows = _validate_input_rows(rows, task_id)
    if "tax_group" not in clean_rows[0]:
        raise SplitNotPossibleError(
            f"Cross-taxa (AC2F) split is not possible for {task_id!r}: required 'tax_group' column is missing."
        )

    taxa_present = {str(r.get("tax_group") or "") for r in clean_rows}
    if target_taxon not in taxa_present or len(taxa_present - {target_taxon, ""}) == 0:
        raise SplitNotPossibleError(
            f"Cross-taxa (AC2F) split is not possible for {task_id!r}: need both {target_taxon!r} "
            f"and at least one source taxon, found {sorted(taxa_present)}."
        )

    # Split rows first by taxon, then check standardized InChIKey overlap across source vs target taxa
    dev_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    test_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in clean_rows:
        tg = str(r.get("tax_group") or "")
        if not tg:
            raise SplitNotPossibleError(f"Task {task_id!r} has empty tax_group value")
        if tg == target_taxon:
            test_by_ik[str(r["inchikey"])].append(r)
        else:
            dev_by_ik[str(r["inchikey"])].append(r)

    shared_iks = set(dev_by_ik.keys()) & set(test_by_ik.keys())
    excluded: list[dict[str, Any]] = []

    if mode == "diff":
        for ik in sorted(shared_iks):
            for r in dev_by_ik.pop(ik) + test_by_ik.pop(ik):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_cross_taxa_overlap",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_cross_taxa_inchikey_overlap",
                    }
                )
    else:
        # `same` keeps only chemicals observed in both source and target taxa (intentionally overlapping)
        if not shared_iks:
            raise SplitNotPossibleError(
                f"Cross-taxa AC2F-same split is not possible for {task_id!r}: zero shared InChIKeys across taxa."
            )
        for ik in sorted(set(dev_by_ik.keys()) - shared_iks):
            for r in dev_by_ik.pop(ik):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_non_shared_taxa",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_non_shared_ac2f_same",
                    }
                )
        for ik in sorted(set(test_by_ik.keys()) - shared_iks):
            for r in test_by_ik.pop(ik):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_non_shared_taxa",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_non_shared_ac2f_same",
                    }
                )

    dev_groups, _ = _prepare_groups(
        [r for grp in dev_by_ik.values() for r in grp],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )
    test_groups, _ = _prepare_groups(
        [r for grp in test_by_ik.values() for r in grp],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )

    rng = random.Random(seed)
    dev_list = list(dev_groups)
    rng.shuffle(dev_list)
    total_dev = sum(len(g.rows) for g in dev_list)
    target_cal = max(1, round(total_dev * calibration_fraction)) if calibration_fraction > 0 else 0
    cal_groups: list[_MoleculeGroup] = []
    train_groups: list[_MoleculeGroup] = []
    cal_rows_cnt = 0
    for i, g in enumerate(dev_list):
        if target_cal > 0 and cal_rows_cnt < target_cal and (len(dev_list) - i) > n_folds:
            cal_groups.append(g)
            cal_rows_cnt += len(g.rows)
        else:
            train_groups.append(g)

    fold_map = _assign_folds([[g] for g in train_groups], n_folds=n_folds, seed=seed)
    assignments: list[tuple[_MoleculeGroup, str, int, str]] = []
    for g in train_groups:
        assignments.append((g, "train", fold_map[g.group_key], g.group_key))
    for g in cal_groups:
        assignments.append((g, "calibration", -1, g.group_key))
    for g in test_groups:
        assignments.append((g, "test", -1, g.group_key))

    return _build_split_table(
        task_id=task_id,
        split_strategy=f"cross_taxa_ac2f_{mode}",
        assignments=assignments,
        excluded_rows=excluded,
    )


def official_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    official_col: str,
    strategy_name: str,
    calibration_fraction: float = 0.12,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    filter_col: str | None = None,
) -> pa.Table:
    """Wrap an official dataset split unchanged for `test`, adding `train` folds & `calibration`."""
    clean_rows = _validate_input_rows(rows, task_id)
    if official_col not in clean_rows[0]:
        raise SplitNotPossibleError(f"Official split column {official_col!r} not found in {task_id!r}")

    active_rows = (
        [r for r in clean_rows if bool(r.get(filter_col, False))]
        if filter_col is not None
        else clean_rows
    )
    excluded: list[dict[str, Any]] = []
    if filter_col is not None:
        for r in clean_rows:
            if not bool(r.get(filter_col, False)):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_subset",
                        "_fold": -1,
                        "_group_id": str(r["inchikey"]),
                        "_scaffold": "",
                        "_dedup_action": f"outside_{filter_col}",
                    }
                )

    dev_rows = [r for r in active_rows if str(r.get(official_col) or "") != "test"]
    test_rows = [r for r in active_rows if str(r.get(official_col) or "") == "test"]
    if not dev_rows or not test_rows:
        raise SplitNotPossibleError(
            f"Official split {official_col!r} in {task_id!r} lacks train or test rows"
        )

    # Preserve official fold IDs if column uses '0'..'4', else assign grouped 5-fold CV
    official_fold_vals = {str(r.get(official_col) or "") for r in dev_rows}
    has_official_folds = official_fold_vals.issubset({str(i) for i in range(n_folds)})

    # Group development rows by InChIKey so calibration never splits an InChIKey from train
    dev_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in dev_rows:
        dev_by_ik[str(r["inchikey"])].append(r)

    dev_iks = sorted(dev_by_ik.keys())
    rng = random.Random(seed)
    rng.shuffle(dev_iks)
    target_cal_rows = max(1, round(len(dev_rows) * calibration_fraction)) if calibration_fraction > 0 else 0
    cal_iks: set[str] = set()
    cal_cnt = 0
    for i, ik in enumerate(dev_iks):
        if target_cal_rows > 0 and cal_cnt < target_cal_rows and (len(dev_iks) - i) > n_folds:
            cal_iks.add(ik)
            cal_cnt += len(dev_by_ik[ik])

    train_dev_groups, _ = _prepare_groups(
        [r for ik in dev_iks if ik not in cal_iks for r in dev_by_ik[ik]],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )
    cal_dev_groups, _ = _prepare_groups(
        [r for ik in cal_iks for r in dev_by_ik[ik]],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    ) if cal_iks else ([], [])

    test_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in test_rows:
        test_by_ik[str(r["inchikey"])].append(r)
    test_groups, _ = _prepare_groups(
        test_rows,
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )

    assignments: list[tuple[_MoleculeGroup, str, int, str]] = []
    if has_official_folds:
        # Keep official fold assignments on a per-row basis while preserving grouped cal/test
        for g in train_dev_groups:
            # All rows in an official fold table keep their published fold value
            fold_vals = {int(str(r[official_col])) for r in g.rows}
            if len(fold_vals) == 1:
                assignments.append((g, "train", next(iter(fold_vals)), g.group_key))
            else:
                # Official split put same InChIKey across folds (e.g. totallyrandom); emit per-row split
                for r in g.rows:
                    single = _MoleculeGroup(
                        group_key=g.group_key,
                        inchikey=g.inchikey,
                        canonical_smiles=g.canonical_smiles,
                        scaffold_smiles=g.scaffold_smiles,
                        rows=(r,),
                        sort_target=g.sort_target,
                        max_year=g.max_year,
                        tax_groups=g.tax_groups,
                    )
                    assignments.append((single, "train", int(str(r[official_col])), g.group_key))
    else:
        fold_map = _assign_folds([[g] for g in train_dev_groups], n_folds=n_folds, seed=seed)
        for g in train_dev_groups:
            assignments.append((g, "train", fold_map[g.group_key], g.group_key))

    for g in cal_dev_groups:
        assignments.append((g, "calibration", -1, g.group_key))
    for g in test_groups:
        assignments.append((g, "test", -1, g.group_key))

    for g, _, _, _ in assignments:
        for r in g.rows:
            r["_dedup_action"] = "official_source_split"

    return _build_split_table(
        task_id=task_id,
        split_strategy=strategy_name,
        assignments=assignments,
        excluded_rows=excluded,
    )


def _save_split_table(table: pa.Table, destination: Path) -> dict[str, Any]:
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, destination, expected_columns=table.column_names
    )
    rows = table.to_pylist()
    counts = defaultdict(int)
    for r in rows:
        counts[r["partition"]] += 1
    return {
        "file": destination.name,
        "bytes": file_bytes,
        "sha256": sha256_str,
        "total_rows": re_read_rows,
        "partition_counts": dict(sorted(counts.items())),
    }


def build_all_splits(
    prepared_dir: Path,
    output_dir: Path,
    *,
    seed: int = DEFAULT_SEED,
    n_folds: int = DEFAULT_N_FOLDS,
) -> dict[str, Any]:
    """Generate versioned split Parquet tables for all prepared Week 02 tasks and audit them."""
    splits_dir = output_dir / "splits"
    splits_dir.mkdir(parents=True, exist_ok=True)
    saved_entries: list[dict[str, Any]] = []
    split_paths: list[Path] = []

    def emit(task_id: str, strategy: str, table: pa.Table) -> None:
        dest = splits_dir / f"{task_id}__{strategy}.parquet"
        meta = _save_split_table(table, dest)
        saved_entries.append({"task_id": task_id, "split_strategy": strategy, **meta})
        split_paths.append(dest)

    # 1. ApisTox: official MaxMin, Time, Random + molecule-grouped scaffold check
    apistox_path = prepared_dir / "apistox.parquet"
    if apistox_path.is_file():
        api_rows = pq.read_table(apistox_path).to_pylist()
        for col, name in (
            ("split_maxmin", "official_maxmin"),
            ("split_time", "official_time"),
            ("split_random", "official_random"),
        ):
            emit("apistox", name, official_split(api_rows, task_id="apistox", official_col=col, strategy_name=name, n_folds=n_folds, seed=seed))
        emit("apistox", "scaffold_murcko", scaffold_murcko_split(api_rows, task_id="apistox", n_folds=n_folds, seed=seed))

    # 2. ADORE: official t-F2F & a-CA2F splits (audited unchanged) + corrected molecule-grouped splits
    adore_path = prepared_dir / "adore.parquet"
    if adore_path.is_file():
        adore_rows = pq.read_table(adore_path).to_pylist()
        for f_col, col, name in (
            ("in_tf2f", "split_tf2f_scaffold_murcko", "official_tf2f_scaffold_murcko"),
            ("in_tf2f", "split_tf2f_occurrence", "official_tf2f_occurrence"),
            ("in_tf2f", "split_tf2f_random", "official_tf2f_random"),
            ("in_tf2f", "split_tf2f_totallyrandom", "official_tf2f_totallyrandom"),
            ("in_aca2f_same", "split_aca2f_same_occurrence", "official_aca2f_same"),
            ("in_aca2f_diff", "split_aca2f_diff_occurrence", "official_aca2f_diff"),
        ):
            emit(
                "adore",
                name,
                official_split(
                    adore_rows,
                    task_id="adore",
                    official_col=col,
                    strategy_name=name,
                    filter_col=f_col,
                    n_folds=n_folds,
                    seed=seed,
                ),
            )
        # Molecule-grouped corrected splits with 0 exact InChIKey overlap
        tf2f_only = [r for r in adore_rows if bool(r["in_tf2f"])]
        emit(
            "adore",
            "corrected_tf2f_occurrence",
            occurrence_split(
                tf2f_only,
                task_id="adore",
                strategy_name="corrected_tf2f_occurrence",
                n_folds=n_folds,
                seed=seed,
                deduplicate_agreed=False,
                conflict_policy="keep_grouped",
            ),
        )
        emit(
            "adore",
            "scaffold_murcko",
            scaffold_murcko_split(
                adore_rows,
                task_id="adore",
                n_folds=n_folds,
                seed=seed,
                deduplicate_agreed=False,
                conflict_policy="keep_grouped",
            ),
        )
        emit(
            "adore",
            "cross_taxa_ac2f_diff",
            cross_taxa_split(
                adore_rows,
                task_id="adore",
                target_taxon="fish",
                mode="diff",
                n_folds=n_folds,
                seed=seed,
            ),
        )

    # 3. Six TDC tasks: Bemis-Murcko scaffold split (primary) + MaxMin diversity check
    for tdc_task in ("dili", "herg", "ames", "ld50_zhu", "lipophilicity_az", "solubility_aqsoldb"):
        p = prepared_dir / f"{tdc_task}.parquet"
        if not p.is_file():
            continue
        tdc_rows = pq.read_table(p).to_pylist()
        emit(
            tdc_task,
            "scaffold_murcko",
            scaffold_murcko_split(tdc_rows, task_id=tdc_task, n_folds=n_folds, seed=seed),
        )

    # Run leakage & Tanimoto novelty audit across all emitted split files
    audit_json = output_dir / "split_audit_report.json"
    audit_md = output_dir / "split_audit_report.md"
    audit_sims = output_dir / "held_out_tanimoto_similarities.parquet"
    audit_payload = run_split_audit(
        split_paths,
        audit_json,
        audit_md,
        output_sims_parquet=audit_sims,
    )

    manifest = {
        "schema_version": SPLIT_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "seed": seed,
        "n_folds": n_folds,
        "unsplit_catalogs": [
            {
                "task_id": "lotus_plantae",
                "reason": "Unlabeled natural-product catalog; reserved for Week 10 OOD check and Week 13 screening.",
            }
        ],
        "splits": saved_entries,
        "audit_report_json": audit_json.name,
        "audit_report_md": audit_md.name,
        "held_out_similarities_parquet": audit_sims.name,
        "audit_summary": {
            "total_checks": audit_payload["total_checks"],
            "passed_checks": audit_payload["passed_checks"],
            "failed_checks": audit_payload["failed_checks"],
            "empty_novel_slices": audit_payload["empty_novel_slices"],
        },
    }
    manifest_path = output_dir / "split_manifest.json"
    tmp = manifest_path.with_name(manifest_path.name + ".tmp")
    try:
        tmp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        tmp.replace(manifest_path)
    finally:
        tmp.unlink(missing_ok=True)
    return manifest


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-split`."""
    parser = argparse.ArgumentParser(
        description="Build versioned row-to-split Parquet tables and run the Tanimoto leakage audit."
    )
    parser.add_argument(
        "--prepared-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
        help="Directory holding Week 02 prepared Parquet tables",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03"),
        help="Directory for Week 03 split tables and audit reports",
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--n-folds", type=int, default=DEFAULT_N_FOLDS)
    args = parser.parse_args(argv)
    try:
        manifest = build_all_splits(
            args.prepared_dir,
            args.output_dir,
            seed=args.seed,
            n_folds=args.n_folds,
        )
    except (OSError, ValueError) as exc:
        print(f"split generation failed: {exc}", file=sys.stderr)
        return 1

    s = manifest["audit_summary"]
    print(
        f"Generated {len(manifest['splits'])} split tables ({manifest['schema_version']}). "
        f"Audit: {s['passed_checks']}/{s['total_checks']} passed zero-overlap gate, "
        f"{s['failed_checks']} failed (legacy source splits), {s['empty_novel_slices']} empty novel slices."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

### Complete file: `tests/test_splits.py`

New: splitter, audit, missing-field and overlap checks. Create it in the learner project.

```python
"""Focused tests for Week 03 splitters and pairwise Tanimoto leakage audit gate."""

from __future__ import annotations

import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from verdemol.data.standardize import standardize_smiles
from verdemol.splits.audit import (
    audit_partition_pair,
    audit_split_table,
    compute_bemis_murcko_scaffold,
    compute_morgan_fingerprint,
    main as audit_main,
)
from verdemol.splits.splitters import (
    SplitNotPossibleError,
    build_all_splits,
    cross_taxa_split,
    main as split_main,
    maxmin_split,
    occurrence_split,
    official_split,
    scaffold_murcko_split,
    time_split,
)


def _make_row(
    idx: int,
    smiles: str,
    target: float = 0.0,
    *,
    task_id: str = "demo",
    year: int | None = None,
    tax_group: str | None = None,
    has_label_conflict: bool = False,
) -> dict[str, object]:
    std = standardize_smiles(smiles)
    row: dict[str, object] = {
        "row_id": f"{task_id}:{idx:04d}",
        "task_id": task_id,
        "source_row_index": idx,
        "input_smiles": std.input_smiles,
        "canonical_smiles": std.canonical_smiles,
        "inchikey": std.inchikey,
        "is_duplicate_inchikey": False,
        "has_label_conflict": has_label_conflict,
        "target": target,
    }
    if year is not None:
        row["year"] = year
    if tax_group is not None:
        row["tax_group"] = tax_group
    return row


def _diverse_smiles_panel() -> list[str]:
    """Sixteen distinct molecules across multiple scaffolds and acyclic chains."""
    return [
        "c1ccccc1",  # benzene
        "Cc1ccccc1",  # toluene (shares benzene scaffold)
        "CCc1ccccc1",  # ethylbenzene (shares benzene scaffold)
        "COc1ccccc1",  # anisole (shares benzene scaffold)
        "c1ccncc1",  # pyridine
        "Cc1ccncc1",  # methylpyridine (shares pyridine scaffold)
        "c1ccc2ccccc2c1",  # naphthalene
        "Cc1ccc2ccccc2c1",  # methylnaphthalene
        "C1CCCCC1",  # cyclohexane
        "CC1CCCCC1",  # methylcyclohexane
        "c1cnc2ccccc2n1",  # quinoxaline
        "c1ccc(cc1)-c2ccccc2",  # biphenyl
        "C1CCNCC1",  # piperidine
        "C1CCOCC1",  # tetrahydropyran
        "CCO",  # acyclic ethanol
        "CCCC(=O)O",  # acyclic butyric acid
    ]


def test_morgan_and_scaffold_helpers_handle_valid_and_invalid_inputs() -> None:
    fp = compute_morgan_fingerprint("CC(=O)Oc1ccccc1C(=O)O")
    assert len(fp) == 2048
    assert compute_bemis_murcko_scaffold("CC(=O)Oc1ccccc1C(=O)O") == "c1ccccc1"
    assert compute_bemis_murcko_scaffold("CCO") == ""
    with pytest.raises(ValueError, match="Invalid SMILES"):
        compute_morgan_fingerprint("C1CC")
    with pytest.raises(ValueError, match="non-empty"):
        compute_bemis_murcko_scaffold("   ")


def test_scaffold_split_groups_scaffolds_duplicates_and_conflicts_cleanly() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i % 2)) for i, sm in enumerate(panel)]
    # Add an agreed duplicate (OCC matches CCO) and a conflicting duplicate pair
    rows.append(_make_row(100, "OCC", 0.0))
    rows.append(_make_row(101, "C1CC1", 0.0, has_label_conflict=True))
    rows.append(_make_row(102, "C1CC1", 1.0, has_label_conflict=True))

    table = scaffold_murcko_split(rows, task_id="demo", n_folds=5, seed=42)
    assert table.num_rows == len(rows)

    records = table.to_pylist()
    excluded_conflict = [r for r in records if r["partition"] == "excluded_conflict"]
    excluded_dup = [r for r in records if r["partition"] == "excluded_duplicate"]
    assert len(excluded_conflict) == 2
    assert len(excluded_dup) == 1

    summaries, _ = audit_split_table(records)
    assert all(s.gate_passed for s in summaries)
    assert all(s.exact_inchikey_overlap_count == 0 for s in summaries)
    assert all(s.nonempty_scaffold_overlap_count == 0 for s in summaries)

    train_folds = {r["fold"] for r in records if r["partition"] == "train"}
    assert train_folds == {0, 1, 2, 3, 4}


def test_maxmin_split_selects_diverse_heldout_and_passes_audit() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i)) for i, sm in enumerate(panel)]
    table = maxmin_split(rows, task_id="demo", n_folds=5, seed=42)
    summaries, _ = audit_split_table(table.to_pylist())
    assert all(s.gate_passed for s in summaries)
    assert all(s.exact_inchikey_overlap_count == 0 for s in summaries)


def test_time_split_respects_chronology_and_fails_without_year() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i), year=1990 + i) for i, sm in enumerate(panel)]
    # Add older/newer duplicate of CCO so max(year) keeps them together without leakage
    rows.append(_make_row(99, "OCC", 0.0, year=1985))

    table = time_split(rows, task_id="demo", n_folds=5, seed=42)
    records = table.to_pylist()
    summaries, _ = audit_split_table(records)
    assert all(s.gate_passed for s in summaries)

    year_by_row = {r["row_id"]: r["year"] for r in rows}
    train_max_year = max(year_by_row[r["row_id"]] for r in records if r["partition"] == "train")
    test_min_year = min(year_by_row[r["row_id"]] for r in records if r["partition"] == "test")
    assert train_max_year <= test_min_year

    # Missing 'year' field must raise SplitNotPossibleError
    no_year_rows = [_make_row(i, sm, float(i)) for i, sm in enumerate(panel)]
    with pytest.raises(SplitNotPossibleError, match="year"):
        time_split(no_year_rows, task_id="tdc_like")


def test_occurrence_split_keeps_multi_assay_molecules_together() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i)) for i, sm in enumerate(panel)]
    # Repeat every molecule across 2 simulated assays
    rows.extend([_make_row(100 + i, sm, float(i) + 0.5) for i, sm in enumerate(panel)])

    table = occurrence_split(rows, task_id="adore_like", n_folds=5, seed=42)
    records = table.to_pylist()
    assert len(records) == 32
    summaries, _ = audit_split_table(records)
    assert all(s.gate_passed for s in summaries)
    assert all(s.exact_inchikey_overlap_count == 0 for s in summaries)


def test_cross_taxa_split_diff_vs_same_and_missing_tax_group() -> None:
    panel = _diverse_smiles_panel()
    # 7 crusta-only, 7 fish-only, and 2 shared across both taxa
    rows = []
    for i, sm in enumerate(panel[:7]):
        rows.append(_make_row(i, sm, float(i), tax_group="crusta"))
    for i, sm in enumerate(panel[7:14]):
        rows.append(_make_row(100 + i, sm, float(i), tax_group="fish"))
    for i, sm in enumerate(panel[14:]):
        rows.append(_make_row(200 + i, sm, 1.0, tax_group="crusta"))
        rows.append(_make_row(300 + i, sm, 2.0, tax_group="fish"))

    diff_table = cross_taxa_split(rows, task_id="adore_like", mode="diff", n_folds=5, seed=42)
    diff_recs = diff_table.to_pylist()
    assert sum(1 for r in diff_recs if r["partition"] == "excluded_cross_taxa_overlap") == 4
    diff_summaries, _ = audit_split_table(diff_recs)
    assert all(s.gate_passed for s in diff_summaries)

    same_table = cross_taxa_split(
        rows, task_id="adore_like", mode="same", calibration_fraction=0.0, n_folds=2, seed=42
    )
    same_summaries, _ = audit_split_table(same_table.to_pylist())
    assert same_summaries[0].gate_passed is False
    assert same_summaries[0].exact_inchikey_overlap_count == 2
    assert same_summaries[0].novel_slice_empty is True

    no_taxa = [_make_row(i, sm, 0.0) for i, sm in enumerate(panel)]
    with pytest.raises(SplitNotPossibleError, match="tax_group"):
        cross_taxa_split(no_taxa, task_id="tdc_like")


def test_audit_flags_empty_novel_slice_and_leakage_separately() -> None:
    # Zero InChIKey overlap, yet test molecule is close analog (>= 0.60 Tanimoto) -> empty novel slice
    long_chain_train = [_make_row(0, "CCCCCCCCCCCCCCCCCCCC", 1.0)]
    close_analog_test = [_make_row(1, "CCCCCCCCCCCCCCCCCCC", 1.0)]
    summary, _ = audit_partition_pair(
        long_chain_train,
        close_analog_test,
        task_id="demo",
        split_strategy="manual",
        comparison="train_vs_test",
    )
    assert summary.gate_passed is True
    assert summary.novel_slice_count == 0
    assert summary.novel_slice_empty is True
    assert "empty" in summary.notes.lower()

    # Exact InChIKey overlap fails Gate 1
    leaked_test = [_make_row(2, "CCCCCCCCCCCCCCCCCCCC", 1.0)]
    leaked_summary, _ = audit_partition_pair(
        long_chain_train,
        leaked_test,
        task_id="demo",
        split_strategy="leaked",
        comparison="train_vs_test",
    )
    assert leaked_summary.gate_passed is False
    assert leaked_summary.exact_inchikey_overlap_count == 1


def test_build_all_splits_and_cli_audit_roundtrip(tmp_path: Path) -> None:
    prepared_dir = tmp_path / "prepared"
    splits_out = tmp_path / "week03"
    prepared_dir.mkdir(parents=True)

    panel = _diverse_smiles_panel()
    dili_rows = [_make_row(i, sm, float(i % 2), task_id="dili") for i, sm in enumerate(panel)]
    schema = pa.schema(
        [
            pa.field("row_id", pa.string(), nullable=False),
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("source_row_index", pa.int64(), nullable=False),
            pa.field("input_smiles", pa.string(), nullable=False),
            pa.field("canonical_smiles", pa.string(), nullable=False),
            pa.field("inchikey", pa.string(), nullable=False),
            pa.field("is_duplicate_inchikey", pa.bool_(), nullable=False),
            pa.field("has_label_conflict", pa.bool_(), nullable=False),
            pa.field("target", pa.float64(), nullable=False),
        ]
    )
    pq.write_table(pa.Table.from_pylist(dili_rows, schema=schema), prepared_dir / "dili.parquet")

    assert split_main(["--prepared-dir", str(prepared_dir), "--output-dir", str(splits_out)]) == 0
    manifest = json.loads((splits_out / "split_manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema_version"] == "week-03.v1"
    assert manifest["unsplit_catalogs"][0]["task_id"] == "lotus_plantae"
    assert (splits_out / "split_audit_report.json").is_file()
    assert (splits_out / "split_audit_report.md").is_file()
    assert (splits_out / "held_out_tanimoto_similarities.parquet").is_file()

    assert (
        audit_main(
            [
                "--splits-dir",
                str(splits_out / "splits"),
                "--output-json",
                str(splits_out / "re_audit.json"),
                "--output-md",
                str(splits_out / "re_audit.md"),
                "--fail-on-leakage",
            ]
        )
        == 0
    )

    # Now create an intentional leaky split table and verify --fail-on-leakage exits 1
    leaky = official_split(
        [{**r, "off_col": "0" if i < 14 else "test"} for i, r in enumerate(dili_rows)]
        + [{**dili_rows[0], "row_id": "dili:9999", "off_col": "test"}],
        task_id="dili",
        official_col="off_col",
        strategy_name="leaky_official",
        calibration_fraction=0.0,
        n_folds=2,
    )
    pq.write_table(leaky, splits_out / "splits/dili__leaky_official.parquet")
    assert (
        audit_main(
            [
                "--splits-dir",
                str(splits_out / "splits"),
                "--output-json",
                str(splits_out / "re_audit_leak.json"),
                "--output-md",
                str(splits_out / "re_audit_leak.md"),
                "--fail-on-leakage",
            ]
        )
        == 1
    )
```

### Complete book lab: `notebooks/week-03-lab.ipynb`

This file already exists in the **learning book**: [open the Week 03 lab](../../notebooks/week-03-lab.ipynb). The complete notebook is shown below for inspection, not as a file to put in the learner project. Its cells use the book's sample and reference environment, so running it checks the book example, not your separate project. Follow the earlier lab instructions to run it from the book root. Its practice data or synthetic labels are not full benchmark evidence.

```json
{
 "cells": [
  {
   "cell_type": "markdown",
   "id": "week-03-intro",
   "metadata": {},
   "source": [
    "# Week 03 CPU lab: Splitters & Tanimoto Leakage Audit Gate\n",
    "\n",
    "This lab computes Bemis–Murcko scaffolds and Morgan fingerprints (`radius=3, 2048 bits`) on the ten offline sample molecules, builds grouped train/calibration/test splits on **synthetic** practice targets, checks when `time` and `cross_taxa` splits are not possible, and tests the Tanimoto leakage audit gate.\n",
    "\n",
    "- **Working directory:** run from the `verdemol-learning` repository root.\n",
    "- **Prerequisites:** read [Week 03 notes](../roadmap/week-03-splitters-and-tanimoto-leakage-audit/learning-notes.md) first.\n",
    "- **Return trip:** [Week 03 practice](../roadmap/week-03-splitters-and-tanimoto-leakage-audit/exercises.md).\n",
    "- **Important guardrail:** `datasets/mini_samples/sample_molecules.csv` has **no measured outcome labels**. Target values attached below are explicitly **synthetic** fixtures for testing splits and overlap gates—never use them to measure model accuracy.\n"
   ]
  },
  {
   "cell_type": "code",
   "id": "week-03-setup",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "import csv\n",
    "import sys\n",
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
    "from rdkit import DataStructs, __version__ as rdkit_version\n",
    "from verdemol.data.standardize import standardize_smiles\n",
    "from verdemol.splits import (\n",
    "    SplitNotPossibleError,\n",
    "    audit_partition_pair,\n",
    "    audit_split_table,\n",
    "    compute_bemis_murcko_scaffold,\n",
    "    compute_morgan_fingerprint,\n",
    "    cross_taxa_split,\n",
    "    maxmin_split,\n",
    "    scaffold_murcko_split,\n",
    "    time_split,\n",
    ")\n",
    "\n",
    "with (root / \"datasets/mini_samples/sample_molecules.csv\").open(encoding=\"utf-8\", newline=\"\") as f:\n",
    "    sample_rows = list(csv.DictReader(f))\n",
    "\n",
    "print(f\"Python: {sys.version.split()[0]}, RDKit: {rdkit_version}, sample rows: {len(sample_rows)}\")"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-03-scaffolds-heading",
   "metadata": {},
   "source": [
    "## 1. Inspect Bemis–Murcko scaffolds and pairwise Tanimoto similarity\n",
    "\n",
    "Molecules that share a ring system (such as `aspirin`, `ibuprofen`, and `acetaminophen`, all built around a benzene ring `c1ccccc1`) share a Bemis–Murcko scaffold, while an acyclic molecule such as `metformin_hcl_salt` has an empty ring scaffold (`\"\"`)."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-03-scaffolds",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "fps = {}\n",
    "for row in sample_rows:\n",
    "    std = standardize_smiles(row[\"smiles\"])\n",
    "    scaf = compute_bemis_murcko_scaffold(std.canonical_smiles)\n",
    "    fps[row[\"name\"]] = compute_morgan_fingerprint(std.canonical_smiles)\n",
    "    print(f\"{row['name']:20s} | scaffold={scaf or '<acyclic>':30s} | inchikey={std.inchikey[:14]}\")\n",
    "\n",
    "sim_karanja_pair = DataStructs.TanimotoSimilarity(fps[\"karanjin\"], fps[\"pongamol\"])\n",
    "sim_aspirin_neonic = DataStructs.TanimotoSimilarity(fps[\"aspirin\"], fps[\"imidacloprid\"])\n",
    "print(f\"\\nTanimoto(karanjin, pongamol)   = {sim_karanja_pair:.3f}\")\n",
    "print(f\"Tanimoto(aspirin, imidacloprid)= {sim_aspirin_neonic:.3f}\")"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-03-splits-heading",
   "metadata": {},
   "source": [
    "## 2. Group duplicates, reserve train folds + calibration + test, and audit overlap\n",
    "\n",
    "We build a **synthetic** 16-molecule panel from the 10 sample rows plus 6 distinct scaffolds, along with an agreed duplicate (`CCO`/`OCC`) and a conflicting duplicate pair (`C1CC1`), then run `scaffold_murcko_split` and `maxmin_split`."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-03-splits",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "extra_smiles = [\n",
    "    \"c1ccncc1\",\n",
    "    \"Cc1ccncc1\",\n",
    "    \"c1ccc2ccccc2c1\",\n",
    "    \"C1CCCCC1\",\n",
    "    \"C1CCNCC1\",\n",
    "    \"C1CCOCC1\",\n",
    "    \"CCO\",\n",
    "    \"OCC\",\n",
    "    \"C1CC1\",\n",
    "    \"C1CC1\",\n",
    "]\n",
    "synthetic_rows = []\n",
    "for i, r in enumerate(sample_rows):\n",
    "    std = standardize_smiles(r[\"smiles\"])\n",
    "    synthetic_rows.append({\n",
    "        \"row_id\": f\"syn:{i:04d}\",\n",
    "        \"task_id\": \"synthetic_demo\",\n",
    "        \"source_row_index\": i,\n",
    "        \"input_smiles\": std.input_smiles,\n",
    "        \"canonical_smiles\": std.canonical_smiles,\n",
    "        \"inchikey\": std.inchikey,\n",
    "        \"is_duplicate_inchikey\": False,\n",
    "        \"has_label_conflict\": False,\n",
    "        \"target\": float(i % 2),\n",
    "    })\n",
    "for j, sm in enumerate(extra_smiles):\n",
    "    idx = len(sample_rows) + j\n",
    "    std = standardize_smiles(sm)\n",
    "    is_conflict = sm == \"C1CC1\"\n",
    "    synthetic_rows.append({\n",
    "        \"row_id\": f\"syn:{idx:04d}\",\n",
    "        \"task_id\": \"synthetic_demo\",\n",
    "        \"source_row_index\": idx,\n",
    "        \"input_smiles\": std.input_smiles,\n",
    "        \"canonical_smiles\": std.canonical_smiles,\n",
    "        \"inchikey\": std.inchikey,\n",
    "        \"is_duplicate_inchikey\": sm in {\"CCO\", \"OCC\", \"C1CC1\"},\n",
    "        \"has_label_conflict\": is_conflict,\n",
    "        \"target\": 1.0 if (is_conflict and j == len(extra_smiles) - 1) else 0.0,\n",
    "    })\n",
    "\n",
    "scaf_table = scaffold_murcko_split(synthetic_rows, task_id=\"synthetic_demo\", n_folds=5, seed=42)\n",
    "maxmin_table = maxmin_split(synthetic_rows, task_id=\"synthetic_demo\", n_folds=5, seed=42)\n",
    "\n",
    "for name, tbl in [(\"scaffold_murcko\", scaf_table), (\"maxmin\", maxmin_table)]:\n",
    "    recs = tbl.to_pylist()\n",
    "    summaries, _ = audit_split_table(recs)\n",
    "    counts = {}\n",
    "    for r in recs:\n",
    "        counts[r[\"partition\"]] = counts.get(r[\"partition\"], 0) + 1\n",
    "    print(f\"{name}: total={tbl.num_rows}, partitions={counts}\")\n",
    "    for s in summaries:\n",
    "        print(\n",
    "            f\"  [{s.comparison}] ik_overlap={s.exact_inchikey_overlap_count}, \"\n",
    "            f\"scaffold_overlap={s.nonempty_scaffold_overlap_count}, \"\n",
    "            f\"novel(<0.60)={s.novel_slice_count}/{s.held_out_row_count}, gate={s.gate_passed}\"\n",
    "        )\n",
    "        assert s.gate_passed"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-03-failures-heading",
   "metadata": {},
   "source": [
    "## 3. Check infeasible splits, leakage failure, and empty novel slices\n",
    "\n",
    "A splitter must fail clearly when required columns (`year` or `tax_group`) are missing, and the leakage gate must reject exact InChIKey overlap and warn when the `< 0.60` novel slice is empty."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-03-failures",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "for fn, label in [(time_split, \"time_split\"), (cross_taxa_split, \"cross_taxa_split\")]:\n",
    "    try:\n",
    "        fn(synthetic_rows, task_id=\"synthetic_demo\")\n",
    "    except SplitNotPossibleError as err:\n",
    "        print(f\"{label} refused cleanly: {err}\")\n",
    "    else:\n",
    "        raise AssertionError(f\"{label} should fail without metadata\")\n",
    "\n",
    "# Intentional exact molecule overlap fails Gate 1\n",
    "leaked_summary, _ = audit_partition_pair(\n",
    "    synthetic_rows[:5],\n",
    "    synthetic_rows[:2],\n",
    "    task_id=\"synthetic_demo\",\n",
    "    split_strategy=\"bad_random_leak\",\n",
    "    comparison=\"train_vs_test\",\n",
    ")\n",
    "print(\"Intentional overlap gate_passed:\", leaked_summary.gate_passed, \"|\", leaked_summary.notes)\n",
    "assert leaked_summary.gate_passed is False\n",
    "\n",
    "# Close analog without exact overlap produces an empty < 0.60 novel slice warning\n",
    "std_c20 = standardize_smiles(\"CCCCCCCCCCCCCCCCCCCC\")\n",
    "std_c19 = standardize_smiles(\"CCCCCCCCCCCCCCCCCCC\")\n",
    "analog_summary, _ = audit_partition_pair(\n",
    "    [{\"row_id\": \"tr:0\", \"canonical_smiles\": std_c20.canonical_smiles, \"inchikey\": std_c20.inchikey}],\n",
    "    [{\"row_id\": \"te:0\", \"canonical_smiles\": std_c19.canonical_smiles, \"inchikey\": std_c19.inchikey}],\n",
    "    task_id=\"synthetic_demo\",\n",
    "    split_strategy=\"close_analog\",\n",
    "    comparison=\"train_vs_test\",\n",
    ")\n",
    "print(\"Empty novel slice flag:\", analog_summary.novel_slice_empty, \"|\", analog_summary.notes)\n",
    "assert analog_summary.novel_slice_empty is True"
   ]
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "Python (VerdeMol Week 03)",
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
uv run --frozen verdemol-split --prepared-dir artifacts/week-02 --output-dir artifacts/week-03
uv run --frozen verdemol-audit-splits --splits-dir artifacts/week-03/splits --output-json artifacts/week-03/recheck.json --output-md artifacts/week-03/recheck.md --output-sims-parquet artifacts/week-03/recheck-similarities.parquet --fail-on-leakage
```

The last command checks **all** splits, including unchanged official ADORE splits known to have overlap. It is expected to exit nonzero on the pinned full inputs; inspect the reports rather than changing the official assignments or calling that a pass. Use the named clean splits for the enforced check described in the [checklist](validation-checklist.md). Week 04 consumes the original Week 03 similarity report and splits, not the recheck filenames.

Use the [build task](build-task.md) and [validation checklist](validation-checklist.md) for the full input, failure checks, evidence and next-week handoff. A copied file or expected output is not evidence that you ran it. If a command fails, read the error and fix the named issue before continuing.

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · [Contents](../../LEARNING_PATH.md)
