# Week 04 learning notes: turn molecules into checked numbers

A simple model cannot read `CCO` as a prediction. It needs numbers. This week turns the Week 02 molecule table into stable feature tables, joins them to the Week 03 split IDs, and runs a small **baseline**. A baseline is the first simple result. Its job is to reveal broken data and give later models something honest to beat.

You need no feature-engineering experience. Before starting, check the earlier handoffs:

- [Week 02 checklist](../week-02-datasets-provenance-and-license-firewall/validation-checklist.md): each row has `row_id`, `canonical_smiles`, `inchikey`, and `target`.
- [Week 03 checklist](../week-03-splitters-and-tanimoto-leakage-audit/validation-checklist.md): those rows have a `partition` and `fold`; held-out identities do not overlap train.

The important idea is **one row, one stable identity, one vector**. If the feature row for aspirin gets attached to caffeine, a score can look meaningful while answering the wrong question.

## 1. The words used this week

A **feature** is one number that describes an input. Atom count is a feature: ethanol has two carbon atoms. A **feature vector** is all the numbers for one molecule, kept in one fixed order. A **matrix** is a table where rows are molecules and columns are features.

A **fingerprint** is a long list of bits. Here a bit is `0` or `1`. A `1` means a chosen local structure or pattern was found. It does not say whether the whole molecule is safe. Different fingerprints ask different questions:

- `atom_counts`: 18 easy-to-read composition, ring, fragment, and charge counts.
- `rdkit2d`: 200 physical and graph measurements.
- `maccs`: 166 named structural keys.
- `ecfp4`: 2,048 bits from local atom neighbourhoods within a radius of 2.
- `avalon`: 512 bits from path and structure patterns.
- `atompairs`: 2,048 bits based on pairs of atoms and the path between them.

A **registry** is the single list of allowed feature names. It also records width, data type, settings, and a **cache key**. The cache is the saved table; the key changes when a setting or software version changes. That prevents an ECFP4 table from being silently reused after its radius changes.

**ECFP4 is not the Week 03 leakage fingerprint.** Week 04's ECFP4 uses radius 2. Week 03's leakage audit uses Morgan radius 3 and 2,048 bits. They have different jobs and must not be mixed.

The exact registry settings are not left to memory:

| Name | Width | Type | Main settings |
|---|---:|---|---|
| `atom_counts` | 18 | `float32` | common elements, H, heavy/ring/fragment/charge counts |
| `rdkit2d` | 200 | `float32` | `normalized=False`, clipping at `2147483647`, one worker |
| `maccs` | 166 | `uint8` | binary keys, no counts |
| `ecfp4` | 2,048 | `uint8` | radius 2, binary |
| `avalon` | 512 | `uint8` | binary |
| `atompairs` | 2,048 | `uint8` | binary |

Define one immutable `FeatureSpec` with those settings plus ordered feature names and description. `FeatureMatrix` holds a computed matrix and its cache key. `AlignedFeatureSplit` holds task/split/version, vector metadata, row IDs, InChIKeys, partitions, folds, targets and the aligned matrix. These three records prevent a bare NumPy array from losing its meaning.

## 2. Follow one molecule

Run this in a terminal from the learning repository root:

```sh
uv sync --project reference-implementation --extra test --extra notebook --frozen
uv run --project reference-implementation --frozen python -c \
  "from verdemol.features import compute_features; print(compute_features(['CCO'], 'atom_counts'))"
```

For ethanol, look for:

- three heavy atoms: two carbon atoms and one oxygen atom;
- six attached hydrogen atoms;
- zero rings;
- one fragment;
- zero total charge.

`CCO.Cl` changes to more than one fragment because the dot separates disconnected pieces. Week 04 does not remove either piece. The features describe exactly the graph handed over by Week 01.

Now ask for ECFP4:

```sh
uv run --project reference-implementation --frozen python -c \
  "from verdemol.features import compute_features; x=compute_features(['CCO'], 'ecfp4'); print(x.matrix.shape, x.dtype, x.matrix.sum())"
```

The matrix shape is `(1, 2048)`: one molecule and 2,048 columns. The sum is the number of bits set to `1`; that number is a useful sanity check but not a toxicity score.

## 3. Why molecule identity needs care

A cache should be indexed by the exact `canonical_smiles`, not by the Standard InChIKey alone. Two different tautomer graphs can have the same Standard InChIKey and different feature vectors. A **tautomer** is a molecule drawing in which a hydrogen and bonding pattern move between nearby positions.

The cache therefore stores:

1. sorted, unique `canonical_smiles`;
2. one feature vector for each;
3. one unchanged cache key on every row;
4. a manifest naming the feature settings, package versions, row count, checksum, and `NaN` count.

The cache key is a SHA-256 hash of a sorted JSON record containing feature name, schema version, width, dtype, parameters, RDKit version and scikit-fingerprints version. The file name uses the first 12 hex characters, but the full `sha256:` value stays in every Parquet row and the manifest. This short file label is never used as the equality test; full keys are.

The registry API is small and named for each action: `get_feature_spec(name, overrides)` returns an immutable specification; `compute_features` validates SMILES and returns a matrix; `build_feature_cache` scans prepared tables and writes/reuses all caches; `load_cached_features` verifies one file; and `align_features_to_split` returns the row-ordered `AlignedFeatureSplit`. Unknown names and unsupported shape/key changes raise before a model receives data.

`NaN` means “not a number.” Some metal-containing `rdkit2d` rows can produce `NaN` partial-charge columns. Keep those values visible in the cache. Do not replace them before a model fold exists, because that would make preprocessing decision-making global.

If a setting changes, the cache key changes. The loader must reject a stale table instead of quietly joining old vectors to new rows.

## 4. Build the cache

From the repository root:

```sh
uv run --project reference-implementation --frozen verdemol-featurize \
  --prepared-dir reference-implementation/artifacts/week-02 \
  --cache-dir reference-implementation/artifacts/week-04/features_cache
```

The first run computes registered features. A second unchanged run should say it reused them. The exact cache file names contain a short key, for example `ecfp4__abcdef.parquet`. The manifest sits one folder above the cache.

Open `feature_registry_manifest.json`. Check at least:

- the schema version is `week-04.v1`;
- RDKit and scikit-fingerprints versions are recorded;
- each cache has a full cache key, file checksum, width, type, and row count;
- the unique graph count is not confused with the unique InChIKey count;
- `rdkit2d` `NaN` rows are recorded rather than hidden.

Do not put generated feature files in Git. They are local verification artifacts and can be rebuilt from the pinned Week 02 tables.

## 5. Join features to the split

The feature cache is molecule-level. Week 03 is row-level. Join through both `row_id` and `canonical_smiles`:

1. Read the prepared row for `row_id`.
2. Read the split row with that same `row_id`.
3. Check both `inchikey` and `canonical_smiles` match.
4. Reject duplicate `row_id` values.
5. Look up the vector by `canonical_smiles`.
6. Preserve the split table's row order, `partition`, and `fold`.

The cache reader enforces exact columns in this order: `canonical_smiles`, `cache_key`, `features`. `features` is a fixed-size Arrow list, not a variable-length list. Reject mixed keys, zero rows, duplicate SMILES, a wrong list width, and a key different from the expected registry spec. Alignment rejects duplicate IDs in either table, a task mismatch, an identity mismatch, and a molecule missing from the cache. Excluded rows stay visible in the source split and are omitted by default from the model matrix; pass `include_excluded=True` only for an audit that intentionally examines them.

A common bad shortcut is `df.merge(..., sort=False)`. It may preserve the original row count but still attach rows by the wrong key. The reference code fails loudly on a missing row, duplicate row, identity mismatch, stale feature key, or missing vector.

## 6. Keep preprocessing inside each fold

Some `rdkit2d` columns may be missing. A `SimpleImputer` fills a missing value with the median seen during fitting. A `StandardScaler` changes each column to a common scale.

The word **fitting** matters. Fit imputation and scaling only on the training rows for that fold. Apply the fitted values to that fold's validation rows. Never fit them on the validation or calibration/test rows.

Imagine fold 0's validation molecule is unusually large. If that molecule helps set the scaler, the score uses information from the row being judged. This is **leakage**: hidden information crosses the evaluation boundary.

The baseline builds a `Pipeline`, so imputation, scaling and the simple model happen in one fixed order. The checked settings are: logistic regression with `C=0.1` for MACCS/ECFP4 and `C=1.0` for other binary features, `max_iter=1000`, seed 42; Ridge with `alpha=10` for MACCS/ECFP4 and `alpha=1` otherwise, `solver="lsqr"`, tolerance `1e-4`, seed 42. These are fixed Week 04 baselines, not a search. For out-of-fold predictions:

1. choose fold 0 as validation;
2. fit on folds 1–4;
3. predict fold 0;
4. repeat for folds 1–4;
5. join the five predictions by row ID.

The fit used for the untouched `test` partition uses all train folds at once. The Week 03 `calibration` partition remains unused until Week 09.

## 7. Choose a baseline and a metric

The smallest classification baseline predicts the most common class. A linear logistic model on atom counts is still simple but can learn useful weights. We also run linear models on `rdkit2d`, MACCS and ECFP4.

For binary tasks, report **AUROC** as the primary score and average precision as a second score. AUROC asks whether a positive example tends to receive a higher score than a negative one. `0.5` is the simple random-rank reference; it is not always useful on imbalanced data, which is why average precision stays in the report.

For continuous tasks, report **MAE** as the primary score and Spearman correlation as a second view. MAE is the average size of the prediction error. It uses the target's stated unit. Lower MAE is better; higher AUROC is better.

The third stored numeric field is balanced accuracy for classification and RMSE for regression. A binary model must predict the probability for class `1`, not the largest class position; use the estimator's `classes_` order. A dummy classifier with only one observed class may return a single probability column, which is expanded to an all-`0` or all-`1` vector explicitly.

If a slice contains one class, AUROC cannot be calculated. Save `None` and explain why. A constant prediction has no useful ranking, so Spearman is also undefined. Do not replace these values with zero just to fill a table.

## 8. Run the baselines

After the cache exists:

```sh
uv run --project reference-implementation --frozen verdemol-baselines \
  --prepared-dir reference-implementation/artifacts/week-02 \
  --splits-dir reference-implementation/artifacts/week-03/splits \
  --cache-dir reference-implementation/artifacts/week-04/features_cache \
  --sims-parquet reference-implementation/artifacts/week-03/held_out_tanimoto_similarities.parquet \
  --output-dir reference-implementation/artifacts/week-04
```

The command writes:

- `baseline_metrics.csv` and `baseline_metrics.json`;
- `baseline_report.md`;
- `baseline_oof_predictions.parquet`.

Each metric row names the task, split, model, feature registry entry, cache key, and counts for train, calibration, and test. Each OOF row names the source row, fold, target, and prediction. That lets Week 05 pair models on exactly the same rows.

`BaselineMetricRow` is the structured summary: task type/ID, split strategy/version, model/featurizer/cache key, primary metric name, train/calibration/test/novel row counts, OOF primary and two secondary values, test primary and two secondary values, novel primary, and notes. `evaluate_split_baseline` produces one row plus the OOF prediction records; `run_all_baselines` loops the checked task/split and model list, then writes CSV, JSON, Markdown and Parquet atomically.

The default model list is:

1. `dummy` on atom counts;
2. `atom_counts_linear`;
3. `rdkit2d_linear`;
4. `maccs_linear`;
5. `ecfp4_linear`.

The complete default split list is four ApisTox splits, four ADORE splits used for Week 04 comparison, and the six TDC scaffold splits. Missing prepared/split pairs fail only when the final run would have no matched table; deliberately unavailable optional inputs are skipped by name. A full book replay expects all 14 pairs and 70 metric runs (five models each). The full run must also record 427,095 OOF keys for the pinned Week 01–03 artifacts; a different source snapshot can legitimately change that count and must not be relabelled as the checked result.

An official split and a corrected split both remain visible. A score on a leaky official split is not a score on the corrected split. Read the Week 03 audit beside any result. Never choose a split because it gives a better number.

The plan mentions a `0.81` ApisTox AUROC only as a reference to investigate on a matching source and split. Do not call this week's score a pass merely because it crosses `0.81`, and do not tune on the untouched test to chase it.

## 9. Run the CPU lab and focused checks

From the root, run:

```sh
uv run --project reference-implementation --extra test --extra notebook --frozen \
  jupyter lab notebooks/week-04-lab.ipynb
```

Choose **Kernel → Restart Kernel and Run All**. The lab uses synthetic target values for code-path checks. Their scores are not scientific benchmark evidence.

Run:

```sh
uv run --project reference-implementation --extra test --frozen \
  pytest -q reference-implementation/tests/test_features.py
```

If a fingerprint shape differs, open the registry's width and package version. If row alignment fails, stop and return to the named row; do not reorder either file to “make it work.” If the notebook cannot import scikit-fingerprints, rerun the frozen environment setup rather than installing a second global package.

## 10. Hand on the smallest useful package

Week 05 needs the following, with checks:

- the feature registry and verified cache manifest;
- row-aligned vectors and the cache-key verifier;
- fold-strict baseline code and OOF predictions;
- a metrics table that names the task, split, target type, and held-out novelty slice;
- recorded failures, including undefined metrics and stale or misaligned caches.

Self-check: explain in everyday words why ECFP4 does not match Week 03's audit fingerprint, why InChIKey alone is not the feature cache key, and how a scaler can leak test information. If you cannot answer, revisit sections 1, 3, and 6 before continuing.

Before handing on `baseline_oof_predictions.parquet`, audit its full key `(task_id, split_strategy, split_version, row_id, model_name, featurizer_name)`. Every key must appear once, `partition` must be `train`, fold must be 0–4, and prediction must be finite. This is the connection contract for Week 05: later model rows are paired on that key, not by file row position.

## Sources and course connections

- [scikit-fingerprints](https://scikit-fingerprints.readthedocs.io/) — registered fingerprint and descriptor interfaces.
- [RDKit fingerprints and descriptors](https://www.rdkit.org/docs/GettingStartedInPython.html) — molecule graph parsing and representation.
- [scikit-learn model evaluation](https://scikit-learn.org/stable/modules/model_evaluation.html) — metrics and pipelines.
- [Course map](../../SYLLABUS_MAPPING.md) — connects feature representation to the CSTU data-preparation and evaluation outcomes.

The exact versions belong in the generated manifest. Read the installed versions, not an unpinned web example. The external sources support the lesson; this file teaches the full Week 04 path.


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
|       |-- splits/
|       |   |-- __init__.py
|       |   |-- audit.py
|       |   `-- splitters.py
|       `-- features/
|           |-- __init__.py
|           |-- registry.py
|           `-- baselines.py
|-- tests/
|   |-- test_standardize.py
|   |-- test_fetchers.py
|   |-- test_splits.py
|   `-- test_features.py
|-- .github/
|   `-- workflows/
|       |-- validate-week-01-reference.yml
|       `-- validate-week-04-reference.yml
`-- artifacts (generated local folder)
```
These trees list project files, not every generated file. `uv.lock` is generated dependency data, not handwritten code. The virtual environment and raw or generated datasets are not committed. The practice notebook stays in the **book**, not in this learner tree.
### What changes and why
- **Modified `pyproject.toml`:** keep the earlier settings and add only the lines shown with `+` below. The full replacement follows. Lines starting `-` would be removed; lines starting `+` are added; the other lines provide context.

```diff
--- before/pyproject.toml
+++ after/pyproject.toml
@@ -9,0 +10,2 @@
+    "scikit-learn>=1.5,<2",
+    "scikit-fingerprints>=1.14,<2",
@@ -25,0 +28,2 @@
+verdemol-featurize = "verdemol.features.registry:main"
+verdemol-baselines = "verdemol.features.baselines:main"
```
- **src/verdemol/features/__init__.py:** New: expose feature and baseline functions.
- **src/verdemol/features/registry.py:** New: register, compute, cache and align features.
- **src/verdemol/features/baselines.py:** New: fit fold-strict baselines and save scores and predictions.
- **tests/test_features.py:** New: cache, alignment, baselines and leakage checks.
- **.github/workflows/validate-week-04-reference.yml:** New: learner-root version of the book's Week 04 CI workflow.

Create the parent folders before adding files:

```sh
mkdir -p .github/workflows src/verdemol/features tests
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
    "scikit-learn>=1.5,<2",
    "scikit-fingerprints>=1.14,<2",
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
verdemol-featurize = "verdemol.features.registry:main"
verdemol-baselines = "verdemol.features.baselines:main"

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

### Complete file: `src/verdemol/features/__init__.py`

New: expose feature and baseline functions. Create it in the learner project.

```python
"""Featurizer registry and Tier-0 sanity baselines for Week 04."""

from verdemol.features.baselines import (
    BASELINE_VERSION,
    BaselineMetricRow,
    evaluate_split_baseline,
    main as baselines_main,
    run_all_baselines,
)
from verdemol.features.registry import (
    ATOM_COUNT_FEATURE_NAMES,
    FEATURIZER_REGISTRY,
    FEATURIZER_VERSION,
    AlignedFeatureSplit,
    FeatureMatrix,
    FeatureSpec,
    align_features_to_split,
    build_feature_cache,
    compute_features,
    get_feature_spec,
    load_cached_features,
    main as featurize_main,
)

__all__ = [
    "ATOM_COUNT_FEATURE_NAMES",
    "AlignedFeatureSplit",
    "BASELINE_VERSION",
    "BaselineMetricRow",
    "FEATURIZER_REGISTRY",
    "FEATURIZER_VERSION",
    "FeatureMatrix",
    "FeatureSpec",
    "align_features_to_split",
    "baselines_main",
    "build_feature_cache",
    "compute_features",
    "evaluate_split_baseline",
    "featurize_main",
    "get_feature_spec",
    "load_cached_features",
    "run_all_baselines",
]
```

### Complete file: `src/verdemol/features/registry.py`

New: register, compute, cache and align features. Create it in the learner project.

```python
"""Versioned featurizer registry, molecule-keyed Parquet cache, and split alignment (Week 04)."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import Chem, __version__ as rdkit_version
from rdkit.Chem import rdMolDescriptors
from skfp.fingerprints import (
    AtomPairFingerprint,
    AvalonFingerprint,
    ECFPFingerprint,
    MACCSFingerprint,
    RDKit2DDescriptorsFingerprint,
)

from verdemol.data.fetchers import compute_file_digest, write_parquet_verified

FEATURIZER_VERSION = "week-04.v1"

ATOM_COUNT_FEATURE_NAMES: tuple[str, ...] = (
    "heavy_atom_count",
    "count_C",
    "count_H",
    "count_N",
    "count_O",
    "count_S",
    "count_P",
    "count_F",
    "count_Cl",
    "count_Br",
    "count_I",
    "count_B",
    "count_other_heavy",
    "ring_count",
    "aromatic_ring_count",
    "fragment_count",
    "net_formal_charge",
    "abs_formal_charge",
)

_COUNTED_ATOMIC_NUMS: dict[int, int] = {
    6: 1,   # C
    7: 3,   # N
    8: 4,   # O
    16: 5,  # S
    15: 6,  # P
    9: 7,   # F
    17: 8,  # Cl
    35: 9,  # Br
    53: 10, # I
    5: 11,  # B
}


def _skfp_version() -> str:
    return importlib.metadata.version("scikit-fingerprints")


@dataclass(frozen=True)
class FeatureSpec:
    """Immutable configuration and metadata contract for one registered featurizer."""

    name: str
    family: str
    n_features: int
    dtype: str
    params: tuple[tuple[str, Any], ...]
    feature_names: tuple[str, ...]
    description: str
    schema_version: str = FEATURIZER_VERSION

    @property
    def params_dict(self) -> dict[str, Any]:
        return dict(self.params)

    def cache_key(self) -> str:
        """Deterministic SHA-256 digest of featurizer name, params, and library versions."""
        payload = {
            "name": self.name,
            "schema_version": self.schema_version,
            "n_features": self.n_features,
            "dtype": self.dtype,
            "params": self.params_dict,
            "rdkit": rdkit_version,
            "scikit_fingerprints": _skfp_version(),
        }
        digest = hashlib.sha256(
            json.dumps(payload, sort_keys=True).encode("utf-8")
        ).hexdigest()
        return f"sha256:{digest}"

    def short_key(self) -> str:
        return self.cache_key().split(":", 1)[1][:12]


@dataclass(frozen=True)
class FeatureMatrix:
    """Computed dense feature array paired with its registry spec and cache key."""

    featurizer_name: str
    cache_key: str
    feature_names: tuple[str, ...]
    dtype: str
    matrix: np.ndarray


@dataclass(frozen=True)
class AlignedFeatureSplit:
    """Feature matrix strictly aligned row-for-row with a Week 03 split table."""

    task_id: str
    split_strategy: str
    split_version: str
    featurizer_name: str
    cache_key: str
    feature_names: tuple[str, ...]
    row_ids: tuple[str, ...]
    inchikeys: tuple[str, ...]
    partitions: tuple[str, ...]
    folds: np.ndarray
    targets: np.ndarray
    X: np.ndarray


def _parse_mols(smiles_list: Sequence[str]) -> list[Chem.Mol]:
    if not smiles_list:
        raise ValueError("Cannot compute features for an empty SMILES sequence")
    mols: list[Chem.Mol] = []
    for idx, sm in enumerate(smiles_list):
        if not isinstance(sm, str) or not sm.strip():
            raise ValueError(f"SMILES at index {idx} must be a non-empty string")
        mol = Chem.MolFromSmiles(sm)
        if mol is None:
            raise ValueError(f"Invalid SMILES at index {idx}: {sm!r}")
        mols.append(mol)
    return mols


def _compute_atom_counts(mols: Sequence[Chem.Mol]) -> np.ndarray:
    """Compute 18 pure element, ring, fragment, and formal-charge counts."""
    mat = np.zeros((len(mols), len(ATOM_COUNT_FEATURE_NAMES)), dtype=np.float32)
    for row_idx, mol in enumerate(mols):
        heavy = 0
        total_h = 0
        other_heavy = 0
        formal_charge = 0
        abs_formal_charge = 0
        for atom in mol.GetAtoms():
            anum = atom.GetAtomicNum()
            q = atom.GetFormalCharge()
            formal_charge += q
            abs_formal_charge += abs(q)
            total_h += atom.GetTotalNumHs(includeNeighbors=True)
            if anum == 1:
                continue
            heavy += 1
            col = _COUNTED_ATOMIC_NUMS.get(anum)
            if col is not None:
                mat[row_idx, col] += 1.0
            else:
                other_heavy += 1
        mat[row_idx, 0] = float(heavy)
        mat[row_idx, 2] = float(total_h)
        mat[row_idx, 12] = float(other_heavy)
        mat[row_idx, 13] = float(rdMolDescriptors.CalcNumRings(mol))
        mat[row_idx, 14] = float(rdMolDescriptors.CalcNumAromaticRings(mol))
        mat[row_idx, 15] = float(len(Chem.GetMolFrags(mol)))
        mat[row_idx, 16] = float(formal_charge)
        mat[row_idx, 17] = float(abs_formal_charge)
    return mat


def _build_skfp_transformer(name: str, params: Mapping[str, Any]) -> Any:
    if name == "rdkit2d":
        return RDKit2DDescriptorsFingerprint(**params)
    if name == "ecfp4":
        return ECFPFingerprint(**params)
    if name == "maccs":
        return MACCSFingerprint(**params)
    if name == "avalon":
        return AvalonFingerprint(**params)
    if name == "atompairs":
        return AtomPairFingerprint(**params)
    raise KeyError(f"Unsupported scikit-fingerprints featurizer {name!r}")


def _make_default_specs() -> dict[str, FeatureSpec]:
    rdkit2d_inst = RDKit2DDescriptorsFingerprint(
        normalized=False, clip_val=2147483647, n_jobs=1
    )
    ecfp4_inst = ECFPFingerprint(fp_size=2048, radius=2, count=False, n_jobs=1)
    maccs_inst = MACCSFingerprint(count=False, n_jobs=1)
    avalon_inst = AvalonFingerprint(fp_size=512, count=False, n_jobs=1)
    atompairs_inst = AtomPairFingerprint(fp_size=2048, count=False, n_jobs=1)

    return {
        "atom_counts": FeatureSpec(
            name="atom_counts",
            family="tier0_composition",
            n_features=len(ATOM_COUNT_FEATURE_NAMES),
            dtype="float32",
            params=(),
            feature_names=ATOM_COUNT_FEATURE_NAMES,
            description="18 deterministic RDKit element, hydrogen, ring, fragment, and formal-charge counts.",
        ),
        "rdkit2d": FeatureSpec(
            name="rdkit2d",
            family="tier0_descriptors",
            n_features=200,
            dtype="float32",
            params=(("clip_val", 2147483647), ("n_jobs", 1), ("normalized", False)),
            feature_names=tuple(str(c) for c in rdkit2d_inst.get_feature_names_out()),
            description="200 RDKit 2D physicochemical and topological descriptors via scikit-fingerprints (may yield NaN partial charges on inorganic/metal species).",
        ),
        "ecfp4": FeatureSpec(
            name="ecfp4",
            family="skfp_fingerprint",
            n_features=2048,
            dtype="uint8",
            params=(("count", False), ("fp_size", 2048), ("n_jobs", 1), ("radius", 2)),
            feature_names=tuple(str(c) for c in ecfp4_inst.get_feature_names_out()),
            description="ECFP4 (Morgan radius 2, diameter 4, 2048 binary bits) via scikit-fingerprints (distinct from Week 03 Gate 1 radius-3 ECFP6 audit).",
        ),
        "maccs": FeatureSpec(
            name="maccs",
            family="skfp_fingerprint",
            n_features=166,
            dtype="uint8",
            params=(("count", False), ("n_jobs", 1)),
            feature_names=tuple(str(c) for c in maccs_inst.get_feature_names_out()),
            description="166 active MACCS structural keys via scikit-fingerprints.",
        ),
        "avalon": FeatureSpec(
            name="avalon",
            family="skfp_fingerprint",
            n_features=512,
            dtype="uint8",
            params=(("count", False), ("fp_size", 512), ("n_jobs", 1)),
            feature_names=tuple(str(c) for c in avalon_inst.get_feature_names_out()),
            description="512-bit Avalon path/substructure fingerprint via scikit-fingerprints.",
        ),
        "atompairs": FeatureSpec(
            name="atompairs",
            family="skfp_fingerprint",
            n_features=2048,
            dtype="uint8",
            params=(("count", False), ("fp_size", 2048), ("n_jobs", 1)),
            feature_names=tuple(str(c) for c in atompairs_inst.get_feature_names_out()),
            description="2048-bit hashed Atom Pair fingerprint via scikit-fingerprints.",
        ),
    }


FEATURIZER_REGISTRY: dict[str, FeatureSpec] = _make_default_specs()


def get_feature_spec(
    name: str,
    *,
    overrides: Mapping[str, Any] | None = None,
) -> FeatureSpec:
    """Look up a registered FeatureSpec and optionally apply parameter overrides."""
    if name not in FEATURIZER_REGISTRY:
        raise KeyError(
            f"Unknown featurizer {name!r}; registered: {sorted(FEATURIZER_REGISTRY)}"
        )
    base = FEATURIZER_REGISTRY[name]
    if not overrides:
        return base

    merged_params = base.params_dict
    merged_params.update(overrides)
    if name == "atom_counts":
        if overrides:
            raise ValueError(f"Featurizer {name!r} takes no parameter overrides")
        return base

    inst = _build_skfp_transformer(name, merged_params)
    feature_names = tuple(str(c) for c in inst.get_feature_names_out())
    n_features = len(feature_names)
    dtype = "float32" if name == "rdkit2d" else (
        "int32" if merged_params.get("count", False) else "uint8"
    )
    return FeatureSpec(
        name=name,
        family=base.family,
        n_features=n_features,
        dtype=dtype,
        params=tuple(sorted(merged_params.items())),
        feature_names=feature_names,
        description=base.description,
        schema_version=base.schema_version,
    )


def compute_features(
    smiles_list: Sequence[str],
    featurizer_name: str,
    *,
    overrides: Mapping[str, Any] | None = None,
) -> FeatureMatrix:
    """Compute a deterministic dense FeatureMatrix from validated SMILES strings."""
    spec = get_feature_spec(featurizer_name, overrides=overrides)
    mols = _parse_mols(smiles_list)

    if featurizer_name == "atom_counts":
        arr = _compute_atom_counts(mols)
    else:
        inst = _build_skfp_transformer(featurizer_name, spec.params_dict)
        raw = inst.transform(mols)
        arr = np.asarray(raw, dtype=np.dtype(spec.dtype))
        if np.issubdtype(arr.dtype, np.floating):
            arr = np.where(np.isfinite(arr), arr, np.nan).astype(np.float32, copy=False)

    expected_shape = (len(mols), spec.n_features)
    if arr.shape != expected_shape:
        raise RuntimeError(
            f"Featurizer {featurizer_name!r} returned shape {arr.shape}, expected {expected_shape}"
        )
    return FeatureMatrix(
        featurizer_name=spec.name,
        cache_key=spec.cache_key(),
        feature_names=spec.feature_names,
        dtype=spec.dtype,
        matrix=np.ascontiguousarray(arr),
    )


def _arrow_element_type(dtype_name: str) -> pa.DataType:
    if dtype_name == "uint8":
        return pa.uint8()
    if dtype_name == "int32":
        return pa.int32()
    if dtype_name == "float32":
        return pa.float32()
    raise ValueError(f"Unsupported cache element dtype {dtype_name!r}")


def _cache_filename(spec: FeatureSpec) -> str:
    return f"{spec.name}__{spec.short_key()}.parquet"


def build_feature_cache(
    prepared_dir: Path,
    cache_dir: Path,
    *,
    featurizer_names: Sequence[str] | None = None,
    task_ids: Sequence[str] = (
        "apistox",
        "adore",
        "dili",
        "herg",
        "ames",
        "ld50_zhu",
        "lipophilicity_az",
        "solubility_aqsoldb",
    ),
    overwrite: bool = False,
) -> dict[str, Any]:
    """Collect unique canonical SMILES graphs, compute selected featurizers, and cache as Parquet.

    Note: The cache is keyed by `canonical_smiles` rather than `inchikey` because Standard InChIKey
    is tautomer- and salt-bond-invariant; two valid rows sharing an InChIKey across datasets (e.g.,
    prototropic tautomers) have distinct molecular graphs and distinct fingerprint/descriptor vectors.
    """
    names = list(featurizer_names) if featurizer_names is not None else list(FEATURIZER_REGISTRY)
    for name in names:
        get_feature_spec(name)

    unique_smiles: set[str] = set()
    unique_inchikeys: set[str] = set()
    task_molecule_counts: dict[str, int] = {}
    for task_id in task_ids:
        pq_path = prepared_dir / f"{task_id}.parquet"
        if not pq_path.is_file():
            continue
        tbl = pq.read_table(pq_path, columns=["inchikey", "canonical_smiles"])
        iks = tbl["inchikey"].to_pylist()
        sms = tbl["canonical_smiles"].to_pylist()
        task_molecule_counts[task_id] = len(sms)
        unique_inchikeys.update(str(ik) for ik in iks)
        unique_smiles.update(str(sm) for sm in sms)

    if not unique_smiles:
        raise ValueError(f"No prepared labeled Parquet tables found in {prepared_dir}")

    ordered_smiles = sorted(unique_smiles)

    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_entries: list[dict[str, Any]] = []

    for name in names:
        spec = get_feature_spec(name)
        c_key = spec.cache_key()
        out_path = cache_dir / _cache_filename(spec)

        reused = False
        if out_path.is_file() and not overwrite:
            try:
                existing_smiles, existing_mat, existing_key = load_cached_features(
                    out_path, expected_spec=spec
                )
                if list(existing_smiles) == ordered_smiles and existing_key == c_key:
                    reused = True
                    arr = existing_mat
                    re_read_rows = len(existing_smiles)
                    file_bytes = out_path.stat().st_size
                    sha256_str = "sha256:" + compute_file_digest(out_path, "sha256")
            except ValueError:
                reused = False

        if not reused:
            fm = compute_features(ordered_smiles, name)
            arr = fm.matrix
            elem_type = _arrow_element_type(spec.dtype)
            flat = pa.array(arr.ravel(), type=elem_type)
            vec_col = pa.FixedSizeListArray.from_arrays(flat, spec.n_features)
            schema = pa.schema(
                [
                    pa.field("canonical_smiles", pa.string(), nullable=False),
                    pa.field("cache_key", pa.string(), nullable=False),
                    pa.field("features", pa.list_(elem_type, spec.n_features), nullable=False),
                ]
            )
            table = pa.table(
                {
                    "canonical_smiles": pa.array(ordered_smiles, type=pa.string()),
                    "cache_key": pa.array([c_key] * len(ordered_smiles), type=pa.string()),
                    "features": vec_col,
                },
                schema=schema,
            )
            re_read_rows, file_bytes, sha256_str = write_parquet_verified(
                table,
                out_path,
                expected_columns=("canonical_smiles", "cache_key", "features"),
            )

        nan_rows = (
            int(np.isnan(arr).any(axis=1).sum())
            if np.issubdtype(arr.dtype, np.floating)
            else 0
        )
        cache_entries.append(
            {
                "name": spec.name,
                "family": spec.family,
                "n_features": spec.n_features,
                "dtype": spec.dtype,
                "params": spec.params_dict,
                "cache_key": c_key,
                "parquet_file": out_path.name,
                "parquet_bytes": file_bytes,
                "parquet_sha256": sha256_str,
                "unique_molecules": re_read_rows,
                "nan_rows": nan_rows,
                "reused_cache": reused,
                "feature_names_sample": list(spec.feature_names[:10]),
                "description": spec.description,
            }
        )

    manifest = {
        "schema_version": FEATURIZER_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "rdkit": rdkit_version,
            "scikit_fingerprints": _skfp_version(),
            "numpy": np.__version__,
            "pyarrow": pa.__version__,
        },
        "unique_molecule_count": len(ordered_smiles),
        "unique_inchikey_count": len(unique_inchikeys),
        "task_row_counts": task_molecule_counts,
        "featurizers": cache_entries,
    }
    manifest_path = cache_dir.parent / "feature_registry_manifest.json"
    tmp = manifest_path.with_name(manifest_path.name + ".tmp")
    try:
        tmp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        tmp.replace(manifest_path)
    finally:
        tmp.unlink(missing_ok=True)
    return manifest


def load_cached_features(
    cache_path: Path,
    *,
    expected_spec: FeatureSpec | None = None,
) -> tuple[tuple[str, ...], np.ndarray, str]:
    """Read and validate a cached canonical-SMILES-keyed feature Parquet table."""
    if not cache_path.is_file():
        raise FileNotFoundError(f"Missing cached feature file: {cache_path}")
    table = pq.read_table(cache_path)
    expected_cols = ("canonical_smiles", "cache_key", "features")
    if tuple(table.column_names) != expected_cols:
        raise ValueError(
            f"Cache schema mismatch in {cache_path}: expected {expected_cols}, got {tuple(table.column_names)}"
        )
    if table.num_rows == 0:
        raise ValueError(f"Cached feature table {cache_path} has 0 rows")

    cache_keys = set(table["cache_key"].to_pylist())
    if len(cache_keys) != 1:
        raise ValueError(f"Cache table {cache_path} contains mixed cache keys: {sorted(cache_keys)}")
    cache_key = next(iter(cache_keys))

    list_type = table.schema.field("features").type
    if not pa.types.is_fixed_size_list(list_type):
        raise ValueError(f"Expected FixedSizeList column in {cache_path}, got {list_type}")
    n_features = list_type.list_size

    if expected_spec is not None:
        if cache_key != expected_spec.cache_key():
            raise ValueError(
                f"Stale feature cache {cache_path}: key {cache_key} != expected {expected_spec.cache_key()}"
            )
        if n_features != expected_spec.n_features:
            raise ValueError(
                f"Feature width mismatch in {cache_path}: {n_features} != {expected_spec.n_features}"
            )

    smiles_keys = tuple(str(x) for x in table["canonical_smiles"].to_pylist())
    if len(set(smiles_keys)) != len(smiles_keys):
        raise ValueError(f"Duplicate canonical_smiles in feature cache {cache_path}")

    flat_np = table["features"].combine_chunks().values.to_numpy(zero_copy_only=False)
    mat = np.asarray(flat_np).reshape(len(smiles_keys), n_features)
    return smiles_keys, np.ascontiguousarray(mat), cache_key


def align_features_to_split(
    prepared_parquet: Path,
    split_parquet: Path,
    cache_dir: Path,
    featurizer_name: str,
    *,
    include_excluded: bool = False,
) -> AlignedFeatureSplit:
    """Align cached molecule features strictly to Week 03 split row_id ordering."""
    spec = get_feature_spec(featurizer_name)
    cache_path = cache_dir / _cache_filename(spec)
    cache_smiles, cache_mat, cache_key = load_cached_features(cache_path, expected_spec=spec)
    sm_to_row = {sm: idx for idx, sm in enumerate(cache_smiles)}

    prep_tbl = pq.read_table(
        prepared_parquet,
        columns=["row_id", "task_id", "inchikey", "canonical_smiles", "target"],
    )
    split_tbl = pq.read_table(split_parquet)

    prep_by_id: dict[str, dict[str, Any]] = {}
    for r in prep_tbl.to_pylist():
        rid = str(r["row_id"])
        if rid in prep_by_id:
            raise ValueError(f"Duplicate row_id {rid!r} in prepared table {prepared_parquet}")
        prep_by_id[rid] = r

    split_rows = split_tbl.to_pylist()
    seen_ids: set[str] = set()
    aligned_indices: list[int] = []
    row_ids: list[str] = []
    inchikeys: list[str] = []
    partitions: list[str] = []
    folds: list[int] = []
    targets: list[float] = []

    task_id_val = ""
    strategy_val = ""
    version_val = ""

    for srow in split_rows:
        rid = str(srow["row_id"])
        if rid in seen_ids:
            raise ValueError(f"Duplicate row_id {rid!r} in split table {split_parquet}")
        seen_ids.add(rid)

        prow = prep_by_id.get(rid)
        if prow is None:
            raise ValueError(
                f"Alignment failure: row_id {rid!r} in {split_parquet.name} missing from {prepared_parquet.name}"
            )
        if str(srow["task_id"]) != str(prow["task_id"]):
            raise ValueError(
                f"Task mismatch for row_id {rid!r} between {split_parquet.name} "
                f"and {prepared_parquet.name}"
            )
        if str(srow["inchikey"]) != str(prow["inchikey"]) or str(srow["canonical_smiles"]) != str(prow["canonical_smiles"]):
            raise ValueError(
                f"Identity mismatch for row_id {rid!r} between {split_parquet.name} and {prepared_parquet.name}"
            )
        row_task = str(srow["task_id"])
        row_strategy = str(srow["split_strategy"])
        row_version = str(srow["split_version"])
        metadata = (row_task, row_strategy, row_version)
        if task_id_val and metadata != (task_id_val, strategy_val, version_val):
            raise ValueError(
                f"Mixed task/split metadata in {split_parquet.name}: "
                f"expected {(task_id_val, strategy_val, version_val)}, got {metadata}"
            )
        task_id_val, strategy_val, version_val = metadata

        part = str(srow["partition"])
        if not include_excluded and part.startswith("excluded_"):
            continue

        sm = str(prow["canonical_smiles"])
        mat_idx = sm_to_row.get(sm)
        if mat_idx is None:
            raise ValueError(
                f"canonical_smiles {sm!r} for row_id {rid!r} missing from feature cache {cache_path.name}"
            )

        row_ids.append(rid)
        inchikeys.append(str(srow["inchikey"]))
        partitions.append(part)
        folds.append(int(srow["fold"]))
        targets.append(float(prow["target"]))
        aligned_indices.append(mat_idx)

    if not row_ids:
        raise ValueError(f"Zero active rows aligned for {split_parquet.name}")

    X = np.ascontiguousarray(cache_mat[aligned_indices])
    return AlignedFeatureSplit(
        task_id=task_id_val,
        split_strategy=strategy_val,
        split_version=version_val,
        featurizer_name=spec.name,
        cache_key=cache_key,
        feature_names=spec.feature_names,
        row_ids=tuple(row_ids),
        inchikeys=tuple(inchikeys),
        partitions=tuple(partitions),
        folds=np.asarray(folds, dtype=np.int32),
        targets=np.asarray(targets, dtype=np.float64),
        X=X,
    )


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-featurize`."""
    parser = argparse.ArgumentParser(
        description="Compute and cache registered featurizers as verified Parquet matrices."
    )
    parser.add_argument(
        "--prepared-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
        help="Directory holding Week 02 prepared Parquet tables",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-04/features_cache"),
        help="Directory for molecule-keyed Parquet feature cache",
    )
    parser.add_argument(
        "--featurizers",
        nargs="+",
        default=None,
        help="Subset of registered featurizer names (default: all registered)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Recompute features even when a matching Parquet cache already exists",
    )
    args = parser.parse_args(argv)
    try:
        manifest = build_feature_cache(
            args.prepared_dir,
            args.cache_dir,
            featurizer_names=args.featurizers,
            overwrite=args.overwrite,
        )
    except (OSError, ValueError, KeyError) as exc:
        print(f"featurization failed: {exc}", file=sys.stderr)
        return 1

    print(
        f"Cached {len(manifest['featurizers'])} featurizers across "
        f"{manifest['unique_molecule_count']:,} unique labeled molecules ({manifest['schema_version']})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

### Complete file: `src/verdemol/features/baselines.py`

New: fit fold-strict baselines and save scores and predictions. Create it in the learner project.

```python
"""Leak-free Tier-0 sanity baselines and feature-split alignment evaluation (Week 04)."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence
import warnings

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import ConstantInputWarning, spearmanr
from sklearn.dummy import DummyClassifier, DummyRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import average_precision_score, balanced_accuracy_score, mean_absolute_error, roc_auc_score, root_mean_squared_error
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from verdemol.data.fetchers import TASK_SPECS, write_parquet_verified
from verdemol.features.registry import align_features_to_split

BASELINE_VERSION = "week-04.v1"

DEFAULT_BASELINE_MODEL_SPECS: tuple[tuple[str, str], ...] = (
    ("dummy", "atom_counts"),
    ("atom_counts_linear", "atom_counts"),
    ("rdkit2d_linear", "rdkit2d"),
    ("maccs_linear", "maccs"),
    ("ecfp4_linear", "ecfp4"),
)

DEFAULT_SPLIT_TARGETS: tuple[tuple[str, str], ...] = (
    ("apistox", "official_maxmin"),
    ("apistox", "official_time"),
    ("apistox", "official_random"),
    ("apistox", "scaffold_murcko"),
    ("adore", "official_tf2f_scaffold_murcko"),
    ("adore", "corrected_tf2f_occurrence"),
    ("adore", "scaffold_murcko"),
    ("adore", "cross_taxa_ac2f_diff"),
    ("dili", "scaffold_murcko"),
    ("herg", "scaffold_murcko"),
    ("ames", "scaffold_murcko"),
    ("ld50_zhu", "scaffold_murcko"),
    ("lipophilicity_az", "scaffold_murcko"),
    ("solubility_aqsoldb", "scaffold_murcko"),
)


@dataclass(frozen=True)
class BaselineMetricRow:
    """Single task × split × baseline summary metric row."""

    task_id: str
    task_type: str
    split_strategy: str
    split_version: str
    model_name: str
    featurizer_name: str
    cache_key: str
    primary_metric_name: str
    train_rows: int
    calibration_rows: int
    test_rows: int
    novel_test_rows: int
    oof_primary: float | None
    oof_secondary_a: float | None
    oof_secondary_b: float | None
    test_primary: float | None
    test_secondary_a: float | None
    test_secondary_b: float | None
    novel_test_primary: float | None
    notes: str


def _build_estimator(model_name: str, task_type: str) -> Any:
    if task_type == "binary":
        if model_name == "dummy":
            return DummyClassifier(strategy="most_frequent")
        c_val = 0.1 if model_name in ("ecfp4_linear", "maccs_linear") else 1.0
        return Pipeline(
            [
                ("imputer", SimpleImputer(strategy="median", keep_empty_features=True)),
                ("scaler", StandardScaler()),
                ("estimator", LogisticRegression(C=c_val, max_iter=1000, random_state=42)),
            ]
        )
    if task_type == "regression":
        if model_name == "dummy":
            return DummyRegressor(strategy="median")
        alpha = 10.0 if model_name in ("ecfp4_linear", "maccs_linear") else 1.0
        return Pipeline(
            [
                ("imputer", SimpleImputer(strategy="median", keep_empty_features=True)),
                ("scaler", StandardScaler()),
                ("estimator", Ridge(alpha=alpha, solver="lsqr", tol=1e-4, random_state=42)),
            ]
        )
    raise ValueError(f"Unsupported task_type {task_type!r}")


def _compute_task_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    *,
    task_type: str,
) -> tuple[float | None, float | None, float | None, str]:
    if len(y_true) == 0:
        return None, None, None, "empty evaluation slice"
    if task_type == "binary":
        if len(np.unique(y_true)) < 2:
            return None, None, None, "single class in slice; AUROC undefined"
        auc = float(roc_auc_score(y_true, y_pred))
        ap = float(average_precision_score(y_true, y_pred))
        bacc = float(balanced_accuracy_score(y_true, (y_pred >= 0.5).astype(int)))
        return auc, ap, bacc, ""

    mae = float(mean_absolute_error(y_true, y_pred))
    rmse = float(root_mean_squared_error(y_true, y_pred))
    note = ""
    if np.allclose(y_pred, y_pred[0]):
        sp = None
        note = "constant predictions; Spearman undefined"
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConstantInputWarning)
            corr = float(spearmanr(y_true, y_pred).statistic)
        sp = corr if np.isfinite(corr) else None
    return mae, sp, rmse, note


def _predict_values(estimator: Any, X: np.ndarray, *, task_type: str) -> np.ndarray:
    if task_type == "binary":
        probs = estimator.predict_proba(X)
        if probs.shape[1] == 1:
            cls = int(estimator.classes_[0])
            return np.full(len(X), 1.0 if cls == 1 else 0.0, dtype=np.float64)
        idx = list(estimator.classes_).index(1)
        return np.asarray(probs[:, idx], dtype=np.float64)
    return np.asarray(estimator.predict(X), dtype=np.float64)


def evaluate_split_baseline(
    prepared_parquet: Path,
    split_parquet: Path,
    cache_dir: Path,
    *,
    model_name: str,
    featurizer_name: str,
    task_type: str,
    novel_test_row_ids: set[str] | None = None,
) -> tuple[BaselineMetricRow, list[dict[str, Any]]]:
    """Run fold-strict 5-fold OOF CV plus frozen single-shot test evaluation for one baseline."""
    aligned = align_features_to_split(
        prepared_parquet,
        split_parquet,
        cache_dir,
        featurizer_name,
        include_excluded=False,
    )
    partitions = np.asarray(aligned.partitions)
    folds = aligned.folds
    y = aligned.targets
    X = aligned.X.astype(np.float32, copy=False)

    train_mask = partitions == "train"
    cal_mask = partitions == "calibration"
    test_mask = partitions == "test"

    unique_folds = sorted(int(f) for f in set(folds[train_mask]) if int(f) >= 0)
    if len(unique_folds) < 2:
        raise ValueError(
            f"Need >= 2 CV folds in train partition for {aligned.task_id}/{aligned.split_strategy}"
        )

    oof_preds = np.full(len(y), np.nan, dtype=np.float64)
    for f in unique_folds:
        fit_mask = train_mask & (folds != f)
        val_mask = train_mask & (folds == f)
        if not np.any(fit_mask) or not np.any(val_mask):
            continue
        est = _build_estimator(model_name, task_type)
        est.fit(X[fit_mask], y[fit_mask])
        oof_preds[val_mask] = _predict_values(est, X[val_mask], task_type=task_type)

    if np.isnan(oof_preds[train_mask]).any():
        raise RuntimeError(
            f"Unscored train rows remaining in OOF predictions for {aligned.task_id}/{aligned.split_strategy}"
        )

    oof_a, oof_b, oof_c, note_oof = _compute_task_metrics(
        y[train_mask], oof_preds[train_mask], task_type=task_type
    )

    # Fit once strictly on full train folds (0..4) for frozen read-only test evaluation
    # Calibration rows stay completely untouched here until Week 09.
    final_est = _build_estimator(model_name, task_type)
    final_est.fit(X[train_mask], y[train_mask])
    test_preds = _predict_values(final_est, X[test_mask], task_type=task_type) if np.any(test_mask) else np.empty(0)
    te_a, te_b, te_c, note_te = _compute_task_metrics(y[test_mask], test_preds, task_type=task_type)

    novel_primary: float | None = None
    novel_count = 0
    if novel_test_row_ids is not None and np.any(test_mask):
        te_row_ids = [aligned.row_ids[i] for i in np.where(test_mask)[0]]
        te_novel_idx = np.asarray([rid in novel_test_row_ids for rid in te_row_ids], dtype=bool)
        novel_count = int(te_novel_idx.sum())
        if novel_count > 0:
            nov_a, _, _, _ = _compute_task_metrics(
                y[test_mask][te_novel_idx], test_preds[te_novel_idx], task_type=task_type
            )
            novel_primary = nov_a

    combined_notes = "; ".join(n for n in (note_oof, note_te) if n)
    metric_row = BaselineMetricRow(
        task_id=aligned.task_id,
        task_type=task_type,
        split_strategy=aligned.split_strategy,
        split_version=aligned.split_version,
        model_name=model_name,
        featurizer_name=aligned.featurizer_name,
        cache_key=aligned.cache_key,
        primary_metric_name="roc_auc" if task_type == "binary" else "mae",
        train_rows=int(train_mask.sum()),
        calibration_rows=int(cal_mask.sum()),
        test_rows=int(test_mask.sum()),
        novel_test_rows=novel_count,
        oof_primary=oof_a,
        oof_secondary_a=oof_b,
        oof_secondary_b=oof_c,
        test_primary=te_a,
        test_secondary_a=te_b,
        test_secondary_b=te_c,
        novel_test_primary=novel_primary,
        notes=combined_notes,
    )

    oof_records: list[dict[str, Any]] = []
    for idx in np.where(train_mask)[0]:
        oof_records.append(
            {
                "row_id": aligned.row_ids[idx],
                "task_id": aligned.task_id,
                "split_strategy": aligned.split_strategy,
                "split_version": aligned.split_version,
                "model_name": model_name,
                "featurizer_name": aligned.featurizer_name,
                "partition": "train",
                "fold": int(folds[idx]),
                "target": float(y[idx]),
                "prediction": float(oof_preds[idx]),
            }
        )
    return metric_row, oof_records


def _load_novel_test_index(sims_parquet: Path | None) -> dict[tuple[str, str], set[str]]:
    if sims_parquet is None or not sims_parquet.is_file():
        return {}
    tbl = pq.read_table(
        sims_parquet,
        columns=["task_id", "split_strategy", "comparison", "row_id", "in_novel_slice_lt_060"],
    )
    out: dict[tuple[str, str], set[str]] = {}
    for row in tbl.to_pylist():
        if row["comparison"] == "train_vs_test" and bool(row["in_novel_slice_lt_060"]):
            out.setdefault((str(row["task_id"]), str(row["split_strategy"])), set()).add(
                str(row["row_id"])
            )
    return out


def run_all_baselines(
    prepared_dir: Path,
    splits_dir: Path,
    cache_dir: Path,
    output_dir: Path,
    *,
    sims_parquet: Path | None = None,
    split_targets: Sequence[tuple[str, str]] = DEFAULT_SPLIT_TARGETS,
    model_specs: Sequence[tuple[str, str]] = DEFAULT_BASELINE_MODEL_SPECS,
) -> dict[str, Any]:
    """Run all Tier-0 baselines across curated Week 03 splits and save summary + OOF Parquet."""
    output_dir.mkdir(parents=True, exist_ok=True)
    novel_map = _load_novel_test_index(sims_parquet)

    metric_rows: list[BaselineMetricRow] = []
    all_oof_records: list[dict[str, Any]] = []

    for task_id, split_strategy in split_targets:
        prep_path = prepared_dir / f"{task_id}.parquet"
        split_path = splits_dir / f"{task_id}__{split_strategy}.parquet"
        if not prep_path.is_file() or not split_path.is_file():
            continue
        task_type = TASK_SPECS[task_id].task_type
        novel_ids = novel_map.get((task_id, split_strategy))
        for model_name, featurizer_name in model_specs:
            row, oof_recs = evaluate_split_baseline(
                prep_path,
                split_path,
                cache_dir,
                model_name=model_name,
                featurizer_name=featurizer_name,
                task_type=task_type,
                novel_test_row_ids=novel_ids,
            )
            metric_rows.append(row)
            all_oof_records.extend(oof_recs)

    if not metric_rows:
        raise ValueError("No split tables matched baseline evaluation targets")

    # Write CSV summary
    csv_path = output_dir / "baseline_metrics.csv"
    fieldnames = list(asdict(metric_rows[0]).keys())
    tmp_csv = csv_path.with_name(csv_path.name + ".tmp")
    try:
        with tmp_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            for r in metric_rows:
                writer.writerow(asdict(r))
        tmp_csv.replace(csv_path)
    finally:
        tmp_csv.unlink(missing_ok=True)

    # Write Markdown report
    md_lines = [
        "# Week 04 Tier-0 Sanity Baselines Report",
        "",
        f"- **Generated (UTC):** `{datetime.now(timezone.utc).isoformat()}`",
        f"- **Schema version:** `{BASELINE_VERSION}`",
        "- **Protocol:** Preprocessing (`SimpleImputer(median)` + `StandardScaler`) and linear models (`LogisticRegression` / `Ridge`) fit strictly inside `train` CV folds `0..4`; held-out `test` metrics come from a single frozen fit on `train` with zero parameter tuning and unused `calibration`.",
        "",
        "| Task | Split | Model | Featurizer | Primary metric | OOF primary | OOF sec (AP / Spearman) | Test primary | Test sec | Novel `<0.60` primary |",
        "|---|---|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in metric_rows:
        def _fmt(v: float | None) -> str:
            return f"{v:.3f}" if v is not None else "n/a"

        sec_label = "AP" if r.task_type == "binary" else "Spearman"
        md_lines.append(
            f"| `{r.task_id}` | `{r.split_strategy}` | `{r.model_name}` | `{r.featurizer_name}` | "
            f"`{r.primary_metric_name}` ({sec_label}) | {_fmt(r.oof_primary)} | {_fmt(r.oof_secondary_a)} | "
            f"{_fmt(r.test_primary)} | {_fmt(r.test_secondary_a)} | {_fmt(r.novel_test_primary)} |"
        )
    md_path = output_dir / "baseline_report.md"
    tmp_md = md_path.with_name(md_path.name + ".tmp")
    try:
        tmp_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
        tmp_md.replace(md_path)
    finally:
        tmp_md.unlink(missing_ok=True)

    # Write OOF predictions Parquet for Week 05 comparison
    oof_schema = pa.schema(
        [
            pa.field("row_id", pa.string(), nullable=False),
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("split_strategy", pa.string(), nullable=False),
            pa.field("split_version", pa.string(), nullable=False),
            pa.field("model_name", pa.string(), nullable=False),
            pa.field("featurizer_name", pa.string(), nullable=False),
            pa.field("partition", pa.string(), nullable=False),
            pa.field("fold", pa.int32(), nullable=False),
            pa.field("target", pa.float64(), nullable=False),
            pa.field("prediction", pa.float64(), nullable=False),
        ]
    )
    oof_tbl = pa.Table.from_pylist(all_oof_records, schema=oof_schema)
    oof_path = output_dir / "baseline_oof_predictions.parquet"
    oof_rows, oof_bytes, oof_sha = write_parquet_verified(
        oof_tbl, oof_path, expected_columns=tuple(oof_schema.names)
    )

    payload = {
        "schema_version": BASELINE_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "run_count": len(metric_rows),
        "oof_predictions_parquet": oof_path.name,
        "oof_predictions_rows": oof_rows,
        "oof_predictions_bytes": oof_bytes,
        "oof_predictions_sha256": oof_sha,
        "metrics": [asdict(r) for r in metric_rows],
    }
    json_path = output_dir / "baseline_metrics.json"
    tmp_json = json_path.with_name(json_path.name + ".tmp")
    try:
        tmp_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        tmp_json.replace(json_path)
    finally:
        tmp_json.unlink(missing_ok=True)
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-baselines`."""
    parser = argparse.ArgumentParser(
        description="Run fold-strict Tier-0 sanity baselines on Week 02/03 tables and cached features."
    )
    parser.add_argument(
        "--prepared-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
    )
    parser.add_argument(
        "--splits-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/splits"),
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-04/features_cache"),
    )
    parser.add_argument(
        "--sims-parquet",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/held_out_tanimoto_similarities.parquet"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-04"),
    )
    args = parser.parse_args(argv)
    try:
        payload = run_all_baselines(
            args.prepared_dir,
            args.splits_dir,
            args.cache_dir,
            args.output_dir,
            sims_parquet=args.sims_parquet,
        )
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        print(f"baseline run failed: {exc}", file=sys.stderr)
        return 1

    print(
        f"Evaluated {payload['run_count']} baseline runs ({payload['schema_version']}); "
        f"saved {payload['oof_predictions_rows']:,} OOF prediction rows."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

### Complete file: `tests/test_features.py`

New: cache, alignment, baselines and leakage checks. Create it in the learner project.

```python
"""Focused unit and integration tests for Week 04 featurizers, Parquet caching, alignment, and baselines."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from sklearn.pipeline import Pipeline

from verdemol.data.standardize import standardize_smiles
from verdemol.features import baselines, registry
from verdemol.splits.splitters import scaffold_murcko_split


def _make_synthetic_prepared_rows(n_per_group: int = 12) -> list[dict[str, object]]:
    """Build deterministic binary & regression test rows spanning diverse ring/acyclic scaffolds."""
    base_smiles = [
        ("aspirin", "CC(=O)Oc1ccccc1C(=O)O", 1.0),
        ("toluene", "Cc1ccccc1", 0.0),
        ("phenol", "Oc1ccccc1", 0.0),
        ("naphthalene", "c1ccc2ccccc2c1", 1.0),
        ("pyridine", "c1ccncc1", 0.0),
        ("picoline", "Cc1ccncc1", 0.0),
        ("thiophene", "c1ccsc1", 1.0),
        ("furan", "c1ccoc1", 0.0),
        ("indole", "c1ccc2[nH]ccc2c1", 1.0),
        ("quinoline", "c1ccc2ncccc2c1", 1.0),
        ("ethanol", "CCO", 0.0),
        ("propanol", "CCCO", 0.0),
        ("acetic_acid", "CC(=O)O", 0.0),
        ("organotin_toxic", "CCC[Sn](CCC)(CCC)Cl", 1.0),
        ("chlorobenzene", "Clc1ccccc1", 1.0),
        ("bromopyridine", "Brc1cccnc1", 1.0),
        ("biphenyl", "c1ccc(-c2ccccc2)cc1", 1.0),
        ("cyclohexane", "C1CCCCC1", 0.0),
    ]
    rows: list[dict[str, object]] = []
    for idx, (name, raw_sm, label) in enumerate(base_smiles[:n_per_group]):
        st = standardize_smiles(raw_sm)
        rows.append(
            {
                "row_id": f"syn:{idx:04d}",
                "task_id": "apistox",
                "source_group": "synthetic",
                "source_row_index": idx,
                "source_record_id": name,
                "input_smiles": raw_sm,
                "canonical_smiles": st.canonical_smiles,
                "inchikey": st.inchikey,
                "fragment_count": st.fragment_count,
                "is_mixture": st.is_mixture,
                "formal_charge_before": st.formal_charge_before,
                "formal_charge_after": st.formal_charge_after,
                "inchikey_group_size": 1,
                "is_duplicate_inchikey": False,
                "has_label_conflict": False,
                "license_terms": "synthetic-test",
                "target": float(label),
            }
        )
    return rows


def test_registry_specs_and_cache_key_invalidation() -> None:
    expected = {"atom_counts", "rdkit2d", "ecfp4", "maccs", "avalon", "atompairs"}
    assert set(registry.FEATURIZER_REGISTRY) == expected

    ecfp4 = registry.get_feature_spec("ecfp4")
    ecfp6 = registry.get_feature_spec("ecfp4", overrides={"radius": 3})
    avalon_default = registry.get_feature_spec("avalon")
    avalon_1024 = registry.get_feature_spec("avalon", overrides={"fp_size": 1024})

    assert ecfp4.params_dict["radius"] == 2
    assert ecfp4.n_features == 2048
    assert ecfp4.dtype == "uint8"
    assert ecfp4.cache_key() != ecfp6.cache_key()
    assert avalon_default.n_features == 512
    assert avalon_1024.n_features == 1024
    assert avalon_default.cache_key() != avalon_1024.cache_key()

    with pytest.raises(KeyError):
        registry.get_feature_spec("unknown_fp")
    with pytest.raises(ValueError):
        registry.get_feature_spec("atom_counts", overrides={"fp_size": 32})


def test_compute_features_shapes_composition_and_bad_smiles() -> None:
    smiles = ["CCO", "c1ccccc1", "CCO.Cl"]
    atom_fm = registry.compute_features(smiles, "atom_counts")
    assert atom_fm.matrix.shape == (3, 18)
    assert atom_fm.matrix.dtype == np.float32

    names = list(atom_fm.feature_names)
    # CCO: 3 heavy (2 C, 1 O), 6 H, 0 rings, 1 frag
    assert atom_fm.matrix[0, names.index("heavy_atom_count")] == pytest.approx(3.0)
    assert atom_fm.matrix[0, names.index("count_C")] == pytest.approx(2.0)
    assert atom_fm.matrix[0, names.index("count_O")] == pytest.approx(1.0)
    assert atom_fm.matrix[0, names.index("count_H")] == pytest.approx(6.0)
    # c1ccccc1: 1 aromatic ring
    assert atom_fm.matrix[1, names.index("aromatic_ring_count")] == pytest.approx(1.0)
    # CCO.Cl: 2 fragments, 1 Cl
    assert atom_fm.matrix[2, names.index("fragment_count")] == pytest.approx(2.0)
    assert atom_fm.matrix[2, names.index("count_Cl")] == pytest.approx(1.0)

    for fname, width, dt in (
        ("maccs", 166, np.uint8),
        ("avalon", 512, np.uint8),
        ("ecfp4", 2048, np.uint8),
        ("atompairs", 2048, np.uint8),
        ("rdkit2d", 200, np.float32),
    ):
        fm = registry.compute_features(smiles, fname)
        assert fm.matrix.shape == (3, width)
        assert fm.matrix.dtype == dt

    for bad in ([], ["not_a_smiles"], ["CCO", ""]):
        with pytest.raises(ValueError):
            registry.compute_features(bad, "ecfp4")


def test_rdkit2d_organotin_nan_and_fold_strict_imputation() -> None:
    fm = registry.compute_features(["CCO", "CCC[Sn](CCC)(CCC)Cl"], "rdkit2d")
    assert fm.matrix.shape == (2, 200)
    assert np.isfinite(fm.matrix[0]).all()
    assert np.isnan(fm.matrix[1]).any()

    # Verify pipeline survives an all-NaN feature column cleanly inside a fold
    est = baselines._build_estimator("rdkit2d_linear", "binary")
    assert isinstance(est, Pipeline)
    X_fold = np.array(
        [
            [1.0, np.nan],
            [2.0, np.nan],
            [3.0, np.nan],
            [4.0, np.nan],
        ],
        dtype=np.float64,
    )
    y_fold = np.array([0.0, 0.0, 1.0, 1.0])
    est.fit(X_fold, y_fold)
    preds = est.predict_proba(np.array([[1.5, np.nan], [3.5, np.nan]]))
    assert preds.shape == (2, 2)
    assert np.isfinite(preds).all()


def test_parquet_cache_roundtrip_reuse_tamper_and_alignment_checks(tmp_path: Path) -> None:
    prep_dir = tmp_path / "week02"
    split_dir = tmp_path / "week03"
    cache_dir = tmp_path / "week04" / "features_cache"
    prep_dir.mkdir(parents=True)
    split_dir.mkdir(parents=True)

    rows = _make_synthetic_prepared_rows(n_per_group=18)
    prep_tbl = pa.Table.from_pylist(rows)
    prep_path = prep_dir / "apistox.parquet"
    pq.write_table(prep_tbl, prep_path)

    split_tbl = scaffold_murcko_split(rows, task_id="apistox", n_folds=5, seed=42)
    split_path = split_dir / "apistox__scaffold_murcko.parquet"
    pq.write_table(split_tbl, split_path)

    manifest1 = registry.build_feature_cache(
        prep_dir,
        cache_dir,
        featurizer_names=("atom_counts", "ecfp4", "rdkit2d"),
        task_ids=("apistox",),
    )
    assert manifest1["unique_molecule_count"] == 18
    assert all(not e["reused_cache"] for e in manifest1["featurizers"])

    # Second run with same specs reuses cache deterministically
    manifest2 = registry.build_feature_cache(
        prep_dir,
        cache_dir,
        featurizer_names=("atom_counts", "ecfp4", "rdkit2d"),
        task_ids=("apistox",),
    )
    assert all(e["reused_cache"] for e in manifest2["featurizers"])

    # Align features to split and verify exact row_id & molecule identity match
    aligned = registry.align_features_to_split(prep_path, split_path, cache_dir, "ecfp4")
    active_split = [r for r in split_tbl.to_pylist() if not r["partition"].startswith("excluded_")]
    assert aligned.row_ids == tuple(r["row_id"] for r in active_split)
    assert aligned.X.shape == (len(active_split), 2048)

    # Stale cache key triggers explicit ValueError
    spec_ecfp4 = registry.get_feature_spec("ecfp4")
    ecfp_file = cache_dir / f"ecfp4__{spec_ecfp4.short_key()}.parquet"
    stale_spec = registry.get_feature_spec("ecfp4", overrides={"radius": 3})
    with pytest.raises(ValueError, match="Stale feature cache"):
        registry.load_cached_features(ecfp_file, expected_spec=stale_spec)

    # Row mismatch between split table and prepared table fails loudly
    bad_split_rows = split_tbl.to_pylist()
    bad_split_rows[0]["inchikey"] = "WRONGINCHIKEY0-UHFFFAOYSA-N"
    bad_split_path = split_dir / "bad_split.parquet"
    pq.write_table(pa.Table.from_pylist(bad_split_rows, schema=split_tbl.schema), bad_split_path)
    with pytest.raises(ValueError, match="Identity mismatch"):
        registry.align_features_to_split(prep_path, bad_split_path, cache_dir, "ecfp4")

    duplicate_prep_rows = [*rows, rows[0]]
    duplicate_prep_path = prep_dir / "duplicate_prepared.parquet"
    pq.write_table(pa.Table.from_pylist(duplicate_prep_rows, schema=prep_tbl.schema), duplicate_prep_path)
    with pytest.raises(ValueError, match="Duplicate row_id"):
        registry.align_features_to_split(
            duplicate_prep_path, split_path, cache_dir, "ecfp4"
        )


def test_cross_dataset_tautomers_share_inchikey_but_cache_distinct_graphs(tmp_path: Path) -> None:
    """Two tautomers sharing an InChIKey across datasets keep separate graph feature vectors."""
    prep_dir = tmp_path / "week02"
    cache_dir = tmp_path / "week04" / "features_cache"
    prep_dir.mkdir(parents=True)

    taut_a = standardize_smiles("CCCCc1c(C)[nH]c(N(C)C)nc1=O")
    taut_b = standardize_smiles("CCCCc1c(C)nc(N(C)C)[nH]c1=O")
    assert taut_a.inchikey == taut_b.inchikey
    assert taut_a.canonical_smiles != taut_b.canonical_smiles

    rows_a = [
        {
            "row_id": "apistox:00000",
            "task_id": "apistox",
            "inchikey": taut_a.inchikey,
            "canonical_smiles": taut_a.canonical_smiles,
            "target": 0.0,
        }
    ]
    rows_b = [
        {
            "row_id": "adore:00000",
            "task_id": "adore",
            "inchikey": taut_b.inchikey,
            "canonical_smiles": taut_b.canonical_smiles,
            "target": 1.0,
        }
    ]
    pq.write_table(pa.Table.from_pylist(rows_a), prep_dir / "apistox.parquet")
    pq.write_table(pa.Table.from_pylist(rows_b), prep_dir / "adore.parquet")

    manifest = registry.build_feature_cache(
        prep_dir,
        cache_dir,
        featurizer_names=("ecfp4",),
        task_ids=("apistox", "adore"),
    )
    assert manifest["unique_molecule_count"] == 2
    assert manifest["unique_inchikey_count"] == 1



def test_baselines_binary_regression_and_cli_roundtrip(tmp_path: Path) -> None:
    prep_dir = tmp_path / "week02"
    splits_dir = tmp_path / "week03" / "splits"
    w4_dir = tmp_path / "week04"
    cache_dir = w4_dir / "features_cache"
    prep_dir.mkdir(parents=True)
    splits_dir.mkdir(parents=True)

    # Create both binary (apistox schema) and regression (ld50_zhu schema) synthetic tasks
    bin_rows = _make_synthetic_prepared_rows(n_per_group=18)
    pq.write_table(pa.Table.from_pylist(bin_rows), prep_dir / "apistox.parquet")
    pq.write_table(
        scaffold_murcko_split(bin_rows, task_id="apistox", n_folds=5, seed=42),
        splits_dir / "apistox__scaffold_murcko.parquet",
    )

    reg_rows = []
    for i, r in enumerate(bin_rows):
        rr = dict(r)
        rr["task_id"] = "ld50_zhu"
        rr["row_id"] = f"ld:{i:04d}"
        # Synthetic MW-like target correlated with heavy atoms
        rr["target"] = float(i * 0.25 + 1.0)
        reg_rows.append(rr)
    pq.write_table(pa.Table.from_pylist(reg_rows), prep_dir / "ld50_zhu.parquet")
    pq.write_table(
        scaffold_murcko_split(reg_rows, task_id="ld50_zhu", n_folds=5, seed=42),
        splits_dir / "ld50_zhu__scaffold_murcko.parquet",
    )

    assert (
        registry.main(
            [
                "--prepared-dir",
                str(prep_dir),
                "--cache-dir",
                str(cache_dir),
            ]
        )
        == 0
    )
    assert (w4_dir / "feature_registry_manifest.json").is_file()

    # Create synthetic held_out_tanimoto_similarities.parquet matching exact Week 03 schema
    api_split_rows = pq.read_table(splits_dir / "apistox__scaffold_murcko.parquet").to_pylist()
    sims_records = [
        {
            "row_id": str(r["row_id"]),
            "task_id": "apistox",
            "split_strategy": "scaffold_murcko",
            "comparison": "train_vs_test",
            "partition": "test",
            "inchikey": str(r["inchikey"]),
            "max_tanimoto_to_train": 0.45,
            "in_novel_slice_lt_060": True,
        }
        for r in api_split_rows
        if r["partition"] == "test"
    ]
    sims_path = tmp_path / "held_out_tanimoto_similarities.parquet"
    pq.write_table(pa.Table.from_pylist(sims_records), sims_path)

    assert (
        baselines.main(
            [
                "--prepared-dir",
                str(prep_dir),
                "--splits-dir",
                str(splits_dir),
                "--cache-dir",
                str(cache_dir),
                "--sims-parquet",
                str(sims_path),
                "--output-dir",
                str(w4_dir),
            ]
        )
        == 0
    )
    metrics_json = json.loads((w4_dir / "baseline_metrics.json").read_text(encoding="utf-8"))
    # 2 splits x 5 baseline models = 10 runs
    assert metrics_json["run_count"] == 10
    api_ecfp = [
        m
        for m in metrics_json["metrics"]
        if m["task_id"] == "apistox" and m["model_name"] == "ecfp4_linear"
    ][0]
    assert api_ecfp["novel_test_rows"] == len(sims_records)
    assert (w4_dir / "baseline_metrics.csv").is_file()
    assert (w4_dir / "baseline_report.md").is_file()
    oof_tbl = pq.read_table(w4_dir / "baseline_oof_predictions.parquet")
    # OOF rows cover only partition == "train"
    assert set(oof_tbl["partition"].to_pylist()) == {"train"}

    # Constant regression dummy on single-fit test set returns None for Spearman instead of NaN/error
    dummy_reg = [
        m
        for m in metrics_json["metrics"]
        if m["task_id"] == "ld50_zhu" and m["model_name"] == "dummy"
    ][0]
    assert dummy_reg["oof_primary"] is not None
    assert dummy_reg["test_primary"] is not None
    assert dummy_reg["test_secondary_a"] is None
    assert "constant predictions; Spearman undefined" in dummy_reg["notes"]


def test_fold_strict_pipeline_avoids_global_scaler_leakage() -> None:
    """Confirm fold-local SimpleImputer + StandardScaler differs from leaky global scaling."""
    X = np.array([[0.0], [1.0], [2.0], [100.0]], dtype=np.float64)
    y = np.array([0.0, 0.0, 1.0, 1.0])
    train_idx = np.array([0, 1, 2])
    test_idx = np.array([3])

    pipe_strict = baselines._build_estimator("atom_counts_linear", "binary")
    pipe_strict.fit(X[train_idx], y[train_idx])
    strict_scaled_test = pipe_strict[:-1].transform(X[test_idx])

    pipe_leaky = baselines._build_estimator("atom_counts_linear", "binary")
    pipe_leaky[:-1].fit(X)
    leaky_scaled_test = pipe_leaky[:-1].transform(X[test_idx])

    assert not np.allclose(strict_scaled_test, leaky_scaled_test)
```

### Complete file: `.github/workflows/validate-week-04-reference.yml`

New: learner-root version of the book's Week 04 CI workflow. Create it in the learner project.

```yaml
name: Validate Week 04 Reference Build

on:
  push:
    paths:
      - ".github/workflows/validate-week-04-reference.yml"
      - "src/**"
      - "tests/**"
      - "pyproject.toml"
      - "uv.lock"
      - ".python-version"
  pull_request:
    paths:
      - ".github/workflows/validate-week-04-reference.yml"
      - "src/**"
      - "tests/**"
      - "pyproject.toml"
      - "uv.lock"
      - ".python-version"

jobs:
  tests:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - uses: astral-sh/setup-uv@v5
        with:
          enable-cache: true
          cache-dependency-glob: "uv.lock"
      - name: Install Python
        run: uv python install 3.11
      - name: Install the locked Week 04 project
        run: uv sync --extra test --frozen
      - name: Run Week 04 tests
        run: uv run --extra test --frozen pytest -q tests/test_features.py
```

### Complete book lab: `notebooks/week-04-lab.ipynb`

This file already exists in the **learning book**: [open the Week 04 lab](../../notebooks/week-04-lab.ipynb). The complete notebook is shown below for inspection, not as a file to put in the learner project. Its cells use the book's sample and reference environment, so running it checks the book example, not your separate project. Follow the earlier lab instructions to run it from the book root. Its practice data or synthetic labels are not full benchmark evidence.

```json
{
 "cells": [
  {
   "cell_type": "markdown",
   "id": "w4-header",
   "metadata": {},
   "source": [
    "# Week 04 Guided Lab: Featurizer Registry & Tier-0 Sanity Baselines\n",
    "\n",
    "**Working directory:** run Jupyter from the repository root (`verdemol-learning/`) using the project's Python 3.11 environment (`reference-implementation/.venv`, or an environment with `rdkit<=2025.3.6`, `scikit-learn>=1.5`, `scikit-fingerprints>=1.14`, `pandas`, and `pyarrow`).\n",
    "\n",
    "**Dataset notice:** Cells below inspect the offline 10-molecule file [`datasets/mini_samples/sample_molecules.csv`](../datasets/mini_samples/sample_molecules.csv) alongside small **synthetic** target values (`synthetic_*`) created strictly to verify code paths and fold-strict pipelines. **Never cite synthetic-target scores as scientific benchmark performance.** Real ApisTox, ADORE, and TDC baseline scores come from running `verdemol-featurize` and `verdemol-baselines` on the pinned Week 02/03 Parquet tables.\n",
    "\n",
    "[Return to Week 04 practice](../roadmap/week-04-featurizer-registry-and-sanity-baselines/exercises.md)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "w4-setup",
   "metadata": {},
   "outputs": [],
   "source": [
    "from pathlib import Path\n",
    "import csv\n",
    "import importlib.metadata\n",
    "import tempfile\n",
    "\n",
    "import numpy as np\n",
    "import pandas as pd\n",
    "import pyarrow as pa\n",
    "import pyarrow.parquet as pq\n",
    "import rdkit\n",
    "import sklearn\n",
    "from sklearn.impute import SimpleImputer\n",
    "from sklearn.preprocessing import StandardScaler\n",
    "\n",
    "from verdemol.data.standardize import standardize_smiles\n",
    "from verdemol.splits.splitters import scaffold_murcko_split\n",
    "from verdemol.features import (\n",
    "    FEATURIZER_REGISTRY,\n",
    "    align_features_to_split,\n",
    "    build_feature_cache,\n",
    "    compute_features,\n",
    "    evaluate_split_baseline,\n",
    "    get_feature_spec,\n",
    ")\n",
    "\n",
    "print('Python:', __import__('sys').version.split()[0])\n",
    "print('RDKit:', rdkit.__version__)\n",
    "print('scikit-learn:', sklearn.__version__)\n",
    "print('scikit-fingerprints:', importlib.metadata.version('scikit-fingerprints'))\n",
    "print('Registered featurizers:', sorted(FEATURIZER_REGISTRY))\n",
    "\n",
    "sample_path = Path('datasets/mini_samples/sample_molecules.csv')\n",
    "if not sample_path.exists():\n",
    "    sample_path = Path('../datasets/mini_samples/sample_molecules.csv')\n",
    "assert sample_path.exists(), f'Missing sample dataset: {sample_path}'\n",
    "\n",
    "with sample_path.open(encoding='utf-8') as f:\n",
    "    sample_rows = list(csv.DictReader(f))\n",
    "print(f'Loaded {len(sample_rows)} molecules from {sample_path}')\n",
    "std_sample = [standardize_smiles(r['smiles']) for r in sample_rows]"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "w4-counts-and-fps",
   "metadata": {},
   "outputs": [],
   "source": [
    "# 1. From molecules to pure AtomCounts and scikit-fingerprints bit vectors\n",
    "sample_smiles = [s.canonical_smiles for s in std_sample]\n",
    "sample_names = [r['name'] for r in sample_rows]\n",
    "\n",
    "atom_fm = compute_features(sample_smiles, 'atom_counts')\n",
    "cols_to_show = ['heavy_atom_count', 'count_C', 'count_N', 'count_O', 'count_Cl', 'ring_count', 'aromatic_ring_count', 'fragment_count']\n",
    "df_counts = pd.DataFrame(atom_fm.matrix, columns=list(atom_fm.feature_names))[cols_to_show]\n",
    "df_counts.insert(0, 'name', sample_names)\n",
    "print(df_counts.to_string(index=False))\n",
    "\n",
    "print('\\nRegistered featurizer matrix shapes & non-zero density on the 10-molecule sample:')\n",
    "for fname in ['atom_counts', 'maccs', 'avalon', 'ecfp4', 'atompairs', 'rdkit2d']:\n",
    "    fm = compute_features(sample_smiles, fname)\n",
    "    spec = FEATURIZER_REGISTRY[fname]\n",
    "    if fm.dtype == 'uint8':\n",
    "        density = float(fm.matrix.mean())\n",
    "        extra = f'bit_density={density:.3f}'\n",
    "    else:\n",
    "        extra = f'nan_cells={int(np.isnan(fm.matrix).sum())}'\n",
    "    print(f'  {fname:11s} | shape={fm.matrix.shape} | dtype={fm.dtype:7s} | {extra} | short_key={spec.short_key()}')"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "w4-cache-keys-tautomers-nans",
   "metadata": {},
   "outputs": [],
   "source": [
    "# 2. Cache-key invalidation, cross-dataset tautomers, and RDKit2D NaN partial-charge edge case\n",
    "ecfp4_spec = get_feature_spec('ecfp4')\n",
    "ecfp6_spec = get_feature_spec('ecfp4', overrides={'radius': 3})\n",
    "avalon_512 = get_feature_spec('avalon')\n",
    "avalon_1024 = get_feature_spec('avalon', overrides={'fp_size': 1024})\n",
    "print('ECFP4 (radius=2) key:', ecfp4_spec.cache_key()[:24])\n",
    "print('ECFP6 (radius=3) key:', ecfp6_spec.cache_key()[:24])\n",
    "print('Avalon 512 vs 1024 keys distinct?', avalon_512.cache_key() != avalon_1024.cache_key())\n",
    "\n",
    "# Prototropic tautomers observed in ApisTox vs ADORE: identical Standard InChIKey, distinct SMILES graphs\n",
    "taut_a = standardize_smiles('CCCCc1c(C)[nH]c(N(C)C)nc1=O')\n",
    "taut_b = standardize_smiles('CCCCc1c(C)nc(N(C)C)[nH]c1=O')\n",
    "fps_taut = compute_features([taut_a.canonical_smiles, taut_b.canonical_smiles], 'ecfp4').matrix\n",
    "bit_diff = int(np.sum(fps_taut[0] != fps_taut[1]))\n",
    "print(f'\\nTautomer shared InChIKey: {taut_a.inchikey} | canonical_smiles equal? {taut_a.canonical_smiles == taut_b.canonical_smiles}')\n",
    "print(f'ECFP4 differing bits between tautomers: {bit_diff} / 2048 -> reason to key feature cache by canonical_smiles!')\n",
    "\n",
    "# Organotin species (synthetic probe mimicking real ADORE/ApisTox Sn/Hg entries)\n",
    "tin_fm = compute_features(['CCC[Sn](CCC)(CCC)Cl'], 'rdkit2d')\n",
    "nan_cols = [tin_fm.feature_names[i] for i in np.where(np.isnan(tin_fm.matrix[0]))[0]]\n",
    "print(f'Organotin RDKit2D NaN columns ({len(nan_cols)}): {nan_cols}')\n",
    "\n",
    "# Explicit error check on invalid SMILES\n",
    "try:\n",
    "    compute_features(['C1CC'], 'ecfp4')\n",
    "except ValueError as exc:\n",
    "    print('Invalid SMILES cleanly rejected:', exc)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "w4-synthetic-baselines",
   "metadata": {},
   "outputs": [],
   "source": [
    "# 3. Fold-strict preprocessing & synthetic Tier-0 baseline walkthrough (SYNTHETIC targets only!)\n",
    "synthetic_specs = [\n",
    "    ('syn_aspirin', sample_rows[0]['smiles'], 1),\n",
    "    ('syn_caffeine', sample_rows[1]['smiles'], 0),\n",
    "    ('syn_ibuprofen', sample_rows[2]['smiles'], 1),\n",
    "    ('syn_acetaminophen', sample_rows[3]['smiles'], 0),\n",
    "    ('syn_metformin_hcl', sample_rows[4]['smiles'], 0),\n",
    "    ('syn_imidacloprid', sample_rows[5]['smiles'], 1),\n",
    "    ('syn_atrazine', sample_rows[6]['smiles'], 1),\n",
    "    ('syn_karanjin', sample_rows[7]['smiles'], 1),\n",
    "    ('syn_pongamol', sample_rows[8]['smiles'], 1),\n",
    "    ('syn_thymol', sample_rows[9]['smiles'], 0),\n",
    "    ('syn_toluene', 'Cc1ccccc1', 0),\n",
    "    ('syn_naphthalene', 'c1ccc2ccccc2c1', 1),\n",
    "    ('syn_pyridine', 'c1ccncc1', 0),\n",
    "    ('syn_thiophene', 'c1ccsc1', 1),\n",
    "    ('syn_indole', 'c1ccc2[nH]ccc2c1', 1),\n",
    "    ('syn_ethanol', 'CCO', 0),\n",
    "    ('syn_acetic_acid', 'CC(=O)O', 0),\n",
    "    ('syn_chlorobenzene', 'Clc1ccccc1', 1),\n",
    "    ('syn_cyclohexane', 'C1CCCCC1', 0),\n",
    "    ('syn_organotin', 'CCC[Sn](CCC)(CCC)Cl', 1),\n",
    "]\n",
    "syn_rows = []\n",
    "for i, (sid, raw_sm, y) in enumerate(synthetic_specs):\n",
    "    st = standardize_smiles(raw_sm)\n",
    "    syn_rows.append({\n",
    "        'row_id': f'syn:{i:04d}',\n",
    "        'task_id': 'synthetic_tox',\n",
    "        'source_row_index': i,\n",
    "        'source_record_id': sid,\n",
    "        'input_smiles': raw_sm,\n",
    "        'canonical_smiles': st.canonical_smiles,\n",
    "        'inchikey': st.inchikey,\n",
    "        'has_label_conflict': False,\n",
    "        'target': float(y),\n",
    "    })\n",
    "\n",
    "with tempfile.TemporaryDirectory() as tmpdir:\n",
    "    tmp = Path(tmpdir)\n",
    "    prep_p = tmp / 'synthetic_tox.parquet'\n",
    "    split_p = tmp / 'synthetic_tox__scaffold_murcko.parquet'\n",
    "    cache_d = tmp / 'features_cache'\n",
    "\n",
    "    pq.write_table(pa.Table.from_pylist(syn_rows), prep_p)\n",
    "    split_tbl = scaffold_murcko_split(syn_rows, task_id='synthetic_tox', n_folds=5, seed=42)\n",
    "    pq.write_table(split_tbl, split_p)\n",
    "\n",
    "    m1 = build_feature_cache(tmp, cache_d, featurizer_names=('atom_counts', 'rdkit2d', 'maccs', 'ecfp4'), task_ids=('synthetic_tox',))\n",
    "    m2 = build_feature_cache(tmp, cache_d, featurizer_names=('atom_counts', 'rdkit2d', 'maccs', 'ecfp4'), task_ids=('synthetic_tox',))\n",
    "    print('Run 1 reused_cache flags:', [e['reused_cache'] for e in m1['featurizers']])\n",
    "    print('Run 2 reused_cache flags:', [e['reused_cache'] for e in m2['featurizers']])\n",
    "\n",
    "    aligned_r2d = align_features_to_split(prep_p, split_p, cache_d, 'rdkit2d')\n",
    "    tr_mask = np.asarray(aligned_r2d.partitions) == 'train'\n",
    "    te_mask = np.asarray(aligned_r2d.partitions) == 'test'\n",
    "    imp_strict = SimpleImputer(strategy='median', keep_empty_features=True)\n",
    "    scl_strict = StandardScaler()\n",
    "    X_tr_strict = scl_strict.fit_transform(imp_strict.fit_transform(aligned_r2d.X[tr_mask]))\n",
    "    X_te_strict = scl_strict.transform(imp_strict.transform(aligned_r2d.X[te_mask]))\n",
    "    X_te_leaky = StandardScaler().fit_transform(SimpleImputer(strategy='median', keep_empty_features=True).fit_transform(aligned_r2d.X))[te_mask]\n",
    "    max_scale_leak = float(np.max(np.abs(X_te_strict - X_te_leaky)))\n",
    "    print(f'Fold-strict vs global scaler max |diff| on test rows: {max_scale_leak:.4f}')\n",
    "\n",
    "    summary_rows = []\n",
    "    for mname, fname in [('dummy', 'atom_counts'), ('atom_counts_linear', 'atom_counts'), ('rdkit2d_linear', 'rdkit2d'), ('maccs_linear', 'maccs'), ('ecfp4_linear', 'ecfp4')]:\n",
    "        row, oof_recs = evaluate_split_baseline(\n",
    "            prep_p, split_p, cache_d, model_name=mname, featurizer_name=fname, task_type='binary'\n",
    "        )\n",
    "        summary_rows.append({\n",
    "            'model': mname,\n",
    "            'featurizer': fname,\n",
    "            'train_rows': row.train_rows,\n",
    "            'cal_rows': row.calibration_rows,\n",
    "            'test_rows': row.test_rows,\n",
    "            'oof_auroc_synthetic': round(row.oof_primary, 3) if row.oof_primary is not None else None,\n",
    "        })\n",
    "    print('\\nSYNTHETIC Tier-0 baseline comparison (code-path check only):')\n",
    "    print(pd.DataFrame(summary_rows).to_string(index=False))"
   ]
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "Python 3",
   "language": "python",
   "name": "python3"
  },
  "language_info": {
   "name": "python",
   "version": "3.11.18"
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
cp "$BOOK/reference-implementation/uv.lock" uv.lock
uv sync --extra test --extra notebook --frozen
uv run --extra test --frozen pytest -q
uv run --frozen verdemol-featurize --prepared-dir artifacts/week-02 --cache-dir artifacts/week-04/features_cache
uv run --frozen verdemol-baselines --prepared-dir artifacts/week-02 --splits-dir artifacts/week-03/splits --cache-dir artifacts/week-04/features_cache --sims-parquet artifacts/week-03/held_out_tanimoto_similarities.parquet --output-dir artifacts/week-04
```

At this point the full `pyproject.toml` matches the checked reference, so its generated lock can be used unchanged. If you change the project metadata or dependencies, run `uv lock` instead and record the new versions; do not claim the old reference environment. The full cache and baseline runs can take significant time and disk space. Check the output manifest, alignment, OOF keys and reports as taught above.

Use the [build task](build-task.md) and [validation checklist](validation-checklist.md) for the full input, failure checks, evidence and next-week handoff. A copied file or expected output is not evidence that you ran it. If a command fails, read the error and fix the named issue before continuing.

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · [Contents](../../LEARNING_PATH.md)
