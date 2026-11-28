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

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · [Contents](../../LEARNING_PATH.md)
