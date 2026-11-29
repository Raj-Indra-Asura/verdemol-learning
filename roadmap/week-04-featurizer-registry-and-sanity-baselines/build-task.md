# Week 04 build task: Featurizer Registry & Tier-0 Sanity Baselines

- **Target:** `src/verdemol/features/`
- **Bring:** 03 split/fold IDs and 02 molecules.
- **Scope:** registered composition, descriptor and fingerprint features with a Parquet cache plus simple linear baselines.
- **Hand on:** Cached numeric features keyed by molecule and settings, a feature registry, and a simple baseline table by task and split. Check row alignment and reproduce a baseline before tagging `v0.1.0`.

Do this in your separate `verdemol` repository. The checked book example is in `reference-implementation/`; the notes show the complete code so you can follow it and compare outcomes. Understand and check the code in your own project.

## 1. Add and lock the tools

In the project root, declare Python 3.11, pandas, PyArrow, scikit-learn, scikit-fingerprints and a compatible RDKit version in `pyproject.toml`. Add pytest and Jupyter as optional extras. Run `uv lock` and `uv sync --extra test --extra notebook --frozen`.

The version constraint must respect the installed scikit-fingerprints release. The checked reference records `scikit-fingerprints 1.18.0` with `RDKit 2025.03.6`. If another compatible version is used, regenerate the cache key instead of pretending the old vectors are valid. See [The words used this week](learning-notes.md#1-the-words-used-this-week).

## 2. Define the registry

Create:

```text
src/verdemol/features/
  __init__.py
  registry.py
  baselines.py
tests/test_features.py
```

Give each feature specification a stable name, family, width, dtype, parameter map, ordered feature names, description and cache-key method. Register `atom_counts`, `rdkit2d`, `maccs`, `ecfp4`, `avalon`, and `atompairs`.

**Check:** changing ECFP radius or Avalon width changes the cache key. An unknown feature raises `KeyError`. `atom_counts` rejects unused parameter overrides.

## 3. Compute features safely

Implement `compute_features(smiles, featurizer_name)`. Reject an empty list, blank text and invalid SMILES; stop without returning a matrix. Return a matrix, feature names, dtype and cache key together. See [Follow one molecule](learning-notes.md#2-follow-one-molecule).

Atom counts contain 18 columns: heavy atoms, common element counts, H count, ring counts, fragments, net charge and absolute charge. Other widths come from the registered transformer. Preserve `NaN` values from `rdkit2d`; reject an unexpected matrix shape.

**Tests:** run one ordinary molecule, a mixture, invalid text, an organotin `rdkit2d` `NaN`, and all six registered widths.

## 4. Build a molecule-keyed Parquet cache

Read prepared tables from Week 02, collect unique `canonical_smiles`, sort them once, and cache every registered matrix. The Parquet table has exactly `canonical_smiles`, `cache_key`, and fixed-width `features`.

Key the cache by canonical graph plus feature settings and library versions. Do not key it only by `inchikey`: tautomers may share a Standard InChIKey but need different graph vectors. Write a manifest with checksums, row counts, types, versions and `NaN` row counts.

**Failure cases:** reject stale cache keys, duplicate canonical SMILES, mixed cache keys, wrong column names and wrong feature width. A second unchanged run must reuse the cache. See [Why molecule identity needs care](learning-notes.md#3-why-molecule-identity-needs-care) and [Build the cache](learning-notes.md#4-build-the-cache).

## 5. Align each split without guessing

Implement `align_features_to_split(prepared, split, cache_dir, featurizer)`.

For each split row, find the prepared row by exact `row_id`. Check `inchikey` and `canonical_smiles`. Keep the split order, partition and fold. Find the vector by canonical SMILES. Excluded rows are omitted by default, not silently deleted from the split source.

**Failure cases:** duplicate `row_id`, missing prepared row, identity mismatch and missing cache vector must all raise a clear error. Add a test that changes an identity field and confirms no matrix is returned.

## 6. Build fold-strict preprocessing and baselines

For binary tasks, use `DummyClassifier(most_frequent)` plus logistic regression on atom counts, `rdkit2d`, MACCS and ECFP4. For regression tasks, use `DummyRegressor(median)` plus Ridge.

Put median imputation, scaling and the model in a pipeline. Fit it only on training folds for each OOF prediction, then transform that fold's validation rows. Leave `calibration` untouched. Fit one final train-only model for the test result. Do not search parameters on test rows.

Report classification AUROC and average precision; report regression MAE, Spearman and RMSE. If a metric is undefined, store no value and a plain-language note.

**Leakage test:** prove a global scaler gives different test values from a train-only scaler. See [Keep preprocessing inside each fold](learning-notes.md#6-keep-preprocessing-inside-each-fold).

## 7. Save evidence for Week 05

Run the feature CLI, then the baseline CLI from the lesson. Save:

- `feature_registry_manifest.json`;
- one verified cache Parquet per registered feature;
- `baseline_metrics.csv` and `.json`;
- `baseline_oof_predictions.parquet`;
- `baseline_report.md`.

The OOF table must contain `row_id`, task, split, model, feature name, fold, target and prediction. Reconcile every train row. Keep official leaky, corrected clean, and `<0.60` novelty results named separately.

Run the CPU notebook and the focused tests:

```sh
cd /path/to/verdemol
uv run --extra test --frozen pytest -q tests/test_features.py
```

Record versions, command, elapsed time, peak RAM, row counts, checksums and observed errors. Tagging `v0.1.0` belongs only after the learner verifies these checks; the book's local reference run does not tag the learner's project.

## Wait for later weeks

Do not compare tuned tree ensembles, train graph networks, stack models, calibrate uncertainty, or select a final model yet. Week 05 needs the frozen OOF rows and simple score as its starting point.

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
