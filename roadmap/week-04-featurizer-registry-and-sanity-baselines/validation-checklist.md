# Week 04 checklist

Keep learner boxes blank until you finish the work in your own `verdemol`. The author records separate reference-build evidence.

**Connects from:** [Week 03 checklist](../week-03-splitters-and-tanimoto-leakage-audit/validation-checklist.md) (`row_id`, split, fold, molecule identity and audit) · **Hands on to:** [Week 05 build task](../week-05-gbdt-ensembles-and-experiment-tracking/build-task.md) (registry, caches, aligned rows and baseline OOF predictions).

## Learner checks

- [ ] **Registry:** the six required names have stable widths, types and parameters. A changed setting changes the cache key; unknown or stale entries fail.
- [ ] **Features:** `compute_features` rejects blank, empty and invalid SMILES, preserves every disconnected fragment, and produces the expected matrix shape. Organotin `rdkit2d` `NaN` values remain visible until fold-local imputation.
- [ ] **Cache:** Parquet rows are unique and sorted by `canonical_smiles`; each row has one cache key and fixed-width vector. The manifest records checksums, versions, graph and InChIKey counts, task row counts and `NaN` rows.
- [ ] **Alignment:** each split `row_id` appears once, and its InChIKey plus canonical SMILES match the prepared table. Feature order follows split order. Mismatches and stale cache keys stop the run.
- [ ] **Baseline protocol:** imputers/scalers fit only in the current fold's training rows. OOF predictions cover every active train row exactly once. The `calibration` rows remain unused; test is scored by one train-only model.
- [ ] **Results:** classification saves AUROC and average precision; regression saves MAE, Spearman and RMSE. Undefined slices have no invented number and explain why. Official leaky and corrected clean split results stay separate.
- [ ] **Replay:** run the CPU notebook from a fresh kernel, focused tests, cache reuse, one baseline, and repository validation. Record versions, command, elapsed time, peak RAM and the observed result.
- [ ] **Release boundary:** verify [sharing rules](../../LICENSE_FIREWALL.md), keep generated caches/artifacts out of Git, and tag learner `v0.1.0` only after those checks.

## Author's reference evidence

- **2026-11-29, staged lesson-code check:** Applied the Week 04 files to the temporary Week 03 project, checked and installed the reference lock and test extra: **58 cumulative tests passed**. This checks the documented reconstruction, not a new full-data replay or human beginner review.
- [x] Implemented the feature registry, Parquet cache, split alignment, Tier-0 baselines, OOF output, CLI entry points, seven focused tests and CPU notebook.
- [x] Locked environment: `uv lock --project reference-implementation --check --offline` resolved 138 packages, including RDKit 2025.03.6 and scikit-fingerprints 1.18.0. `uv sync --project reference-implementation --extra test --frozen` completed, and the full repository suite reported **58 passed**.
- [x] Focused implementation checks cover cache reuse/staleness, all six feature shapes, `NaN` imputation, task/identity mismatch, duplicate prepared IDs, tautomer graph separation, baseline output and fold-local scaling.
- [x] CPU notebook: fresh-kernel execution passed in **10.13 s** with **461,216 KiB (~450.4 MiB)** peak process-tree RSS. It found shapes `(10, 18)` and `(10, 2048)` for atom counts and ECFP4, four organotin `rdkit2d` `NaN` columns, 12 differing bits for the paired tautomer, and a `11.5293` strict-vs-global test-scaler difference.
- [x] Full feature replay: six registered featurizers reused verified caches for **26,015 unique canonical graphs** (**25,891 InChIKeys**); `rdkit2d` records **113 NaN rows**. Every cache has a package/settings cache key and SHA-256 in `feature_registry_manifest.json`.
- [x] Full baseline replay: `verdemol-baselines` completed **70 runs across 14 task/split pairs** and wrote **427,095 OOF predictions**. The audit found `427,095` unique keys, zero duplicate row/model/feature keys, every partition value `train`, and 70 metric rows. The Week 03 calibration rows were not used.
- [x] Fresh Week 01–04 connected replay: Week 04 rebuilt all six caches from the new RDKit 2025.03.6 Week 02 preparation and fresh Week 03 splits. It reproduced **26,015 graphs / 25,891 InChIKeys**, `rdkit2d` **113 NaN rows**, **70 runs**, **427,095 OOF keys with zero duplicates**, and OOF SHA-256 `6a6d5ebaef16f2c5aed66fd32005c4e27f48f46947c3094d64ea8d779b575dec`. The Week 04 notebook also passed from a fresh kernel. Status: `passed`.
- [x] Repository validation passed: 1,091 relative links, zero errors; `git diff --check`, lock consistency and local-only artifact ignore checks passed. Generated Week 04 files remain outside Git.
- [ ] Human review of the lesson and reference evidence: pending.

Continue to the quiz. The journal and progress tracker come after it.

---

**Previous:** [Build task](build-task.md) · **Next:** [Quiz](quiz.md) · [Contents](../../LEARNING_PATH.md)
