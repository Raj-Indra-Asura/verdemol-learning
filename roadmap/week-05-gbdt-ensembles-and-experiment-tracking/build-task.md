# Week 05 build task: GBDT Ensembles & Experiment Tracking

*Specification skeleton. No production solution or completed result is claimed here.*

- **Target:** `src/verdemol/models/gbdt.py`
- **Bring:** 04 features and baseline; 03 training folds.
- **Scope:** Tier 1 CatBoost, LightGBM, XGBoost, RF across 5 fixed seeds (42-46) + local SQLite MLflow logging (W&B optional)
- **Hand on:** Five-seed tree-model runs, saved models, scores and out-of-fold predictions (each training row scored by a model that did not see it). For each model record task, split version/strategy, row ID, fold, seed and prediction with class order or units. Log locally; online tracking is optional.

## Instructions to write
For each step in the separate `verdemol` repo, specify the working folder, input and shape, action, output and failure case. Give the check, expected observation and a link to the part of the notes that teaches it.

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
