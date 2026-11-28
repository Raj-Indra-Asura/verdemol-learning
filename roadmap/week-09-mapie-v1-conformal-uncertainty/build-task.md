# Week 09 build task: MAPIE v1 Conformal Uncertainty Quantification

*Specification skeleton. No production solution or completed result is claimed here.*

- **Target:** `src/verdemol/uncertainty/conformal.py`
- **Bring:** 08 frozen predictors, 03 unused calibration set.
- **Scope:** Conformal prediction theory + MAPIE v1 (SplitConformalClassifier, ConformalizedQuantileRegressor) targeting 90% +/- 3% coverage
- **Hand on:** Reloadable uncertainty wrapper, settings and calibration IDs. Fit on calibration rows only; specify the separate evaluation rows, task type and when the coverage assumptions do not hold. Report measured coverage and set size/interval width, not just the 90% target.

## Instructions to write
For each step in the separate `verdemol` repo, specify the working folder, input and shape, action, output and failure case. Give the check, expected observation and a link to the part of the notes that teaches it.

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
