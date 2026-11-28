# Week 08 build task: Hybrid OOF Stacking & Statistical Significance

*Specification skeleton. No production solution or completed result is claimed here.*

- **Target:** `src/verdemol/eval/stats.py`
- **Bring:** 05 and 07 prediction rows and models; 03 partitions.
- **Scope:** Leak-free out-of-fold meta-stacker + 10,000-iter Paired Bootstrap 95% CIs & Holm-Bonferroni CLDs (H2)
- **Hand on:** Align by task, split, row ID, fold and seed, with separate columns for each model's predictions. Reject missing/duplicate rows; check training exclusions. Save a reloadable single model and stack, feature order, and a paired comparison with uncertainty and multiple-test correction (H2). No fitting or model choice on final test rows. Milestone `v0.2.0`.

## Instructions to write
For each step in the separate `verdemol` repo, specify the working folder, input and shape, action, output and failure case. Give the check, expected observation and a link to the part of the notes that teaches it.

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
