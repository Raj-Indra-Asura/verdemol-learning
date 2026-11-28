# Week 10 build task: Applicability Domain & OOD Abstention Gate

*Specification skeleton. No production solution or completed result is claimed here.*

- **Target:** `src/verdemol/uncertainty/ad.py`
- **Bring:** 09 wrapper and 04 training features.
- **Scope:** scikit-fingerprints AD checks (kNN/centroid Tanimoto distance), PAINS/Lipinski filters, explicit LOW_CONFIDENCE_OOD gate (H3)
- **Hand on:** A rule fixed on development data for saying “not enough similar examples.” Return the flag with the prediction; show an in-range and an unfamiliar example and report coverage by group (H3). Do not tune against the final test or claim coverage on unlabelled molecules.

## Instructions to write
Keep the preregistered H3 check fixed: maximum similarity to training **< 0.35** defines the unfamiliar LOTUS group for Week 13. Do not substitute Week 03's `< 0.60` benchmark subset or tune this criterion on the screening results. See the [uncertainty release gate](../../release-records/README.md#six-checks-for-v100).

For each step in the separate `verdemol` repo, specify the working folder, input and shape, action, output and failure case. Give the check, expected observation and a link to the part of the notes that teaches it.

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
