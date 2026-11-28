# Week 04 closed-book quiz: Featurizer Registry & Tier-0 Sanity Baselines

Close the notes. Pass: **8/10**. Record the actual score after checking.

## Questions

1. What is a feature, and what is a feature matrix?
2. How is Week 04 ECFP4 different from the Morgan fingerprint in Week 03's leakage audit?
3. Why is the cache keyed by canonical SMILES rather than only Standard InChIKey?
4. Name four facts a cache manifest must record.
5. Why must a stale cache key fail instead of warning and continuing?
6. How do `row_id`, `inchikey`, and `canonical_smiles` work together during alignment?
7. Which rows may fit a missing-value median and scaler for OOF fold 0?
8. Which Week 03 partition stays unused by Week 04 baselines?
9. What does a `0.5` dummy-classifier AUROC tell you, and what second classification metric helps with class imbalance?
10. Why is a synthetic lab score not a scientific ApisTox score?

## Answer key

1. A feature is one numeric property; a matrix is rows of molecule vectors and one fixed column order. [The words](learning-notes.md#1-the-words-used-this-week)
2. ECFP4 uses radius 2; the Week 03 audit uses Morgan radius 3, 2,048 bits, for leakage not model input. [Words](learning-notes.md#1-the-words-used-this-week)
3. Tautomers can share a Standard InChIKey but have different graphs and vectors. [Identity](learning-notes.md#3-why-molecule-identity-needs-care)
4. For example: schema/version, feature settings, package versions, width/type, row count, checksum, and `NaN` rows. [Cache](learning-notes.md#4-build-the-cache)
5. A changed setting can invalidate every vector while keeping the file path; silently reusing it corrupts the model input. [Cache](learning-notes.md#4-build-the-cache)
6. `row_id` finds the same record, while the SMILES and InChIKey checks guard against attaching a different molecule. [Join](learning-notes.md#5-join-features-to-the-split)
7. Only train folds 1–4. Fold 0 is validation and must not affect fitting. [Preprocessing](learning-notes.md#6-keep-preprocessing-inside-each-fold)
8. The `calibration` partition stays for Week 09. [Baselines](learning-notes.md#7-choose-a-baseline-and-a-metric)
9. It means the predictions have no useful class ranking in that evaluation, and average precision is useful when positives are uncommon. [Metric](learning-notes.md#7-choose-a-baseline-and-a-metric)
10. Synthetic labels were made only to exercise code, not measured from a scientific source. [Lab](learning-notes.md#9-run-the-cpu-lab-and-focused-checks)

---

**Previous:** [Checklist](validation-checklist.md) · **Next:** [Reflection](reflection.md) · [Contents](../../LEARNING_PATH.md)
