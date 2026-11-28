# Week 03 closed-book quiz: Splitters & Tanimoto Leakage Audit Gate

Close the notes first. Pass is **8/10**. Write your score only after checking the key.

## Questions

1. Why do we split labeled datasets into **three** disjoint molecule partitions (`train` folds `0..4`, `calibration`, and `test`) instead of only `train` and `test`?
2. What does a Bemis–Murcko scaffold keep and what does it remove, and what happens if all acyclic molecules (`""`) are merged into a single group?
3. Why must duplicate standardized InChIKeys and label conflicts be grouped or resolved **before** assigning train, calibration, and test partitions?
4. What is Tanimoto similarity between two binary molecular fingerprints, and what exact Morgan fingerprint settings does VerdeMol's Gate 1 audit require?
5. Under Release Gate 1 (`No data leakage`), what defines the **novel held-out slice**, and why must an empty novel slice (`0` rows) never be reported as a perfect score?
6. Explain the difference between ADORE's official `t-F2F` `totallyrandom` split and a molecule-grouped `occurrence` or `scaffold_murcko` split.
7. Explain why ADORE's `a-CA2F-same` cross-taxa split produces `100%` InChIKey overlap (`972 / 972` unique `test` InChIKeys) and `0 / 22,538` `< 0.60` novel rows against its full development pool, while `a-CA2F-diff` separates chemicals across taxa.
8. What should `time_split` or `cross_taxa_split` do when executed on a TDC table such as `DILI` or `AMES` that lacks `year` and `tax_group` columns?
9. When an official publisher split (such as ADORE's `t-F2F occurrence`) fails VerdeMol's standardized InChIKey overlap check, what does Release Gate 1 require?
10. Which Week 02 Parquet table is **not** split into supervised train/calibration/test partitions in Week 03, and why?

## Answer key

1. `train` (`fold 0..4`) fits and compares models in Weeks 04–08; `calibration` remains completely unseen during training so Week 09 can fit conformal intervals without bias; `test` stays untouched for final evaluation. See [The question and the words you need](learning-notes.md#the-question-and-the-words-you-need).
2. A Bemis–Murcko scaffold keeps ring systems and inter-ring linkers while stripping side chains. Acyclic molecules return `""`; merging all `""` rows into one bucket could put a huge chunk of unrelated molecules into a single partition, so each acyclic InChIKey gets its own `acyclic:<inchikey>` group. See [2. Build Bemis–Murcko scaffold and MaxMin splits](learning-notes.md#2-build-bemismurcko-scaffold-and-maxmin-splits).
3. Otherwise one copy of a molecule can land in `train` while its duplicate or conflicting copy lands in `test`, causing direct memorization leakage and inflated scores. See [1. Group duplicates and resolve label conflicts before splitting](learning-notes.md#1-group-duplicates-and-resolve-label-conflicts-before-splitting).
4. Tanimoto similarity is $|A \cap B| / |A \cup B|$ in $[0, 1]$ between two bit vectors. VerdeMol Gate 1 specifies **Morgan fingerprints with radius `3` and `2048` bits**. See [The question and the words you need](learning-notes.md#the-question-and-the-words-you-need) and [4. Run the Tanimoto Leakage Audit Gate (verdemol-audit-splits)](learning-notes.md#4-run-the-tanimoto-leakage-audit-gate-verdemol-audit-splits).
5. The novel held-out slice consists of held-out rows whose maximum Tanimoto similarity to training is strictly **`< 0.60`**. An empty slice (`0` rows) tests no unfamiliar chemistry at all and must trigger a warning (`novel_slice_empty = True`), not a pass. See [4. Run the Tanimoto Leakage Audit Gate (verdemol-audit-splits)](learning-notes.md#4-run-the-tanimoto-leakage-audit-gate-verdemol-audit-splits).
6. `totallyrandom` splits individual fish assay rows randomly, placing the same chemical tested across assays on both sides (`800` overlapping InChIKeys); molecule-grouped `occurrence` and `scaffold_murcko` keep all rows of each standardized InChIKey (or scaffold) in one partition (`0` overlap). See [3. Build Time, Occurrence, and Cross-Taxa (AC2F) splits — and fail when fields are missing](learning-notes.md#3-build-time-occurrence-and-cross-taxa-ac2f-splits--and-fail-when-fields-are-missing).
7. `a-CA2F-same` intentionally evaluates cross-taxa transfer on the *same* set of chemicals tested in both crustaceans/algae and fish (`972` of `972` unique `test` InChIKeys present in dev, `0` novel rows `< 0.60` vs. dev; after reserving `128` dev InChIKeys into `calibration`, `train_vs_test` still shows `844` overlapping InChIKeys and `calibration_vs_test` shows `128`), whereas `a-CA2F-diff` evaluates on chemicals tested in fish that were held out from crustacean/algae training. See [3. Build Time, Occurrence, and Cross-Taxa (AC2F) splits — and fail when fields are missing](learning-notes.md#3-build-time-occurrence-and-cross-taxa-ac2f-splits--and-fail-when-fields-are-missing).
8. Raise `SplitNotPossibleError` explaining which required column (`year` or `tax_group`) is missing rather than silently falling back to a random split. See [3. Build Time, Occurrence, and Cross-Taxa (AC2F) splits — and fail when fields are missing](learning-notes.md#3-build-time-occurrence-and-cross-taxa-ac2f-splits--and-fail-when-fields-are-missing).
9. Keep the official source split unchanged and report its audit failure openly, then create and audit a separate corrected molecule-grouped split (`corrected_tf2f_occurrence`, `cross_taxa_ac2f_diff`). See [5. Build, verify, and audit all benchmark split tables](learning-notes.md#5-build-verify-and-audit-all-benchmark-split-tables).
10. `lotus_plantae.parquet`, because it is an unlabeled natural-product screening catalog with no measured toxicity or ADMET target; it is reserved for Week 10 OOD flagging and Week 13 botanical screening. See [5. Build, verify, and audit all benchmark split tables](learning-notes.md#5-build-verify-and-audit-all-benchmark-split-tables).

---

**Previous:** [Checklist](validation-checklist.md) · **Next:** [Reflection](reflection.md) · [Contents](../../LEARNING_PATH.md)
