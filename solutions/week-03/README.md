# Week 03 worked answers: splitters & Tanimoto leakage audit

Try [the six practice questions](../../roadmap/week-03-splitters-and-tanimoto-leakage-audit/exercises.md) first.

1. **Three disjoint partitions (`train`, `calibration`, `test`):**
   - `train` (`fold 0..4`) is used in Weeks 04–08 to fit baselines, GBDTs, graph networks, and out-of-fold stackers.
   - `calibration` is held completely out of model fitting and stacking so Week 09's conformal predictors (`MAPIE v1`) can calibrate coverage intervals/sets on exchangeable unseen molecules.
   - `test` stays untouched for final evaluation. If a molecule appears in both `train` and `calibration`, conformal calibration residuals will look artificially tiny and produce overconfident intervals that under-cover on new compounds.

2. **Empty novel slice (`< 0.60`) and `a-CA2F-same`:**
   - By design, ADORE's `a-CA2F-same` tests cross-taxa prediction on the **exact same `972` unique chemicals** in fish (`22,538` rows) that appeared in the raw crustacean/algae development pool (`6,374` rows; `0 / 22,538` test rows have max similarity `< 0.60` against dev). Once `official_split` reserves `128` dev InChIKeys (`874` rows) into `calibration`, `train_vs_test` still shows `844` shared InChIKeys (`2,412 / 22,538` below `0.60` relative to `train` alone) while `calibration_vs_test` shares the remaining `128` InChIKeys.
   - Whenever an audit comparison yields `0` novel rows (`< 0.60`)—as on full dev-vs-test `a-CA2F-same` or the CPU lab's `C20`/`C19` close-analog check—flagging `novel_slice_empty = True` prevents averaging over `0` rows or mistaking an empty subset for a passing novelty score, while reminding readers that `a-CA2F-same` measures cross-species extrapolation on known molecules rather than novel-scaffold generalization (`a-CA2F-diff`).

3. **Three bugs in the `hERG` scaffold split snippet:**
   - **Acyclic `""` collapse:** `MurckoScaffoldSmiles` returns `""` for all acyclic molecules; grouping directly by `scaf` merges every acyclic compound into one bucket instead of using `f"acyclic:{inchikey}"`.
   - **Ignored `has_label_conflict` and agreed duplicates:** `herg` contains 33 duplicate standardized InChIKey groups including 8 label conflicts; splitting raw rows lets identical molecules leak across train and test. Group by `inchikey` and move conflicting groups to `excluded_conflict` (`fold = -1`) first.
   - **Row-index slicing breaks scaffolds & lacks `calibration`/folds:** `rows[:0.8*N]` splits rows independently of `groups[scaf]`, cutting across scaffolds and reserving neither 5 CV folds nor a `calibration` partition.

4. **Three bugs in the audit & Time split snippet:**
   - **Wrong Morgan fingerprint parameters:** Gate 1 specifies **radius `3` and `2048` bits** (`GetMorganGenerator(radius=3, fpSize=2048)`), not radius `2` / `1024` bits.
   - **Checking `canonical_smiles` instead of `inchikey` and skipping empty-slice/fold checks:** Two representations or tautomers/salts may differ in SMILES punctuation or missing fold checks; Gate 1 requires zero exact `inchikey` overlap across `train`, `calibration`, `test`, and CV folds, plus reporting `< 0.60` novel slice size.
   - **Silent fallback when `year` is missing:** Returning `random_split(rows)` hides the fact that a temporal split cannot be computed without timestamps. Week 03's `time_split` raises `SplitNotPossibleError` explaining why the split is impossible with available fields.

5. **Expected CPU lab observations (`notebooks/week-03-lab.ipynb`):**
   - `aspirin`, `ibuprofen`, `acetaminophen`, and `thymol` share scaffold `c1ccccc1`; `metformin_hcl_salt` is `<acyclic>`.
   - `Tanimoto(karanjin, pongamol)` (`0.282` under Morgan r=3, 2048 bits) is higher than `Tanimoto(aspirin, imidacloprid)` (`0.051`).
   - Both `time_split` and `cross_taxa_split` raise `SplitNotPossibleError` on the synthetic table lacking `year` and `tax_group`.
   - `audit_partition_pair` sets `gate_passed=False` on the intentional overlap and sets `novel_slice_empty=True` on the `C20`/`C19` close-analog check.

6. **CI-ready tests (`tests/test_splits.py`):**
   - Compare with `test_time_split_respects_chronology_and_fails_without_year` and `test_build_all_splits_and_cli_audit_roundtrip` in [split tests](../../reference-implementation/tests/test_splits.py).
   - Verifying `SplitNotPossibleError` stops silent fallbacks, and `--fail-on-leakage` returning exit code `1` ensures CI rejects leaky splits before Week 04 features or models ever run.

**Return to:** [Week 03 practice](../../roadmap/week-03-splitters-and-tanimoto-leakage-audit/exercises.md)
