# Week 04 Exercises: Featurizer Registry & Tier-0 Sanity Baselines

Try each problem before looking at the worked answers.

## Part A: explain it

1. Why is a 2,048-bit ECFP4 vector more reproducible than an unordered list of words? What extra information does the cache key need to make the vector reproducible after a software upgrade?
2. Why can two canonical SMILES with the same Standard InChIKey need two different feature rows? What loss could happen if the cache is keyed only by InChIKey?
3. A model trained on folds 1–4 fills missing `rdkit2d` values using the median from **all** split rows. Explain the leakage in one sentence. How should the same value be filled?

## Part B: find the bug

4. This code attaches vectors after changing row order:

   ```python
   split = split.sort_values("inchikey")
   X = features["ecfp4"].to_numpy()
   model.fit(X[train_mask], y)
   ```

   Name at least two identities the code must check before using row `i` with vector `i`. Rewrite the join rule in plain Python or pseudocode.

5. This AUROC code uses the whole table:

   ```python
   y_pred = model.fit(X, y).predict_proba(X)[:, 1]
   score = roc_auc_score(y, y_pred)
   ```

   Explain why the score is too optimistic. Draw the folds 0–4 flow with “fit,” “predict,” and “score” labels.

## Part C: run and test

6. Run the [Week 04 lab](../../notebooks/week-04-lab.ipynb). Record:
   - the matrix shape for `atom_counts` and ECFP4;
   - the number of `NaN` columns for the organotin `rdkit2d` example;
   - the maximum difference between a fold-strict and global scaler;
   - a reminder that the lab targets are synthetic.

7. Add a test that changes an aligned split row's `canonical_smiles` and expects an identity-mismatch error. Then change a cache from ECFP radius 2 to an expected radius-3 spec and expect a stale-cache error. Run only `tests/test_features.py`.

**Side trips:** [Week 04 lab](../../notebooks/week-04-lab.ipynb) · [Worked answers](../../solutions/week-04/README.md) (after trying). Return here, then continue to the build task.

---

**Previous:** [Learning notes](learning-notes.md) · **Next:** [Build task](build-task.md) · [Contents](../../LEARNING_PATH.md)
