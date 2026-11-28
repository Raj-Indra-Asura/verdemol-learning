# Week 03 practice: splitters & Tanimoto leakage audit

Try each problem before opening the [worked answers](../../solutions/week-03/README.md). Use the [notes](learning-notes.md) if a word or step is unclear.

## A. Think it through

1. Why do we split every benchmark dataset into **three** disjoint molecule groups (`train` folds `0..4`, `calibration`, and `test`) instead of just `train` and `test`? Which future week uses `calibration`, and what happens if a molecule appears in both `train` and `calibration`?
2. On ADORE's official `a-CA2F-same` cross-taxa split, all `972` unique `test` InChIKeys appear in the raw development pool (`train + calibration`), so `0` out of `22,538` held-out `test` rows have max Tanimoto similarity `< 0.60` relative to full dev (and after reserving `128` dev InChIKeys into `calibration`, `train` alone still overlaps `844` `test` InChIKeys with `max_sim = 1.000`). Why does `0` rows in `< 0.60` happen by design against the `a-CA2F-same` dev pool, and why must `verdemol-audit-splits` flag `novel_slice_empty = True` whenever a held-out audit has `0` rows `< 0.60` instead of reporting `100%` or ignoring the empty slice?

## B. Find the bug

3. A script attempts a TDC Bemis–Murcko scaffold split on `herg.parquet` and audits overlap:

   ```python
   # Buggy scaffold split on raw rows
   for i, row in enumerate(rows):
       scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(row["canonical_smiles"]))
       groups[scaf].append(row)
   # Assign 80% of rows to train and 20% to test by row index, ignoring InChIKey conflicts
   train_rows, test_rows = rows[:int(0.8 * len(rows))], rows[int(0.8 * len(rows)):]
   ```

   Identify **three** leakage or grouping bugs (involving acyclic molecules, conflicting duplicates, and row-index slicing) and show how Week 03's `scaffold_murcko_split` fixes each one.

4. Another script implements a Morgan similarity leakage check and Time split:

   ```python
   gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
   max_sim = max(DataStructs.BulkTanimotoSimilarity(test_fp, train_fps))
   # Check only canonical_smiles overlap; skip time split silently if 'year' missing
   if "year" not in rows[0]:
       return random_split(rows)
   ```

   Identify **three** bugs (fingerprint settings vs. Gate 1 spec, exact identity key, and silent fallback when `year` is missing) and explain the right behavior.

## C. Try it on files and tests

5. From the learning repository root, open [`week-03-lab.ipynb`](../../notebooks/week-03-lab.ipynb) and run every cell from a fresh kernel (**Kernel → Restart Kernel and Run All**). Record:
   - Which sample molecules share the benzene (`c1ccccc1`) scaffold vs. `<acyclic>`.
   - The `Tanimoto(karanjin, pongamol)` similarity vs. `Tanimoto(aspirin, imidacloprid)`.
   - What `time_split` and `cross_taxa_split` do when `year` and `tax_group` are missing, and what `audit_partition_pair` reports for the intentional overlap and the `C20`/`C19` close analog pair.
6. In `tests/test_splits.py`, inspect or write two focused `pytest` checks:
   - One proving `time_split` raises `SplitNotPossibleError` when `year` is absent, and preserves `max(train_year) <= min(test_year)` when present.
   - One proving `verdemol-audit-splits --fail-on-leakage` exits with code `1` when a split Parquet table contains even one overlapping `inchikey` between `train` and `test`.
   Run `pytest` and explain why both checks belong in CI before training any Week 04 baseline.

**Side trips:** [CPU lab](../../notebooks/week-03-lab.ipynb) · [Worked answers](../../solutions/week-03/README.md) (after trying). Return here, then continue to the build task.

---

**Previous:** [Learning notes](learning-notes.md) · **Next:** [Build task](build-task.md) · [Contents](../../LEARNING_PATH.md)
