# Week 01 practice: molecule text and IDs

Try each question before opening the [worked answers](../../solutions/week-01/README.md). Use the [notes](learning-notes.md) if a word or step is unclear.

## A. Think it through

1. The input file contains `CCO` and `OCC`. What two output fields should match, and why should both original rows remain in the output?
2. The input `CCO.Cl` has two pieces separated by a dot. What should the program report? Why would deleting one piece without a rule be risky?

## B. Find the bug

3. This code turns a failed parse into a blank molecule and then continues. Explain what is unsafe. Rewrite it so invalid text is reported clearly.

   ```python
   molecule = Chem.MolFromSmiles(smiles)
   canonical = Chem.MolToSmiles(molecule)
   ```

4. This code silently drops rows that happen to have an old InChIKey:

   ```python
   by_key = {}
   for row in rows:
       result = standardize_smiles(row["SMILES"])
       by_key[result.inchikey] = row
   ```

   Name two different source rows that could be lost. Change the data shape so duplicates are **reported** rather than erased.

## C. Try it on files and tests

5. From the repository root, open `notebooks/week-01-lab.ipynb` and run every cell in order. Record the canonical SMILES, fragment count and key for `CCO`, `OCC` and `CCO.Cl`. Which rows share a key? Which one is marked as a mixture?
6. Add a test for a string that has a valid ring and one for an unfinished ring. Run `uv run --project reference-implementation pytest`. Explain how the results differ and why invalid input must not create output.

**Side trips:** [CPU lab](../../notebooks/week-01-lab.ipynb) · [Worked answers](../../solutions/week-01/README.md) (after trying). Return here, then continue to the build task.

---

**Previous:** [Learning notes](learning-notes.md) · **Next:** [Build task](build-task.md) · [Contents](../../LEARNING_PATH.md)
