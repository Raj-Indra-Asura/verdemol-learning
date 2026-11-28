# Week 01 worked answers: molecule text and IDs

Try [the six practice questions](../../roadmap/week-01-project-understanding-and-smiles/exercises.md) first.

1. `canonical_smiles` and `inchikey` should match. Canonicalization parses the connections and selects the same repeatable spelling. Keep both rows: they may have different original names, sources, or measurement records.
2. Keep two fragments, set `is_mixture=True`, and retain the whole structure. A dot records disconnected pieces. Removing one may change what the source record means.
3. If parsing fails, RDKit returns no molecule. Passing that missing result to a writing function can crash or hide the parse failure. Check it first:

   ```python
   molecule = Chem.MolFromSmiles(smiles)
   if molecule is None:
       raise ValueError(f"Invalid SMILES: {smiles!r}")
   canonical = Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
   ```

4. A dictionary assignment replaces the old row whenever the key repeats. That can discard another source, name or outcome. Store all positions under each key, then return only keys with multiple positions:

   ```python
   positions = {}
   for index, row in enumerate(rows):
       result = standardize_smiles(row["SMILES"])
       positions.setdefault(result.inchikey, []).append(index)
   duplicates = {key: indexes for key, indexes in positions.items() if len(indexes) > 1}
   ```

5. `CCO` and `OCC` should have the same canonical spelling and key. `CCO.Cl` should report two fragments and a true mixture flag. The original source row remains in the list.
6. `C1CC1` is a closed three-carbon ring and should parse. `C1CC` opens a ring but does not close it, so it should raise `ValueError`. The test must check both paths. A CSV with a bad row must fail before writing an apparently complete output.

For code questions, compare with the runnable [reference implementation](../../reference-implementation/src/verdemol/data/standardize.py). It intentionally does not delete duplicate records or mixture fragments.

**Return to:** [Week 01 practice](../../roadmap/week-01-project-understanding-and-smiles/exercises.md)
