# Week 01 build task: make molecule names repeatable

The author has implemented this task in the book's [reference project](../../reference-implementation/README.md). The learner follows these same steps in their own `verdemol` project. This page is the build instruction, not the solution code.

- **Working folder:** `verdemol/` (learner's separate repository); reference check: `reference-implementation/`.
- **Input:** a CSV with a `SMILES` column. Start with the ten-row practice sample; verify the full ApisTox source only in an allowed local, non-commercial environment.
- **Hand on:** one output row per input row with original columns, canonical isomeric SMILES, InChIKey, fragment count, mixture flag and charge before/after. The function returns trimmed input; the CSV keeps its original input column unchanged. Follow the [practice-copy walkthrough](learning-notes.md#run-the-ten-row-table-through-the-same-command-as-the-full-data) before testing the full source.

## 1. Set up a small Python project

From the project folder, create a Python 3.11 project with `uv`, RDKit as a runtime dependency, and `pytest` as a test extra. Keep `pyproject.toml`, `uv.lock`, and the `.python-version` file together. Add a CI workflow at the repository-level `.github/workflows/` that installs from the frozen lock and runs the tests.

**Check:** `uv sync --extra test --frozen`, `uv run pytest`, and the same commands in CI. A clean checkout must work without relying on packages installed globally.

## 2. Define one small return type

In `src/verdemol/data/standardize.py`, implement a typed function:

```python
def standardize_smiles(smiles: str) -> StandardizedMolecule: ...
```

The result contains the trimmed original string, canonical isomeric SMILES, InChIKey, fragment count, mixture flag, formal charge before, and formal charge after. Document every field. Keep stereochemistry and isotopes. Use RDKit to parse, neutralize only what its `Uncharger` can, and compute the final SMILES/key.

## 3. Handle errors and fragments explicitly

- Blank or invalid input raises a useful `ValueError`.
- Non-text input raises `TypeError`; do not turn it into a plausible string.
- Count disconnected fragments before changing charge. More than one fragment sets `is_mixture=True`.
- Retain every fragment. Do not select a “main” fragment or remove a salt.
- If RDKit cannot produce an InChIKey, report failure.

## 4. Report duplicates without losing evidence

Implement `find_duplicate_groups(molecules)` returning each repeated InChIKey and all zero-based input positions. Do not create a dictionary that overwrites source rows. Do not decide how measurements from duplicate records should be combined; that needs later dataset context.

## 5. Add an all-or-nothing CSV command

The `verdemol-standardize` command reads `--input` and writes `--output`. Require the exact `SMILES` heading. Keep original columns and add the result fields. If any row is invalid, report its source line and write no partial output. Write to a temporary file and replace the destination only after all rows pass. Print the input row count and duplicate-group count.

## 6. Test before using real source data

Add at least 15 focused edge-case tests. Include blank/invalid/non-text input, two spellings of ethanol, a disconnected mixture, a charged example, stereochemistry, an isotope, duplicate reporting, CSV columns, a bad CSV row, and no partial output. Then run the CPU notebook.

The implementation mechanics, including the dataclass, argparse command, duplicate position map, and temporary CSV write, are taught in [Follow one input from start to finish](learning-notes.md#follow-one-input-from-start-to-finish) and [Run the ten-row table](learning-notes.md#run-the-ten-row-table-through-the-same-command-as-the-full-data).

For the full local integration check, restore data from the learning repository according to [its data register](../../datasets/README.md). From the repository root:

```sh
uv run --project reference-implementation --extra test --frozen verdemol-standardize \
  --input datasets/raw/apistox/dataset_final.csv \
  --output reference-implementation/artifacts/week-01/apistox-standardized.csv
```

Record the RDKit version, file checksum, row count, duplicate count, invalid rows and command output in the checklist. The generated file stays out of Git. Do not upload ApisTox inputs or output; this is a non-commercial local check. Stop if a row is invalid: inspect it and teach a repair decision before claiming the complete source passed.

**Wait for later weeks:** fetching or labeling data, choosing which fragment to keep, deduplicating the benchmark, creating train/test splits, and training a model.

---

**Previous:** [Practice](exercises.md) · **Next:** [Checklist](validation-checklist.md) · [Contents](../../LEARNING_PATH.md)
