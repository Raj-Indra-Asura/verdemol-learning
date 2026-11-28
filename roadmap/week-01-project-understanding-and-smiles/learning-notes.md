# Week 01 learning notes: from molecule text to a repeatable ID

This lesson is for a first-time reader. We will make one small tool in the book's reference project. Later, you can make your own version in your separate `verdemol` project.

## What you need before you begin

You need a computer, an internet connection for the one-time setup, and this learning repository open in a terminal. You do **not** need a GPU, a Kaggle account or measured lab data this week.

A **folder** holds files. The **repository root** is the main folder for this project: it contains `README.md`, `datasets/`, and `reference-implementation/`. A **terminal** is a place to type a command. A command starts a program and gives it an instruction. In VS Code, choose **Terminal → New Terminal**. The prompt shows the folder where the command will run.

Type:

```sh
pwd
ls
```

`pwd` means “print working directory”; it shows where you are. `ls` lists the files and folders there. Check that you see `datasets` and `reference-implementation`. If not, use VS Code's **File → Open Folder** to open the main `verdemol-learning` folder, then open a new terminal.

This book contains both the lesson and the author's checked example. `reference-implementation/` is the project folder for that example. Your future, independent product belongs in a different folder or repository called `verdemol`; do not accidentally create it here.

## Set up the small reference project

**Python** runs the code in this lesson. The project is set for Python 3.11. `uv` installs the right Python version, keeps project packages together and records exact package versions in a lockfile.

Install `uv`. On macOS, Linux, Codespaces and WSL, the official shell installer is:

```sh
curl -LsSf https://astral.sh/uv/install.sh | sh
uv --version
```

If PowerShell is used on Windows, follow `uv`'s official Windows command from the [installation page](https://docs.astral.sh/uv/getting-started/installation/). Close and reopen the terminal if `uv` is not found. Then run these commands from the repository root:

```sh
uv python install 3.11
uv sync --project reference-implementation --extra test --extra notebook --frozen
uv run --project reference-implementation python --version
```

The last line should say `Python 3.11...`. `uv sync` creates `reference-implementation/.venv/` (a private place for packages) and, because `--frozen` is present, reads the checked `reference-implementation/uv.lock`; it does not update that file. `pyproject.toml` says which packages the project needs; `uv.lock` records their exact versions. Keep both. In your own project, run `uv lock` once after changing `pyproject.toml`, then use `uv sync --frozen`. If a command fails, read its last error first. Check internet access, the printed folder, `uv --version`, and the selected Python. Do not solve an install problem by adding a second copy of this project inside the book.

The Week 01 code uses [RDKit](https://www.rdkit.org/docs/GettingStartedInPython.html), a toolkit that reads and works with molecules. `pytest` runs our checks. Jupyter opens the practice notebook. The extra groups named `test` and `notebook` install those tools only when asked. No model or GPU package is required.

In `pyproject.toml`, a beginner can recognize these parts:

```toml
[project]
name = "verdemol"
requires-python = ">=3.11,<3.13"
dependencies = ["rdkit<=2025.3.6"]

[project.optional-dependencies]
test = ["pytest>=8.3,<9"]

[project.scripts]
verdemol-standardize = "verdemol.data.standardize:main"
```

`name` labels the package. `requires-python` rejects unsupported Python. `dependencies` are needed for normal code; the `test` extra is needed only for checks. The script line says that typing `verdemol-standardize` must call the function named `main` in `verdemol/data/standardize.py`. Use the exact constraints from the checked project rather than copying a newer version blindly.

## A molecule can be written as text

A molecule is made of **atoms** held together by **bonds**. Carbon is often written `C`, oxygen `O`, and nitrogen `N`. A **SMILES** string is a short way to write the atoms and bonds in a molecule. For example, `CCO` and `OCC` both describe ethanol: two carbons and an oxygen connected in a line. The first and last atoms are written in a different order, but the connections are the same.

A **CSV** file is a table saved as text. Open `datasets/mini_samples/sample_molecules.csv` in VS Code. The first line reads `name,domain,smiles,note`. A row is one record; a column is one kind of information. Find `aspirin` in the first column. Read across: `domain` gives its example category, `smiles` gives the structure, and `note` gives context. Ethanol is a separate example we type ourselves. This table has **no measured outcome**: there is nothing to compare a prediction against.

Different text can describe the same connected molecule. That matters when we compare records: without a consistent description and ID, we might count the same molecule twice. We use a program to parse the text and then apply one clear rule.

## What “standardize” means here

**Parsing** means checking whether text follows the molecule-writing rules and turning it into a molecule object the computer can inspect. RDKit returns no molecule for invalid text, for example an unfinished ring such as `C1CC`. Our tool reports this as an error. It must not pretend the input is valid or quietly drop the row.

**Canonical SMILES** is RDKit's chosen, repeatable spelling for a parsed molecule under its settings. We keep the original string next to it so the transformation can be checked. Canonicalization does not mean that all chemically similar substances have been made identical.

An **atom charge** records an electrical charge on an atom. Some charged atoms can be made neutral by adding or moving a hydrogen. RDKit's `Uncharger` applies this limited, documented rule. We record the total formal charge before and after it. Not every charge can or should be removed. This is not a full chemistry judgement.

A dot in SMILES separates **fragments**: disconnected pieces written in one string. `CCO.Cl` contains ethanol and a separate chlorine atom. It might describe a mixture or salt. The Week 01 rule is to **count and flag** multiple fragments, not delete any. A future step may decide how a specific dataset should handle salts, but this week's tool must not guess.

An **InChIKey** is a short, standard identifier calculated from a molecule. We use RDKit to create one from the cleaned molecule. It lets us find rows with the same key. The key is stable for our stated parsing and uncharging rule; it does not mean that every tautomer, salt choice, assay or biological effect is identical.

The code records stereochemistry (the 3D arrangement indicated in a string) and isotopes (atoms with different neutron counts). Do not remove information just to make two keys match. For every transformation, retain the input and make the rule visible.

## Follow one input from start to finish

Run this from the repository root after setting up:

```sh
uv run --project reference-implementation python -c "from verdemol.data.standardize import standardize_smiles; print(standardize_smiles('OCC'))"
```

You should see a Python record containing the original text `OCC`, a canonical SMILES for ethanol (normally `CCO`), a 27-character InChIKey, one fragment, `is_mixture=False`, and the charges before and after. The exact ID is calculated by RDKit, not typed by hand.

The work is:

1. Remove spaces at the start and end. Keep the trimmed original.
2. Ask RDKit to parse the string. If it is blank or invalid, stop with an error.
3. Count the fragments and add their atom charges. Save both observations.
4. Ask RDKit to neutralize charges that its `Uncharger` can safely change. Do not strip fragments.
5. Ask RDKit for canonical isomeric SMILES and an InChIKey. “Isomeric” means the output retains stereochemistry and isotope details.
6. Return the input, cleaned text, ID, fragment flag and charge counts together. A record is easier to audit than an unexplained string.

The Python pieces to implement this are:

- A `StandardizedMolecule` declared as `@dataclass(frozen=True)` stores the seven returned fields. “Frozen” stops a later line from changing one field without making a new result.
- `standardize_smiles(smiles: str)` checks the text type, strips outer spaces, calls `Chem.MolFromSmiles`, rejects `None`, computes charge and fragments, calls `Uncharger().uncharge`, then writes canonical isomeric SMILES and the InChIKey.
- `find_duplicate_groups(molecules)` builds a dictionary from key to a **list** of positions with `positions.setdefault(key, []).append(index)`. It returns only lists with at least two positions. A dictionary from key directly to one row is wrong because the later row overwrites the earlier row.
- `standardize_csv(source, destination)` uses `csv.DictReader`, requires an exact `SMILES` heading, saves all errors, writes to `destination.name + ".tmp"`, and replaces the real destination only after every row passed. If an error exists, it raises before opening the temporary output.
- `main(argv)` uses `argparse` to add required `--input` and `--output` paths. It catches expected `OSError`/`ValueError`, prints a useful failure to `stderr`, and returns exit code `1`; a success returns `0`.

These error types are part of the contract: `TypeError` means the value is not text, `ValueError` means the text is blank/invalid or the CSV contract is wrong. Do not catch everything and print a successful-looking zero.

Now compare `CCO` with `OCC`. Their canonical strings and InChIKeys should match. Then try `CCO.Cl`: the result must still contain two fragments and say it is a mixture. If either fragment disappears, the rule has been broken.

## Repeatable checks and careful duplicate handling

### Try the notebook before writing your own checks

From the learning repository root run:

```sh
uv run --project reference-implementation --extra notebook --frozen jupyter lab notebooks/week-01-lab.ipynb
```

A **notebook** is a page with text and small blocks of code called *cells*. The **kernel** is the Python program running them. Choose **Kernel → Restart Kernel and Run All**. Restarting matters: an old value left in memory can make a broken cell appear to work. Read the output below each cell. Look for ten practice rows, a match for the two spellings of ethanol, and a message saying the unfinished ring was rejected. That last message is a successful check, not a request to repair the ring. If an import fails, stop Jupyter and launch it with the command above rather than a different Python installation.

### Turn an observation into a test

In Python, `result = standardize_smiles("OCC")` gives a name to the returned record; `result.input_smiles` reads one field from it. `==` compares values rather than assigning a name. A test turns a sentence you believe into a comparison Python can check:

```python
from verdemol.data.standardize import standardize_smiles

def test_original_spelling_survives():
    result = standardize_smiles("OCC")
    assert result.input_smiles == "OCC"
    assert result.canonical_smiles == "CCO"
```

In your own project, put this example in `tests/test_standardize.py` after implementing the function. `pytest` looks for functions starting with `test_`. If either comparison is false, it shows you the failing line. Notice why we need *both* comparisons: a tool that replaces the original spelling with the cleaned spelling would pass the second check but fail the first.

A **test** is a small example with a known expected result. The test suite checks ordinary text and edge cases such as a charged molecule, a disconnected mixture, stereochemistry, an isotope and invalid input. `uv run --project reference-implementation pytest` should finish with every test passing.

**Deduplication** means finding repeated records, not automatically erasing them. `find_duplicate_groups` reports which input rows share an InChIKey. We keep every source row because two records can have different names, measurements or origins even when the molecule key matches. Later weeks will decide how to combine observations using dataset-specific rules.

### Run the ten-row table through the same command as the full data

The notebook reads lowercase `smiles`. The file command expects uppercase `SMILES`, the spelling used by ApisTox. Column names are case-sensitive. Make a practice copy with just that heading changed; keep the original file untouched. Paste this block into a terminal at the learning repository root:

```sh
mkdir -p reference-implementation/artifacts/week-01
sed '1s/,smiles,/,SMILES,/' datasets/mini_samples/sample_molecules.csv \
  > reference-implementation/artifacts/week-01/practice-input.csv
uv run --project reference-implementation --frozen verdemol-standardize \
  --input reference-implementation/artifacts/week-01/practice-input.csv \
  --output reference-implementation/artifacts/week-01/practice-output.csv
```

`mkdir -p` creates the output folder if needed. `sed` changes the first line only; `>` writes the result to the named copy. Expect **10 rows**. Open the output beside the input. The first columns should still tell the original story; the new columns describe what the tool found. In the salt row, check that the fragment count is greater than one. If the command reports a missing column, inspect the first line of the *input copy* rather than editing the source or deleting a row.

For a full-data check, first run `python datasets/fetch.py apistox` from the repository root to restore and verify the permitted local input. Then run:

```sh
uv run --project reference-implementation verdemol-standardize \
  --input datasets/raw/apistox/dataset_final.csv \
  --output reference-implementation/artifacts/week-01/apistox-standardized.csv
```

The output goes to a private, ignored `artifacts/` folder. This uses the locally fetched ApisTox file under this project's non-commercial policy; the source itself is **not** copied into the reference project or Git. The program writes every original column and the new standardization fields. It prints a row count and number of duplicate groups.

If even one input row is invalid, the command lists the source line and stops **without writing a partial output**. Inspect that row and RDKit's message. Do not fix it silently, delete the row, or claim the whole dataset passed. Keep the source unchanged. A valid row with two fragments is not a parse error; it is retained and flagged.

To finish the build, place `standardize.py` in `src/verdemol/data/`, add an empty `__init__.py` in that folder so it is an importable Python package, and put the tests in `tests/test_standardize.py`. A focused test should ask one question: repeatability, charge, stereo/isotope retention, fragment count, duplicate positions, CSV shape or atomic failure. Run `pytest` after each small group of tests instead of writing the whole file before seeing an error.

## What carries into Week 02

Week 02 uses the cleaned molecule text, InChIKey, original row and source details. It needs the source's label and units too. This week does not download the data, change its license, choose a task, or decide how measurements should be combined.

**Self-check:** Explain why `CCO` and `OCC` can share a key. What does `CCO.Cl` keep? What happens on invalid text? Why do we report duplicates instead of deleting them? If you cannot answer, revisit the matching sections before the practice.

## Sources and course connection

- [RDKit: Getting Started in Python](https://www.rdkit.org/docs/GettingStartedInPython.html) — parsing and writing SMILES.
- [RDKit: Molecular sanitization and standardization](https://www.rdkit.org/docs/source/rdkit.Chem.MolStandardize.rdMolStandardize.html) — the versioned standardization tools, including uncharging.
- [RDKit: InChI functions](https://www.rdkit.org/docs/source/rdkit.Chem.inchi.html) — creating standard identifiers.
- [CSTU curriculum map](../../SYLLABUS_MAPPING.md) — chemistry foundations and the connection to structured text.

The checked Week 01–04 reference uses **RDKit 2025.03.6** because scikit-fingerprints 1.18.0 requires `rdkit<=2025.3.6`. That exact choice is recorded by the lockfile. Read the upstream documentation for the installed version; an outside page supports the lesson but does not replace its explanations.

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · [Contents](../../LEARNING_PATH.md)
