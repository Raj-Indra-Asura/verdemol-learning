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


## Implementation: build this week
The teaching above explains the ideas. Now build them in order in your **separate** `verdemol/` folder. This is a staged learning reconstruction of the current reference code, not a record of what was committed in each historical week. Source files and tests below match the current reference; the earlier project settings are reconstructed for this sequence. The two CI files are adapted to run at the learner project's root, not inside `reference-implementation/`.
A path is relative to `verdemol/` unless it says **book**. Create folders first. In VS Code, open the learner folder, create each named file, and paste the complete matching block, replacing the whole file when marked modified. Do not paste the fence lines (the lines with three backticks). Save before running commands. Files not listed as new or modified stay as they were. A `.py` file is Python code; `.toml` is project settings; `.yml` is a CI instruction; `.ipynb` is a notebook in JSON form.
### Before this week
```text
(empty learner project)
```
### After this week
```text
verdemol/
|-- .python-version
|-- .gitignore
|-- pyproject.toml
|-- uv.lock (generated)
|-- src/
|   `-- verdemol/
|       |-- __init__.py
|       `-- data/
|           |-- __init__.py
|           `-- standardize.py
|-- tests/
|   `-- test_standardize.py
|-- .github/
|   `-- workflows/
|       `-- validate-week-01-reference.yml
`-- artifacts (generated local folder)
```
These trees list project files, not every generated file. `uv.lock` is generated dependency data, not handwritten code. The virtual environment and raw or generated datasets are not committed. The practice notebook stays in the **book**, not in this learner tree.
### What changes and why
- **New `pyproject.toml`:** declare the package, Python, dependencies, tests, notebook extra and standardizer command.
- **.python-version:** New: select Python 3.11.
- **.gitignore:** New: keep environments and generated artifacts out of Git.
- **src/verdemol/__init__.py:** New: package name and reference version.
- **src/verdemol/data/__init__.py:** New: mark the data folder as a package.
- **src/verdemol/data/standardize.py:** New: parsing, standardization, duplicate reporting and CSV command.
- **tests/test_standardize.py:** New: normal and failure checks for the cleaner.
- **.github/workflows/validate-week-01-reference.yml:** New: learner-root version of the book's Week 01 CI workflow.

Create the parent folders before adding files:

```sh
mkdir -p .github/workflows src/verdemol src/verdemol/data tests
```

### Complete project settings: `pyproject.toml`

New file. The package name is the reference's internal package label; it does not change your folder or import name. Keep it unchanged to use the Week 04 reference lock.

```toml
[project]
name = "verdemol-reference"
version = "0.1.0"
description = "Reference build for the VerdeMol learning book"
requires-python = ">=3.11,<3.13"
dependencies = [
    "rdkit>=2024.3.1,<=2025.3.6",
]

[project.optional-dependencies]
test = [
    "pytest>=8.3,<9",
]
notebook = [
    "jupyter>=1.1,<2",
]

[project.scripts]
verdemol-standardize = "verdemol.data.standardize:main"

[build-system]
requires = ["hatchling>=1.26,<2"]
build-backend = "hatchling.build"

[tool.hatch.build.targets.wheel]
packages = ["src/verdemol"]

[tool.pytest.ini_options]
testpaths = ["tests"]

[tool.ruff]
line-length = 100
target-version = "py311"
```

### Complete file: `.python-version`

New: select Python 3.11. Create it in the learner project.

```text
3.11
```

### Complete file: `.gitignore`

New: keep environments and generated artifacts out of Git. Create it in the learner project.

```gitignore
.venv/
__pycache__/
.pytest_cache/
.ruff_cache/
artifacts/
*.py[cod]
```

### Complete file: `src/verdemol/__init__.py`

New: package name and reference version. Create it in the learner project.

```python
"""Reference implementation used to test the VerdeMol learning book."""

__version__ = "0.1.0"
```

### Complete file: `src/verdemol/data/__init__.py`

New: mark the data folder as a package. Create it in the learner project.

```python
"""Molecule data preparation for the reference implementation."""
```

### Complete file: `src/verdemol/data/standardize.py`

New: parsing, standardization, duplicate reporting and CSV command. Create it in the learner project.

```python
"""Deterministic SMILES standardization for Week 01."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass
from pathlib import Path
import sys
from typing import Iterable, Sequence

from rdkit import Chem
from rdkit.Chem import Mol
from rdkit.Chem.MolStandardize import rdMolStandardize


@dataclass(frozen=True)
class StandardizedMolecule:
    """The input and the explicitly requested normalized molecule fields."""

    input_smiles: str
    canonical_smiles: str
    inchikey: str
    fragment_count: int
    is_mixture: bool
    formal_charge_before: int
    formal_charge_after: int


_UNCHARGER = rdMolStandardize.Uncharger()


def _formal_charge(molecule: Mol) -> int:
    return sum(atom.GetFormalCharge() for atom in molecule.GetAtoms())


def standardize_smiles(smiles: str) -> StandardizedMolecule:
    """Parse, uncharge when possible, retain all fragments, then create stable identifiers.

    Stereochemistry and isotopes are retained. Disconnected fragments are tagged, not
    silently removed. The original input is kept so every transformation is inspectable.
    """
    if not isinstance(smiles, str):
        raise TypeError(f"SMILES must be text, not {type(smiles).__name__}")
    original = smiles.strip()
    if not original:
        raise ValueError("SMILES is empty")

    molecule = Chem.MolFromSmiles(original)
    if molecule is None:
        raise ValueError(f"Invalid SMILES: {original!r}")

    charge_before = _formal_charge(molecule)
    fragment_count = len(Chem.GetMolFrags(molecule))
    uncharged = _UNCHARGER.uncharge(molecule)
    canonical = Chem.MolToSmiles(uncharged, canonical=True, isomericSmiles=True)
    # Guard against RDKit Uncharger breaking aromaticity on cyclopentadienyl anions
    final_mol = uncharged if Chem.MolFromSmiles(canonical) is not None else molecule
    if final_mol is molecule:
        canonical = Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(final_mol)
    if not inchikey:
        raise ValueError(f"Could not create an InChIKey for SMILES: {original!r}")

    return StandardizedMolecule(
        input_smiles=original,
        canonical_smiles=canonical,
        inchikey=inchikey,
        fragment_count=fragment_count,
        is_mixture=fragment_count > 1,
        formal_charge_before=charge_before,
        formal_charge_after=_formal_charge(final_mol),
    )


def find_duplicate_groups(
    molecules: Iterable[StandardizedMolecule],
) -> dict[str, tuple[int, ...]]:
    """Return repeated InChIKeys and their zero-based positions without deleting rows."""
    positions: dict[str, list[int]] = {}
    for index, molecule in enumerate(molecules):
        positions.setdefault(molecule.inchikey, []).append(index)
    return {
        inchikey: tuple(indices)
        for inchikey, indices in positions.items()
        if len(indices) > 1
    }


def standardize_csv(source: Path, destination: Path) -> tuple[int, int]:
    """Write all rows plus standardization fields; refuse partial output on bad input."""
    if source.resolve() == destination.resolve():
        raise ValueError("Input and output paths must be different")
    destination.parent.mkdir(parents=True, exist_ok=True)

    with source.open(encoding="utf-8-sig", newline="") as input_file:
        reader = csv.DictReader(input_file)
        if not reader.fieldnames or "SMILES" not in reader.fieldnames:
            raise ValueError(f"{source} must have a column named SMILES")
        input_fields = list(reader.fieldnames)
        rows: list[dict[str, str]] = []
        molecules: list[StandardizedMolecule] = []
        errors: list[str] = []
        for line_number, row in enumerate(reader, start=2):
            smiles = row.get("SMILES")
            try:
                molecules.append(standardize_smiles(smiles if smiles is not None else ""))
                rows.append(row)
            except (TypeError, ValueError) as error:
                errors.append(f"line {line_number}: {error}")
        if errors:
            raise ValueError("No output written; invalid rows:\n" + "\n".join(errors))

    output_fields = input_fields + [
        "canonical_smiles",
        "inchikey",
        "fragment_count",
        "is_mixture",
        "formal_charge_before",
        "formal_charge_after",
    ]
    temporary = destination.with_name(destination.name + ".tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as output_file:
            writer = csv.DictWriter(output_file, fieldnames=output_fields)
            writer.writeheader()
            for row, molecule in zip(rows, molecules, strict=True):
                values = asdict(molecule)
                values.pop("input_smiles")
                writer.writerow({**row, **values})
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    return len(rows), len(find_duplicate_groups(molecules))


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="CSV file with a SMILES column")
    parser.add_argument("--output", type=Path, required=True, help="new CSV output path")
    args = parser.parse_args(argv)
    try:
        row_count, duplicate_group_count = standardize_csv(args.input, args.output)
    except (OSError, ValueError) as error:
        print(f"standardization failed: {error}", file=sys.stderr)
        return 1
    print(
        f"Standardized {row_count} rows; found {duplicate_group_count} duplicate groups. "
        f"Output: {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

### Complete file: `tests/test_standardize.py`

New: normal and failure checks for the cleaner. Create it in the learner project.

```python
import csv
from pathlib import Path

import pytest
from rdkit import Chem

from verdemol.data.standardize import (
    find_duplicate_groups,
    standardize_csv,
    standardize_smiles,
)


@pytest.mark.parametrize(
    "smiles",
    [
        "CCO",  # simple valid input
        " CCO ",  # surrounding whitespace
        "OCC",  # a different atom order for ethanol
        "C",  # one atom
        "c1ccccc1",  # aromatic ring
        "C=C",  # double bond
        "N#N",  # triple bond
        "C[C@H](O)F",  # stereochemistry
        "[13CH4]",  # isotope
        "CC(=O)O",  # common functional groups
        "C1CCCCC1",  # ring
        "CC(=O)[O-]",  # charged atom
        "C[N+](C)(C)C.[Cl-]",  # charged salt
        "CCO.Cl",  # disconnected components
        "C1CC1",  # small ring
        "O",  # single atom with implicit hydrogens
    ],
)
def test_valid_examples_produce_repeatable_ids(smiles: str) -> None:
    first = standardize_smiles(smiles)
    second = standardize_smiles(smiles)
    assert first == second
    assert len(first.inchikey) == 27
    assert Chem.MolFromSmiles(first.canonical_smiles) is not None


def test_atom_order_does_not_change_canonical_form_or_key() -> None:
    ethanol = standardize_smiles("CCO")
    other_order = standardize_smiles("OCC")
    assert ethanol.canonical_smiles == other_order.canonical_smiles
    assert ethanol.inchikey == other_order.inchikey


def test_original_text_is_trimmed_and_retained() -> None:
    result = standardize_smiles("  CCO  ")
    assert result.input_smiles == "CCO"


def test_invalid_or_empty_input_fails_with_a_clear_error() -> None:
    with pytest.raises(ValueError, match="Invalid SMILES"):
        standardize_smiles("C1CC")
    with pytest.raises(ValueError, match="empty"):
        standardize_smiles("  ")


def test_non_text_input_is_not_silently_converted() -> None:
    with pytest.raises(TypeError, match="must be text"):
        standardize_smiles(None)  # type: ignore[arg-type]


def test_mixture_is_tagged_and_no_fragment_is_removed() -> None:
    result = standardize_smiles("CCO.Cl")
    assert result.fragment_count == 2
    assert result.is_mixture is True
    assert len(Chem.GetMolFrags(Chem.MolFromSmiles(result.canonical_smiles))) == 2


def test_charge_and_stereochemistry_are_reported_and_retained() -> None:
    salt = standardize_smiles("C[N+](C)(C)C.[Cl-]")
    assert salt.is_mixture is True
    assert salt.formal_charge_before == 0
    assert salt.formal_charge_after == 0

    chiral = standardize_smiles("C[C@H](O)F")
    assert "@" in chiral.canonical_smiles


def test_uncharger_neutralizes_a_carboxylate_and_reports_charge_change() -> None:
    result = standardize_smiles("CC(=O)[O-]")
    assert result.formal_charge_before == -1
    assert result.formal_charge_after == 0
    assert result.canonical_smiles == "CC(=O)O"


def test_permanent_positive_charge_is_not_removed() -> None:
    result = standardize_smiles("C[N+](C)(C)C")
    assert result.formal_charge_before == 1
    assert result.formal_charge_after == 1
    assert "+" in result.canonical_smiles


def test_aromatic_cyclopentadienyl_anion_preserves_roundtrip_parseability() -> None:
    mmt = "C[c-]1cccc1.[C-]#[O+].[C-]#[O+].[C-]#[O+].[Mn]"
    result = standardize_smiles(mmt)
    assert Chem.MolFromSmiles(result.canonical_smiles) is not None
    assert result.formal_charge_after == result.formal_charge_before


def test_all_three_fragments_are_counted_and_retained() -> None:
    result = standardize_smiles("CCO.Cl.O")
    assert result.fragment_count == 3
    assert len(Chem.GetMolFrags(Chem.MolFromSmiles(result.canonical_smiles))) == 3


def test_duplicate_report_preserves_source_rows() -> None:
    ethanol = standardize_smiles("CCO")
    duplicates = find_duplicate_groups(
        [ethanol, standardize_smiles("OCC"), standardize_smiles("c1ccccc1")]
    )
    assert duplicates == {ethanol.inchikey: (0, 1)}


def test_csv_preserves_all_rows_and_adds_molecule_fields(tmp_path: Path) -> None:
    source = tmp_path / "source.csv"
    output = tmp_path / "out" / "standardized.csv"
    source.write_text("name,SMILES\nethanol,CCO\nethanol-other-order,OCC\n", encoding="utf-8")
    row_count, duplicate_group_count = standardize_csv(source, output)
    with output.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert (row_count, duplicate_group_count) == (2, 1)
    assert len(rows) == 2
    assert rows[0]["inchikey"] == rows[1]["inchikey"]
    assert rows[0]["is_mixture"] == "False"


def test_csv_bad_row_fails_without_partial_output(tmp_path: Path) -> None:
    source = tmp_path / "source.csv"
    output = tmp_path / "out.csv"
    source.write_text("name,SMILES\ngood,CCO\nbad,C1CC\n", encoding="utf-8")
    with pytest.raises(ValueError, match="No output written"):
        standardize_csv(source, output)
    assert not output.exists()


def test_csv_bad_row_does_not_replace_existing_output(tmp_path: Path) -> None:
    source = tmp_path / "source.csv"
    output = tmp_path / "out.csv"
    output.write_text("previous result\n", encoding="utf-8")
    source.write_text("name,SMILES\nbad,C1CC\n", encoding="utf-8")
    with pytest.raises(ValueError, match="No output written"):
        standardize_csv(source, output)
    assert output.read_text(encoding="utf-8") == "previous result\n"
    assert not output.with_name(output.name + ".tmp").exists()


def test_csv_requires_the_expected_column(tmp_path: Path) -> None:
    source = tmp_path / "source.csv"
    source.write_text("name,structure\nethanol,CCO\n", encoding="utf-8")
    with pytest.raises(ValueError, match="SMILES"):
        standardize_csv(source, tmp_path / "out.csv")
```

### Complete file: `.github/workflows/validate-week-01-reference.yml`

New: learner-root version of the book's Week 01 CI workflow. Create it in the learner project.

```yaml
name: Validate Week 01 Reference Build

on:
  push:
    paths:
      - ".github/workflows/validate-week-01-reference.yml"
      - "src/**"
      - "tests/**"
      - "pyproject.toml"
      - "uv.lock"
      - ".python-version"
  pull_request:
    paths:
      - ".github/workflows/validate-week-01-reference.yml"
      - "src/**"
      - "tests/**"
      - "pyproject.toml"
      - "uv.lock"
      - ".python-version"

jobs:
  tests:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - uses: astral-sh/setup-uv@v5
        with:
          enable-cache: true
          cache-dependency-glob: "uv.lock"
      - name: Install Python
        run: uv python install 3.11
      - name: Install the locked Week 01 project
        run: uv sync --extra test --frozen
      - name: Run unit tests
        run: uv run --extra test --frozen pytest -q
```

### Complete book lab: `notebooks/week-01-lab.ipynb`

This file already exists in the **learning book**: [open the Week 01 lab](../../notebooks/week-01-lab.ipynb). The complete notebook is shown below for inspection, not as a file to put in the learner project. Its cells use the book's sample and reference environment, so running it checks the book example, not your separate project. Follow the earlier lab instructions to run it from the book root. Its practice data or synthetic labels are not full benchmark evidence.

```json
{
 "cells": [
  {
   "cell_type": "markdown",
   "id": "week-01-intro",
   "metadata": {},
   "source": [
    "# Week 01 CPU lab: make molecule names repeatable\n",
    "\n",
    "This short lab uses the reference implementation and ten offline examples. It has no measured outcome labels and cannot measure model accuracy. Read [Week 01 notes](../roadmap/week-01-project-understanding-and-smiles/learning-notes.md) first.\n",
    "\n",
    "From the repository root, start Jupyter with the locked reference environment:\n",
    "\n",
    "```sh\n",
    "uv run --project reference-implementation --extra notebook jupyter lab notebooks/week-01-lab.ipynb\n",
    "```\n",
    "\n",
    "Choose **Kernel → Restart Kernel and Run All**. The cells should finish without errors. The last cell is an intentional check: unfinished molecule text must be rejected.\n"
   ]
  },
  {
   "cell_type": "code",
   "id": "week-01-load-sample",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "import csv\n",
    "import sys\n",
    "from pathlib import Path\n",
    "\n",
    "root = Path.cwd()\n",
    "while not (root / \"datasets/mini_samples/sample_molecules.csv\").is_file() and root != root.parent:\n",
    "    root = root.parent\n",
    "assert (root / \"datasets/mini_samples/sample_molecules.csv\").is_file(), (\n",
    "    \"Start Jupyter from inside the verdemol-learning repository.\"\n",
    ")\n",
    "sys.path.insert(0, str(root / \"reference-implementation/src\"))\n",
    "from verdemol.data.standardize import standardize_smiles\n",
    "\n",
    "sample_path = root / \"datasets/mini_samples/sample_molecules.csv\"\n",
    "with sample_path.open(encoding=\"utf-8\", newline=\"\") as sample_file:\n",
    "    sample_rows = list(csv.DictReader(sample_file))\n",
    "\n",
    "print(f\"Read {len(sample_rows)} practice rows.\")\n",
    "print(\"These examples have no measured outcome labels.\")"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-01-compare-heading",
   "metadata": {},
   "source": [
    "## Compare two spellings\n",
    "\n",
    "`CCO` and `OCC` both describe ethanol. Compare the canonical form and InChIKey returned by the tool."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-01-compare",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "ethanol_a = standardize_smiles(\"CCO\")\n",
    "ethanol_b = standardize_smiles(\"OCC\")\n",
    "print(\"First:\", ethanol_a)\n",
    "print(\"Second:\", ethanol_b)\n",
    "assert ethanol_a.canonical_smiles == ethanol_b.canonical_smiles\n",
    "assert ethanol_a.inchikey == ethanol_b.inchikey\n",
    "print(\"The standardized forms and identifiers match.\")"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-01-sample-heading",
   "metadata": {},
   "source": [
    "## Read the sample without losing its rows\n",
    "\n",
    "Keep each original row next to its standardization result. The practice file includes a disconnected salt example."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-01-sample-rows",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "for row in sample_rows:\n",
    "    molecule = standardize_smiles(row[\"smiles\"])\n",
    "    print(\n",
    "        row[\"name\"],\n",
    "        \"->\",\n",
    "        molecule.canonical_smiles,\n",
    "        \"fragments:\",\n",
    "        molecule.fragment_count,\n",
    "        \"mixture:\",\n",
    "        molecule.is_mixture,\n",
    "    )"
   ]
  },
  {
   "cell_type": "markdown",
   "id": "week-01-errors-heading",
   "metadata": {},
   "source": [
    "## Keep every fragment and catch bad text\n",
    "\n",
    "`CCO.Cl` has two separate pieces. `C1CC` has a ring that never closes, so it is invalid. The second example should raise `ValueError`; the `try` block lets us show the error without stopping the lab."
   ]
  },
  {
   "cell_type": "code",
   "id": "week-01-errors",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "salt_example = standardize_smiles(\"CCO.Cl\")\n",
    "print(salt_example)\n",
    "assert salt_example.fragment_count == 2\n",
    "assert salt_example.is_mixture\n",
    "\n",
    "try:\n",
    "    standardize_smiles(\"C1CC\")\n",
    "except ValueError as error:\n",
    "    print(\"The bad input was rejected:\", error)\n",
    "else:\n",
    "    raise AssertionError(\"An unfinished ring must not be accepted.\")"
   ]
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "Python (VerdeMol Week 01)",
   "language": "python",
   "name": "python3"
  },
  "language_info": {
   "name": "python",
   "version": "3.11"
  }
 },
 "nbformat": 4,
 "nbformat_minor": 5
}
```

### Install, run and check the handoff

In a terminal opened at the root of your separate `verdemol/`, set `BOOK` to the **absolute path of your existing learning repository** on your computer. Replace the example path; keep the quotes if it contains spaces. This variable lasts only for this terminal session. Check that the book's data register exists before continuing.

```sh
BOOK="/absolute/path/to/verdemol-learning"
test -f "$BOOK/datasets/README.md" && echo "Book found"
```

```sh
uv lock
uv sync --extra test --extra notebook --frozen
uv run --extra test --frozen pytest -q
mkdir -p artifacts/week-01
sed '1s/smiles/SMILES/' "$BOOK/datasets/mini_samples/sample_molecules.csv" > artifacts/week-01/practice-input.csv
uv run --frozen verdemol-standardize --input artifacts/week-01/practice-input.csv --output artifacts/week-01/practice-output.csv
```

The sample has ten rows and no measured targets. Expect ten output rows. The `sed` command changes only the sample copy's heading; the source remains unchanged. An invalid SMILES must stop the command rather than leave a partial output. Use the full-data command in the [build task](build-task.md) only under the data-use rules.

Use the [build task](build-task.md) and [validation checklist](validation-checklist.md) for the full input, failure checks, evidence and next-week handoff. A copied file or expected output is not evidence that you ran it. If a command fails, read the error and fix the named issue before continuing.

---

**Previous:** [Overview](README.md) · **Next:** [Practice](exercises.md) · [Contents](../../LEARNING_PATH.md)
