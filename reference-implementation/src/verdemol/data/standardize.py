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
