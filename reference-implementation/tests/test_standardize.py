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
