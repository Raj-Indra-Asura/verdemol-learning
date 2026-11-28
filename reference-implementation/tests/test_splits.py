"""Focused tests for Week 03 splitters and pairwise Tanimoto leakage audit gate."""

from __future__ import annotations

import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from verdemol.data.standardize import standardize_smiles
from verdemol.splits.audit import (
    audit_partition_pair,
    audit_split_table,
    compute_bemis_murcko_scaffold,
    compute_morgan_fingerprint,
    main as audit_main,
)
from verdemol.splits.splitters import (
    SplitNotPossibleError,
    build_all_splits,
    cross_taxa_split,
    main as split_main,
    maxmin_split,
    occurrence_split,
    official_split,
    scaffold_murcko_split,
    time_split,
)


def _make_row(
    idx: int,
    smiles: str,
    target: float = 0.0,
    *,
    task_id: str = "demo",
    year: int | None = None,
    tax_group: str | None = None,
    has_label_conflict: bool = False,
) -> dict[str, object]:
    std = standardize_smiles(smiles)
    row: dict[str, object] = {
        "row_id": f"{task_id}:{idx:04d}",
        "task_id": task_id,
        "source_row_index": idx,
        "input_smiles": std.input_smiles,
        "canonical_smiles": std.canonical_smiles,
        "inchikey": std.inchikey,
        "is_duplicate_inchikey": False,
        "has_label_conflict": has_label_conflict,
        "target": target,
    }
    if year is not None:
        row["year"] = year
    if tax_group is not None:
        row["tax_group"] = tax_group
    return row


def _diverse_smiles_panel() -> list[str]:
    """Sixteen distinct molecules across multiple scaffolds and acyclic chains."""
    return [
        "c1ccccc1",  # benzene
        "Cc1ccccc1",  # toluene (shares benzene scaffold)
        "CCc1ccccc1",  # ethylbenzene (shares benzene scaffold)
        "COc1ccccc1",  # anisole (shares benzene scaffold)
        "c1ccncc1",  # pyridine
        "Cc1ccncc1",  # methylpyridine (shares pyridine scaffold)
        "c1ccc2ccccc2c1",  # naphthalene
        "Cc1ccc2ccccc2c1",  # methylnaphthalene
        "C1CCCCC1",  # cyclohexane
        "CC1CCCCC1",  # methylcyclohexane
        "c1cnc2ccccc2n1",  # quinoxaline
        "c1ccc(cc1)-c2ccccc2",  # biphenyl
        "C1CCNCC1",  # piperidine
        "C1CCOCC1",  # tetrahydropyran
        "CCO",  # acyclic ethanol
        "CCCC(=O)O",  # acyclic butyric acid
    ]


def test_morgan_and_scaffold_helpers_handle_valid_and_invalid_inputs() -> None:
    fp = compute_morgan_fingerprint("CC(=O)Oc1ccccc1C(=O)O")
    assert len(fp) == 2048
    assert compute_bemis_murcko_scaffold("CC(=O)Oc1ccccc1C(=O)O") == "c1ccccc1"
    assert compute_bemis_murcko_scaffold("CCO") == ""
    with pytest.raises(ValueError, match="Invalid SMILES"):
        compute_morgan_fingerprint("C1CC")
    with pytest.raises(ValueError, match="non-empty"):
        compute_bemis_murcko_scaffold("   ")


def test_scaffold_split_groups_scaffolds_duplicates_and_conflicts_cleanly() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i % 2)) for i, sm in enumerate(panel)]
    # Add an agreed duplicate (OCC matches CCO) and a conflicting duplicate pair
    rows.append(_make_row(100, "OCC", 0.0))
    rows.append(_make_row(101, "C1CC1", 0.0, has_label_conflict=True))
    rows.append(_make_row(102, "C1CC1", 1.0, has_label_conflict=True))

    table = scaffold_murcko_split(rows, task_id="demo", n_folds=5, seed=42)
    assert table.num_rows == len(rows)

    records = table.to_pylist()
    excluded_conflict = [r for r in records if r["partition"] == "excluded_conflict"]
    excluded_dup = [r for r in records if r["partition"] == "excluded_duplicate"]
    assert len(excluded_conflict) == 2
    assert len(excluded_dup) == 1

    summaries, _ = audit_split_table(records)
    assert all(s.gate_passed for s in summaries)
    assert all(s.exact_inchikey_overlap_count == 0 for s in summaries)
    assert all(s.nonempty_scaffold_overlap_count == 0 for s in summaries)

    train_folds = {r["fold"] for r in records if r["partition"] == "train"}
    assert train_folds == {0, 1, 2, 3, 4}


def test_maxmin_split_selects_diverse_heldout_and_passes_audit() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i)) for i, sm in enumerate(panel)]
    table = maxmin_split(rows, task_id="demo", n_folds=5, seed=42)
    summaries, _ = audit_split_table(table.to_pylist())
    assert all(s.gate_passed for s in summaries)
    assert all(s.exact_inchikey_overlap_count == 0 for s in summaries)


def test_time_split_respects_chronology_and_fails_without_year() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i), year=1990 + i) for i, sm in enumerate(panel)]
    # Add older/newer duplicate of CCO so max(year) keeps them together without leakage
    rows.append(_make_row(99, "OCC", 0.0, year=1985))

    table = time_split(rows, task_id="demo", n_folds=5, seed=42)
    records = table.to_pylist()
    summaries, _ = audit_split_table(records)
    assert all(s.gate_passed for s in summaries)

    year_by_row = {r["row_id"]: r["year"] for r in rows}
    train_max_year = max(year_by_row[r["row_id"]] for r in records if r["partition"] == "train")
    test_min_year = min(year_by_row[r["row_id"]] for r in records if r["partition"] == "test")
    assert train_max_year <= test_min_year

    # Missing 'year' field must raise SplitNotPossibleError
    no_year_rows = [_make_row(i, sm, float(i)) for i, sm in enumerate(panel)]
    with pytest.raises(SplitNotPossibleError, match="year"):
        time_split(no_year_rows, task_id="tdc_like")


def test_occurrence_split_keeps_multi_assay_molecules_together() -> None:
    panel = _diverse_smiles_panel()
    rows = [_make_row(i, sm, float(i)) for i, sm in enumerate(panel)]
    # Repeat every molecule across 2 simulated assays
    rows.extend([_make_row(100 + i, sm, float(i) + 0.5) for i, sm in enumerate(panel)])

    table = occurrence_split(rows, task_id="adore_like", n_folds=5, seed=42)
    records = table.to_pylist()
    assert len(records) == 32
    summaries, _ = audit_split_table(records)
    assert all(s.gate_passed for s in summaries)
    assert all(s.exact_inchikey_overlap_count == 0 for s in summaries)


def test_cross_taxa_split_diff_vs_same_and_missing_tax_group() -> None:
    panel = _diverse_smiles_panel()
    # 7 crusta-only, 7 fish-only, and 2 shared across both taxa
    rows = []
    for i, sm in enumerate(panel[:7]):
        rows.append(_make_row(i, sm, float(i), tax_group="crusta"))
    for i, sm in enumerate(panel[7:14]):
        rows.append(_make_row(100 + i, sm, float(i), tax_group="fish"))
    for i, sm in enumerate(panel[14:]):
        rows.append(_make_row(200 + i, sm, 1.0, tax_group="crusta"))
        rows.append(_make_row(300 + i, sm, 2.0, tax_group="fish"))

    diff_table = cross_taxa_split(rows, task_id="adore_like", mode="diff", n_folds=5, seed=42)
    diff_recs = diff_table.to_pylist()
    assert sum(1 for r in diff_recs if r["partition"] == "excluded_cross_taxa_overlap") == 4
    diff_summaries, _ = audit_split_table(diff_recs)
    assert all(s.gate_passed for s in diff_summaries)

    same_table = cross_taxa_split(
        rows, task_id="adore_like", mode="same", calibration_fraction=0.0, n_folds=2, seed=42
    )
    same_summaries, _ = audit_split_table(same_table.to_pylist())
    assert same_summaries[0].gate_passed is False
    assert same_summaries[0].exact_inchikey_overlap_count == 2
    assert same_summaries[0].novel_slice_empty is True

    no_taxa = [_make_row(i, sm, 0.0) for i, sm in enumerate(panel)]
    with pytest.raises(SplitNotPossibleError, match="tax_group"):
        cross_taxa_split(no_taxa, task_id="tdc_like")


def test_audit_flags_empty_novel_slice_and_leakage_separately() -> None:
    # Zero InChIKey overlap, yet test molecule is close analog (>= 0.60 Tanimoto) -> empty novel slice
    long_chain_train = [_make_row(0, "CCCCCCCCCCCCCCCCCCCC", 1.0)]
    close_analog_test = [_make_row(1, "CCCCCCCCCCCCCCCCCCC", 1.0)]
    summary, _ = audit_partition_pair(
        long_chain_train,
        close_analog_test,
        task_id="demo",
        split_strategy="manual",
        comparison="train_vs_test",
    )
    assert summary.gate_passed is True
    assert summary.novel_slice_count == 0
    assert summary.novel_slice_empty is True
    assert "empty" in summary.notes.lower()

    # Exact InChIKey overlap fails Gate 1
    leaked_test = [_make_row(2, "CCCCCCCCCCCCCCCCCCCC", 1.0)]
    leaked_summary, _ = audit_partition_pair(
        long_chain_train,
        leaked_test,
        task_id="demo",
        split_strategy="leaked",
        comparison="train_vs_test",
    )
    assert leaked_summary.gate_passed is False
    assert leaked_summary.exact_inchikey_overlap_count == 1


def test_build_all_splits_and_cli_audit_roundtrip(tmp_path: Path) -> None:
    prepared_dir = tmp_path / "prepared"
    splits_out = tmp_path / "week03"
    prepared_dir.mkdir(parents=True)

    panel = _diverse_smiles_panel()
    dili_rows = [_make_row(i, sm, float(i % 2), task_id="dili") for i, sm in enumerate(panel)]
    schema = pa.schema(
        [
            pa.field("row_id", pa.string(), nullable=False),
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("source_row_index", pa.int64(), nullable=False),
            pa.field("input_smiles", pa.string(), nullable=False),
            pa.field("canonical_smiles", pa.string(), nullable=False),
            pa.field("inchikey", pa.string(), nullable=False),
            pa.field("is_duplicate_inchikey", pa.bool_(), nullable=False),
            pa.field("has_label_conflict", pa.bool_(), nullable=False),
            pa.field("target", pa.float64(), nullable=False),
        ]
    )
    pq.write_table(pa.Table.from_pylist(dili_rows, schema=schema), prepared_dir / "dili.parquet")

    assert split_main(["--prepared-dir", str(prepared_dir), "--output-dir", str(splits_out)]) == 0
    manifest = json.loads((splits_out / "split_manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema_version"] == "week-03.v1"
    assert manifest["unsplit_catalogs"][0]["task_id"] == "lotus_plantae"
    assert (splits_out / "split_audit_report.json").is_file()
    assert (splits_out / "split_audit_report.md").is_file()
    assert (splits_out / "held_out_tanimoto_similarities.parquet").is_file()

    assert (
        audit_main(
            [
                "--splits-dir",
                str(splits_out / "splits"),
                "--output-json",
                str(splits_out / "re_audit.json"),
                "--output-md",
                str(splits_out / "re_audit.md"),
                "--fail-on-leakage",
            ]
        )
        == 0
    )

    # Now create an intentional leaky split table and verify --fail-on-leakage exits 1
    leaky = official_split(
        [{**r, "off_col": "0" if i < 14 else "test"} for i, r in enumerate(dili_rows)]
        + [{**dili_rows[0], "row_id": "dili:9999", "off_col": "test"}],
        task_id="dili",
        official_col="off_col",
        strategy_name="leaky_official",
        calibration_fraction=0.0,
        n_folds=2,
    )
    pq.write_table(leaky, splits_out / "splits/dili__leaky_official.parquet")
    assert (
        audit_main(
            [
                "--splits-dir",
                str(splits_out / "splits"),
                "--output-json",
                str(splits_out / "re_audit_leak.json"),
                "--output-md",
                str(splits_out / "re_audit_leak.md"),
                "--fail-on-leakage",
            ]
        )
        == 1
    )
