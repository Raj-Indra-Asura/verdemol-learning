"""Leakage-free grouped splitters (Scaffold, MaxMin, Time, Occurrence, Cross-Taxa) for Week 03."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
import json
from pathlib import Path
import random
import sys
from typing import Any, Mapping, Sequence

import pyarrow as pa
import pyarrow.parquet as pq
from rdkit.SimDivFilters import rdSimDivPickers

from verdemol.data.fetchers import write_parquet_verified
from verdemol.splits.audit import (
    compute_bemis_murcko_scaffold,
    compute_morgan_fingerprint,
    run_split_audit,
)

SPLIT_VERSION = "week-03.v1"
DEFAULT_SEED = 42
DEFAULT_N_FOLDS = 5


class SplitNotPossibleError(ValueError):
    """Raised when a split strategy cannot be applied using the available table fields."""


@dataclass(frozen=True)
class _MoleculeGroup:
    """One grouped unit (typically one unique standardized InChIKey) kept together across splits."""

    group_key: str
    inchikey: str
    canonical_smiles: str
    scaffold_smiles: str
    rows: tuple[dict[str, Any], ...]
    sort_target: float
    max_year: int | None
    tax_groups: frozenset[str]


def _validate_fractions(test_fraction: float, calibration_fraction: float) -> None:
    if not (0.0 < test_fraction < 1.0):
        raise ValueError(f"test_fraction must be in (0, 1), got {test_fraction}")
    if not (0.0 <= calibration_fraction < 1.0):
        raise ValueError(f"calibration_fraction must be in [0, 1), got {calibration_fraction}")
    if test_fraction + calibration_fraction >= 1.0:
        raise ValueError(
            f"test_fraction ({test_fraction}) + calibration_fraction ({calibration_fraction}) must be < 1.0"
        )


def _validate_input_rows(rows: Sequence[Mapping[str, Any]], task_id: str) -> list[dict[str, Any]]:
    if not rows:
        raise ValueError(f"Task {task_id!r} has no rows to split")
    required = {"row_id", "canonical_smiles", "inchikey"}
    missing = required - set(rows[0].keys())
    if missing:
        raise ValueError(f"Task {task_id!r} rows missing required columns: {sorted(missing)}")
    return [dict(r) for r in rows]


def _prepare_groups(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    deduplicate_agreed: bool,
    conflict_policy: str,
) -> tuple[list[_MoleculeGroup], list[dict[str, Any]]]:
    """Group rows by standardized InChIKey and apply explicit duplicate/conflict rules."""
    if conflict_policy not in ("exclude_conflicting", "keep_grouped"):
        raise ValueError(f"Unknown conflict_policy {conflict_policy!r}")

    clean_rows = _validate_input_rows(rows, task_id)
    by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in clean_rows:
        by_ik[str(row["inchikey"])].append(row)

    active_groups: list[_MoleculeGroup] = []
    excluded_rows: list[dict[str, Any]] = []
    scaffold_cache: dict[str, str] = {}

    for ik in sorted(by_ik.keys()):
        grp_rows = sorted(by_ik[ik], key=lambda r: int(r.get("source_row_index", 0)))
        has_conflict = any(bool(r.get("has_label_conflict", False)) for r in grp_rows)

        if has_conflict and conflict_policy == "exclude_conflicting":
            for r in grp_rows:
                excluded_rows.append(
                    {
                        **r,
                        "_partition": "excluded_conflict",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_label_conflict",
                    }
                )
            continue

        if deduplicate_agreed and len(grp_rows) > 1:
            kept = grp_rows[0]
            for extra in grp_rows[1:]:
                excluded_rows.append(
                    {
                        **extra,
                        "_partition": "excluded_duplicate",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_agreed_duplicate",
                    }
                )
            selected_rows = (kept,)
            dedup_action = "kept_agreed_duplicate_rep"
        else:
            selected_rows = tuple(grp_rows)
            dedup_action = "kept"

        sm = str(selected_rows[0]["canonical_smiles"])
        scaf = scaffold_cache.get(ik)
        if scaf is None:
            scaf = compute_bemis_murcko_scaffold(sm)
            scaffold_cache[ik] = scaf
        scaffold_group = scaf if scaf else f"acyclic:{ik}"

        years = [int(r["year"]) for r in selected_rows if r.get("year") is not None]
        tax_groups = frozenset(str(r["tax_group"]) for r in selected_rows if r.get("tax_group"))
        targets = [float(r["target"]) for r in selected_rows if r.get("target") is not None]
        mean_target = sum(targets) / len(targets) if targets else 0.0

        for r in selected_rows:
            r["_dedup_action"] = dedup_action
        active_groups.append(
            _MoleculeGroup(
                group_key=ik,
                inchikey=ik,
                canonical_smiles=sm,
                scaffold_smiles=scaffold_group,
                rows=selected_rows,
                sort_target=mean_target,
                max_year=max(years) if years else None,
                tax_groups=tax_groups,
            )
        )

    if not active_groups:
        raise SplitNotPossibleError(f"Task {task_id!r} has zero active groups after conflict filtering")
    return active_groups, excluded_rows


def _assign_folds(
    train_buckets: Sequence[Sequence[_MoleculeGroup]],
    n_folds: int,
    seed: int,
) -> dict[str, int]:
    """Assign each training group bucket deterministically to one CV fold in `0..n_folds-1`."""
    if n_folds < 2:
        raise ValueError(f"n_folds must be >= 2, got {n_folds}")
    if len(train_buckets) < n_folds:
        raise SplitNotPossibleError(
            f"Need at least {n_folds} training groups for {n_folds}-fold CV, found {len(train_buckets)}"
        )
    rng = random.Random(seed)
    ordered = [list(b) for b in train_buckets]
    rng.shuffle(ordered)
    ordered.sort(key=lambda b: (-sum(len(g.rows) for g in b), b[0].group_key))

    fold_loads = [0] * n_folds
    group_to_fold: dict[str, int] = {}
    for bucket in ordered:
        best_fold = min(range(n_folds), key=lambda f: (fold_loads[f], f))
        bucket_rows = sum(len(g.rows) for g in bucket)
        fold_loads[best_fold] += bucket_rows
        for g in bucket:
            group_to_fold[g.group_key] = best_fold
    return group_to_fold


def _partition_buckets(
    ordered_buckets: Sequence[Sequence[_MoleculeGroup]],
    *,
    total_active_rows: int,
    test_fraction: float,
    calibration_fraction: float,
    n_folds: int,
    seed: int,
    assign_test_first: bool = False,
) -> tuple[list[tuple[_MoleculeGroup, str, int]], dict[str, int]]:
    """Allocate disjoint group buckets into `train` (folds), `calibration`, and `test`."""
    _validate_fractions(test_fraction, calibration_fraction)
    if len(ordered_buckets) < (n_folds + (1 if calibration_fraction > 0 else 0) + 1):
        raise SplitNotPossibleError(
            f"Not enough distinct molecule/scaffold groups ({len(ordered_buckets)}) "
            f"to create {n_folds} train folds plus calibration and test sets."
        )

    target_test = max(1, round(total_active_rows * test_fraction))
    target_cal = max(1, round(total_active_rows * calibration_fraction)) if calibration_fraction > 0 else 0

    train_b: list[Sequence[_MoleculeGroup]] = []
    cal_b: list[Sequence[_MoleculeGroup]] = []
    test_b: list[Sequence[_MoleculeGroup]] = []

    if assign_test_first:
        # e.g., chronological or MaxMin ordered where held-out buckets come from the start/end
        test_count = 0
        cal_count = 0
        idx = 0
        while idx < len(ordered_buckets) and test_count < target_test:
            b = ordered_buckets[idx]
            test_b.append(b)
            test_count += sum(len(g.rows) for g in b)
            idx += 1
        while idx < len(ordered_buckets) and cal_count < target_cal:
            b = ordered_buckets[idx]
            cal_b.append(b)
            cal_count += sum(len(g.rows) for g in b)
            idx += 1
        train_b.extend(ordered_buckets[idx:])
    else:
        # Fill largest groups into train first, then calibration, then test (classic scaffold split)
        target_train = total_active_rows - target_test - target_cal
        train_count = 0
        cal_count = 0
        for i, b in enumerate(ordered_buckets):
            remaining_buckets = len(ordered_buckets) - i
            needed_for_heldout = (1 if cal_b == [] and target_cal > 0 else 0) + (1 if test_b == [] else 0)
            b_size = sum(len(g.rows) for g in b)
            if (
                len(train_b) < n_folds or train_count + b_size <= target_train
            ) and remaining_buckets > needed_for_heldout:
                train_b.append(b)
                train_count += b_size
            elif target_cal > 0 and (not cal_b or cal_count + b_size <= target_cal) and remaining_buckets > 1:
                cal_b.append(b)
                cal_count += b_size
            else:
                test_b.append(b)

    if len(train_b) < n_folds or not test_b or (target_cal > 0 and not cal_b):
        raise SplitNotPossibleError(
            f"Insufficient distinct groups ({len(ordered_buckets)}) after reserving "
            f"{len(train_b)} train, {len(cal_b)} calibration, and {len(test_b)} test buckets."
        )

    fold_map = _assign_folds(train_b, n_folds=n_folds, seed=seed)
    assignments: list[tuple[_MoleculeGroup, str, int]] = []
    for b in train_b:
        for g in b:
            assignments.append((g, "train", fold_map[g.group_key]))
    for b in cal_b:
        for g in b:
            assignments.append((g, "calibration", -1))
    for b in test_b:
        for g in b:
            assignments.append((g, "test", -1))
    return assignments, fold_map


def _build_split_table(
    *,
    task_id: str,
    split_strategy: str,
    assignments: Sequence[tuple[_MoleculeGroup, str, int, str]],
    excluded_rows: Sequence[Mapping[str, Any]],
) -> pa.Table:
    records: list[dict[str, Any]] = []
    for group, partition, fold, group_id in assignments:
        for row in group.rows:
            records.append(
                {
                    "row_id": str(row["row_id"]),
                    "task_id": task_id,
                    "inchikey": group.inchikey,
                    "canonical_smiles": group.canonical_smiles,
                    "scaffold_smiles": group.scaffold_smiles,
                    "split_strategy": split_strategy,
                    "split_version": SPLIT_VERSION,
                    "partition": partition,
                    "fold": int(fold),
                    "group_id": group_id,
                    "dedup_action": str(row.get("_dedup_action", "kept")),
                }
            )
    for ex in excluded_rows:
        records.append(
            {
                "row_id": str(ex["row_id"]),
                "task_id": task_id,
                "inchikey": str(ex["inchikey"]),
                "canonical_smiles": str(ex["canonical_smiles"]),
                "scaffold_smiles": str(ex.get("_scaffold", "")),
                "split_strategy": split_strategy,
                "split_version": SPLIT_VERSION,
                "partition": str(ex["_partition"]),
                "fold": int(ex["_fold"]),
                "group_id": str(ex["_group_id"]),
                "dedup_action": str(ex["_dedup_action"]),
            }
        )

    records.sort(key=lambda r: r["row_id"])
    schema = pa.schema(
        [
            pa.field("row_id", pa.string(), nullable=False),
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("inchikey", pa.string(), nullable=False),
            pa.field("canonical_smiles", pa.string(), nullable=False),
            pa.field("scaffold_smiles", pa.string(), nullable=False),
            pa.field("split_strategy", pa.string(), nullable=False),
            pa.field("split_version", pa.string(), nullable=False),
            pa.field("partition", pa.string(), nullable=False),
            pa.field("fold", pa.int32(), nullable=False),
            pa.field("group_id", pa.string(), nullable=False),
            pa.field("dedup_action", pa.string(), nullable=False),
        ]
    )
    return pa.Table.from_pylist(records, schema=schema)


def scaffold_murcko_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = True,
    conflict_policy: str = "exclude_conflicting",
) -> pa.Table:
    """Group by Bemis–Murcko scaffold (and InChIKey) before splitting into train/cal/test."""
    groups, excluded = _prepare_groups(
        rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    by_scaffold: dict[str, list[_MoleculeGroup]] = defaultdict(list)
    for g in groups:
        by_scaffold[g.scaffold_smiles].append(g)

    ordered_buckets = sorted(
        by_scaffold.values(),
        key=lambda b: (-sum(len(g.rows) for g in b), b[0].scaffold_smiles),
    )
    total_active = sum(len(g.rows) for g in groups)
    raw_assignments, _ = _partition_buckets(
        ordered_buckets,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=False,
    )
    assignments = [(g, part, fold, g.scaffold_smiles) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy="scaffold_murcko",
        assignments=assignments,
        excluded_rows=excluded,
    )


def maxmin_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = True,
    conflict_policy: str = "exclude_conflicting",
) -> pa.Table:
    """Select maximally diverse held-out molecule groups via RDKit MaxMinPicker."""
    groups, excluded = _prepare_groups(
        rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    _validate_fractions(test_fraction, calibration_fraction)
    total_active = sum(len(g.rows) for g in groups)
    target_heldout = max(2 if calibration_fraction > 0 else 1, round(total_active * (test_fraction + calibration_fraction)))
    n_picks = min(len(groups) - n_folds, max(1, round(len(groups) * (test_fraction + calibration_fraction))))
    if n_picks < (2 if calibration_fraction > 0 else 1) or len(groups) - n_picks < n_folds:
        raise SplitNotPossibleError(
            f"Task {task_id!r} lacks enough groups ({len(groups)}) for MaxMin {n_folds}-fold + held-out split."
        )

    fps = [compute_morgan_fingerprint(g.canonical_smiles) for g in groups]
    picker = rdSimDivPickers.MaxMinPicker()
    picked_indices = list(picker.LazyBitVectorPick(fps, len(fps), n_picks, seed=seed))
    picked_set = set(picked_indices)

    held_buckets = [[groups[i]] for i in picked_indices]
    train_buckets = [[g] for i, g in enumerate(groups) if i not in picked_set]
    ordered_buckets = held_buckets + train_buckets

    raw_assignments, _ = _partition_buckets(
        ordered_buckets,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=True,
    )
    assignments = [(g, part, fold, g.group_key) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy="maxmin",
        assignments=assignments,
        excluded_rows=excluded,
    )


def time_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = True,
    conflict_policy: str = "exclude_conflicting",
) -> pa.Table:
    """Chronological molecule-grouped split using `year`; fails clearly when `year` is absent."""
    clean_rows = _validate_input_rows(rows, task_id)
    if "year" not in clean_rows[0] or any(r.get("year") is None for r in clean_rows):
        raise SplitNotPossibleError(
            f"Time split is not possible for {task_id!r}: required 'year' column is missing or incomplete."
        )
    groups, excluded = _prepare_groups(
        clean_rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    if len({g.max_year for g in groups}) < 2:
        raise SplitNotPossibleError(f"Time split is not possible for {task_id!r}: all rows share one year.")

    ordered_newest_first = [[g] for g in sorted(groups, key=lambda g: (-(g.max_year or 0), g.group_key))]
    total_active = sum(len(g.rows) for g in groups)
    raw_assignments, _ = _partition_buckets(
        ordered_newest_first,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=True,
    )
    assignments = [(g, part, fold, g.group_key) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy="time",
        assignments=assignments,
        excluded_rows=excluded,
    )


def occurrence_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    strategy_name: str = "occurrence_grouped",
    test_fraction: float = 0.20,
    calibration_fraction: float = 0.10,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    deduplicate_agreed: bool = False,
    conflict_policy: str = "keep_grouped",
) -> pa.Table:
    """Molecule-grouped occurrence split keeping all assays of one InChIKey in one partition."""
    groups, excluded = _prepare_groups(
        rows,
        task_id=task_id,
        deduplicate_agreed=deduplicate_agreed,
        conflict_policy=conflict_policy,
    )
    rng = random.Random(seed)
    shuffled = [[g] for g in groups]
    rng.shuffle(shuffled)
    total_active = sum(len(g.rows) for g in groups)
    raw_assignments, _ = _partition_buckets(
        shuffled,
        total_active_rows=total_active,
        test_fraction=test_fraction,
        calibration_fraction=calibration_fraction,
        n_folds=n_folds,
        seed=seed,
        assign_test_first=True,
    )
    assignments = [(g, part, fold, g.group_key) for g, part, fold in raw_assignments]
    return _build_split_table(
        task_id=task_id,
        split_strategy=strategy_name,
        assignments=assignments,
        excluded_rows=excluded,
    )


def cross_taxa_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    target_taxon: str = "fish",
    mode: str = "diff",
    calibration_fraction: float = 0.12,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
) -> pa.Table:
    """Cross-taxa AC2F split (`source taxa -> target_taxon`); requires `tax_group` column."""
    if mode not in ("diff", "same"):
        raise ValueError(f"cross_taxa mode must be 'diff' or 'same', got {mode!r}")
    clean_rows = _validate_input_rows(rows, task_id)
    if "tax_group" not in clean_rows[0]:
        raise SplitNotPossibleError(
            f"Cross-taxa (AC2F) split is not possible for {task_id!r}: required 'tax_group' column is missing."
        )

    taxa_present = {str(r.get("tax_group") or "") for r in clean_rows}
    if target_taxon not in taxa_present or len(taxa_present - {target_taxon, ""}) == 0:
        raise SplitNotPossibleError(
            f"Cross-taxa (AC2F) split is not possible for {task_id!r}: need both {target_taxon!r} "
            f"and at least one source taxon, found {sorted(taxa_present)}."
        )

    # Split rows first by taxon, then check standardized InChIKey overlap across source vs target taxa
    dev_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    test_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in clean_rows:
        tg = str(r.get("tax_group") or "")
        if not tg:
            raise SplitNotPossibleError(f"Task {task_id!r} has empty tax_group value")
        if tg == target_taxon:
            test_by_ik[str(r["inchikey"])].append(r)
        else:
            dev_by_ik[str(r["inchikey"])].append(r)

    shared_iks = set(dev_by_ik.keys()) & set(test_by_ik.keys())
    excluded: list[dict[str, Any]] = []

    if mode == "diff":
        for ik in sorted(shared_iks):
            for r in dev_by_ik.pop(ik) + test_by_ik.pop(ik):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_cross_taxa_overlap",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_cross_taxa_inchikey_overlap",
                    }
                )
    else:
        # `same` keeps only chemicals observed in both source and target taxa (intentionally overlapping)
        if not shared_iks:
            raise SplitNotPossibleError(
                f"Cross-taxa AC2F-same split is not possible for {task_id!r}: zero shared InChIKeys across taxa."
            )
        for ik in sorted(set(dev_by_ik.keys()) - shared_iks):
            for r in dev_by_ik.pop(ik):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_non_shared_taxa",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_non_shared_ac2f_same",
                    }
                )
        for ik in sorted(set(test_by_ik.keys()) - shared_iks):
            for r in test_by_ik.pop(ik):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_non_shared_taxa",
                        "_fold": -1,
                        "_group_id": ik,
                        "_scaffold": "",
                        "_dedup_action": "excluded_non_shared_ac2f_same",
                    }
                )

    dev_groups, _ = _prepare_groups(
        [r for grp in dev_by_ik.values() for r in grp],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )
    test_groups, _ = _prepare_groups(
        [r for grp in test_by_ik.values() for r in grp],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )

    rng = random.Random(seed)
    dev_list = list(dev_groups)
    rng.shuffle(dev_list)
    total_dev = sum(len(g.rows) for g in dev_list)
    target_cal = max(1, round(total_dev * calibration_fraction)) if calibration_fraction > 0 else 0
    cal_groups: list[_MoleculeGroup] = []
    train_groups: list[_MoleculeGroup] = []
    cal_rows_cnt = 0
    for i, g in enumerate(dev_list):
        if target_cal > 0 and cal_rows_cnt < target_cal and (len(dev_list) - i) > n_folds:
            cal_groups.append(g)
            cal_rows_cnt += len(g.rows)
        else:
            train_groups.append(g)

    fold_map = _assign_folds([[g] for g in train_groups], n_folds=n_folds, seed=seed)
    assignments: list[tuple[_MoleculeGroup, str, int, str]] = []
    for g in train_groups:
        assignments.append((g, "train", fold_map[g.group_key], g.group_key))
    for g in cal_groups:
        assignments.append((g, "calibration", -1, g.group_key))
    for g in test_groups:
        assignments.append((g, "test", -1, g.group_key))

    return _build_split_table(
        task_id=task_id,
        split_strategy=f"cross_taxa_ac2f_{mode}",
        assignments=assignments,
        excluded_rows=excluded,
    )


def official_split(
    rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    official_col: str,
    strategy_name: str,
    calibration_fraction: float = 0.12,
    n_folds: int = DEFAULT_N_FOLDS,
    seed: int = DEFAULT_SEED,
    filter_col: str | None = None,
) -> pa.Table:
    """Wrap an official dataset split unchanged for `test`, adding `train` folds & `calibration`."""
    clean_rows = _validate_input_rows(rows, task_id)
    if official_col not in clean_rows[0]:
        raise SplitNotPossibleError(f"Official split column {official_col!r} not found in {task_id!r}")

    active_rows = (
        [r for r in clean_rows if bool(r.get(filter_col, False))]
        if filter_col is not None
        else clean_rows
    )
    excluded: list[dict[str, Any]] = []
    if filter_col is not None:
        for r in clean_rows:
            if not bool(r.get(filter_col, False)):
                excluded.append(
                    {
                        **r,
                        "_partition": "excluded_subset",
                        "_fold": -1,
                        "_group_id": str(r["inchikey"]),
                        "_scaffold": "",
                        "_dedup_action": f"outside_{filter_col}",
                    }
                )

    dev_rows = [r for r in active_rows if str(r.get(official_col) or "") != "test"]
    test_rows = [r for r in active_rows if str(r.get(official_col) or "") == "test"]
    if not dev_rows or not test_rows:
        raise SplitNotPossibleError(
            f"Official split {official_col!r} in {task_id!r} lacks train or test rows"
        )

    # Preserve official fold IDs if column uses '0'..'4', else assign grouped 5-fold CV
    official_fold_vals = {str(r.get(official_col) or "") for r in dev_rows}
    has_official_folds = official_fold_vals.issubset({str(i) for i in range(n_folds)})

    # Group development rows by InChIKey so calibration never splits an InChIKey from train
    dev_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in dev_rows:
        dev_by_ik[str(r["inchikey"])].append(r)

    dev_iks = sorted(dev_by_ik.keys())
    rng = random.Random(seed)
    rng.shuffle(dev_iks)
    target_cal_rows = max(1, round(len(dev_rows) * calibration_fraction)) if calibration_fraction > 0 else 0
    cal_iks: set[str] = set()
    cal_cnt = 0
    for i, ik in enumerate(dev_iks):
        if target_cal_rows > 0 and cal_cnt < target_cal_rows and (len(dev_iks) - i) > n_folds:
            cal_iks.add(ik)
            cal_cnt += len(dev_by_ik[ik])

    train_dev_groups, _ = _prepare_groups(
        [r for ik in dev_iks if ik not in cal_iks for r in dev_by_ik[ik]],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )
    cal_dev_groups, _ = _prepare_groups(
        [r for ik in cal_iks for r in dev_by_ik[ik]],
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    ) if cal_iks else ([], [])

    test_by_ik: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in test_rows:
        test_by_ik[str(r["inchikey"])].append(r)
    test_groups, _ = _prepare_groups(
        test_rows,
        task_id=task_id,
        deduplicate_agreed=False,
        conflict_policy="keep_grouped",
    )

    assignments: list[tuple[_MoleculeGroup, str, int, str]] = []
    if has_official_folds:
        # Keep official fold assignments on a per-row basis while preserving grouped cal/test
        for g in train_dev_groups:
            # All rows in an official fold table keep their published fold value
            fold_vals = {int(str(r[official_col])) for r in g.rows}
            if len(fold_vals) == 1:
                assignments.append((g, "train", next(iter(fold_vals)), g.group_key))
            else:
                # Official split put same InChIKey across folds (e.g. totallyrandom); emit per-row split
                for r in g.rows:
                    single = _MoleculeGroup(
                        group_key=g.group_key,
                        inchikey=g.inchikey,
                        canonical_smiles=g.canonical_smiles,
                        scaffold_smiles=g.scaffold_smiles,
                        rows=(r,),
                        sort_target=g.sort_target,
                        max_year=g.max_year,
                        tax_groups=g.tax_groups,
                    )
                    assignments.append((single, "train", int(str(r[official_col])), g.group_key))
    else:
        fold_map = _assign_folds([[g] for g in train_dev_groups], n_folds=n_folds, seed=seed)
        for g in train_dev_groups:
            assignments.append((g, "train", fold_map[g.group_key], g.group_key))

    for g in cal_dev_groups:
        assignments.append((g, "calibration", -1, g.group_key))
    for g in test_groups:
        assignments.append((g, "test", -1, g.group_key))

    for g, _, _, _ in assignments:
        for r in g.rows:
            r["_dedup_action"] = "official_source_split"

    return _build_split_table(
        task_id=task_id,
        split_strategy=strategy_name,
        assignments=assignments,
        excluded_rows=excluded,
    )


def _save_split_table(table: pa.Table, destination: Path) -> dict[str, Any]:
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, destination, expected_columns=table.column_names
    )
    rows = table.to_pylist()
    counts = defaultdict(int)
    for r in rows:
        counts[r["partition"]] += 1
    return {
        "file": destination.name,
        "bytes": file_bytes,
        "sha256": sha256_str,
        "total_rows": re_read_rows,
        "partition_counts": dict(sorted(counts.items())),
    }


def build_all_splits(
    prepared_dir: Path,
    output_dir: Path,
    *,
    seed: int = DEFAULT_SEED,
    n_folds: int = DEFAULT_N_FOLDS,
) -> dict[str, Any]:
    """Generate versioned split Parquet tables for all prepared Week 02 tasks and audit them."""
    splits_dir = output_dir / "splits"
    splits_dir.mkdir(parents=True, exist_ok=True)
    saved_entries: list[dict[str, Any]] = []
    split_paths: list[Path] = []

    def emit(task_id: str, strategy: str, table: pa.Table) -> None:
        dest = splits_dir / f"{task_id}__{strategy}.parquet"
        meta = _save_split_table(table, dest)
        saved_entries.append({"task_id": task_id, "split_strategy": strategy, **meta})
        split_paths.append(dest)

    # 1. ApisTox: official MaxMin, Time, Random + molecule-grouped scaffold check
    apistox_path = prepared_dir / "apistox.parquet"
    if apistox_path.is_file():
        api_rows = pq.read_table(apistox_path).to_pylist()
        for col, name in (
            ("split_maxmin", "official_maxmin"),
            ("split_time", "official_time"),
            ("split_random", "official_random"),
        ):
            emit("apistox", name, official_split(api_rows, task_id="apistox", official_col=col, strategy_name=name, n_folds=n_folds, seed=seed))
        emit("apistox", "scaffold_murcko", scaffold_murcko_split(api_rows, task_id="apistox", n_folds=n_folds, seed=seed))

    # 2. ADORE: official t-F2F & a-CA2F splits (audited unchanged) + corrected molecule-grouped splits
    adore_path = prepared_dir / "adore.parquet"
    if adore_path.is_file():
        adore_rows = pq.read_table(adore_path).to_pylist()
        for f_col, col, name in (
            ("in_tf2f", "split_tf2f_scaffold_murcko", "official_tf2f_scaffold_murcko"),
            ("in_tf2f", "split_tf2f_occurrence", "official_tf2f_occurrence"),
            ("in_tf2f", "split_tf2f_random", "official_tf2f_random"),
            ("in_tf2f", "split_tf2f_totallyrandom", "official_tf2f_totallyrandom"),
            ("in_aca2f_same", "split_aca2f_same_occurrence", "official_aca2f_same"),
            ("in_aca2f_diff", "split_aca2f_diff_occurrence", "official_aca2f_diff"),
        ):
            emit(
                "adore",
                name,
                official_split(
                    adore_rows,
                    task_id="adore",
                    official_col=col,
                    strategy_name=name,
                    filter_col=f_col,
                    n_folds=n_folds,
                    seed=seed,
                ),
            )
        # Molecule-grouped corrected splits with 0 exact InChIKey overlap
        tf2f_only = [r for r in adore_rows if bool(r["in_tf2f"])]
        emit(
            "adore",
            "corrected_tf2f_occurrence",
            occurrence_split(
                tf2f_only,
                task_id="adore",
                strategy_name="corrected_tf2f_occurrence",
                n_folds=n_folds,
                seed=seed,
                deduplicate_agreed=False,
                conflict_policy="keep_grouped",
            ),
        )
        emit(
            "adore",
            "scaffold_murcko",
            scaffold_murcko_split(
                adore_rows,
                task_id="adore",
                n_folds=n_folds,
                seed=seed,
                deduplicate_agreed=False,
                conflict_policy="keep_grouped",
            ),
        )
        emit(
            "adore",
            "cross_taxa_ac2f_diff",
            cross_taxa_split(
                adore_rows,
                task_id="adore",
                target_taxon="fish",
                mode="diff",
                n_folds=n_folds,
                seed=seed,
            ),
        )

    # 3. Six TDC tasks: Bemis-Murcko scaffold split (primary) + MaxMin diversity check
    for tdc_task in ("dili", "herg", "ames", "ld50_zhu", "lipophilicity_az", "solubility_aqsoldb"):
        p = prepared_dir / f"{tdc_task}.parquet"
        if not p.is_file():
            continue
        tdc_rows = pq.read_table(p).to_pylist()
        emit(
            tdc_task,
            "scaffold_murcko",
            scaffold_murcko_split(tdc_rows, task_id=tdc_task, n_folds=n_folds, seed=seed),
        )

    # Run leakage & Tanimoto novelty audit across all emitted split files
    audit_json = output_dir / "split_audit_report.json"
    audit_md = output_dir / "split_audit_report.md"
    audit_sims = output_dir / "held_out_tanimoto_similarities.parquet"
    audit_payload = run_split_audit(
        split_paths,
        audit_json,
        audit_md,
        output_sims_parquet=audit_sims,
    )

    manifest = {
        "schema_version": SPLIT_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "seed": seed,
        "n_folds": n_folds,
        "unsplit_catalogs": [
            {
                "task_id": "lotus_plantae",
                "reason": "Unlabeled natural-product catalog; reserved for Week 10 OOD check and Week 13 screening.",
            }
        ],
        "splits": saved_entries,
        "audit_report_json": audit_json.name,
        "audit_report_md": audit_md.name,
        "held_out_similarities_parquet": audit_sims.name,
        "audit_summary": {
            "total_checks": audit_payload["total_checks"],
            "passed_checks": audit_payload["passed_checks"],
            "failed_checks": audit_payload["failed_checks"],
            "empty_novel_slices": audit_payload["empty_novel_slices"],
        },
    }
    manifest_path = output_dir / "split_manifest.json"
    tmp = manifest_path.with_name(manifest_path.name + ".tmp")
    try:
        tmp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        tmp.replace(manifest_path)
    finally:
        tmp.unlink(missing_ok=True)
    return manifest


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-split`."""
    parser = argparse.ArgumentParser(
        description="Build versioned row-to-split Parquet tables and run the Tanimoto leakage audit."
    )
    parser.add_argument(
        "--prepared-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
        help="Directory holding Week 02 prepared Parquet tables",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03"),
        help="Directory for Week 03 split tables and audit reports",
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--n-folds", type=int, default=DEFAULT_N_FOLDS)
    args = parser.parse_args(argv)
    try:
        manifest = build_all_splits(
            args.prepared_dir,
            args.output_dir,
            seed=args.seed,
            n_folds=args.n_folds,
        )
    except (OSError, ValueError) as exc:
        print(f"split generation failed: {exc}", file=sys.stderr)
        return 1

    s = manifest["audit_summary"]
    print(
        f"Generated {len(manifest['splits'])} split tables ({manifest['schema_version']}). "
        f"Audit: {s['passed_checks']}/{s['total_checks']} passed zero-overlap gate, "
        f"{s['failed_checks']} failed (legacy source splits), {s['empty_novel_slices']} empty novel slices."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
