"""Pairwise Tanimoto leakage audit gate for Week 03 (reused by Week 14 `verdemol audit`)."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

MORGAN_RADIUS = 3
MORGAN_NBITS = 2048
NOVEL_TANIMOTO_THRESHOLD = 0.60

_MORGAN_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    radius=MORGAN_RADIUS, fpSize=MORGAN_NBITS
)


@dataclass(frozen=True)
class PairwiseAuditSummary:
    """Leakage and similarity distribution summary between training and held-out rows."""

    task_id: str
    split_strategy: str
    split_version: str
    comparison: str
    train_row_count: int
    train_unique_inchikeys: int
    held_out_row_count: int
    held_out_unique_inchikeys: int
    exact_inchikey_overlap_count: int
    overlapping_inchikeys_sample: tuple[str, ...]
    exact_canonical_smiles_overlap_count: int
    nonempty_scaffold_overlap_count: int
    novel_threshold: float
    novel_slice_count: int
    novel_slice_fraction: float
    novel_slice_empty: bool
    identical_fingerprint_count: int
    similarity_min: float | None
    similarity_median: float | None
    similarity_mean: float | None
    similarity_p90: float | None
    similarity_max: float | None
    gate_passed: bool
    notes: str


def compute_morgan_fingerprint(smiles: str) -> DataStructs.ExplicitBitVect:
    """Compute a Morgan fingerprint (radius 3, 2048 bits) from a SMILES string."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for fingerprint calculation: {smiles!r}")
    return _MORGAN_GENERATOR.GetFingerprint(mol)


def compute_bemis_murcko_scaffold(smiles: str) -> str:
    """Return canonical Bemis–Murcko scaffold SMILES, or empty string for acyclic molecules."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for scaffold calculation: {smiles!r}")
    return MurckoScaffold.MurckoScaffoldSmiles(mol=mol)


def _cached_fingerprints(
    rows: Sequence[Mapping[str, Any]],
    fp_cache: dict[str, DataStructs.ExplicitBitVect],
) -> list[DataStructs.ExplicitBitVect]:
    fps: list[DataStructs.ExplicitBitVect] = []
    for row in rows:
        sm = str(row["canonical_smiles"])
        key = str(row.get("inchikey") or sm)
        fp = fp_cache.get(key)
        if fp is None:
            fp = compute_morgan_fingerprint(sm)
            fp_cache[key] = fp
        fps.append(fp)
    return fps


def _cached_scaffolds(
    rows: Sequence[Mapping[str, Any]],
    scaffold_cache: dict[str, str],
) -> set[str]:
    scaffolds: set[str] = set()
    for row in rows:
        existing = row.get("scaffold_smiles")
        if isinstance(existing, str) and not existing.startswith("acyclic:"):
            scaf = existing
        else:
            sm = str(row["canonical_smiles"])
            key = str(row.get("inchikey") or sm)
            scaf = scaffold_cache.get(key)
            if scaf is None:
                scaf = compute_bemis_murcko_scaffold(sm)
                scaffold_cache[key] = scaf
        if scaf:
            scaffolds.add(scaf)
    return scaffolds


def audit_partition_pair(
    train_rows: Sequence[Mapping[str, Any]],
    held_out_rows: Sequence[Mapping[str, Any]],
    *,
    task_id: str,
    split_strategy: str,
    split_version: str = "week-03.v1",
    comparison: str = "train_vs_test",
    novel_threshold: float = NOVEL_TANIMOTO_THRESHOLD,
    fp_cache: dict[str, DataStructs.ExplicitBitVect] | None = None,
    scaffold_cache: dict[str, str] | None = None,
) -> tuple[PairwiseAuditSummary, list[dict[str, Any]]]:
    """Audit exact molecule overlap and max-Tanimoto similarity against `train_rows`."""
    if not (0.0 < novel_threshold <= 1.0):
        raise ValueError(f"novel_threshold must be in (0, 1], got {novel_threshold}")
    fp_cache = fp_cache if fp_cache is not None else {}
    scaffold_cache = scaffold_cache if scaffold_cache is not None else {}

    train_iks = {str(r["inchikey"]) for r in train_rows}
    held_iks = {str(r["inchikey"]) for r in held_out_rows}
    overlap_iks = sorted(train_iks & held_iks)

    train_smiles = {str(r["canonical_smiles"]) for r in train_rows}
    held_smiles = {str(r["canonical_smiles"]) for r in held_out_rows}
    smiles_overlap = len(train_smiles & held_smiles)

    train_scaffolds = _cached_scaffolds(train_rows, scaffold_cache)
    held_scaffolds = _cached_scaffolds(held_out_rows, scaffold_cache)
    scaffold_overlap = len(train_scaffolds & held_scaffolds)

    if not train_rows or not held_out_rows:
        summary = PairwiseAuditSummary(
            task_id=task_id,
            split_strategy=split_strategy,
            split_version=split_version,
            comparison=comparison,
            train_row_count=len(train_rows),
            train_unique_inchikeys=len(train_iks),
            held_out_row_count=len(held_out_rows),
            held_out_unique_inchikeys=len(held_iks),
            exact_inchikey_overlap_count=len(overlap_iks),
            overlapping_inchikeys_sample=tuple(overlap_iks[:10]),
            exact_canonical_smiles_overlap_count=smiles_overlap,
            nonempty_scaffold_overlap_count=scaffold_overlap,
            novel_threshold=novel_threshold,
            novel_slice_count=0,
            novel_slice_fraction=0.0,
            novel_slice_empty=True,
            identical_fingerprint_count=0,
            similarity_min=None,
            similarity_median=None,
            similarity_mean=None,
            similarity_p90=None,
            similarity_max=None,
            gate_passed=False,
            notes="Empty train or held-out partition; cannot pass leakage gate.",
        )
        return summary, []

    # Deduplicate reference training fingerprints by InChIKey for fast bulk comparison
    train_unique_fps: list[DataStructs.ExplicitBitVect] = []
    seen_tr_keys: set[str] = set()
    for row in train_rows:
        sm = str(row["canonical_smiles"])
        key = str(row.get("inchikey") or sm)
        if key in seen_tr_keys:
            continue
        seen_tr_keys.add(key)
        fp = fp_cache.get(key)
        if fp is None:
            fp = compute_morgan_fingerprint(sm)
            fp_cache[key] = fp
        train_unique_fps.append(fp)

    held_fps = _cached_fingerprints(held_out_rows, fp_cache)
    max_sims: list[float] = []
    per_row_sims: list[dict[str, Any]] = []
    for row, h_fp in zip(held_out_rows, held_fps, strict=True):
        sims = DataStructs.BulkTanimotoSimilarity(h_fp, train_unique_fps)
        max_sim = float(max(sims)) if sims else 0.0
        max_sims.append(max_sim)
        per_row_sims.append(
            {
                "row_id": str(row.get("row_id", "")),
                "task_id": task_id,
                "split_strategy": split_strategy,
                "comparison": comparison,
                "partition": str(row.get("partition", "")),
                "inchikey": str(row["inchikey"]),
                "max_tanimoto_to_train": max_sim,
                "in_novel_slice_lt_060": max_sim < novel_threshold,
            }
        )

    arr = np.asarray(max_sims, dtype=np.float64)
    novel_count = int(np.sum(arr < novel_threshold))
    identical_fp_count = int(np.sum(arr >= 1.0 - 1e-9))
    novel_fraction = novel_count / len(held_out_rows)
    novel_empty = novel_count == 0
    gate_passed = len(overlap_iks) == 0

    note_parts: list[str] = []
    if gate_passed:
        note_parts.append("Zero exact InChIKey overlap.")
    else:
        note_parts.append(
            f"LEAKAGE DETECTED: {len(overlap_iks)} exact InChIKey(s) appear in both partitions."
        )
    if novel_empty:
        note_parts.append(
            f"Held-out novel slice (< {novel_threshold:.2f}) has 0 rows; do not report an empty subset as a score."
        )

    summary = PairwiseAuditSummary(
        task_id=task_id,
        split_strategy=split_strategy,
        split_version=split_version,
        comparison=comparison,
        train_row_count=len(train_rows),
        train_unique_inchikeys=len(train_iks),
        held_out_row_count=len(held_out_rows),
        held_out_unique_inchikeys=len(held_iks),
        exact_inchikey_overlap_count=len(overlap_iks),
        overlapping_inchikeys_sample=tuple(overlap_iks[:10]),
        exact_canonical_smiles_overlap_count=smiles_overlap,
        nonempty_scaffold_overlap_count=scaffold_overlap,
        novel_threshold=novel_threshold,
        novel_slice_count=novel_count,
        novel_slice_fraction=novel_fraction,
        novel_slice_empty=novel_empty,
        identical_fingerprint_count=identical_fp_count,
        similarity_min=float(np.min(arr)),
        similarity_median=float(np.median(arr)),
        similarity_mean=float(np.mean(arr)),
        similarity_p90=float(np.percentile(arr, 90)),
        similarity_max=float(np.max(arr)),
        gate_passed=gate_passed,
        notes=" ".join(note_parts),
    )
    return summary, per_row_sims


def audit_split_table(
    source: Path | Sequence[Mapping[str, Any]],
    *,
    include_calibration_checks: bool = True,
    novel_threshold: float = NOVEL_TANIMOTO_THRESHOLD,
    fp_cache: dict[str, DataStructs.ExplicitBitVect] | None = None,
    scaffold_cache: dict[str, str] | None = None,
) -> tuple[list[PairwiseAuditSummary], list[dict[str, Any]]]:
    """Audit all active partitions (`train` vs `test`, plus `calibration` if present) of a split table."""
    if isinstance(source, Path):
        rows = pq.read_table(source).to_pylist()
    else:
        rows = list(source)
    if not rows:
        raise ValueError("Split table contains no rows")

    task_id = str(rows[0]["task_id"])
    split_strategy = str(rows[0]["split_strategy"])
    split_version = str(rows[0].get("split_version", "week-03.v1"))

    train_rows = [r for r in rows if r["partition"] == "train"]
    cal_rows = [r for r in rows if r["partition"] == "calibration"]
    test_rows = [r for r in rows if r["partition"] == "test"]

    fp_cache = fp_cache if fp_cache is not None else {}
    scaffold_cache = scaffold_cache if scaffold_cache is not None else {}

    summaries: list[PairwiseAuditSummary] = []
    sim_rows: list[dict[str, Any]] = []

    test_summary, test_sims = audit_partition_pair(
        train_rows,
        test_rows,
        task_id=task_id,
        split_strategy=split_strategy,
        split_version=split_version,
        comparison="train_vs_test",
        novel_threshold=novel_threshold,
        fp_cache=fp_cache,
        scaffold_cache=scaffold_cache,
    )
    summaries.append(test_summary)
    sim_rows.extend(test_sims)

    if include_calibration_checks and cal_rows:
        cal_summary, cal_sims = audit_partition_pair(
            train_rows,
            cal_rows,
            task_id=task_id,
            split_strategy=split_strategy,
            split_version=split_version,
            comparison="train_vs_calibration",
            novel_threshold=novel_threshold,
            fp_cache=fp_cache,
            scaffold_cache=scaffold_cache,
        )
        summaries.append(cal_summary)
        sim_rows.extend(cal_sims)

        cal_test_summary, _ = audit_partition_pair(
            cal_rows,
            test_rows,
            task_id=task_id,
            split_strategy=split_strategy,
            split_version=split_version,
            comparison="calibration_vs_test",
            novel_threshold=novel_threshold,
            fp_cache=fp_cache,
            scaffold_cache=scaffold_cache,
        )
        summaries.append(cal_test_summary)

    # Check internal 5-fold InChIKey leakage among training rows
    folds = sorted({int(r["fold"]) for r in train_rows if int(r["fold"]) >= 0})
    if len(folds) > 1:
        fold_sets = [
            {str(r["inchikey"]) for r in train_rows if int(r["fold"]) == f}
            for f in folds
        ]
        seen_fold_iks: set[str] = set()
        cross_fold_overlap = 0
        for fs in fold_sets:
            cross_fold_overlap += len(seen_fold_iks & fs)
            seen_fold_iks |= fs
        if cross_fold_overlap > 0:
            # Mark train_vs_test summary failed if internal CV folds share InChIKeys
            first = summaries[0]
            summaries[0] = PairwiseAuditSummary(
                **{
                    **asdict(first),
                    "gate_passed": False,
                    "notes": f"{first.notes} CV FOLD LEAKAGE: {cross_fold_overlap} overlapping InChIKeys across folds.",
                }
            )

    return summaries, sim_rows


def _write_text_atomic(content: str, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    try:
        temporary.write_text(content, encoding="utf-8")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def write_audit_reports(
    summaries: Sequence[PairwiseAuditSummary],
    output_json: Path,
    output_md: Path,
    *,
    per_row_sims: Sequence[Mapping[str, Any]] | None = None,
    output_sims_parquet: Path | None = None,
) -> dict[str, Any]:
    """Write `audit-splits` JSON and Markdown reports (and optional per-row similarity Parquet)."""
    passed_count = sum(1 for s in summaries if s.gate_passed)
    failed_count = len(summaries) - passed_count
    empty_novel_count = sum(1 for s in summaries if s.novel_slice_empty)

    payload: dict[str, Any] = {
        "schema_version": "week-03-audit.v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "morgan_radius": MORGAN_RADIUS,
        "morgan_nbits": MORGAN_NBITS,
        "novel_tanimoto_threshold": NOVEL_TANIMOTO_THRESHOLD,
        "total_checks": len(summaries),
        "passed_checks": passed_count,
        "failed_checks": failed_count,
        "empty_novel_slices": empty_novel_count,
        "results": [
            {
                **asdict(s),
                "overlapping_inchikeys_sample": list(s.overlapping_inchikeys_sample),
            }
            for s in summaries
        ],
    }
    _write_text_atomic(json.dumps(payload, indent=2) + "\n", output_json)

    lines = [
        "# Split Leakage & Tanimoto Novelty Audit Report",
        "",
        f"- **Generated (UTC):** `{payload['generated_at_utc']}`",
        f"- **Fingerprint:** Morgan radius `{MORGAN_RADIUS}`, `{MORGAN_NBITS}` bits (Tanimoto similarity)",
        f"- **Novel slice threshold:** max similarity to training `< {NOVEL_TANIMOTO_THRESHOLD:.2f}`",
        f"- **Checks run:** `{len(summaries)}` (`{passed_count}` passed zero-overlap gate, `{failed_count}` failed, `{empty_novel_count}` empty novel slices)",
        "",
        "| Task | Strategy | Comparison | Train (uniq IK) | Held-out | IK overlap | Scaffold overlap | Novel `<0.60` | Median sim | Max sim | Gate |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for s in summaries:
        med = f"{s.similarity_median:.3f}" if s.similarity_median is not None else "n/a"
        mx = f"{s.similarity_max:.3f}" if s.similarity_max is not None else "n/a"
        novel_str = f"{s.novel_slice_count}/{s.held_out_row_count} ({100*s.novel_slice_fraction:.1f}%)"
        if s.novel_slice_empty:
            novel_str += " [EMPTY]"
        gate_str = "PASS" if s.gate_passed else "FAIL"
        lines.append(
            f"| `{s.task_id}` | `{s.split_strategy}` | `{s.comparison}` | "
            f"{s.train_row_count:,} ({s.train_unique_inchikeys:,}) | {s.held_out_row_count:,} | "
            f"{s.exact_inchikey_overlap_count:,} | {s.nonempty_scaffold_overlap_count:,} | "
            f"{novel_str} | {med} | {mx} | **{gate_str}** |"
        )
    lines.append("")
    failing = [s for s in summaries if not s.gate_passed or s.novel_slice_empty]
    if failing:
        lines.append("## Findings & Warnings")
        for s in failing:
            lines.append(f"- **`{s.task_id}` (`{s.split_strategy}`, `{s.comparison}`):** {s.notes}")
        lines.append("")

    _write_text_atomic("\n".join(lines), output_md)

    if output_sims_parquet is not None and per_row_sims is not None:
        schema = pa.schema(
            [
                pa.field("row_id", pa.string(), nullable=False),
                pa.field("task_id", pa.string(), nullable=False),
                pa.field("split_strategy", pa.string(), nullable=False),
                pa.field("comparison", pa.string(), nullable=False),
                pa.field("partition", pa.string(), nullable=False),
                pa.field("inchikey", pa.string(), nullable=False),
                pa.field("max_tanimoto_to_train", pa.float64(), nullable=False),
                pa.field("in_novel_slice_lt_060", pa.bool_(), nullable=False),
            ]
        )
        table = pa.Table.from_pylist(list(per_row_sims), schema=schema)
        output_sims_parquet.parent.mkdir(parents=True, exist_ok=True)
        tmp = output_sims_parquet.with_name(output_sims_parquet.name + ".tmp")
        try:
            pq.write_table(table, tmp, compression="zstd")
            tmp.replace(output_sims_parquet)
        finally:
            tmp.unlink(missing_ok=True)

    return payload


def run_split_audit(
    split_files: Sequence[Path],
    output_json: Path,
    output_md: Path,
    *,
    include_calibration_checks: bool = True,
    novel_threshold: float = NOVEL_TANIMOTO_THRESHOLD,
    output_sims_parquet: Path | None = None,
) -> dict[str, Any]:
    """Audit one or more split Parquet files and save JSON + Markdown reports."""
    if not split_files:
        raise ValueError("No split Parquet files supplied to audit")
    fp_cache: dict[str, DataStructs.ExplicitBitVect] = {}
    scaffold_cache: dict[str, str] = {}
    all_summaries: list[PairwiseAuditSummary] = []
    all_sims: list[dict[str, Any]] = []

    for split_path in sorted(split_files):
        summaries, sims = audit_split_table(
            split_path,
            include_calibration_checks=include_calibration_checks,
            novel_threshold=novel_threshold,
            fp_cache=fp_cache,
            scaffold_cache=scaffold_cache,
        )
        all_summaries.extend(summaries)
        all_sims.extend(sims)

    return write_audit_reports(
        all_summaries,
        output_json,
        output_md,
        per_row_sims=all_sims if output_sims_parquet is not None else None,
        output_sims_parquet=output_sims_parquet,
    )


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-audit-splits` (reused by `verdemol audit`)."""
    parser = argparse.ArgumentParser(
        description="Audit row-to-split Parquet tables for exact InChIKey leakage and Tanimoto novelty."
    )
    parser.add_argument(
        "--splits-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/splits"),
        help="Directory containing split assignment *.parquet files",
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/split_audit_report.json"),
        help="Output JSON report path",
    )
    parser.add_argument(
        "--output-md",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/split_audit_report.md"),
        help="Output Markdown summary path",
    )
    parser.add_argument(
        "--output-sims-parquet",
        type=Path,
        default=None,
        help="Optional Parquet output recording per-row max Tanimoto similarity to training",
    )
    parser.add_argument(
        "--fail-on-leakage",
        action="store_true",
        help="Exit with code 1 if any audited split fails the zero-InChIKey-overlap gate",
    )
    args = parser.parse_args(argv)
    try:
        split_files = sorted(args.splits_dir.glob("*.parquet"))
        payload = run_split_audit(
            split_files,
            args.output_json,
            args.output_md,
            output_sims_parquet=args.output_sims_parquet,
        )
    except (OSError, ValueError) as exc:
        print(f"split audit failed: {exc}", file=sys.stderr)
        return 1

    print(
        f"Audited {payload['total_checks']} split comparisons: "
        f"{payload['passed_checks']} passed, {payload['failed_checks']} failed, "
        f"{payload['empty_novel_slices']} empty novel slices."
    )
    if args.fail_on_leakage and payload["failed_checks"] > 0:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
