"""Leak-free Tier-0 sanity baselines and feature-split alignment evaluation (Week 04)."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence
import warnings

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import ConstantInputWarning, spearmanr
from sklearn.dummy import DummyClassifier, DummyRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import average_precision_score, balanced_accuracy_score, mean_absolute_error, roc_auc_score, root_mean_squared_error
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from verdemol.data.fetchers import TASK_SPECS, write_parquet_verified
from verdemol.features.registry import align_features_to_split

BASELINE_VERSION = "week-04.v1"

DEFAULT_BASELINE_MODEL_SPECS: tuple[tuple[str, str], ...] = (
    ("dummy", "atom_counts"),
    ("atom_counts_linear", "atom_counts"),
    ("rdkit2d_linear", "rdkit2d"),
    ("maccs_linear", "maccs"),
    ("ecfp4_linear", "ecfp4"),
)

DEFAULT_SPLIT_TARGETS: tuple[tuple[str, str], ...] = (
    ("apistox", "official_maxmin"),
    ("apistox", "official_time"),
    ("apistox", "official_random"),
    ("apistox", "scaffold_murcko"),
    ("adore", "official_tf2f_scaffold_murcko"),
    ("adore", "corrected_tf2f_occurrence"),
    ("adore", "scaffold_murcko"),
    ("adore", "cross_taxa_ac2f_diff"),
    ("dili", "scaffold_murcko"),
    ("herg", "scaffold_murcko"),
    ("ames", "scaffold_murcko"),
    ("ld50_zhu", "scaffold_murcko"),
    ("lipophilicity_az", "scaffold_murcko"),
    ("solubility_aqsoldb", "scaffold_murcko"),
)


@dataclass(frozen=True)
class BaselineMetricRow:
    """Single task × split × baseline summary metric row."""

    task_id: str
    task_type: str
    split_strategy: str
    split_version: str
    model_name: str
    featurizer_name: str
    cache_key: str
    primary_metric_name: str
    train_rows: int
    calibration_rows: int
    test_rows: int
    novel_test_rows: int
    oof_primary: float | None
    oof_secondary_a: float | None
    oof_secondary_b: float | None
    test_primary: float | None
    test_secondary_a: float | None
    test_secondary_b: float | None
    novel_test_primary: float | None
    notes: str


def _build_estimator(model_name: str, task_type: str) -> Any:
    if task_type == "binary":
        if model_name == "dummy":
            return DummyClassifier(strategy="most_frequent")
        c_val = 0.1 if model_name in ("ecfp4_linear", "maccs_linear") else 1.0
        return Pipeline(
            [
                ("imputer", SimpleImputer(strategy="median", keep_empty_features=True)),
                ("scaler", StandardScaler()),
                ("estimator", LogisticRegression(C=c_val, max_iter=1000, random_state=42)),
            ]
        )
    if task_type == "regression":
        if model_name == "dummy":
            return DummyRegressor(strategy="median")
        alpha = 10.0 if model_name in ("ecfp4_linear", "maccs_linear") else 1.0
        return Pipeline(
            [
                ("imputer", SimpleImputer(strategy="median", keep_empty_features=True)),
                ("scaler", StandardScaler()),
                ("estimator", Ridge(alpha=alpha, solver="lsqr", tol=1e-4, random_state=42)),
            ]
        )
    raise ValueError(f"Unsupported task_type {task_type!r}")


def _compute_task_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    *,
    task_type: str,
) -> tuple[float | None, float | None, float | None, str]:
    if len(y_true) == 0:
        return None, None, None, "empty evaluation slice"
    if task_type == "binary":
        if len(np.unique(y_true)) < 2:
            return None, None, None, "single class in slice; AUROC undefined"
        auc = float(roc_auc_score(y_true, y_pred))
        ap = float(average_precision_score(y_true, y_pred))
        bacc = float(balanced_accuracy_score(y_true, (y_pred >= 0.5).astype(int)))
        return auc, ap, bacc, ""

    mae = float(mean_absolute_error(y_true, y_pred))
    rmse = float(root_mean_squared_error(y_true, y_pred))
    note = ""
    if np.allclose(y_pred, y_pred[0]):
        sp = None
        note = "constant predictions; Spearman undefined"
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConstantInputWarning)
            corr = float(spearmanr(y_true, y_pred).statistic)
        sp = corr if np.isfinite(corr) else None
    return mae, sp, rmse, note


def _predict_values(estimator: Any, X: np.ndarray, *, task_type: str) -> np.ndarray:
    if task_type == "binary":
        probs = estimator.predict_proba(X)
        if probs.shape[1] == 1:
            cls = int(estimator.classes_[0])
            return np.full(len(X), 1.0 if cls == 1 else 0.0, dtype=np.float64)
        idx = list(estimator.classes_).index(1)
        return np.asarray(probs[:, idx], dtype=np.float64)
    return np.asarray(estimator.predict(X), dtype=np.float64)


def evaluate_split_baseline(
    prepared_parquet: Path,
    split_parquet: Path,
    cache_dir: Path,
    *,
    model_name: str,
    featurizer_name: str,
    task_type: str,
    novel_test_row_ids: set[str] | None = None,
) -> tuple[BaselineMetricRow, list[dict[str, Any]]]:
    """Run fold-strict 5-fold OOF CV plus frozen single-shot test evaluation for one baseline."""
    aligned = align_features_to_split(
        prepared_parquet,
        split_parquet,
        cache_dir,
        featurizer_name,
        include_excluded=False,
    )
    partitions = np.asarray(aligned.partitions)
    folds = aligned.folds
    y = aligned.targets
    X = aligned.X.astype(np.float32, copy=False)

    train_mask = partitions == "train"
    cal_mask = partitions == "calibration"
    test_mask = partitions == "test"

    unique_folds = sorted(int(f) for f in set(folds[train_mask]) if int(f) >= 0)
    if len(unique_folds) < 2:
        raise ValueError(
            f"Need >= 2 CV folds in train partition for {aligned.task_id}/{aligned.split_strategy}"
        )

    oof_preds = np.full(len(y), np.nan, dtype=np.float64)
    for f in unique_folds:
        fit_mask = train_mask & (folds != f)
        val_mask = train_mask & (folds == f)
        if not np.any(fit_mask) or not np.any(val_mask):
            continue
        est = _build_estimator(model_name, task_type)
        est.fit(X[fit_mask], y[fit_mask])
        oof_preds[val_mask] = _predict_values(est, X[val_mask], task_type=task_type)

    if np.isnan(oof_preds[train_mask]).any():
        raise RuntimeError(
            f"Unscored train rows remaining in OOF predictions for {aligned.task_id}/{aligned.split_strategy}"
        )

    oof_a, oof_b, oof_c, note_oof = _compute_task_metrics(
        y[train_mask], oof_preds[train_mask], task_type=task_type
    )

    # Fit once strictly on full train folds (0..4) for frozen read-only test evaluation
    # Calibration rows stay completely untouched here until Week 09.
    final_est = _build_estimator(model_name, task_type)
    final_est.fit(X[train_mask], y[train_mask])
    test_preds = _predict_values(final_est, X[test_mask], task_type=task_type) if np.any(test_mask) else np.empty(0)
    te_a, te_b, te_c, note_te = _compute_task_metrics(y[test_mask], test_preds, task_type=task_type)

    novel_primary: float | None = None
    novel_count = 0
    if novel_test_row_ids is not None and np.any(test_mask):
        te_row_ids = [aligned.row_ids[i] for i in np.where(test_mask)[0]]
        te_novel_idx = np.asarray([rid in novel_test_row_ids for rid in te_row_ids], dtype=bool)
        novel_count = int(te_novel_idx.sum())
        if novel_count > 0:
            nov_a, _, _, _ = _compute_task_metrics(
                y[test_mask][te_novel_idx], test_preds[te_novel_idx], task_type=task_type
            )
            novel_primary = nov_a

    combined_notes = "; ".join(n for n in (note_oof, note_te) if n)
    metric_row = BaselineMetricRow(
        task_id=aligned.task_id,
        task_type=task_type,
        split_strategy=aligned.split_strategy,
        split_version=aligned.split_version,
        model_name=model_name,
        featurizer_name=aligned.featurizer_name,
        cache_key=aligned.cache_key,
        primary_metric_name="roc_auc" if task_type == "binary" else "mae",
        train_rows=int(train_mask.sum()),
        calibration_rows=int(cal_mask.sum()),
        test_rows=int(test_mask.sum()),
        novel_test_rows=novel_count,
        oof_primary=oof_a,
        oof_secondary_a=oof_b,
        oof_secondary_b=oof_c,
        test_primary=te_a,
        test_secondary_a=te_b,
        test_secondary_b=te_c,
        novel_test_primary=novel_primary,
        notes=combined_notes,
    )

    oof_records: list[dict[str, Any]] = []
    for idx in np.where(train_mask)[0]:
        oof_records.append(
            {
                "row_id": aligned.row_ids[idx],
                "task_id": aligned.task_id,
                "split_strategy": aligned.split_strategy,
                "split_version": aligned.split_version,
                "model_name": model_name,
                "featurizer_name": aligned.featurizer_name,
                "partition": "train",
                "fold": int(folds[idx]),
                "target": float(y[idx]),
                "prediction": float(oof_preds[idx]),
            }
        )
    return metric_row, oof_records


def _load_novel_test_index(sims_parquet: Path | None) -> dict[tuple[str, str], set[str]]:
    if sims_parquet is None or not sims_parquet.is_file():
        return {}
    tbl = pq.read_table(
        sims_parquet,
        columns=["task_id", "split_strategy", "comparison", "row_id", "in_novel_slice_lt_060"],
    )
    out: dict[tuple[str, str], set[str]] = {}
    for row in tbl.to_pylist():
        if row["comparison"] == "train_vs_test" and bool(row["in_novel_slice_lt_060"]):
            out.setdefault((str(row["task_id"]), str(row["split_strategy"])), set()).add(
                str(row["row_id"])
            )
    return out


def run_all_baselines(
    prepared_dir: Path,
    splits_dir: Path,
    cache_dir: Path,
    output_dir: Path,
    *,
    sims_parquet: Path | None = None,
    split_targets: Sequence[tuple[str, str]] = DEFAULT_SPLIT_TARGETS,
    model_specs: Sequence[tuple[str, str]] = DEFAULT_BASELINE_MODEL_SPECS,
) -> dict[str, Any]:
    """Run all Tier-0 baselines across curated Week 03 splits and save summary + OOF Parquet."""
    output_dir.mkdir(parents=True, exist_ok=True)
    novel_map = _load_novel_test_index(sims_parquet)

    metric_rows: list[BaselineMetricRow] = []
    all_oof_records: list[dict[str, Any]] = []

    for task_id, split_strategy in split_targets:
        prep_path = prepared_dir / f"{task_id}.parquet"
        split_path = splits_dir / f"{task_id}__{split_strategy}.parquet"
        if not prep_path.is_file() or not split_path.is_file():
            continue
        task_type = TASK_SPECS[task_id].task_type
        novel_ids = novel_map.get((task_id, split_strategy))
        for model_name, featurizer_name in model_specs:
            row, oof_recs = evaluate_split_baseline(
                prep_path,
                split_path,
                cache_dir,
                model_name=model_name,
                featurizer_name=featurizer_name,
                task_type=task_type,
                novel_test_row_ids=novel_ids,
            )
            metric_rows.append(row)
            all_oof_records.extend(oof_recs)

    if not metric_rows:
        raise ValueError("No split tables matched baseline evaluation targets")

    # Write CSV summary
    csv_path = output_dir / "baseline_metrics.csv"
    fieldnames = list(asdict(metric_rows[0]).keys())
    tmp_csv = csv_path.with_name(csv_path.name + ".tmp")
    try:
        with tmp_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            for r in metric_rows:
                writer.writerow(asdict(r))
        tmp_csv.replace(csv_path)
    finally:
        tmp_csv.unlink(missing_ok=True)

    # Write Markdown report
    md_lines = [
        "# Week 04 Tier-0 Sanity Baselines Report",
        "",
        f"- **Generated (UTC):** `{datetime.now(timezone.utc).isoformat()}`",
        f"- **Schema version:** `{BASELINE_VERSION}`",
        "- **Protocol:** Preprocessing (`SimpleImputer(median)` + `StandardScaler`) and linear models (`LogisticRegression` / `Ridge`) fit strictly inside `train` CV folds `0..4`; held-out `test` metrics come from a single frozen fit on `train` with zero parameter tuning and unused `calibration`.",
        "",
        "| Task | Split | Model | Featurizer | Primary metric | OOF primary | OOF sec (AP / Spearman) | Test primary | Test sec | Novel `<0.60` primary |",
        "|---|---|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in metric_rows:
        def _fmt(v: float | None) -> str:
            return f"{v:.3f}" if v is not None else "n/a"

        sec_label = "AP" if r.task_type == "binary" else "Spearman"
        md_lines.append(
            f"| `{r.task_id}` | `{r.split_strategy}` | `{r.model_name}` | `{r.featurizer_name}` | "
            f"`{r.primary_metric_name}` ({sec_label}) | {_fmt(r.oof_primary)} | {_fmt(r.oof_secondary_a)} | "
            f"{_fmt(r.test_primary)} | {_fmt(r.test_secondary_a)} | {_fmt(r.novel_test_primary)} |"
        )
    md_path = output_dir / "baseline_report.md"
    tmp_md = md_path.with_name(md_path.name + ".tmp")
    try:
        tmp_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
        tmp_md.replace(md_path)
    finally:
        tmp_md.unlink(missing_ok=True)

    # Write OOF predictions Parquet for Week 05 comparison
    oof_schema = pa.schema(
        [
            pa.field("row_id", pa.string(), nullable=False),
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("split_strategy", pa.string(), nullable=False),
            pa.field("split_version", pa.string(), nullable=False),
            pa.field("model_name", pa.string(), nullable=False),
            pa.field("featurizer_name", pa.string(), nullable=False),
            pa.field("partition", pa.string(), nullable=False),
            pa.field("fold", pa.int32(), nullable=False),
            pa.field("target", pa.float64(), nullable=False),
            pa.field("prediction", pa.float64(), nullable=False),
        ]
    )
    oof_tbl = pa.Table.from_pylist(all_oof_records, schema=oof_schema)
    oof_path = output_dir / "baseline_oof_predictions.parquet"
    oof_rows, oof_bytes, oof_sha = write_parquet_verified(
        oof_tbl, oof_path, expected_columns=tuple(oof_schema.names)
    )

    payload = {
        "schema_version": BASELINE_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "run_count": len(metric_rows),
        "oof_predictions_parquet": oof_path.name,
        "oof_predictions_rows": oof_rows,
        "oof_predictions_bytes": oof_bytes,
        "oof_predictions_sha256": oof_sha,
        "metrics": [asdict(r) for r in metric_rows],
    }
    json_path = output_dir / "baseline_metrics.json"
    tmp_json = json_path.with_name(json_path.name + ".tmp")
    try:
        tmp_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        tmp_json.replace(json_path)
    finally:
        tmp_json.unlink(missing_ok=True)
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-baselines`."""
    parser = argparse.ArgumentParser(
        description="Run fold-strict Tier-0 sanity baselines on Week 02/03 tables and cached features."
    )
    parser.add_argument(
        "--prepared-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
    )
    parser.add_argument(
        "--splits-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/splits"),
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-04/features_cache"),
    )
    parser.add_argument(
        "--sims-parquet",
        type=Path,
        default=Path("reference-implementation/artifacts/week-03/held_out_tanimoto_similarities.parquet"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-04"),
    )
    args = parser.parse_args(argv)
    try:
        payload = run_all_baselines(
            args.prepared_dir,
            args.splits_dir,
            args.cache_dir,
            args.output_dir,
            sims_parquet=args.sims_parquet,
        )
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        print(f"baseline run failed: {exc}", file=sys.stderr)
        return 1

    print(
        f"Evaluated {payload['run_count']} baseline runs ({payload['schema_version']}); "
        f"saved {payload['oof_predictions_rows']:,} OOF prediction rows."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
