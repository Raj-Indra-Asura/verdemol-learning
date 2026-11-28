"""Focused unit and integration tests for Week 04 featurizers, Parquet caching, alignment, and baselines."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from sklearn.pipeline import Pipeline

from verdemol.data.standardize import standardize_smiles
from verdemol.features import baselines, registry
from verdemol.splits.splitters import scaffold_murcko_split


def _make_synthetic_prepared_rows(n_per_group: int = 12) -> list[dict[str, object]]:
    """Build deterministic binary & regression test rows spanning diverse ring/acyclic scaffolds."""
    base_smiles = [
        ("aspirin", "CC(=O)Oc1ccccc1C(=O)O", 1.0),
        ("toluene", "Cc1ccccc1", 0.0),
        ("phenol", "Oc1ccccc1", 0.0),
        ("naphthalene", "c1ccc2ccccc2c1", 1.0),
        ("pyridine", "c1ccncc1", 0.0),
        ("picoline", "Cc1ccncc1", 0.0),
        ("thiophene", "c1ccsc1", 1.0),
        ("furan", "c1ccoc1", 0.0),
        ("indole", "c1ccc2[nH]ccc2c1", 1.0),
        ("quinoline", "c1ccc2ncccc2c1", 1.0),
        ("ethanol", "CCO", 0.0),
        ("propanol", "CCCO", 0.0),
        ("acetic_acid", "CC(=O)O", 0.0),
        ("organotin_toxic", "CCC[Sn](CCC)(CCC)Cl", 1.0),
        ("chlorobenzene", "Clc1ccccc1", 1.0),
        ("bromopyridine", "Brc1cccnc1", 1.0),
        ("biphenyl", "c1ccc(-c2ccccc2)cc1", 1.0),
        ("cyclohexane", "C1CCCCC1", 0.0),
    ]
    rows: list[dict[str, object]] = []
    for idx, (name, raw_sm, label) in enumerate(base_smiles[:n_per_group]):
        st = standardize_smiles(raw_sm)
        rows.append(
            {
                "row_id": f"syn:{idx:04d}",
                "task_id": "apistox",
                "source_group": "synthetic",
                "source_row_index": idx,
                "source_record_id": name,
                "input_smiles": raw_sm,
                "canonical_smiles": st.canonical_smiles,
                "inchikey": st.inchikey,
                "fragment_count": st.fragment_count,
                "is_mixture": st.is_mixture,
                "formal_charge_before": st.formal_charge_before,
                "formal_charge_after": st.formal_charge_after,
                "inchikey_group_size": 1,
                "is_duplicate_inchikey": False,
                "has_label_conflict": False,
                "license_terms": "synthetic-test",
                "target": float(label),
            }
        )
    return rows


def test_registry_specs_and_cache_key_invalidation() -> None:
    expected = {"atom_counts", "rdkit2d", "ecfp4", "maccs", "avalon", "atompairs"}
    assert set(registry.FEATURIZER_REGISTRY) == expected

    ecfp4 = registry.get_feature_spec("ecfp4")
    ecfp6 = registry.get_feature_spec("ecfp4", overrides={"radius": 3})
    avalon_default = registry.get_feature_spec("avalon")
    avalon_1024 = registry.get_feature_spec("avalon", overrides={"fp_size": 1024})

    assert ecfp4.params_dict["radius"] == 2
    assert ecfp4.n_features == 2048
    assert ecfp4.dtype == "uint8"
    assert ecfp4.cache_key() != ecfp6.cache_key()
    assert avalon_default.n_features == 512
    assert avalon_1024.n_features == 1024
    assert avalon_default.cache_key() != avalon_1024.cache_key()

    with pytest.raises(KeyError):
        registry.get_feature_spec("unknown_fp")
    with pytest.raises(ValueError):
        registry.get_feature_spec("atom_counts", overrides={"fp_size": 32})


def test_compute_features_shapes_composition_and_bad_smiles() -> None:
    smiles = ["CCO", "c1ccccc1", "CCO.Cl"]
    atom_fm = registry.compute_features(smiles, "atom_counts")
    assert atom_fm.matrix.shape == (3, 18)
    assert atom_fm.matrix.dtype == np.float32

    names = list(atom_fm.feature_names)
    # CCO: 3 heavy (2 C, 1 O), 6 H, 0 rings, 1 frag
    assert atom_fm.matrix[0, names.index("heavy_atom_count")] == pytest.approx(3.0)
    assert atom_fm.matrix[0, names.index("count_C")] == pytest.approx(2.0)
    assert atom_fm.matrix[0, names.index("count_O")] == pytest.approx(1.0)
    assert atom_fm.matrix[0, names.index("count_H")] == pytest.approx(6.0)
    # c1ccccc1: 1 aromatic ring
    assert atom_fm.matrix[1, names.index("aromatic_ring_count")] == pytest.approx(1.0)
    # CCO.Cl: 2 fragments, 1 Cl
    assert atom_fm.matrix[2, names.index("fragment_count")] == pytest.approx(2.0)
    assert atom_fm.matrix[2, names.index("count_Cl")] == pytest.approx(1.0)

    for fname, width, dt in (
        ("maccs", 166, np.uint8),
        ("avalon", 512, np.uint8),
        ("ecfp4", 2048, np.uint8),
        ("atompairs", 2048, np.uint8),
        ("rdkit2d", 200, np.float32),
    ):
        fm = registry.compute_features(smiles, fname)
        assert fm.matrix.shape == (3, width)
        assert fm.matrix.dtype == dt

    for bad in ([], ["not_a_smiles"], ["CCO", ""]):
        with pytest.raises(ValueError):
            registry.compute_features(bad, "ecfp4")


def test_rdkit2d_organotin_nan_and_fold_strict_imputation() -> None:
    fm = registry.compute_features(["CCO", "CCC[Sn](CCC)(CCC)Cl"], "rdkit2d")
    assert fm.matrix.shape == (2, 200)
    assert np.isfinite(fm.matrix[0]).all()
    assert np.isnan(fm.matrix[1]).any()

    # Verify pipeline survives an all-NaN feature column cleanly inside a fold
    est = baselines._build_estimator("rdkit2d_linear", "binary")
    assert isinstance(est, Pipeline)
    X_fold = np.array(
        [
            [1.0, np.nan],
            [2.0, np.nan],
            [3.0, np.nan],
            [4.0, np.nan],
        ],
        dtype=np.float64,
    )
    y_fold = np.array([0.0, 0.0, 1.0, 1.0])
    est.fit(X_fold, y_fold)
    preds = est.predict_proba(np.array([[1.5, np.nan], [3.5, np.nan]]))
    assert preds.shape == (2, 2)
    assert np.isfinite(preds).all()


def test_parquet_cache_roundtrip_reuse_tamper_and_alignment_checks(tmp_path: Path) -> None:
    prep_dir = tmp_path / "week02"
    split_dir = tmp_path / "week03"
    cache_dir = tmp_path / "week04" / "features_cache"
    prep_dir.mkdir(parents=True)
    split_dir.mkdir(parents=True)

    rows = _make_synthetic_prepared_rows(n_per_group=18)
    prep_tbl = pa.Table.from_pylist(rows)
    prep_path = prep_dir / "apistox.parquet"
    pq.write_table(prep_tbl, prep_path)

    split_tbl = scaffold_murcko_split(rows, task_id="apistox", n_folds=5, seed=42)
    split_path = split_dir / "apistox__scaffold_murcko.parquet"
    pq.write_table(split_tbl, split_path)

    manifest1 = registry.build_feature_cache(
        prep_dir,
        cache_dir,
        featurizer_names=("atom_counts", "ecfp4", "rdkit2d"),
        task_ids=("apistox",),
    )
    assert manifest1["unique_molecule_count"] == 18
    assert all(not e["reused_cache"] for e in manifest1["featurizers"])

    # Second run with same specs reuses cache deterministically
    manifest2 = registry.build_feature_cache(
        prep_dir,
        cache_dir,
        featurizer_names=("atom_counts", "ecfp4", "rdkit2d"),
        task_ids=("apistox",),
    )
    assert all(e["reused_cache"] for e in manifest2["featurizers"])

    # Align features to split and verify exact row_id & molecule identity match
    aligned = registry.align_features_to_split(prep_path, split_path, cache_dir, "ecfp4")
    active_split = [r for r in split_tbl.to_pylist() if not r["partition"].startswith("excluded_")]
    assert aligned.row_ids == tuple(r["row_id"] for r in active_split)
    assert aligned.X.shape == (len(active_split), 2048)

    # Stale cache key triggers explicit ValueError
    spec_ecfp4 = registry.get_feature_spec("ecfp4")
    ecfp_file = cache_dir / f"ecfp4__{spec_ecfp4.short_key()}.parquet"
    stale_spec = registry.get_feature_spec("ecfp4", overrides={"radius": 3})
    with pytest.raises(ValueError, match="Stale feature cache"):
        registry.load_cached_features(ecfp_file, expected_spec=stale_spec)

    # Row mismatch between split table and prepared table fails loudly
    bad_split_rows = split_tbl.to_pylist()
    bad_split_rows[0]["inchikey"] = "WRONGINCHIKEY0-UHFFFAOYSA-N"
    bad_split_path = split_dir / "bad_split.parquet"
    pq.write_table(pa.Table.from_pylist(bad_split_rows, schema=split_tbl.schema), bad_split_path)
    with pytest.raises(ValueError, match="Identity mismatch"):
        registry.align_features_to_split(prep_path, bad_split_path, cache_dir, "ecfp4")

    duplicate_prep_rows = [*rows, rows[0]]
    duplicate_prep_path = prep_dir / "duplicate_prepared.parquet"
    pq.write_table(pa.Table.from_pylist(duplicate_prep_rows, schema=prep_tbl.schema), duplicate_prep_path)
    with pytest.raises(ValueError, match="Duplicate row_id"):
        registry.align_features_to_split(
            duplicate_prep_path, split_path, cache_dir, "ecfp4"
        )


def test_cross_dataset_tautomers_share_inchikey_but_cache_distinct_graphs(tmp_path: Path) -> None:
    """Two tautomers sharing an InChIKey across datasets keep separate graph feature vectors."""
    prep_dir = tmp_path / "week02"
    cache_dir = tmp_path / "week04" / "features_cache"
    prep_dir.mkdir(parents=True)

    taut_a = standardize_smiles("CCCCc1c(C)[nH]c(N(C)C)nc1=O")
    taut_b = standardize_smiles("CCCCc1c(C)nc(N(C)C)[nH]c1=O")
    assert taut_a.inchikey == taut_b.inchikey
    assert taut_a.canonical_smiles != taut_b.canonical_smiles

    rows_a = [
        {
            "row_id": "apistox:00000",
            "task_id": "apistox",
            "inchikey": taut_a.inchikey,
            "canonical_smiles": taut_a.canonical_smiles,
            "target": 0.0,
        }
    ]
    rows_b = [
        {
            "row_id": "adore:00000",
            "task_id": "adore",
            "inchikey": taut_b.inchikey,
            "canonical_smiles": taut_b.canonical_smiles,
            "target": 1.0,
        }
    ]
    pq.write_table(pa.Table.from_pylist(rows_a), prep_dir / "apistox.parquet")
    pq.write_table(pa.Table.from_pylist(rows_b), prep_dir / "adore.parquet")

    manifest = registry.build_feature_cache(
        prep_dir,
        cache_dir,
        featurizer_names=("ecfp4",),
        task_ids=("apistox", "adore"),
    )
    assert manifest["unique_molecule_count"] == 2
    assert manifest["unique_inchikey_count"] == 1



def test_baselines_binary_regression_and_cli_roundtrip(tmp_path: Path) -> None:
    prep_dir = tmp_path / "week02"
    splits_dir = tmp_path / "week03" / "splits"
    w4_dir = tmp_path / "week04"
    cache_dir = w4_dir / "features_cache"
    prep_dir.mkdir(parents=True)
    splits_dir.mkdir(parents=True)

    # Create both binary (apistox schema) and regression (ld50_zhu schema) synthetic tasks
    bin_rows = _make_synthetic_prepared_rows(n_per_group=18)
    pq.write_table(pa.Table.from_pylist(bin_rows), prep_dir / "apistox.parquet")
    pq.write_table(
        scaffold_murcko_split(bin_rows, task_id="apistox", n_folds=5, seed=42),
        splits_dir / "apistox__scaffold_murcko.parquet",
    )

    reg_rows = []
    for i, r in enumerate(bin_rows):
        rr = dict(r)
        rr["task_id"] = "ld50_zhu"
        rr["row_id"] = f"ld:{i:04d}"
        # Synthetic MW-like target correlated with heavy atoms
        rr["target"] = float(i * 0.25 + 1.0)
        reg_rows.append(rr)
    pq.write_table(pa.Table.from_pylist(reg_rows), prep_dir / "ld50_zhu.parquet")
    pq.write_table(
        scaffold_murcko_split(reg_rows, task_id="ld50_zhu", n_folds=5, seed=42),
        splits_dir / "ld50_zhu__scaffold_murcko.parquet",
    )

    assert (
        registry.main(
            [
                "--prepared-dir",
                str(prep_dir),
                "--cache-dir",
                str(cache_dir),
            ]
        )
        == 0
    )
    assert (w4_dir / "feature_registry_manifest.json").is_file()

    # Create synthetic held_out_tanimoto_similarities.parquet matching exact Week 03 schema
    api_split_rows = pq.read_table(splits_dir / "apistox__scaffold_murcko.parquet").to_pylist()
    sims_records = [
        {
            "row_id": str(r["row_id"]),
            "task_id": "apistox",
            "split_strategy": "scaffold_murcko",
            "comparison": "train_vs_test",
            "partition": "test",
            "inchikey": str(r["inchikey"]),
            "max_tanimoto_to_train": 0.45,
            "in_novel_slice_lt_060": True,
        }
        for r in api_split_rows
        if r["partition"] == "test"
    ]
    sims_path = tmp_path / "held_out_tanimoto_similarities.parquet"
    pq.write_table(pa.Table.from_pylist(sims_records), sims_path)

    assert (
        baselines.main(
            [
                "--prepared-dir",
                str(prep_dir),
                "--splits-dir",
                str(splits_dir),
                "--cache-dir",
                str(cache_dir),
                "--sims-parquet",
                str(sims_path),
                "--output-dir",
                str(w4_dir),
            ]
        )
        == 0
    )
    metrics_json = json.loads((w4_dir / "baseline_metrics.json").read_text(encoding="utf-8"))
    # 2 splits x 5 baseline models = 10 runs
    assert metrics_json["run_count"] == 10
    api_ecfp = [
        m
        for m in metrics_json["metrics"]
        if m["task_id"] == "apistox" and m["model_name"] == "ecfp4_linear"
    ][0]
    assert api_ecfp["novel_test_rows"] == len(sims_records)
    assert (w4_dir / "baseline_metrics.csv").is_file()
    assert (w4_dir / "baseline_report.md").is_file()
    oof_tbl = pq.read_table(w4_dir / "baseline_oof_predictions.parquet")
    # OOF rows cover only partition == "train"
    assert set(oof_tbl["partition"].to_pylist()) == {"train"}

    # Constant regression dummy on single-fit test set returns None for Spearman instead of NaN/error
    dummy_reg = [
        m
        for m in metrics_json["metrics"]
        if m["task_id"] == "ld50_zhu" and m["model_name"] == "dummy"
    ][0]
    assert dummy_reg["oof_primary"] is not None
    assert dummy_reg["test_primary"] is not None
    assert dummy_reg["test_secondary_a"] is None
    assert "constant predictions; Spearman undefined" in dummy_reg["notes"]


def test_fold_strict_pipeline_avoids_global_scaler_leakage() -> None:
    """Confirm fold-local SimpleImputer + StandardScaler differs from leaky global scaling."""
    X = np.array([[0.0], [1.0], [2.0], [100.0]], dtype=np.float64)
    y = np.array([0.0, 0.0, 1.0, 1.0])
    train_idx = np.array([0, 1, 2])
    test_idx = np.array([3])

    pipe_strict = baselines._build_estimator("atom_counts_linear", "binary")
    pipe_strict.fit(X[train_idx], y[train_idx])
    strict_scaled_test = pipe_strict[:-1].transform(X[test_idx])

    pipe_leaky = baselines._build_estimator("atom_counts_linear", "binary")
    pipe_leaky[:-1].fit(X)
    leaky_scaled_test = pipe_leaky[:-1].transform(X[test_idx])

    assert not np.allclose(strict_scaled_test, leaky_scaled_test)
