"""Versioned featurizer registry, molecule-keyed Parquet cache, and split alignment (Week 04)."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import Chem, __version__ as rdkit_version
from rdkit.Chem import rdMolDescriptors
from skfp.fingerprints import (
    AtomPairFingerprint,
    AvalonFingerprint,
    ECFPFingerprint,
    MACCSFingerprint,
    RDKit2DDescriptorsFingerprint,
)

from verdemol.data.fetchers import compute_file_digest, write_parquet_verified

FEATURIZER_VERSION = "week-04.v1"

ATOM_COUNT_FEATURE_NAMES: tuple[str, ...] = (
    "heavy_atom_count",
    "count_C",
    "count_H",
    "count_N",
    "count_O",
    "count_S",
    "count_P",
    "count_F",
    "count_Cl",
    "count_Br",
    "count_I",
    "count_B",
    "count_other_heavy",
    "ring_count",
    "aromatic_ring_count",
    "fragment_count",
    "net_formal_charge",
    "abs_formal_charge",
)

_COUNTED_ATOMIC_NUMS: dict[int, int] = {
    6: 1,   # C
    7: 3,   # N
    8: 4,   # O
    16: 5,  # S
    15: 6,  # P
    9: 7,   # F
    17: 8,  # Cl
    35: 9,  # Br
    53: 10, # I
    5: 11,  # B
}


def _skfp_version() -> str:
    return importlib.metadata.version("scikit-fingerprints")


@dataclass(frozen=True)
class FeatureSpec:
    """Immutable configuration and metadata contract for one registered featurizer."""

    name: str
    family: str
    n_features: int
    dtype: str
    params: tuple[tuple[str, Any], ...]
    feature_names: tuple[str, ...]
    description: str
    schema_version: str = FEATURIZER_VERSION

    @property
    def params_dict(self) -> dict[str, Any]:
        return dict(self.params)

    def cache_key(self) -> str:
        """Deterministic SHA-256 digest of featurizer name, params, and library versions."""
        payload = {
            "name": self.name,
            "schema_version": self.schema_version,
            "n_features": self.n_features,
            "dtype": self.dtype,
            "params": self.params_dict,
            "rdkit": rdkit_version,
            "scikit_fingerprints": _skfp_version(),
        }
        digest = hashlib.sha256(
            json.dumps(payload, sort_keys=True).encode("utf-8")
        ).hexdigest()
        return f"sha256:{digest}"

    def short_key(self) -> str:
        return self.cache_key().split(":", 1)[1][:12]


@dataclass(frozen=True)
class FeatureMatrix:
    """Computed dense feature array paired with its registry spec and cache key."""

    featurizer_name: str
    cache_key: str
    feature_names: tuple[str, ...]
    dtype: str
    matrix: np.ndarray


@dataclass(frozen=True)
class AlignedFeatureSplit:
    """Feature matrix strictly aligned row-for-row with a Week 03 split table."""

    task_id: str
    split_strategy: str
    split_version: str
    featurizer_name: str
    cache_key: str
    feature_names: tuple[str, ...]
    row_ids: tuple[str, ...]
    inchikeys: tuple[str, ...]
    partitions: tuple[str, ...]
    folds: np.ndarray
    targets: np.ndarray
    X: np.ndarray


def _parse_mols(smiles_list: Sequence[str]) -> list[Chem.Mol]:
    if not smiles_list:
        raise ValueError("Cannot compute features for an empty SMILES sequence")
    mols: list[Chem.Mol] = []
    for idx, sm in enumerate(smiles_list):
        if not isinstance(sm, str) or not sm.strip():
            raise ValueError(f"SMILES at index {idx} must be a non-empty string")
        mol = Chem.MolFromSmiles(sm)
        if mol is None:
            raise ValueError(f"Invalid SMILES at index {idx}: {sm!r}")
        mols.append(mol)
    return mols


def _compute_atom_counts(mols: Sequence[Chem.Mol]) -> np.ndarray:
    """Compute 18 pure element, ring, fragment, and formal-charge counts."""
    mat = np.zeros((len(mols), len(ATOM_COUNT_FEATURE_NAMES)), dtype=np.float32)
    for row_idx, mol in enumerate(mols):
        heavy = 0
        total_h = 0
        other_heavy = 0
        formal_charge = 0
        abs_formal_charge = 0
        for atom in mol.GetAtoms():
            anum = atom.GetAtomicNum()
            q = atom.GetFormalCharge()
            formal_charge += q
            abs_formal_charge += abs(q)
            total_h += atom.GetTotalNumHs(includeNeighbors=True)
            if anum == 1:
                continue
            heavy += 1
            col = _COUNTED_ATOMIC_NUMS.get(anum)
            if col is not None:
                mat[row_idx, col] += 1.0
            else:
                other_heavy += 1
        mat[row_idx, 0] = float(heavy)
        mat[row_idx, 2] = float(total_h)
        mat[row_idx, 12] = float(other_heavy)
        mat[row_idx, 13] = float(rdMolDescriptors.CalcNumRings(mol))
        mat[row_idx, 14] = float(rdMolDescriptors.CalcNumAromaticRings(mol))
        mat[row_idx, 15] = float(len(Chem.GetMolFrags(mol)))
        mat[row_idx, 16] = float(formal_charge)
        mat[row_idx, 17] = float(abs_formal_charge)
    return mat


def _build_skfp_transformer(name: str, params: Mapping[str, Any]) -> Any:
    if name == "rdkit2d":
        return RDKit2DDescriptorsFingerprint(**params)
    if name == "ecfp4":
        return ECFPFingerprint(**params)
    if name == "maccs":
        return MACCSFingerprint(**params)
    if name == "avalon":
        return AvalonFingerprint(**params)
    if name == "atompairs":
        return AtomPairFingerprint(**params)
    raise KeyError(f"Unsupported scikit-fingerprints featurizer {name!r}")


def _make_default_specs() -> dict[str, FeatureSpec]:
    rdkit2d_inst = RDKit2DDescriptorsFingerprint(
        normalized=False, clip_val=2147483647, n_jobs=1
    )
    ecfp4_inst = ECFPFingerprint(fp_size=2048, radius=2, count=False, n_jobs=1)
    maccs_inst = MACCSFingerprint(count=False, n_jobs=1)
    avalon_inst = AvalonFingerprint(fp_size=512, count=False, n_jobs=1)
    atompairs_inst = AtomPairFingerprint(fp_size=2048, count=False, n_jobs=1)

    return {
        "atom_counts": FeatureSpec(
            name="atom_counts",
            family="tier0_composition",
            n_features=len(ATOM_COUNT_FEATURE_NAMES),
            dtype="float32",
            params=(),
            feature_names=ATOM_COUNT_FEATURE_NAMES,
            description="18 deterministic RDKit element, hydrogen, ring, fragment, and formal-charge counts.",
        ),
        "rdkit2d": FeatureSpec(
            name="rdkit2d",
            family="tier0_descriptors",
            n_features=200,
            dtype="float32",
            params=(("clip_val", 2147483647), ("n_jobs", 1), ("normalized", False)),
            feature_names=tuple(str(c) for c in rdkit2d_inst.get_feature_names_out()),
            description="200 RDKit 2D physicochemical and topological descriptors via scikit-fingerprints (may yield NaN partial charges on inorganic/metal species).",
        ),
        "ecfp4": FeatureSpec(
            name="ecfp4",
            family="skfp_fingerprint",
            n_features=2048,
            dtype="uint8",
            params=(("count", False), ("fp_size", 2048), ("n_jobs", 1), ("radius", 2)),
            feature_names=tuple(str(c) for c in ecfp4_inst.get_feature_names_out()),
            description="ECFP4 (Morgan radius 2, diameter 4, 2048 binary bits) via scikit-fingerprints (distinct from Week 03 Gate 1 radius-3 ECFP6 audit).",
        ),
        "maccs": FeatureSpec(
            name="maccs",
            family="skfp_fingerprint",
            n_features=166,
            dtype="uint8",
            params=(("count", False), ("n_jobs", 1)),
            feature_names=tuple(str(c) for c in maccs_inst.get_feature_names_out()),
            description="166 active MACCS structural keys via scikit-fingerprints.",
        ),
        "avalon": FeatureSpec(
            name="avalon",
            family="skfp_fingerprint",
            n_features=512,
            dtype="uint8",
            params=(("count", False), ("fp_size", 512), ("n_jobs", 1)),
            feature_names=tuple(str(c) for c in avalon_inst.get_feature_names_out()),
            description="512-bit Avalon path/substructure fingerprint via scikit-fingerprints.",
        ),
        "atompairs": FeatureSpec(
            name="atompairs",
            family="skfp_fingerprint",
            n_features=2048,
            dtype="uint8",
            params=(("count", False), ("fp_size", 2048), ("n_jobs", 1)),
            feature_names=tuple(str(c) for c in atompairs_inst.get_feature_names_out()),
            description="2048-bit hashed Atom Pair fingerprint via scikit-fingerprints.",
        ),
    }


FEATURIZER_REGISTRY: dict[str, FeatureSpec] = _make_default_specs()


def get_feature_spec(
    name: str,
    *,
    overrides: Mapping[str, Any] | None = None,
) -> FeatureSpec:
    """Look up a registered FeatureSpec and optionally apply parameter overrides."""
    if name not in FEATURIZER_REGISTRY:
        raise KeyError(
            f"Unknown featurizer {name!r}; registered: {sorted(FEATURIZER_REGISTRY)}"
        )
    base = FEATURIZER_REGISTRY[name]
    if not overrides:
        return base

    merged_params = base.params_dict
    merged_params.update(overrides)
    if name == "atom_counts":
        if overrides:
            raise ValueError(f"Featurizer {name!r} takes no parameter overrides")
        return base

    inst = _build_skfp_transformer(name, merged_params)
    feature_names = tuple(str(c) for c in inst.get_feature_names_out())
    n_features = len(feature_names)
    dtype = "float32" if name == "rdkit2d" else (
        "int32" if merged_params.get("count", False) else "uint8"
    )
    return FeatureSpec(
        name=name,
        family=base.family,
        n_features=n_features,
        dtype=dtype,
        params=tuple(sorted(merged_params.items())),
        feature_names=feature_names,
        description=base.description,
        schema_version=base.schema_version,
    )


def compute_features(
    smiles_list: Sequence[str],
    featurizer_name: str,
    *,
    overrides: Mapping[str, Any] | None = None,
) -> FeatureMatrix:
    """Compute a deterministic dense FeatureMatrix from validated SMILES strings."""
    spec = get_feature_spec(featurizer_name, overrides=overrides)
    mols = _parse_mols(smiles_list)

    if featurizer_name == "atom_counts":
        arr = _compute_atom_counts(mols)
    else:
        inst = _build_skfp_transformer(featurizer_name, spec.params_dict)
        raw = inst.transform(mols)
        arr = np.asarray(raw, dtype=np.dtype(spec.dtype))
        if np.issubdtype(arr.dtype, np.floating):
            arr = np.where(np.isfinite(arr), arr, np.nan).astype(np.float32, copy=False)

    expected_shape = (len(mols), spec.n_features)
    if arr.shape != expected_shape:
        raise RuntimeError(
            f"Featurizer {featurizer_name!r} returned shape {arr.shape}, expected {expected_shape}"
        )
    return FeatureMatrix(
        featurizer_name=spec.name,
        cache_key=spec.cache_key(),
        feature_names=spec.feature_names,
        dtype=spec.dtype,
        matrix=np.ascontiguousarray(arr),
    )


def _arrow_element_type(dtype_name: str) -> pa.DataType:
    if dtype_name == "uint8":
        return pa.uint8()
    if dtype_name == "int32":
        return pa.int32()
    if dtype_name == "float32":
        return pa.float32()
    raise ValueError(f"Unsupported cache element dtype {dtype_name!r}")


def _cache_filename(spec: FeatureSpec) -> str:
    return f"{spec.name}__{spec.short_key()}.parquet"


def build_feature_cache(
    prepared_dir: Path,
    cache_dir: Path,
    *,
    featurizer_names: Sequence[str] | None = None,
    task_ids: Sequence[str] = (
        "apistox",
        "adore",
        "dili",
        "herg",
        "ames",
        "ld50_zhu",
        "lipophilicity_az",
        "solubility_aqsoldb",
    ),
    overwrite: bool = False,
) -> dict[str, Any]:
    """Collect unique canonical SMILES graphs, compute selected featurizers, and cache as Parquet.

    Note: The cache is keyed by `canonical_smiles` rather than `inchikey` because Standard InChIKey
    is tautomer- and salt-bond-invariant; two valid rows sharing an InChIKey across datasets (e.g.,
    prototropic tautomers) have distinct molecular graphs and distinct fingerprint/descriptor vectors.
    """
    names = list(featurizer_names) if featurizer_names is not None else list(FEATURIZER_REGISTRY)
    for name in names:
        get_feature_spec(name)

    unique_smiles: set[str] = set()
    unique_inchikeys: set[str] = set()
    task_molecule_counts: dict[str, int] = {}
    for task_id in task_ids:
        pq_path = prepared_dir / f"{task_id}.parquet"
        if not pq_path.is_file():
            continue
        tbl = pq.read_table(pq_path, columns=["inchikey", "canonical_smiles"])
        iks = tbl["inchikey"].to_pylist()
        sms = tbl["canonical_smiles"].to_pylist()
        task_molecule_counts[task_id] = len(sms)
        unique_inchikeys.update(str(ik) for ik in iks)
        unique_smiles.update(str(sm) for sm in sms)

    if not unique_smiles:
        raise ValueError(f"No prepared labeled Parquet tables found in {prepared_dir}")

    ordered_smiles = sorted(unique_smiles)

    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_entries: list[dict[str, Any]] = []

    for name in names:
        spec = get_feature_spec(name)
        c_key = spec.cache_key()
        out_path = cache_dir / _cache_filename(spec)

        reused = False
        if out_path.is_file() and not overwrite:
            try:
                existing_smiles, existing_mat, existing_key = load_cached_features(
                    out_path, expected_spec=spec
                )
                if list(existing_smiles) == ordered_smiles and existing_key == c_key:
                    reused = True
                    arr = existing_mat
                    re_read_rows = len(existing_smiles)
                    file_bytes = out_path.stat().st_size
                    sha256_str = "sha256:" + compute_file_digest(out_path, "sha256")
            except ValueError:
                reused = False

        if not reused:
            fm = compute_features(ordered_smiles, name)
            arr = fm.matrix
            elem_type = _arrow_element_type(spec.dtype)
            flat = pa.array(arr.ravel(), type=elem_type)
            vec_col = pa.FixedSizeListArray.from_arrays(flat, spec.n_features)
            schema = pa.schema(
                [
                    pa.field("canonical_smiles", pa.string(), nullable=False),
                    pa.field("cache_key", pa.string(), nullable=False),
                    pa.field("features", pa.list_(elem_type, spec.n_features), nullable=False),
                ]
            )
            table = pa.table(
                {
                    "canonical_smiles": pa.array(ordered_smiles, type=pa.string()),
                    "cache_key": pa.array([c_key] * len(ordered_smiles), type=pa.string()),
                    "features": vec_col,
                },
                schema=schema,
            )
            re_read_rows, file_bytes, sha256_str = write_parquet_verified(
                table,
                out_path,
                expected_columns=("canonical_smiles", "cache_key", "features"),
            )

        nan_rows = (
            int(np.isnan(arr).any(axis=1).sum())
            if np.issubdtype(arr.dtype, np.floating)
            else 0
        )
        cache_entries.append(
            {
                "name": spec.name,
                "family": spec.family,
                "n_features": spec.n_features,
                "dtype": spec.dtype,
                "params": spec.params_dict,
                "cache_key": c_key,
                "parquet_file": out_path.name,
                "parquet_bytes": file_bytes,
                "parquet_sha256": sha256_str,
                "unique_molecules": re_read_rows,
                "nan_rows": nan_rows,
                "reused_cache": reused,
                "feature_names_sample": list(spec.feature_names[:10]),
                "description": spec.description,
            }
        )

    manifest = {
        "schema_version": FEATURIZER_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "rdkit": rdkit_version,
            "scikit_fingerprints": _skfp_version(),
            "numpy": np.__version__,
            "pyarrow": pa.__version__,
        },
        "unique_molecule_count": len(ordered_smiles),
        "unique_inchikey_count": len(unique_inchikeys),
        "task_row_counts": task_molecule_counts,
        "featurizers": cache_entries,
    }
    manifest_path = cache_dir.parent / "feature_registry_manifest.json"
    tmp = manifest_path.with_name(manifest_path.name + ".tmp")
    try:
        tmp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        tmp.replace(manifest_path)
    finally:
        tmp.unlink(missing_ok=True)
    return manifest


def load_cached_features(
    cache_path: Path,
    *,
    expected_spec: FeatureSpec | None = None,
) -> tuple[tuple[str, ...], np.ndarray, str]:
    """Read and validate a cached canonical-SMILES-keyed feature Parquet table."""
    if not cache_path.is_file():
        raise FileNotFoundError(f"Missing cached feature file: {cache_path}")
    table = pq.read_table(cache_path)
    expected_cols = ("canonical_smiles", "cache_key", "features")
    if tuple(table.column_names) != expected_cols:
        raise ValueError(
            f"Cache schema mismatch in {cache_path}: expected {expected_cols}, got {tuple(table.column_names)}"
        )
    if table.num_rows == 0:
        raise ValueError(f"Cached feature table {cache_path} has 0 rows")

    cache_keys = set(table["cache_key"].to_pylist())
    if len(cache_keys) != 1:
        raise ValueError(f"Cache table {cache_path} contains mixed cache keys: {sorted(cache_keys)}")
    cache_key = next(iter(cache_keys))

    list_type = table.schema.field("features").type
    if not pa.types.is_fixed_size_list(list_type):
        raise ValueError(f"Expected FixedSizeList column in {cache_path}, got {list_type}")
    n_features = list_type.list_size

    if expected_spec is not None:
        if cache_key != expected_spec.cache_key():
            raise ValueError(
                f"Stale feature cache {cache_path}: key {cache_key} != expected {expected_spec.cache_key()}"
            )
        if n_features != expected_spec.n_features:
            raise ValueError(
                f"Feature width mismatch in {cache_path}: {n_features} != {expected_spec.n_features}"
            )

    smiles_keys = tuple(str(x) for x in table["canonical_smiles"].to_pylist())
    if len(set(smiles_keys)) != len(smiles_keys):
        raise ValueError(f"Duplicate canonical_smiles in feature cache {cache_path}")

    flat_np = table["features"].combine_chunks().values.to_numpy(zero_copy_only=False)
    mat = np.asarray(flat_np).reshape(len(smiles_keys), n_features)
    return smiles_keys, np.ascontiguousarray(mat), cache_key


def align_features_to_split(
    prepared_parquet: Path,
    split_parquet: Path,
    cache_dir: Path,
    featurizer_name: str,
    *,
    include_excluded: bool = False,
) -> AlignedFeatureSplit:
    """Align cached molecule features strictly to Week 03 split row_id ordering."""
    spec = get_feature_spec(featurizer_name)
    cache_path = cache_dir / _cache_filename(spec)
    cache_smiles, cache_mat, cache_key = load_cached_features(cache_path, expected_spec=spec)
    sm_to_row = {sm: idx for idx, sm in enumerate(cache_smiles)}

    prep_tbl = pq.read_table(
        prepared_parquet,
        columns=["row_id", "task_id", "inchikey", "canonical_smiles", "target"],
    )
    split_tbl = pq.read_table(split_parquet)

    prep_by_id: dict[str, dict[str, Any]] = {}
    for r in prep_tbl.to_pylist():
        rid = str(r["row_id"])
        if rid in prep_by_id:
            raise ValueError(f"Duplicate row_id {rid!r} in prepared table {prepared_parquet}")
        prep_by_id[rid] = r

    split_rows = split_tbl.to_pylist()
    seen_ids: set[str] = set()
    aligned_indices: list[int] = []
    row_ids: list[str] = []
    inchikeys: list[str] = []
    partitions: list[str] = []
    folds: list[int] = []
    targets: list[float] = []

    task_id_val = ""
    strategy_val = ""
    version_val = ""

    for srow in split_rows:
        rid = str(srow["row_id"])
        if rid in seen_ids:
            raise ValueError(f"Duplicate row_id {rid!r} in split table {split_parquet}")
        seen_ids.add(rid)

        prow = prep_by_id.get(rid)
        if prow is None:
            raise ValueError(
                f"Alignment failure: row_id {rid!r} in {split_parquet.name} missing from {prepared_parquet.name}"
            )
        if str(srow["task_id"]) != str(prow["task_id"]):
            raise ValueError(
                f"Task mismatch for row_id {rid!r} between {split_parquet.name} "
                f"and {prepared_parquet.name}"
            )
        if str(srow["inchikey"]) != str(prow["inchikey"]) or str(srow["canonical_smiles"]) != str(prow["canonical_smiles"]):
            raise ValueError(
                f"Identity mismatch for row_id {rid!r} between {split_parquet.name} and {prepared_parquet.name}"
            )
        row_task = str(srow["task_id"])
        row_strategy = str(srow["split_strategy"])
        row_version = str(srow["split_version"])
        metadata = (row_task, row_strategy, row_version)
        if task_id_val and metadata != (task_id_val, strategy_val, version_val):
            raise ValueError(
                f"Mixed task/split metadata in {split_parquet.name}: "
                f"expected {(task_id_val, strategy_val, version_val)}, got {metadata}"
            )
        task_id_val, strategy_val, version_val = metadata

        part = str(srow["partition"])
        if not include_excluded and part.startswith("excluded_"):
            continue

        sm = str(prow["canonical_smiles"])
        mat_idx = sm_to_row.get(sm)
        if mat_idx is None:
            raise ValueError(
                f"canonical_smiles {sm!r} for row_id {rid!r} missing from feature cache {cache_path.name}"
            )

        row_ids.append(rid)
        inchikeys.append(str(srow["inchikey"]))
        partitions.append(part)
        folds.append(int(srow["fold"]))
        targets.append(float(prow["target"]))
        aligned_indices.append(mat_idx)

    if not row_ids:
        raise ValueError(f"Zero active rows aligned for {split_parquet.name}")

    X = np.ascontiguousarray(cache_mat[aligned_indices])
    return AlignedFeatureSplit(
        task_id=task_id_val,
        split_strategy=strategy_val,
        split_version=version_val,
        featurizer_name=spec.name,
        cache_key=cache_key,
        feature_names=spec.feature_names,
        row_ids=tuple(row_ids),
        inchikeys=tuple(inchikeys),
        partitions=tuple(partitions),
        folds=np.asarray(folds, dtype=np.int32),
        targets=np.asarray(targets, dtype=np.float64),
        X=X,
    )


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-featurize`."""
    parser = argparse.ArgumentParser(
        description="Compute and cache registered featurizers as verified Parquet matrices."
    )
    parser.add_argument(
        "--prepared-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
        help="Directory holding Week 02 prepared Parquet tables",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-04/features_cache"),
        help="Directory for molecule-keyed Parquet feature cache",
    )
    parser.add_argument(
        "--featurizers",
        nargs="+",
        default=None,
        help="Subset of registered featurizer names (default: all registered)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Recompute features even when a matching Parquet cache already exists",
    )
    args = parser.parse_args(argv)
    try:
        manifest = build_feature_cache(
            args.prepared_dir,
            args.cache_dir,
            featurizer_names=args.featurizers,
            overwrite=args.overwrite,
        )
    except (OSError, ValueError, KeyError) as exc:
        print(f"featurization failed: {exc}", file=sys.stderr)
        return 1

    print(
        f"Cached {len(manifest['featurizers'])} featurizers across "
        f"{manifest['unique_molecule_count']:,} unique labeled molecules ({manifest['schema_version']})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
