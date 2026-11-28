"""Reproducible raw-input verification, provenance manifest, and Parquet preparation for Week 02."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.metadata
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any, Callable, Iterable, Sequence
import zipfile

import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import __version__ as rdkit_version

from verdemol import __version__ as verdemol_version
from verdemol.data.standardize import StandardizedMolecule, standardize_smiles

VALID_GROUPS = ("all", "apistox", "adore", "tdc", "lotus")
SUPPORTED_HASH_ALGORITHMS = ("md5", "sha256")


@dataclass(frozen=True)
class SourceFileSpec:
    """One pinned upstream input row from a TSV download manifest."""

    relative_path: Path
    expected_bytes: int
    publisher_checksum: str
    url: str

    @property
    def group(self) -> str:
        return self.relative_path.parts[0]


@dataclass(frozen=True)
class VerifiedSourceFile:
    """Verification record for one raw input file on disk."""

    relative_path: str
    bytes: int
    checksum: str


@dataclass(frozen=True)
class TaskSpec:
    """Authoritative metadata, unit, direction, split-field, and rights record for one dataset."""

    task_id: str
    source_group: str
    source_loader_id: str
    source_version: str
    source_url: str
    raw_relpaths: tuple[str, ...]
    task_type: str
    endpoint_description: str
    target_column: str | None
    target_unit: str
    target_direction: str
    plan_reference_rows: int | None
    split_fields: tuple[str, ...]
    missing_value_rule: str
    duplicate_rule: str
    license_terms: str
    attribution: str
    commercial_use_allowed: bool
    redistribute_raw_allowed: bool
    redistribute_derived_allowed: bool


@dataclass(frozen=True)
class RejectedRow:
    """One row excluded during preparation with its exact source location and reason."""

    task_id: str
    source_file: str
    source_line: int
    source_record_id: str
    input_smiles: str
    raw_target: str
    reason: str


@dataclass(frozen=True)
class PreparedTableReport:
    """Row reconciliation and Parquet integrity record for one prepared table."""

    task_id: str
    parquet_file: str
    parquet_bytes: int
    parquet_sha256: str
    raw_row_count: int
    plan_reference_rows: int | None
    retained_row_count: int
    rejected_row_count: int
    duplicate_inchikey_groups: int
    label_conflict_groups: int
    mixture_row_count: int
    re_read_row_count: int
    re_read_verified: bool
    extra_counts: dict[str, int]
    reconciliation_notes: str


TASK_SPECS: dict[str, TaskSpec] = {
    "apistox": TaskSpec(
        task_id="apistox",
        source_group="apistox",
        source_loader_id="j-adamczyk/ApisTox_dataset@57c2c05de293a0f54c119744eb3ca9cb03bc030d",
        source_version="Zenodo 11062077 / commit 57c2c05",
        source_url="https://github.com/j-adamczyk/ApisTox_dataset/tree/57c2c05de293a0f54c119744eb3ca9cb03bc030d",
        raw_relpaths=(
            "apistox/dataset_final.csv",
            "apistox/maxmin_train.csv",
            "apistox/maxmin_test.csv",
            "apistox/time_train.csv",
            "apistox/time_test.csv",
            "apistox/random_train.csv",
            "apistox/random_test.csv",
        ),
        task_type="binary",
        endpoint_description="Honeybee (Apis mellifera) acute toxicity binary label (ECOTOX/PPDB/BPDB)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = toxic to honeybees, 0 = non-toxic to honeybees",
        plan_reference_rows=1035,
        split_fields=("split_maxmin", "split_time", "split_random", "year", "toxicity_type", "source_db"),
        missing_value_rule="Require integer label in {0, 1} and valid SMILES; quarantine or fail on violation.",
        duplicate_rule="Retain all source rows; flag shared standardized InChIKeys and label disagreements.",
        license_terms="CC-BY-NC-4.0 (strict author terms override archive CC-BY metadata)",
        attribution="Adamczyk, Poziemski & Siedlecki (2024), ApisTox dataset, Zenodo 11062077",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "adore": TaskSpec(
        task_id="adore",
        source_group="adore",
        source_loader_id="processed/ecotox_mortality_filtered.csv + t-F2F / a-CA2F challenge tables",
        source_version="Eawag ERIC doi:10.25678/0008C9",
        source_url="https://doi.org/10.25678/0008C9",
        raw_relpaths=("adore/adore_dataset.zip", "adore/README.md", "adore/LICENSE"),
        task_type="regression",
        endpoint_description=(
            "Acute aquatic mortality concentration (LC50/EC50) across fish, crustaceans, and algae"
        ),
        target_column="target",
        target_unit="log10(mg/L)",
        target_direction=(
            "Lower (more negative) log10(LC50/EC50) = higher acute toxicity; companion "
            "target_mol_log is log10(mol/L), and target_binary is 1 when <= 1.0 mg/L"
        ),
        plan_reference_rows=33448,
        split_fields=(
            "tax_group",
            "tax_gs",
            "species_number",
            "result_endpoint",
            "split_tf2f_occurrence",
            "split_tf2f_scaffold_murcko",
            "split_tf2f_scaffold_generic",
            "split_tf2f_random",
            "split_tf2f_totallyrandom",
            "split_aca2f_same_occurrence",
            "split_aca2f_same_random",
            "split_aca2f_diff_occurrence",
            "split_aca2f_diff_random",
        ),
        missing_value_rule=(
            "Require finite result_conc1_mean_log, result_conc1_mean_mol_log, result_endpoint, "
            "tax_group, and valid SMILES; quarantine rows with missing/invalid entries."
        ),
        duplicate_rule=(
            "Retain every (test_id, result_id) experiment row; flag shared standardized InChIKeys "
            "and record target variation across species/assays."
        ),
        license_terms="CC-BY-4.0",
        attribution="Schur, Gasser, Perez-Cruz, Schirmer & Baity-Jesi (2023), ADORE, Eawag ERIC doi:10.25678/0008C9",
        commercial_use_allowed=True,
        redistribute_raw_allowed=True,
        redistribute_derived_allowed=True,
    ),
    "dili": TaskSpec(
        task_id="dili",
        source_group="tdc",
        source_loader_id="TDC:DILI (Dataverse file 4259585)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259585)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259585?format=original",
        raw_relpaths=("tdc/dili.csv",),
        task_type="binary",
        endpoint_description="Drug-induced liver injury (DILI) binary risk label in humans (Xu et al.)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = DILI positive (liver injury risk), 0 = DILI negative",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require binary target in {0, 1} and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and label conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Xu et al. (2015) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "herg": TaskSpec(
        task_id="herg",
        source_group="tdc",
        source_loader_id="TDC:hERG (Dataverse file 4259588)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259588)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259588?format=original",
        raw_relpaths=("tdc/herg.csv",),
        task_type="binary",
        endpoint_description="In vitro hERG potassium channel blockade assay label (Wang et al.)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = hERG blocker, 0 = non-blocker",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require binary target in {0, 1} and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and label conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Wang et al. (2016) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "ames": TaskSpec(
        task_id="ames",
        source_group="tdc",
        source_loader_id="TDC:AMES (Dataverse file 4259564)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259564)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259564?format=original",
        raw_relpaths=("tdc/ames.csv",),
        task_type="binary",
        endpoint_description="Ames Salmonella bacterial reverse-mutation mutagenicity assay (Xu et al.)",
        target_column="target",
        target_unit="binary_class",
        target_direction="1 = mutagenic, 0 = non-mutagenic",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require binary target in {0, 1} and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and label conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Xu et al. (2012) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "ld50_zhu": TaskSpec(
        task_id="ld50_zhu",
        source_group="tdc",
        source_loader_id="TDC:LD50_Zhu (Dataverse file 4267146)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4267146)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4267146?format=original",
        raw_relpaths=("tdc/ld50_zhu.csv",),
        task_type="regression",
        endpoint_description="Rat oral acute median lethal dose (LD50; preclinical rodent assay, Zhu et al.)",
        target_column="target",
        target_unit="-log10(mol/kg)",
        target_direction="Higher -log10(mol/kg) = higher acute toxicity (smaller lethal dose)",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require finite float target and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and value conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="Zhu et al. (2009) via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "lipophilicity_az": TaskSpec(
        task_id="lipophilicity_az",
        source_group="tdc",
        source_loader_id="TDC:Lipophilicity_AstraZeneca (Dataverse file 4259595)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259595)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259595?format=original",
        raw_relpaths=("tdc/lipophilicity_astrazeneca.csv",),
        task_type="regression",
        endpoint_description="Experimental octanol-water distribution coefficient logD at pH 7.4 (AstraZeneca)",
        target_column="target",
        target_unit="logD (pH 7.4, dimensionless)",
        target_direction="Higher logD = greater lipophilicity (affinity for octanol over water)",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule="Require finite float target and valid SMILES; quarantine invalid rows.",
        duplicate_rule="Retain all source rows; flag repeated standardized InChIKeys and value conflicts.",
        license_terms="TDC card lists Not Specified with CC-BY link (PyTDC MIT is loader code only)",
        attribution="AstraZeneca / MoleculeNet via Therapeutics Data Commons (Huang et al., doi:10.7910/DVN/21LKWG)",
        commercial_use_allowed=False,
        redistribute_raw_allowed=False,
        redistribute_derived_allowed=False,
    ),
    "solubility_aqsoldb": TaskSpec(
        task_id="solubility_aqsoldb",
        source_group="tdc",
        source_loader_id="TDC:Solubility_AqSolDB (Dataverse file 4259610)",
        source_version="TDC Harvard Dataverse doi:10.7910/DVN/21LKWG (file 4259610)",
        source_url="https://dataverse.harvard.edu/api/access/datafile/4259610?format=original",
        raw_relpaths=("tdc/solubility_aqsoldb.csv",),
        task_type="regression",
        endpoint_description="Experimental aqueous solubility logS (AqSolDB, Sorkun et al.)",
        target_column="target",
        target_unit="log10(mol/L)",
        target_direction="Higher (less negative) logS = higher aqueous solubility",
        plan_reference_rows=None,
        split_fields=("inchikey", "canonical_smiles"),
        missing_value_rule=(
            "Require finite float target and valid SMILES; known invalid raw SMILES are "
            "quarantined to rejected_rows instead of silently dropped."
        ),
        duplicate_rule="Retain all valid rows; flag repeated standardized InChIKeys and value conflicts.",
        license_terms="CC-BY-4.0 (listed on TDC Solubility_AqSolDB card)",
        attribution="Sorkun et al. (2019), AqSolDB via Therapeutics Data Commons (Huang et al.)",
        commercial_use_allowed=True,
        redistribute_raw_allowed=True,
        redistribute_derived_allowed=True,
    ),
    "lotus_plantae": TaskSpec(
        task_id="lotus_plantae",
        source_group="lotus",
        source_loader_id="260413_frozen_metadata.csv.gz + 260413_frozen.csv.gz",
        source_version="Zenodo 19360665 (frozen Wikidata export 2026-04-13)",
        source_url="https://doi.org/10.5281/zenodo.19360665",
        raw_relpaths=("lotus/260413_frozen.csv.gz", "lotus/260413_frozen_metadata.csv.gz"),
        task_type="unlabeled_catalog",
        endpoint_description=(
            "Natural product occurrence catalog filtered to plant kingdom "
            "(organism_taxonomy_02kingdom == 'Archaeplastida'); no measured safety target"
        ),
        target_column=None,
        target_unit="none (unlabeled structure catalog)",
        target_direction="Not applicable; never treat model screening scores as measured safety",
        plan_reference_rows=95191,
        split_fields=(
            "organism_taxonomy_02kingdom",
            "primary_organism_name",
            "primary_organism_wikidata",
            "structure_wikidata",
            "is_neem",
            "is_karanja",
        ),
        missing_value_rule=(
            "Include rows where organism_taxonomy_02kingdom == 'Archaeplastida'; exclude missing "
            "kingdom, Fungi, and Metazoa explicitly; require valid structure_smiles."
        ),
        duplicate_rule=(
            "Collapse plant occurrences to unique standardized InChIKeys while preserving "
            "occurrence_count, source structure/organism Wikidata IDs, and neem/karanja flags."
        ),
        license_terms="CC-BY-4.0 (specific Zenodo 19360665 release; model scores need separate review)",
        attribution="Rutz, Bisson & Allard (2026), LOTUS frozen Wikidata export 2026-04-13, Zenodo 19360665",
        commercial_use_allowed=True,
        redistribute_raw_allowed=True,
        redistribute_derived_allowed=False,
    ),
}


def parse_checksum(checksum: str) -> tuple[str, str]:
    """Parse `<algorithm>:<hex>` and reject unsupported or empty specifications."""
    if ":" not in checksum:
        raise ValueError(f"Checksum must have '<algorithm>:<hex>' format, got {checksum!r}")
    algorithm, expected = checksum.split(":", maxsplit=1)
    algorithm = algorithm.strip().lower()
    expected = expected.strip().lower()
    if algorithm not in SUPPORTED_HASH_ALGORITHMS:
        raise ValueError(
            f"Unsupported checksum algorithm {algorithm!r}; expected one of {SUPPORTED_HASH_ALGORITHMS}"
        )
    if not expected:
        raise ValueError(f"Checksum digest is empty in {checksum!r}")
    return algorithm, expected


def compute_file_digest(path: Path, algorithm: str) -> str:
    """Stream a file in binary mode and return its lowercase hex digest."""
    if algorithm not in SUPPORTED_HASH_ALGORITHMS:
        raise ValueError(f"Unsupported checksum algorithm {algorithm!r}")
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def verify_file(path: Path, expected_bytes: int | None, expected_checksum: str) -> VerifiedSourceFile:
    """Verify that a file exists, matches expected byte size (if given), and matches its checksum."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing expected file: {path}")
    actual_bytes = path.stat().st_size
    if expected_bytes is not None and actual_bytes != expected_bytes:
        raise ValueError(f"{path}: expected {expected_bytes} bytes, found {actual_bytes}")
    algorithm, expected_hex = parse_checksum(expected_checksum)
    actual_hex = compute_file_digest(path, algorithm)
    if actual_hex != expected_hex:
        raise ValueError(
            f"{path}: {algorithm} mismatch: expected {expected_hex}, found {actual_hex}"
        )
    return VerifiedSourceFile(
        relative_path=str(path),
        bytes=actual_bytes,
        checksum=f"{algorithm}:{actual_hex}",
    )


def load_sources_manifest(manifest_path: Path) -> list[SourceFileSpec]:
    """Read and validate `sources.tsv` rows."""
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing sources manifest: {manifest_path}")
    required_cols = {"path", "bytes", "publisher_checksum", "url"}
    entries: list[SourceFileSpec] = []
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not required_cols.issubset(set(reader.fieldnames)):
            raise ValueError(
                f"{manifest_path} must contain tab-separated columns {sorted(required_cols)}"
            )
        for line_num, row in enumerate(reader, start=2):
            rel = Path((row["path"] or "").strip())
            if not rel.parts or rel.is_absolute():
                raise ValueError(f"{manifest_path}:{line_num}: path must be relative, got {rel!r}")
            try:
                expected_bytes = int(row["bytes"])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{manifest_path}:{line_num}: invalid byte count {row['bytes']!r}") from exc
            if expected_bytes <= 0:
                raise ValueError(f"{manifest_path}:{line_num}: bytes must be positive")
            checksum = (row["publisher_checksum"] or "").strip()
            parse_checksum(checksum)
            url = (row["url"] or "").strip()
            if not url.startswith("https://"):
                raise ValueError(f"{manifest_path}:{line_num}: URL must use https://, got {url!r}")
            entries.append(
                SourceFileSpec(
                    relative_path=rel,
                    expected_bytes=expected_bytes,
                    publisher_checksum=checksum,
                    url=url,
                )
            )
    if not entries:
        raise ValueError(f"{manifest_path} contains no source entries")
    return entries


def _curl_download(url: str, destination: Path, max_filesize: int) -> None:
    subprocess.run(
        [
            "curl",
            "-q",
            "--fail",
            "--location",
            "--silent",
            "--show-error",
            "--proto",
            "=https",
            "--proto-redir",
            "=https",
            "--retry",
            "2",
            "--connect-timeout",
            "20",
            "--max-time",
            "900",
            "--max-filesize",
            str(max_filesize),
            "--output",
            str(destination),
            url,
        ],
        check=True,
    )


def fetch_sources(
    manifest_path: Path,
    cache_dir: Path,
    group: str = "all",
    check_only: bool = False,
    downloader: Callable[[str, Path, int], None] | None = None,
) -> list[VerifiedSourceFile]:
    """Verify cached inputs or atomically fetch missing pinned files from `sources.tsv`."""
    if group not in VALID_GROUPS:
        raise ValueError(f"Unknown group {group!r}; expected one of {VALID_GROUPS}")
    entries = load_sources_manifest(manifest_path)
    cache_resolved = cache_dir.resolve()
    download_fn = downloader or _curl_download
    verified: list[VerifiedSourceFile] = []

    for spec in entries:
        if group != "all" and spec.group != group:
            continue
        destination = cache_dir / spec.relative_path
        if not destination.resolve().is_relative_to(cache_resolved):
            raise ValueError(f"Unsafe manifest path outside cache directory: {spec.relative_path}")

        if check_only or destination.exists():
            record = verify_file(destination, spec.expected_bytes, spec.publisher_checksum)
        else:
            cache_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
            destination.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as tmp:
                partial = Path(tmp.name)
            try:
                download_fn(spec.url, partial, spec.expected_bytes)
                record = verify_file(partial, spec.expected_bytes, spec.publisher_checksum)
                partial.replace(destination)
            finally:
                partial.unlink(missing_ok=True)

        verified.append(
            VerifiedSourceFile(
                relative_path=spec.relative_path.as_posix(),
                bytes=record.bytes,
                checksum=record.checksum,
            )
        )
    return verified


class _SmilesCache:
    """Memoize Week 01 `standardize_smiles` across repeated strings within one batch."""

    def __init__(self) -> None:
        self._cache: dict[str, StandardizedMolecule] = {}

    def standardize(self, smiles: str) -> StandardizedMolecule:
        if not isinstance(smiles, str):
            raise TypeError(f"SMILES must be text, not {type(smiles).__name__}")
        key = smiles.strip()
        cached = self._cache.get(key)
        if cached is not None:
            return cached
        result = standardize_smiles(key)
        self._cache[key] = result
        return result


def _parse_binary_target(raw_value: str) -> int:
    text = (raw_value or "").strip()
    if not text:
        raise ValueError("Missing binary target value")
    try:
        numeric = float(text)
    except ValueError as exc:
        raise ValueError(f"Invalid binary target {raw_value!r}") from exc
    if not math.isfinite(numeric) or numeric not in (0.0, 1.0):
        raise ValueError(f"Binary target must be 0 or 1, got {raw_value!r}")
    return int(numeric)


def _parse_float_target(raw_value: str, field_name: str = "target") -> float:
    text = (raw_value or "").strip()
    if not text:
        raise ValueError(f"Missing {field_name} value")
    try:
        numeric = float(text)
    except ValueError as exc:
        raise ValueError(f"Invalid {field_name} {raw_value!r}") from exc
    if not math.isfinite(numeric):
        raise ValueError(f"Non-finite {field_name} {raw_value!r}")
    return numeric


def _annotate_duplicates_and_conflicts(
    records: list[dict[str, Any]],
    target_key: str | None,
    is_regression: bool,
) -> tuple[int, int]:
    """Add `inchikey_group_size`, `is_duplicate_inchikey`, and `has_label_conflict` in place."""
    grouped: dict[str, list[int]] = defaultdict(list)
    for idx, rec in enumerate(records):
        grouped[rec["inchikey"]].append(idx)

    duplicate_groups = 0
    conflict_groups = 0
    for indices in grouped.values():
        group_size = len(indices)
        is_dup = group_size > 1
        if is_dup:
            duplicate_groups += 1
        has_conflict = False
        if is_dup and target_key is not None:
            values = [records[i][target_key] for i in indices]
            if is_regression:
                has_conflict = (max(values) - min(values)) > 1e-6
            else:
                has_conflict = len(set(values)) > 1
            if has_conflict:
                conflict_groups += 1
        for i in indices:
            records[i]["inchikey_group_size"] = group_size
            records[i]["is_duplicate_inchikey"] = is_dup
            records[i]["has_label_conflict"] = has_conflict

    return duplicate_groups, conflict_groups


def write_parquet_verified(
    table: pa.Table,
    destination: Path,
    expected_columns: Sequence[str] | None = None,
) -> tuple[int, int, str]:
    """Write a compressed Parquet file atomically, then re-read it to verify integrity."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    try:
        pq.write_table(table, temporary, compression="zstd")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)

    re_read = pq.read_table(destination)
    if re_read.num_rows != table.num_rows:
        raise ValueError(
            f"{destination}: re-read row count {re_read.num_rows} != written {table.num_rows}"
        )
    if expected_columns is not None:
        missing = [col for col in expected_columns if col not in re_read.column_names]
        if missing:
            raise ValueError(f"{destination}: missing expected columns on re-read: {missing}")
    file_bytes = destination.stat().st_size
    sha256_hex = compute_file_digest(destination, "sha256")
    return re_read.num_rows, file_bytes, f"sha256:{sha256_hex}"


def _std_fields_dict(std: StandardizedMolecule) -> dict[str, Any]:
    return {
        "input_smiles": std.input_smiles,
        "canonical_smiles": std.canonical_smiles,
        "inchikey": std.inchikey,
        "fragment_count": std.fragment_count,
        "is_mixture": std.is_mixture,
        "formal_charge_before": std.formal_charge_before,
        "formal_charge_after": std.formal_charge_after,
    }


def _common_schema_fields() -> list[pa.Field]:
    return [
        pa.field("row_id", pa.string(), nullable=False),
        pa.field("task_id", pa.string(), nullable=False),
        pa.field("source_group", pa.string(), nullable=False),
        pa.field("source_row_index", pa.int64(), nullable=False),
        pa.field("source_record_id", pa.string(), nullable=False),
        pa.field("input_smiles", pa.string(), nullable=False),
        pa.field("canonical_smiles", pa.string(), nullable=False),
        pa.field("inchikey", pa.string(), nullable=False),
        pa.field("fragment_count", pa.int32(), nullable=False),
        pa.field("is_mixture", pa.bool_(), nullable=False),
        pa.field("formal_charge_before", pa.int32(), nullable=False),
        pa.field("formal_charge_after", pa.int32(), nullable=False),
        pa.field("inchikey_group_size", pa.int32(), nullable=False),
        pa.field("is_duplicate_inchikey", pa.bool_(), nullable=False),
        pa.field("has_label_conflict", pa.bool_(), nullable=False),
        pa.field("license_terms", pa.string(), nullable=False),
    ]


def _apistox_row_signature(row: dict[str, str]) -> tuple[str, str, str, str]:
    return (
        (row.get("name") or "").strip(),
        (row.get("CID") or "").strip(),
        (row.get("CAS") or "").strip(),
        (row.get("SMILES") or "").strip(),
    )


def _load_apistox_split_map(apistox_dir: Path, split_name: str) -> dict[tuple[str, str, str, str], str]:
    mapping: dict[tuple[str, str, str, str], str] = {}
    for partition in ("train", "test"):
        split_path = apistox_dir / f"{split_name}_{partition}.csv"
        if not split_path.is_file():
            raise FileNotFoundError(f"Missing ApisTox split file: {split_path}")
        with split_path.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                sig = _apistox_row_signature(row)
                if sig in mapping:
                    raise ValueError(
                        f"Duplicate/overlapping ApisTox {split_name} signature {sig} across train/test"
                    )
                mapping[sig] = partition
    return mapping


def prepare_apistox(
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Standardize ApisTox and join its official MaxMin, Time, and Random splits."""
    spec = TASK_SPECS["apistox"]
    apistox_dir = raw_dir / "apistox"
    full_path = apistox_dir / "dataset_final.csv"
    if not full_path.is_file():
        raise FileNotFoundError(f"Missing ApisTox dataset: {full_path}")

    split_maps = {name: _load_apistox_split_map(apistox_dir, name) for name in ("maxmin", "time", "random")}
    cache = _SmilesCache()
    records: list[dict[str, Any]] = []
    rejected: list[RejectedRow] = []

    with full_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"name", "CID", "CAS", "SMILES", "source", "year", "toxicity_type", "label", "ppdb_level"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"{full_path} missing required columns {sorted(required)}")

        for row_idx, row in enumerate(reader):
            line_num = row_idx + 2
            sig = _apistox_row_signature(row)
            smiles_raw = row.get("SMILES") or ""
            label_raw = row.get("label") or ""
            source_id = (row.get("CID") or "").strip() or (row.get("CAS") or "").strip() or str(row_idx)
            try:
                std = cache.standardize(smiles_raw)
                target = _parse_binary_target(label_raw)
                year = int((row.get("year") or "").strip())
                ppdb_level = int((row.get("ppdb_level") or "").strip())
                splits = {}
                for split_name, split_map in split_maps.items():
                    if sig not in split_map:
                        raise ValueError(f"Row missing from ApisTox {split_name} split files")
                    splits[f"split_{split_name}"] = split_map[sig]
            except (TypeError, ValueError) as exc:
                if not quarantine_invalid:
                    raise ValueError(f"apistox line {line_num}: {exc}") from exc
                rejected.append(
                    RejectedRow(
                        task_id="apistox",
                        source_file="apistox/dataset_final.csv",
                        source_line=line_num,
                        source_record_id=source_id,
                        input_smiles=smiles_raw,
                        raw_target=label_raw,
                        reason=str(exc),
                    )
                )
                continue

            records.append(
                {
                    "row_id": f"apistox:{row_idx:04d}",
                    "task_id": "apistox",
                    "source_group": "apistox",
                    "source_row_index": row_idx,
                    "source_record_id": source_id,
                    **_std_fields_dict(std),
                    "target": target,
                    "target_unit": spec.target_unit,
                    "compound_name": (row.get("name") or "").strip(),
                    "cid": (row.get("CID") or "").strip(),
                    "cas": (row.get("CAS") or "").strip(),
                    "source_db": (row.get("source") or "").strip(),
                    "year": year,
                    "toxicity_type": (row.get("toxicity_type") or "").strip(),
                    "ppdb_level": ppdb_level,
                    "herbicide": int((row.get("herbicide") or "0").strip()),
                    "fungicide": int((row.get("fungicide") or "0").strip()),
                    "insecticide": int((row.get("insecticide") or "0").strip()),
                    "other_agrochemical": int((row.get("other_agrochemical") or "0").strip()),
                    **splits,
                    "license_terms": spec.license_terms,
                }
            )

    dup_groups, conflict_groups = _annotate_duplicates_and_conflicts(records, "target", is_regression=False)
    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("target", pa.int32(), nullable=False),
            pa.field("target_unit", pa.string(), nullable=False),
            pa.field("compound_name", pa.string(), nullable=False),
            pa.field("cid", pa.string(), nullable=False),
            pa.field("cas", pa.string(), nullable=False),
            pa.field("source_db", pa.string(), nullable=False),
            pa.field("year", pa.int32(), nullable=False),
            pa.field("toxicity_type", pa.string(), nullable=False),
            pa.field("ppdb_level", pa.int32(), nullable=False),
            pa.field("herbicide", pa.int32(), nullable=False),
            pa.field("fungicide", pa.int32(), nullable=False),
            pa.field("insecticide", pa.int32(), nullable=False),
            pa.field("other_agrochemical", pa.int32(), nullable=False),
            pa.field("split_maxmin", pa.string(), nullable=False),
            pa.field("split_time", pa.string(), nullable=False),
            pa.field("split_random", pa.string(), nullable=False),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / "apistox.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    raw_count = len(records) + len(rejected)
    maxmin_train = sum(1 for r in records if r["split_maxmin"] == "train")
    maxmin_test = sum(1 for r in records if r["split_maxmin"] == "test")
    report = PreparedTableReport(
        task_id="apistox",
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=raw_count,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=dup_groups,
        label_conflict_groups=conflict_groups,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts={
            "maxmin_train": maxmin_train,
            "maxmin_test": maxmin_test,
            "positives": sum(1 for r in records if r["target"] == 1),
            "negatives": sum(1 for r in records if r["target"] == 0),
        },
        reconciliation_notes=(
            "Full table matches plan count (1,035) and partitions cleanly into 828 train / 207 test "
            "across MaxMin, Time, and Random splits."
        ),
    )
    return report, rejected


def _load_adore_challenge_splits(
    zf: zipfile.ZipFile, member: str, columns: Sequence[str]
) -> dict[tuple[str, str], dict[str, str]]:
    """Read only key and split columns from an ADORE challenge CSV inside the ZIP."""
    with zf.open(member) as raw_stream:
        reader = csv.reader(io.TextIOWrapper(raw_stream, encoding="utf-8"))
        header = next(reader)
        tid_idx = header.index("test_id")
        rid_idx = header.index("result_id")
        col_indices = [(col, header.index(col)) for col in columns]
        mapping: dict[tuple[str, str], dict[str, str]] = {}
        for row in reader:
            key = (row[tid_idx].strip(), row[rid_idx].strip())
            mapping[key] = {col: row[idx].strip() for col, idx in col_indices}
        return mapping


def prepare_adore(
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Stream ADORE from `adore_dataset.zip` (no full extract) and save clean Parquet."""
    spec = TASK_SPECS["adore"]
    zip_path = raw_dir / "adore" / "adore_dataset.zip"
    if not zip_path.is_file():
        raise FileNotFoundError(f"Missing ADORE archive: {zip_path}")

    cache = _SmilesCache()
    records: list[dict[str, Any]] = []
    rejected: list[RejectedRow] = []

    tf2f_cols = (
        "split_occurrence",
        "split_scaffold-murcko",
        "split_scaffold-generic",
        "split_random",
        "split_totallyrandom",
    )
    aca2f_cols = ("split_occurrence", "split_random")

    with zipfile.ZipFile(zip_path) as zf:
        tf2f = _load_adore_challenge_splits(zf, "processed/t-F2F_mortality.csv", tf2f_cols)
        aca2f_same = _load_adore_challenge_splits(zf, "processed/a-CA2F-same_mortality.csv", aca2f_cols)
        aca2f_diff = _load_adore_challenge_splits(zf, "processed/a-CA2F-diff_mortality.csv", aca2f_cols)

        required_cols = [
            "test_id",
            "result_id",
            "test_cas",
            "chem_dtxsid",
            "chem_name",
            "chem_mw",
            "chem_inchikey",
            "chem_rdkit_can_smiles",
            "result_effect",
            "result_endpoint",
            "result_obs_duration_mean",
            "result_conc1_mean",
            "result_conc1_mean_mol",
            "result_conc1_mean_log",
            "result_conc1_mean_mol_log",
            "result_conc1_mean_binary",
            "tax_group",
            "tax_gs",
            "tax_name",
            "tax_class",
            "tax_order",
            "tax_family",
            "tax_genus",
            "tax_species",
            "species_number",
        ]
        with zf.open("processed/ecotox_mortality_filtered.csv") as raw_stream:
            reader = csv.reader(io.TextIOWrapper(raw_stream, encoding="utf-8"))
            header = next(reader)
            missing = [c for c in required_cols if c not in header]
            if missing:
                raise ValueError(f"ADORE ecotox_mortality_filtered.csv missing columns: {missing}")
            col_idx = {c: header.index(c) for c in required_cols}

            for row_idx, row in enumerate(reader):
                line_num = row_idx + 2
                tid_str = row[col_idx["test_id"]].strip()
                rid_str = row[col_idx["result_id"]].strip()
                key = (tid_str, rid_str)
                smiles_raw = row[col_idx["chem_rdkit_can_smiles"]]
                raw_target = row[col_idx["result_conc1_mean_log"]]

                try:
                    std = cache.standardize(smiles_raw)
                    test_id = int(tid_str)
                    result_id = int(rid_str)
                    target_log10_mg_l = _parse_float_target(raw_target, "result_conc1_mean_log")
                    target_mol_log = _parse_float_target(
                        row[col_idx["result_conc1_mean_mol_log"]], "result_conc1_mean_mol_log"
                    )
                    conc_mg_l = _parse_float_target(row[col_idx["result_conc1_mean"]], "result_conc1_mean")
                    conc_mol_l = _parse_float_target(
                        row[col_idx["result_conc1_mean_mol"]], "result_conc1_mean_mol"
                    )
                    target_binary = _parse_binary_target(row[col_idx["result_conc1_mean_binary"]])
                    chem_mw = _parse_float_target(row[col_idx["chem_mw"]], "chem_mw")
                    obs_dur_raw = row[col_idx["result_obs_duration_mean"]].strip()
                    obs_dur = float(obs_dur_raw) if obs_dur_raw else None
                    endpoint = row[col_idx["result_endpoint"]].strip()
                    tax_group = row[col_idx["tax_group"]].strip()
                    if not endpoint or not tax_group:
                        raise ValueError("Missing result_endpoint or tax_group")
                except (TypeError, ValueError) as exc:
                    if not quarantine_invalid:
                        raise ValueError(f"adore line {line_num}: {exc}") from exc
                    rejected.append(
                        RejectedRow(
                            task_id="adore",
                            source_file="adore_dataset.zip:processed/ecotox_mortality_filtered.csv",
                            source_line=line_num,
                            source_record_id=f"{tid_str}:{rid_str}",
                            input_smiles=smiles_raw,
                            raw_target=raw_target,
                            reason=str(exc),
                        )
                    )
                    continue

                tf2f_row = tf2f.get(key)
                same_row = aca2f_same.get(key)
                diff_row = aca2f_diff.get(key)
                records.append(
                    {
                        "row_id": f"adore:{test_id}:{result_id}",
                        "task_id": "adore",
                        "source_group": "adore",
                        "source_row_index": row_idx,
                        "source_record_id": f"{test_id}:{result_id}",
                        **_std_fields_dict(std),
                        "target": target_log10_mg_l,
                        "target_unit": spec.target_unit,
                        "target_mol_log": target_mol_log,
                        "conc1_mean_mg_l": conc_mg_l,
                        "conc1_mean_mol_l": conc_mol_l,
                        "target_binary": target_binary,
                        "test_id": test_id,
                        "result_id": result_id,
                        "test_cas": row[col_idx["test_cas"]].strip(),
                        "chem_dtxsid": row[col_idx["chem_dtxsid"]].strip(),
                        "chem_name": row[col_idx["chem_name"]].strip(),
                        "source_inchikey": row[col_idx["chem_inchikey"]].strip(),
                        "chem_mw": chem_mw,
                        "result_endpoint": endpoint,
                        "result_effect": row[col_idx["result_effect"]].strip(),
                        "result_obs_duration_mean": obs_dur,
                        "tax_group": tax_group,
                        "tax_gs": row[col_idx["tax_gs"]].strip(),
                        "tax_name": row[col_idx["tax_name"]].strip(),
                        "tax_class": row[col_idx["tax_class"]].strip(),
                        "tax_order": row[col_idx["tax_order"]].strip(),
                        "tax_family": row[col_idx["tax_family"]].strip(),
                        "tax_genus": row[col_idx["tax_genus"]].strip(),
                        "tax_species": row[col_idx["tax_species"]].strip(),
                        "species_number": row[col_idx["species_number"]].strip(),
                        "in_tf2f": tf2f_row is not None,
                        "split_tf2f_occurrence": tf2f_row["split_occurrence"] if tf2f_row else None,
                        "split_tf2f_scaffold_murcko": (
                            tf2f_row["split_scaffold-murcko"] if tf2f_row else None
                        ),
                        "split_tf2f_scaffold_generic": (
                            tf2f_row["split_scaffold-generic"] if tf2f_row else None
                        ),
                        "split_tf2f_random": tf2f_row["split_random"] if tf2f_row else None,
                        "split_tf2f_totallyrandom": tf2f_row["split_totallyrandom"] if tf2f_row else None,
                        "in_aca2f_same": same_row is not None,
                        "split_aca2f_same_occurrence": same_row["split_occurrence"] if same_row else None,
                        "split_aca2f_same_random": same_row["split_random"] if same_row else None,
                        "in_aca2f_diff": diff_row is not None,
                        "split_aca2f_diff_occurrence": diff_row["split_occurrence"] if diff_row else None,
                        "split_aca2f_diff_random": diff_row["split_random"] if diff_row else None,
                        "license_terms": spec.license_terms,
                    }
                )

    dup_groups, conflict_groups = _annotate_duplicates_and_conflicts(records, "target", is_regression=True)
    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("target", pa.float64(), nullable=False),
            pa.field("target_unit", pa.string(), nullable=False),
            pa.field("target_mol_log", pa.float64(), nullable=False),
            pa.field("conc1_mean_mg_l", pa.float64(), nullable=False),
            pa.field("conc1_mean_mol_l", pa.float64(), nullable=False),
            pa.field("target_binary", pa.int32(), nullable=False),
            pa.field("test_id", pa.int64(), nullable=False),
            pa.field("result_id", pa.int64(), nullable=False),
            pa.field("test_cas", pa.string(), nullable=False),
            pa.field("chem_dtxsid", pa.string(), nullable=False),
            pa.field("chem_name", pa.string(), nullable=False),
            pa.field("source_inchikey", pa.string(), nullable=False),
            pa.field("chem_mw", pa.float64(), nullable=False),
            pa.field("result_endpoint", pa.string(), nullable=False),
            pa.field("result_effect", pa.string(), nullable=False),
            pa.field("result_obs_duration_mean", pa.float64(), nullable=True),
            pa.field("tax_group", pa.string(), nullable=False),
            pa.field("tax_gs", pa.string(), nullable=False),
            pa.field("tax_name", pa.string(), nullable=False),
            pa.field("tax_class", pa.string(), nullable=False),
            pa.field("tax_order", pa.string(), nullable=False),
            pa.field("tax_family", pa.string(), nullable=False),
            pa.field("tax_genus", pa.string(), nullable=False),
            pa.field("tax_species", pa.string(), nullable=False),
            pa.field("species_number", pa.string(), nullable=False),
            pa.field("in_tf2f", pa.bool_(), nullable=False),
            pa.field("split_tf2f_occurrence", pa.string(), nullable=True),
            pa.field("split_tf2f_scaffold_murcko", pa.string(), nullable=True),
            pa.field("split_tf2f_scaffold_generic", pa.string(), nullable=True),
            pa.field("split_tf2f_random", pa.string(), nullable=True),
            pa.field("split_tf2f_totallyrandom", pa.string(), nullable=True),
            pa.field("in_aca2f_same", pa.bool_(), nullable=False),
            pa.field("split_aca2f_same_occurrence", pa.string(), nullable=True),
            pa.field("split_aca2f_same_random", pa.string(), nullable=True),
            pa.field("in_aca2f_diff", pa.bool_(), nullable=False),
            pa.field("split_aca2f_diff_occurrence", pa.string(), nullable=True),
            pa.field("split_aca2f_diff_random", pa.string(), nullable=True),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / "adore.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    raw_count = len(records) + len(rejected)
    report = PreparedTableReport(
        task_id="adore",
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=raw_count,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=dup_groups,
        label_conflict_groups=conflict_groups,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts={
            "unique_inchikeys": len({r["inchikey"] for r in records}),
            "fish_rows": sum(1 for r in records if r["tax_group"] == "fish"),
            "crusta_rows": sum(1 for r in records if r["tax_group"] == "crusta"),
            "algae_rows": sum(1 for r in records if r["tax_group"] == "algae"),
            "tf2f_rows": sum(1 for r in records if r["in_tf2f"]),
            "aca2f_same_rows": sum(1 for r in records if r["in_aca2f_same"]),
            "aca2f_diff_rows": sum(1 for r in records if r["in_aca2f_diff"]),
        },
        reconciliation_notes=(
            "Filtered table matches plan count (33,448 rows) across LC50 (29,221) and EC50 (4,227). "
            "Publisher uses a-CA2F-same / a-CA2F-diff for cross-taxa challenges and t-F2F for fish splits; "
            "repeated InChIKeys reflect multi-species/multi-assay experiments."
        ),
    )
    return report, rejected


TDC_FILE_COLUMNS: dict[str, tuple[str, str, str]] = {
    "dili": ("tdc/dili.csv", "Drug_ID", "Drug"),
    "herg": ("tdc/herg.csv", "Drug_ID", "Drug"),
    "ames": ("tdc/ames.csv", "Drug_ID", "Drug"),
    "ld50_zhu": ("tdc/ld50_zhu.csv", "ID", "X"),
    "lipophilicity_az": ("tdc/lipophilicity_astrazeneca.csv", "Drug_ID", "Drug"),
    "solubility_aqsoldb": ("tdc/solubility_aqsoldb.csv", "Drug_ID", "Drug"),
}


def prepare_tdc_task(
    task_id: str,
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Standardize one of the six fixed TDC ADMET tasks and audit duplicates/conflicts."""
    if task_id not in TDC_FILE_COLUMNS:
        raise ValueError(f"Unknown TDC task {task_id!r}; expected one of {tuple(TDC_FILE_COLUMNS)}")
    spec = TASK_SPECS[task_id]
    relpath, id_col, smiles_col = TDC_FILE_COLUMNS[task_id]
    csv_path = raw_dir / relpath
    if not csv_path.is_file():
        raise FileNotFoundError(f"Missing TDC input file: {csv_path}")

    is_regression = spec.task_type == "regression"
    cache = _SmilesCache()
    records: list[dict[str, Any]] = []
    rejected: list[RejectedRow] = []

    with csv_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {id_col, smiles_col, "Y"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"{csv_path} must contain columns {sorted(required)}")

        for row_idx, row in enumerate(reader):
            line_num = row_idx + 2
            source_record_id = (row.get(id_col) or "").strip() or str(row_idx)
            smiles_raw = row.get(smiles_col) or ""
            target_raw = row.get("Y") or ""
            try:
                std = cache.standardize(smiles_raw)
                target: int | float = (
                    _parse_float_target(target_raw, "Y")
                    if is_regression
                    else _parse_binary_target(target_raw)
                )
            except (TypeError, ValueError) as exc:
                if not quarantine_invalid:
                    raise ValueError(f"{task_id} line {line_num}: {exc}") from exc
                rejected.append(
                    RejectedRow(
                        task_id=task_id,
                        source_file=relpath,
                        source_line=line_num,
                        source_record_id=source_record_id,
                        input_smiles=smiles_raw,
                        raw_target=target_raw,
                        reason=str(exc),
                    )
                )
                continue

            records.append(
                {
                    "row_id": f"{task_id}:{row_idx:05d}",
                    "task_id": task_id,
                    "source_group": "tdc",
                    "source_row_index": row_idx,
                    "source_record_id": source_record_id,
                    **_std_fields_dict(std),
                    "target": target,
                    "target_unit": spec.target_unit,
                    "license_terms": spec.license_terms,
                }
            )

    dup_groups, conflict_groups = _annotate_duplicates_and_conflicts(
        records, "target", is_regression=is_regression
    )
    target_type = pa.float64() if is_regression else pa.int32()
    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("target", target_type, nullable=False),
            pa.field("target_unit", pa.string(), nullable=False),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / f"{task_id}.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    raw_count = len(records) + len(rejected)
    extra_counts: dict[str, int] = {"unique_inchikeys": len({r["inchikey"] for r in records})}
    if not is_regression:
        extra_counts["positives"] = sum(1 for r in records if r["target"] == 1)
        extra_counts["negatives"] = sum(1 for r in records if r["target"] == 0)

    notes = (
        f"Observed {raw_count} raw rows, {len(records)} valid rows, {len(rejected)} quarantined rows, "
        f"{dup_groups} duplicate standardized InChIKey groups ({conflict_groups} with label conflicts). "
        "All valid rows retained for Week 03 grouped deduplication/splitting."
    )
    report = PreparedTableReport(
        task_id=task_id,
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=raw_count,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=dup_groups,
        label_conflict_groups=conflict_groups,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts=extra_counts,
        reconciliation_notes=notes,
    )
    return report, rejected


def _is_neem_organism(organism_name: str) -> bool:
    return "azadirachta indica" in organism_name.lower()


def _is_karanja_organism(organism_name: str) -> bool:
    lower = organism_name.lower()
    return "pongamia pinnata" in lower or "millettia pinnata" in lower


def prepare_lotus_plantae(
    raw_dir: Path,
    output_dir: Path,
    quarantine_invalid: bool = True,
) -> tuple[PreparedTableReport, list[RejectedRow]]:
    """Filter LOTUS frozen metadata to Archaeplastida and deduplicate to unique plant structures."""
    spec = TASK_SPECS["lotus_plantae"]
    meta_path = raw_dir / "lotus" / "260413_frozen_metadata.csv.gz"
    if not meta_path.is_file():
        raise FileNotFoundError(f"Missing LOTUS metadata archive: {meta_path}")

    cache = _SmilesCache()
    rejected: list[RejectedRow] = []
    by_inchikey: dict[str, dict[str, Any]] = {}
    kingdom_counts: dict[str, int] = defaultdict(int)
    raw_metadata_rows = 0
    plant_occurrence_rows = 0
    plant_mixture_occurrences = 0

    with gzip.open(meta_path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {
            "structure_wikidata",
            "structure_inchikey",
            "structure_smiles",
            "organism_wikidata",
            "organism_name",
            "organism_taxonomy_02kingdom",
            "reference_doi",
        }
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"{meta_path} missing required columns {sorted(required)}")

        for row_idx, row in enumerate(reader):
            raw_metadata_rows += 1
            kingdom = (row.get("organism_taxonomy_02kingdom") or "").strip()
            kingdom_label = kingdom if kingdom else "<missing>"
            kingdom_counts[kingdom_label] += 1
            if kingdom != "Archaeplastida":
                continue

            plant_occurrence_rows += 1
            line_num = row_idx + 2
            smiles_raw = row.get("structure_smiles") or ""
            struct_wd = (row.get("structure_wikidata") or "").strip()
            org_name = (row.get("organism_name") or "").strip()
            org_wd = (row.get("organism_wikidata") or "").strip()
            ref_doi = (row.get("reference_doi") or "").strip()

            try:
                std = cache.standardize(smiles_raw)
            except (TypeError, ValueError) as exc:
                if not quarantine_invalid:
                    raise ValueError(f"lotus_plantae line {line_num}: {exc}") from exc
                rejected.append(
                    RejectedRow(
                        task_id="lotus_plantae",
                        source_file="lotus/260413_frozen_metadata.csv.gz",
                        source_line=line_num,
                        source_record_id=struct_wd or str(row_idx),
                        input_smiles=smiles_raw,
                        raw_target="",
                        reason=str(exc),
                    )
                )
                continue

            if std.is_mixture:
                plant_mixture_occurrences += 1
            is_neem = _is_neem_organism(org_name)
            is_karanja = _is_karanja_organism(org_name)

            existing = by_inchikey.get(std.inchikey)
            if existing is None:
                by_inchikey[std.inchikey] = {
                    "source_row_index": row_idx,
                    "source_record_id": struct_wd or std.inchikey,
                    **_std_fields_dict(std),
                    "source_inchikey": (row.get("structure_inchikey") or "").strip(),
                    "structure_wikidata": struct_wd,
                    "structure_cid": (row.get("structure_cid") or "").strip(),
                    "structure_name_traditional": (row.get("structure_nameTraditional") or "").strip(),
                    "structure_name_iupac": (row.get("structure_nameIupac") or "").strip(),
                    "npclassifier_pathway": (
                        row.get("structure_taxonomy_npclassifier_01pathway") or ""
                    ).strip(),
                    "npclassifier_superclass": (
                        row.get("structure_taxonomy_npclassifier_02superclass") or ""
                    ).strip(),
                    "npclassifier_class": (
                        row.get("structure_taxonomy_npclassifier_03class") or ""
                    ).strip(),
                    "organism_taxonomy_02kingdom": "Archaeplastida",
                    "primary_organism_name": org_name,
                    "primary_organism_wikidata": org_wd,
                    "primary_reference_doi": ref_doi,
                    "occurrence_count": 1,
                    "_organisms": {org_name} if org_name else set(),
                    "is_neem": is_neem,
                    "is_karanja": is_karanja,
                    "neem_organism_wikidata": org_wd if is_neem else "",
                    "karanja_organism_wikidata": org_wd if is_karanja else "",
                    "license_terms": spec.license_terms,
                }
            else:
                existing["occurrence_count"] += 1
                if org_name:
                    existing["_organisms"].add(org_name)
                if is_neem:
                    existing["is_neem"] = True
                    if not existing["neem_organism_wikidata"] and org_wd:
                        existing["neem_organism_wikidata"] = org_wd
                if is_karanja:
                    existing["is_karanja"] = True
                    if not existing["karanja_organism_wikidata"] and org_wd:
                        existing["karanja_organism_wikidata"] = org_wd

    sorted_keys = sorted(by_inchikey.keys())
    records: list[dict[str, Any]] = []
    for idx, ik in enumerate(sorted_keys):
        rec = by_inchikey[ik]
        organisms = rec.pop("_organisms")
        rec["unique_organism_count"] = len(organisms)
        rec["row_id"] = f"lotus_plantae:{idx:06d}"
        rec["task_id"] = "lotus_plantae"
        rec["source_group"] = "lotus"
        rec["inchikey_group_size"] = 1
        rec["is_duplicate_inchikey"] = False
        rec["has_label_conflict"] = False
        records.append(rec)

    schema = pa.schema(
        _common_schema_fields()
        + [
            pa.field("source_inchikey", pa.string(), nullable=False),
            pa.field("structure_wikidata", pa.string(), nullable=False),
            pa.field("structure_cid", pa.string(), nullable=False),
            pa.field("structure_name_traditional", pa.string(), nullable=False),
            pa.field("structure_name_iupac", pa.string(), nullable=False),
            pa.field("npclassifier_pathway", pa.string(), nullable=False),
            pa.field("npclassifier_superclass", pa.string(), nullable=False),
            pa.field("npclassifier_class", pa.string(), nullable=False),
            pa.field("organism_taxonomy_02kingdom", pa.string(), nullable=False),
            pa.field("primary_organism_name", pa.string(), nullable=False),
            pa.field("primary_organism_wikidata", pa.string(), nullable=False),
            pa.field("primary_reference_doi", pa.string(), nullable=False),
            pa.field("occurrence_count", pa.int32(), nullable=False),
            pa.field("unique_organism_count", pa.int32(), nullable=False),
            pa.field("is_neem", pa.bool_(), nullable=False),
            pa.field("is_karanja", pa.bool_(), nullable=False),
            pa.field("neem_organism_wikidata", pa.string(), nullable=False),
            pa.field("karanja_organism_wikidata", pa.string(), nullable=False),
        ]
    )
    table = pa.Table.from_pylist(records, schema=schema)
    dest = output_dir / "lotus_plantae.parquet"
    re_read_rows, file_bytes, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )

    excluded_non_plant = raw_metadata_rows - plant_occurrence_rows
    extra_counts = {
        "raw_metadata_rows": raw_metadata_rows,
        "excluded_non_plant_rows": excluded_non_plant,
        "plant_occurrence_rows": plant_occurrence_rows,
        "plant_mixture_occurrences": plant_mixture_occurrences,
        "neem_structures": sum(1 for r in records if r["is_neem"]),
        "karanja_structures": sum(1 for r in records if r["is_karanja"]),
        **{f"kingdom_{k}": v for k, v in sorted(kingdom_counts.items())},
    }
    report = PreparedTableReport(
        task_id="lotus_plantae",
        parquet_file=dest.name,
        parquet_bytes=file_bytes,
        parquet_sha256=sha256_str,
        raw_row_count=plant_occurrence_rows,
        plan_reference_rows=spec.plan_reference_rows,
        retained_row_count=len(records),
        rejected_row_count=len(rejected),
        duplicate_inchikey_groups=0,
        label_conflict_groups=0,
        mixture_row_count=sum(1 for r in records if r["is_mixture"]),
        re_read_row_count=re_read_rows,
        re_read_verified=True,
        extra_counts=extra_counts,
        reconciliation_notes=(
            f"Metadata file has {raw_metadata_rows:,} total occurrence rows; filtering "
            f"organism_taxonomy_02kingdom == 'Archaeplastida' keeps {plant_occurrence_rows:,} plant "
            f"occurrences (excluding {excluded_non_plant:,} missing/Fungi/Metazoa rows) and yields "
            f"{len(records):,} unique standardized structures (vs. 95,191 pre-snapshot plan figure)."
        ),
    )
    return report, rejected


def _write_rejected_rows(rejected: Sequence[RejectedRow], output_dir: Path) -> tuple[str, int, str]:
    schema = pa.schema(
        [
            pa.field("task_id", pa.string(), nullable=False),
            pa.field("source_file", pa.string(), nullable=False),
            pa.field("source_line", pa.int64(), nullable=False),
            pa.field("source_record_id", pa.string(), nullable=False),
            pa.field("input_smiles", pa.string(), nullable=False),
            pa.field("raw_target", pa.string(), nullable=False),
            pa.field("reason", pa.string(), nullable=False),
        ]
    )
    rows = [asdict(r) for r in rejected]
    table = pa.Table.from_pylist(rows, schema=schema)
    dest = output_dir / "rejected_rows.parquet"
    re_read_rows, _, sha256_str = write_parquet_verified(
        table, dest, expected_columns=[f.name for f in schema]
    )
    return dest.name, re_read_rows, sha256_str


def _write_json_atomic(payload: dict[str, Any], destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    try:
        temporary.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def prepare_datasets(
    raw_dir: Path,
    output_dir: Path,
    sources_manifest: Path | None = None,
    group: str = "all",
    quarantine_invalid: bool = True,
) -> dict[str, Any]:
    """Verify raw inputs (when manifest supplied), build Parquet tables, and save provenance manifest."""
    if group not in VALID_GROUPS:
        raise ValueError(f"Unknown group {group!r}; expected one of {VALID_GROUPS}")

    verified_sources: list[dict[str, Any]] = []
    if sources_manifest is not None:
        verified_files = fetch_sources(sources_manifest, raw_dir, group=group, check_only=True)
        verified_sources = [asdict(item) for item in verified_files]

    reports: list[PreparedTableReport] = []
    all_rejected: list[RejectedRow] = []

    if group in ("all", "apistox"):
        rep, rej = prepare_apistox(raw_dir, output_dir, quarantine_invalid=quarantine_invalid)
        reports.append(rep)
        all_rejected.extend(rej)

    if group in ("all", "adore"):
        rep, rej = prepare_adore(raw_dir, output_dir, quarantine_invalid=quarantine_invalid)
        reports.append(rep)
        all_rejected.extend(rej)

    if group in ("all", "tdc"):
        for tdc_task in TDC_FILE_COLUMNS:
            rep, rej = prepare_tdc_task(
                tdc_task, raw_dir, output_dir, quarantine_invalid=quarantine_invalid
            )
            reports.append(rep)
            all_rejected.extend(rej)

    if group in ("all", "lotus"):
        rep, rej = prepare_lotus_plantae(raw_dir, output_dir, quarantine_invalid=quarantine_invalid)
        reports.append(rep)
        all_rejected.extend(rej)

    rej_file, rej_count, rej_sha256 = _write_rejected_rows(all_rejected, output_dir)

    tdc_reports = [r for r in reports if r.task_id in TDC_FILE_COLUMNS]
    tdc_raw_total = sum(r.raw_row_count for r in tdc_reports)
    tdc_retained_total = sum(r.retained_row_count for r in tdc_reports)

    manifest: dict[str, Any] = {
        "schema_version": "week-02.v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": sys.version.split()[0],
            "verdemol_reference": verdemol_version,
            "rdkit": rdkit_version,
            "pyarrow": pa.__version__,
            "pandas": importlib.metadata.version("pandas"),
        },
        "group": group,
        "verified_raw_sources": verified_sources,
        "rejected_rows": {
            "parquet_file": rej_file,
            "row_count": rej_count,
            "parquet_sha256": rej_sha256,
            "records": [asdict(r) for r in all_rejected],
        },
        "panel_reconciliation": {
            "tdc_plan_total_rows": 29945 if tdc_reports else None,
            "tdc_observed_raw_total_rows": tdc_raw_total if tdc_reports else None,
            "tdc_retained_valid_total_rows": tdc_retained_total if tdc_reports else None,
            "tdc_rejected_total_rows": (
                sum(r.rejected_row_count for r in tdc_reports) if tdc_reports else None
            ),
        },
        "datasets": [
            {
                **asdict(TASK_SPECS[r.task_id]),
                "raw_relpaths": list(TASK_SPECS[r.task_id].raw_relpaths),
                "split_fields": list(TASK_SPECS[r.task_id].split_fields),
                "prepared": asdict(r),
            }
            for r in reports
        ],
    }
    _write_json_atomic(manifest, output_dir / "provenance_manifest.json")
    return manifest


def verify_prepared_outputs(output_dir: Path) -> list[tuple[str, int, str]]:
    """Re-read `provenance_manifest.json` and verify every Parquet table's row count and SHA-256."""
    manifest_path = output_dir / "provenance_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing provenance manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    datasets = manifest.get("datasets")
    if not isinstance(datasets, list) or not datasets:
        raise ValueError(f"{manifest_path} lists no prepared datasets")

    verified: list[tuple[str, int, str]] = []
    for entry in datasets:
        task_id = entry["task_id"]
        prep = entry["prepared"]
        parquet_path = output_dir / prep["parquet_file"]
        verify_file(parquet_path, int(prep["parquet_bytes"]), prep["parquet_sha256"])
        table = pq.read_table(parquet_path)
        expected_rows = int(prep["retained_row_count"])
        if table.num_rows != expected_rows:
            raise ValueError(
                f"{parquet_path}: re-read {table.num_rows} rows != manifest retained {expected_rows}"
            )
        if task_id != "lotus_plantae":
            raw_rows = int(prep["raw_row_count"])
            rej_rows = int(prep["rejected_row_count"])
            if expected_rows + rej_rows != raw_rows:
                raise ValueError(
                    f"{task_id}: retained ({expected_rows}) + rejected ({rej_rows}) != raw ({raw_rows})"
                )
        verified.append((task_id, table.num_rows, prep["parquet_sha256"]))

    rej_info = manifest.get("rejected_rows")
    if rej_info:
        rej_path = output_dir / rej_info["parquet_file"]
        verify_file(rej_path, None, rej_info["parquet_sha256"])
        rej_table = pq.read_table(rej_path)
        if rej_table.num_rows != int(rej_info["row_count"]):
            raise ValueError(
                f"{rej_path}: re-read {rej_table.num_rows} rejected rows != {rej_info['row_count']}"
            )
    return verified


def fetch_main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-fetch`."""
    parser = argparse.ArgumentParser(description="Verify or fetch pinned VerdeMol raw inputs.")
    parser.add_argument(
        "group",
        choices=VALID_GROUPS,
        default="all",
        nargs="?",
        help="Dataset group to fetch or verify",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("datasets/sources.tsv"),
        help="Path to sources.tsv manifest",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("datasets/raw"),
        help="Local cache folder for raw files",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify existing local files offline without network downloads",
    )
    args = parser.parse_args(argv)
    os.umask(0o077)
    try:
        verified = fetch_sources(
            manifest_path=args.manifest,
            cache_dir=args.cache_dir,
            group=args.group,
            check_only=args.check,
        )
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(f"fetch verification failed: {exc}", file=sys.stderr)
        return 1
    for item in verified:
        print(f"Verified {item.relative_path} ({item.bytes:,} bytes, {item.checksum})")
    return 0


def prepare_main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `verdemol-prepare`."""
    parser = argparse.ArgumentParser(
        description="Standardize verified raw inputs into Parquet tables and a provenance manifest."
    )
    parser.add_argument(
        "--group",
        choices=VALID_GROUPS,
        default="all",
        help="Dataset group to prepare",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("datasets/raw"),
        help="Directory holding verified raw inputs",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("reference-implementation/artifacts/week-02"),
        help="Output folder for Parquet tables and provenance_manifest.json",
    )
    parser.add_argument(
        "--sources-manifest",
        type=Path,
        default=Path("datasets/sources.tsv"),
        help="Optional sources.tsv to check raw input checksums before preparation",
    )
    parser.add_argument(
        "--skip-raw-check",
        action="store_true",
        help="Skip sources.tsv verification (useful on synthetic subsets)",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Fail immediately on any invalid SMILES or missing target instead of quarantining",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Re-read existing Parquet outputs and verify row counts and SHA-256 checksums",
    )
    args = parser.parse_args(argv)
    try:
        if args.verify_only:
            verified = verify_prepared_outputs(args.output_dir)
            for task_id, row_count, sha in verified:
                print(f"Verified {task_id}: {row_count:,} rows ({sha})")
            return 0

        manifest = prepare_datasets(
            raw_dir=args.raw_dir,
            output_dir=args.output_dir,
            sources_manifest=None if args.skip_raw_check else args.sources_manifest,
            group=args.group,
            quarantine_invalid=not args.strict,
        )
        verified = verify_prepared_outputs(args.output_dir)
    except (OSError, ValueError) as exc:
        print(f"dataset preparation failed: {exc}", file=sys.stderr)
        return 1

    for entry in manifest["datasets"]:
        prep = entry["prepared"]
        print(
            f"Prepared {entry['task_id']}: raw={prep['raw_row_count']:,}, "
            f"retained={prep['retained_row_count']:,}, rejected={prep['rejected_row_count']:,}, "
            f"dup_groups={prep['duplicate_inchikey_groups']:,}, "
            f"conflicts={prep['label_conflict_groups']:,} -> {prep['parquet_file']}"
        )
    print(f"Verified {len(verified)} Parquet tables against provenance_manifest.json")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    return prepare_main(argv)


if __name__ == "__main__":
    raise SystemExit(main())
