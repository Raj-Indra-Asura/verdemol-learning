"""Focused unit and end-to-end fixture tests for Week 02 data fetching, provenance, and Parquet prep."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import zipfile

import pyarrow.parquet as pq
import pytest

from verdemol.data.fetchers import (
    TASK_SPECS,
    fetch_main,
    fetch_sources,
    load_sources_manifest,
    parse_checksum,
    prepare_adore,
    prepare_apistox,
    prepare_datasets,
    prepare_lotus_plantae,
    prepare_main,
    prepare_tdc_task,
    verify_file,
    verify_prepared_outputs,
)


def _md5_hex(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def _sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> bytes:
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)
    raw = buf.getvalue().encode("utf-8")
    path.write_bytes(raw)
    return raw


def _build_synthetic_raw_tree(raw_dir: Path) -> Path:
    """Create a minimal offline raw dataset tree covering all 4 source groups and returns sources.tsv."""
    manifest_rows: list[tuple[str, int, str, str]] = []

    def record_file(rel: str, data: bytes, algo: str = "md5") -> None:
        p = raw_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        digest = _md5_hex(data) if algo == "md5" else _sha256_hex(data)
        manifest_rows.append((rel, len(data), f"{algo}:{digest}", f"https://example.org/{rel}"))

    # 1. ApisTox (3 valid rows including one mixture; 2 train, 1 test)
    apistox_cols = [
        "name",
        "CID",
        "CAS",
        "SMILES",
        "source",
        "year",
        "toxicity_type",
        "herbicide",
        "fungicide",
        "insecticide",
        "other_agrochemical",
        "label",
        "ppdb_level",
    ]
    api_rows = [
        {
            "name": "Ethanol",
            "CID": "702",
            "CAS": "64-17-5",
            "SMILES": "CCO",
            "source": "ECOTOX",
            "year": "1990",
            "toxicity_type": "Contact",
            "herbicide": "0",
            "fungicide": "0",
            "insecticide": "0",
            "other_agrochemical": "0",
            "label": "0",
            "ppdb_level": "0",
        },
        {
            "name": "Imidacloprid",
            "CID": "86418",
            "CAS": "138261-41-3",
            "SMILES": "O=[N+]([O-])NC1=NCCN1Cc1ccc(Cl)nc1",
            "source": "PPDB",
            "year": "1992",
            "toxicity_type": "Oral",
            "herbicide": "0",
            "fungicide": "0",
            "insecticide": "1",
            "other_agrochemical": "0",
            "label": "1",
            "ppdb_level": "2",
        },
        {
            "name": "SaltMix",
            "CID": "999",
            "CAS": "00-00-0",
            "SMILES": "CCO.Cl",
            "source": "BPDB",
            "year": "2005",
            "toxicity_type": "Other",
            "herbicide": "1",
            "fungicide": "0",
            "insecticide": "0",
            "other_agrochemical": "0",
            "label": "0",
            "ppdb_level": "1",
        },
    ]
    record_file(
        "apistox/dataset_final.csv",
        _write_csv(raw_dir / "apistox/dataset_final.csv", apistox_cols, api_rows),
    )
    for split_name in ("maxmin", "time", "random"):
        record_file(
            f"apistox/{split_name}_train.csv",
            _write_csv(raw_dir / f"apistox/{split_name}_train.csv", apistox_cols, api_rows[:2]),
        )
        record_file(
            f"apistox/{split_name}_test.csv",
            _write_csv(raw_dir / f"apistox/{split_name}_test.csv", apistox_cols, api_rows[2:]),
        )

    # 2. ADORE zip (2 fish rows + 1 crustacean row, plus extra Mordred column to verify exclusion)
    adore_cols = [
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
        "chem_mordred_MW",
    ]
    adore_rows = [
        {
            "test_id": "1001",
            "result_id": "2001",
            "test_cas": "64-17-5",
            "chem_dtxsid": "DTXSID1",
            "chem_name": "Ethanol",
            "chem_mw": "46.07",
            "chem_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "chem_rdkit_can_smiles": "CCO",
            "result_effect": "MOR",
            "result_endpoint": "LC50",
            "result_obs_duration_mean": "96.0",
            "result_conc1_mean": "10.0",
            "result_conc1_mean_mol": "0.000217",
            "result_conc1_mean_log": "1.0",
            "result_conc1_mean_mol_log": "-3.6635",
            "result_conc1_mean_binary": "0",
            "tax_group": "fish",
            "tax_gs": "Danio_rerio",
            "tax_name": "Zebrafish",
            "tax_class": "Actinopterygii",
            "tax_order": "Cypriniformes",
            "tax_family": "Cyprinidae",
            "tax_genus": "Danio",
            "tax_species": "rerio",
            "species_number": "1",
            "chem_mordred_MW": "46.07",
        },
        {
            "test_id": "1002",
            "result_id": "2002",
            "test_cas": "64-17-5",
            "chem_dtxsid": "DTXSID1",
            "chem_name": "Ethanol",
            "chem_mw": "46.07",
            "chem_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "chem_rdkit_can_smiles": "OCC",
            "result_effect": "MOR",
            "result_endpoint": "EC50",
            "result_obs_duration_mean": "48.0",
            "result_conc1_mean": "0.5",
            "result_conc1_mean_mol": "1.085e-05",
            "result_conc1_mean_log": "-0.30103",
            "result_conc1_mean_mol_log": "-4.964",
            "result_conc1_mean_binary": "1",
            "tax_group": "crusta",
            "tax_gs": "Daphnia_magna",
            "tax_name": "Water Flea",
            "tax_class": "Branchiopoda",
            "tax_order": "Diplostraca",
            "tax_family": "Daphniidae",
            "tax_genus": "Daphnia",
            "tax_species": "magna",
            "species_number": "5",
            "chem_mordred_MW": "46.07",
        },
    ]

    def csv_bytes(cols: list[str], rows: list[dict[str, object]]) -> bytes:
        s = io.StringIO()
        w = csv.DictWriter(s, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
        return s.getvalue().encode("utf-8")

    zip_buf = io.BytesIO()
    with zipfile.ZipFile(zip_buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("processed/ecotox_mortality_filtered.csv", csv_bytes(adore_cols, adore_rows))
        tf2f_cols = [
            "test_id",
            "result_id",
            "split_occurrence",
            "split_scaffold-murcko",
            "split_scaffold-generic",
            "split_random",
            "split_totallyrandom",
        ]
        zf.writestr(
            "processed/t-F2F_mortality.csv",
            csv_bytes(
                tf2f_cols,
                [
                    {
                        "test_id": "1001",
                        "result_id": "2001",
                        "split_occurrence": "0",
                        "split_scaffold-murcko": "test",
                        "split_scaffold-generic": "test",
                        "split_random": "1",
                        "split_totallyrandom": "2",
                    }
                ],
            ),
        )
        ca2f_cols = ["test_id", "result_id", "split_occurrence", "split_random"]
        zf.writestr(
            "processed/a-CA2F-same_mortality.csv",
            csv_bytes(
                ca2f_cols,
                [
                    {"test_id": "1001", "result_id": "2001", "split_occurrence": "test", "split_random": "test"},
                    {"test_id": "1002", "result_id": "2002", "split_occurrence": "0", "split_random": "1"},
                ],
            ),
        )
        zf.writestr(
            "processed/a-CA2F-diff_mortality.csv",
            csv_bytes(
                ca2f_cols,
                [{"test_id": "1002", "result_id": "2002", "split_occurrence": "1", "split_random": "2"}],
            ),
        )
    record_file("adore/adore_dataset.zip", zip_buf.getvalue(), algo="sha256")
    record_file("adore/README.md", b"ADORE README", algo="sha256")
    record_file("adore/LICENSE", b"CC-BY-4.0", algo="sha256")

    # 3. Six TDC tasks (including duplicate conflict in herg and invalid SMILES in solubility_aqsoldb)
    tdc_specs = {
        "tdc/dili.csv": (["Drug_ID", "Drug", "Y"], [{"Drug_ID": "D1", "Drug": "CCO", "Y": "0.0"}]),
        "tdc/herg.csv": (
            ["Drug_ID", "Drug", "Y"],
            [
                {"Drug_ID": "H1", "Drug": "CCO", "Y": "1.0"},
                {"Drug_ID": "H2", "Drug": "OCC", "Y": "0.0"},
            ],
        ),
        "tdc/ames.csv": (["Drug_ID", "Drug", "Y"], [{"Drug_ID": "A1", "Drug": "c1ccccc1", "Y": "1"}]),
        "tdc/ld50_zhu.csv": (["ID", "X", "Y"], [{"ID": "L1", "X": "CCO", "Y": "1.23"}]),
        "tdc/lipophilicity_astrazeneca.csv": (
            ["Drug_ID", "Drug", "Y"],
            [{"Drug_ID": "AZ1", "Drug": "CC(=O)O", "Y": "-0.5"}],
        ),
        "tdc/solubility_aqsoldb.csv": (
            ["Drug_ID", "Drug", "Y"],
            [
                {"Drug_ID": "S1", "Drug": "CCO", "Y": "1.1"},
                {"Drug_ID": "S_BAD", "Drug": "C1CC", "Y": "-2.0"},
            ],
        ),
    }
    for rel, (cols, rows) in tdc_specs.items():
        record_file(rel, _write_csv(raw_dir / rel, cols, rows))

    # 4. LOTUS metadata (2 Archaeplastida occurrences of same structure incl neem, 1 karanja, 1 Fungi, 1 missing)
    lotus_cols = [
        "structure_wikidata",
        "structure_inchikey",
        "structure_smiles",
        "structure_cid",
        "structure_nameTraditional",
        "structure_nameIupac",
        "structure_taxonomy_npclassifier_01pathway",
        "structure_taxonomy_npclassifier_02superclass",
        "structure_taxonomy_npclassifier_03class",
        "organism_wikidata",
        "organism_name",
        "organism_taxonomy_02kingdom",
        "reference_doi",
    ]
    lotus_rows = [
        {
            "structure_wikidata": "Q1",
            "structure_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "structure_smiles": "CCO",
            "structure_cid": "702",
            "structure_nameTraditional": "Ethanol",
            "structure_nameIupac": "ethanol",
            "structure_taxonomy_npclassifier_01pathway": "Other",
            "structure_taxonomy_npclassifier_02superclass": "Other",
            "structure_taxonomy_npclassifier_03class": "Other",
            "organism_wikidata": "Q_NEEM",
            "organism_name": "Azadirachta indica",
            "organism_taxonomy_02kingdom": "Archaeplastida",
            "reference_doi": "10.1000/neem",
        },
        {
            "structure_wikidata": "Q1",
            "structure_inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "structure_smiles": "OCC",
            "structure_cid": "702",
            "structure_nameTraditional": "Ethanol",
            "structure_nameIupac": "ethanol",
            "structure_taxonomy_npclassifier_01pathway": "Other",
            "structure_taxonomy_npclassifier_02superclass": "Other",
            "structure_taxonomy_npclassifier_03class": "Other",
            "organism_wikidata": "Q_OTHER_PLANT",
            "organism_name": "Oryza sativa",
            "organism_taxonomy_02kingdom": "Archaeplastida",
            "reference_doi": "10.1000/rice",
        },
        {
            "structure_wikidata": "Q2",
            "structure_inchikey": "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
            "structure_smiles": "COc1c(-c2ccccc2)oc2ccc3occc3c2c1=O",
            "structure_cid": "100633",
            "structure_nameTraditional": "Karanjin",
            "structure_nameIupac": "karanjin",
            "structure_taxonomy_npclassifier_01pathway": "Shikimates and Phenylpropanoids",
            "structure_taxonomy_npclassifier_02superclass": "Flavonoids",
            "structure_taxonomy_npclassifier_03class": "Flavones",
            "organism_wikidata": "Q_KARANJA",
            "organism_name": "Pongamia pinnata",
            "organism_taxonomy_02kingdom": "Archaeplastida",
            "reference_doi": "10.1000/karanja",
        },
        {
            "structure_wikidata": "Q3",
            "structure_inchikey": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
            "structure_smiles": "c1ccccc1",
            "structure_cid": "241",
            "structure_nameTraditional": "Benzene",
            "structure_nameIupac": "benzene",
            "structure_taxonomy_npclassifier_01pathway": "",
            "structure_taxonomy_npclassifier_02superclass": "",
            "structure_taxonomy_npclassifier_03class": "",
            "organism_wikidata": "Q_FUNGI",
            "organism_name": "Saccharomyces cerevisiae",
            "organism_taxonomy_02kingdom": "Fungi",
            "reference_doi": "10.1000/fungi",
        },
        {
            "structure_wikidata": "Q4",
            "structure_inchikey": "VNWKTOKETHGBQD-UHFFFAOYSA-N",
            "structure_smiles": "C",
            "structure_cid": "297",
            "structure_nameTraditional": "Methane",
            "structure_nameIupac": "methane",
            "structure_taxonomy_npclassifier_01pathway": "",
            "structure_taxonomy_npclassifier_02superclass": "",
            "structure_taxonomy_npclassifier_03class": "",
            "organism_wikidata": "Q_UNK",
            "organism_name": "Unknown taxon",
            "organism_taxonomy_02kingdom": "",
            "reference_doi": "10.1000/unk",
        },
    ]
    gz_buf = io.BytesIO()
    with gzip.GzipFile(fileobj=gz_buf, mode="wb", mtime=0) as gz:
        gz.write(csv_bytes(lotus_cols, lotus_rows))
    record_file("lotus/260413_frozen_metadata.csv.gz", gz_buf.getvalue())
    record_file("lotus/260413_frozen.csv.gz", b"stub-frozen")

    manifest_path = raw_dir.parent / "sources.tsv"
    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["path", "bytes", "publisher_checksum", "url"])
        writer.writerows(manifest_rows)
    return manifest_path


def test_parse_checksum_accepts_md5_and_sha256_and_rejects_bad_formats() -> None:
    assert parse_checksum("MD5:ABC123") == ("md5", "abc123")
    assert parse_checksum("sha256:deadbeef") == ("sha256", "deadbeef")
    with pytest.raises(ValueError, match="format"):
        parse_checksum("abc123")
    with pytest.raises(ValueError, match="Unsupported"):
        parse_checksum("sha1:abc123")
    with pytest.raises(ValueError, match="empty"):
        parse_checksum("md5:")


def test_verify_file_detects_missing_size_mismatch_and_hash_mismatch(tmp_path: Path) -> None:
    target = tmp_path / "sample.bin"
    payload = b"verdemol"
    target.write_bytes(payload)
    good_md5 = f"md5:{_md5_hex(payload)}"
    verified = verify_file(target, len(payload), good_md5)
    assert verified.checksum == good_md5

    with pytest.raises(FileNotFoundError):
        verify_file(tmp_path / "missing.bin", 1, good_md5)
    with pytest.raises(ValueError, match="expected 99 bytes"):
        verify_file(target, 99, good_md5)
    with pytest.raises(ValueError, match="md5 mismatch"):
        verify_file(target, len(payload), "md5:" + "0" * 32)


def test_load_sources_manifest_rejects_unsafe_or_malformed_rows(tmp_path: Path) -> None:
    bad_url = tmp_path / "sources.tsv"
    bad_url.write_text(
        "path\tbytes\tpublisher_checksum\turl\ntdc/dili.csv\t10\tmd5:abc\thttp://insecure.example/a\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="https://"):
        load_sources_manifest(bad_url)

    abs_path = tmp_path / "abs.tsv"
    abs_path.write_text(
        "path\tbytes\tpublisher_checksum\turl\n/etc/passwd\t10\tmd5:abc\thttps://example.org/a\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="relative"):
        load_sources_manifest(abs_path)


def test_fetch_sources_prevents_path_traversal_and_corrupted_overwrite(tmp_path: Path) -> None:
    cache_dir = tmp_path / "raw"
    traversal = tmp_path / "sources_traversal.tsv"
    traversal.write_text(
        "path\tbytes\tpublisher_checksum\turl\n../escape.csv\t3\tmd5:acbd18db4cc2f85cedef654fccc4a4d8\thttps://example.org/e\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Unsafe manifest path"):
        fetch_sources(traversal, cache_dir, check_only=True)

    payload = b"abc"
    manifest = tmp_path / "sources_ok.tsv"
    manifest.write_text(
        f"path\tbytes\tpublisher_checksum\turl\ntdc/dili.csv\t3\tmd5:{_md5_hex(payload)}\thttps://example.org/dili.csv\n",
        encoding="utf-8",
    )
    existing = cache_dir / "tdc/dili.csv"
    existing.parent.mkdir(parents=True)
    existing.write_bytes(b"xyz")

    with pytest.raises(ValueError, match="md5 mismatch"):
        fetch_sources(manifest, cache_dir, check_only=False)
    assert existing.read_bytes() == b"xyz"


def test_fetch_sources_atomic_download_and_bad_download_cleanup(tmp_path: Path) -> None:
    cache_dir = tmp_path / "raw"
    payload = b"hello"
    manifest = tmp_path / "sources.tsv"
    manifest.write_text(
        f"path\tbytes\tpublisher_checksum\turl\ntdc/dili.csv\t5\tmd5:{_md5_hex(payload)}\thttps://example.org/dili.csv\n",
        encoding="utf-8",
    )

    def bad_downloader(_url: str, dest: Path, _max_bytes: int) -> None:
        dest.write_bytes(b"wrong")

    with pytest.raises(ValueError, match="md5 mismatch"):
        fetch_sources(manifest, cache_dir, group="tdc", downloader=bad_downloader)
    assert not (cache_dir / "tdc/dili.csv").exists()
    assert list((cache_dir / "tdc").glob("*")) == []

    def good_downloader(_url: str, dest: Path, _max_bytes: int) -> None:
        dest.write_bytes(payload)

    verified = fetch_sources(manifest, cache_dir, group="tdc", downloader=good_downloader)
    assert len(verified) == 1
    assert (cache_dir / "tdc/dili.csv").read_bytes() == payload


def test_prepare_apistox_joins_splits_and_preserves_mixtures(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    report, rejected = prepare_apistox(raw_dir, out_dir)
    assert rejected == []
    assert report.raw_row_count == 3
    assert report.retained_row_count == 3
    assert report.mixture_row_count == 1
    table = pq.read_table(out_dir / "apistox.parquet")
    assert table.column("split_maxmin").to_pylist() == ["train", "train", "test"]
    assert table.column("is_mixture").to_pylist() == [False, False, True]


def test_prepare_apistox_rejects_overlapping_split_files(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    _build_synthetic_raw_tree(raw_dir)
    # Duplicate test row into maxmin_train so train and test overlap
    train_path = raw_dir / "apistox/maxmin_train.csv"
    test_lines = (raw_dir / "apistox/maxmin_test.csv").read_text(encoding="utf-8").splitlines()
    train_path.write_text(
        train_path.read_text(encoding="utf-8") + test_lines[1] + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="overlapping"):
        prepare_apistox(raw_dir, tmp_path / "out")


def test_prepare_adore_streams_zip_drops_mordred_and_joins_challenges(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    report, rejected = prepare_adore(raw_dir, out_dir)
    assert rejected == []
    assert report.retained_row_count == 2
    assert report.duplicate_inchikey_groups == 1
    assert report.label_conflict_groups == 1
    table = pq.read_table(out_dir / "adore.parquet")
    assert "chem_mordred_MW" not in table.column_names
    assert table.column("in_tf2f").to_pylist() == [True, False]
    assert table.column("split_tf2f_occurrence").to_pylist() == ["0", None]
    assert table.column("target_unit").to_pylist() == ["log10(mg/L)", "log10(mg/L)"]


def test_prepare_tdc_flags_label_conflicts_and_quarantines_invalid_smiles(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    herg_report, herg_rej = prepare_tdc_task("herg", raw_dir, out_dir)
    assert herg_rej == []
    assert herg_report.duplicate_inchikey_groups == 1
    assert herg_report.label_conflict_groups == 1
    herg_table = pq.read_table(out_dir / "herg.parquet")
    assert herg_table.column("has_label_conflict").to_pylist() == [True, True]

    sol_report, sol_rej = prepare_tdc_task("solubility_aqsoldb", raw_dir, out_dir, quarantine_invalid=True)
    assert sol_report.raw_row_count == 2
    assert sol_report.retained_row_count == 1
    assert sol_report.rejected_row_count == 1
    assert len(sol_rej) == 1
    assert sol_rej[0].source_line == 3
    assert "Invalid SMILES" in sol_rej[0].reason

    with pytest.raises(ValueError, match="Invalid SMILES"):
        prepare_tdc_task("solubility_aqsoldb", raw_dir, tmp_path / "strict_out", quarantine_invalid=False)


def test_prepare_lotus_filters_archaeplastida_and_preserves_botanical_flags(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    _build_synthetic_raw_tree(raw_dir)

    report, rejected = prepare_lotus_plantae(raw_dir, out_dir)
    assert rejected == []
    assert report.extra_counts["raw_metadata_rows"] == 5
    assert report.extra_counts["plant_occurrence_rows"] == 3
    assert report.extra_counts["excluded_non_plant_rows"] == 2
    assert report.retained_row_count == 2
    table = pq.read_table(out_dir / "lotus_plantae.parquet").to_pylist()
    by_cid = {r["structure_cid"]: r for r in table}
    assert by_cid["702"]["occurrence_count"] == 2
    assert by_cid["702"]["unique_organism_count"] == 2
    assert by_cid["702"]["is_neem"] is True
    assert by_cid["702"]["neem_organism_wikidata"] == "Q_NEEM"
    assert by_cid["100633"]["is_karanja"] is True


def test_prepare_datasets_manifest_license_firewall_and_tamper_detection(tmp_path: Path) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    manifest_tsv = _build_synthetic_raw_tree(raw_dir)

    manifest = prepare_datasets(raw_dir, out_dir, sources_manifest=manifest_tsv, group="all")
    assert len(manifest["datasets"]) == 9
    assert manifest["rejected_rows"]["row_count"] == 1
    assert TASK_SPECS["apistox"].commercial_use_allowed is False
    assert TASK_SPECS["adore"].commercial_use_allowed is True
    assert TASK_SPECS["solubility_aqsoldb"].redistribute_derived_allowed is True
    assert TASK_SPECS["dili"].redistribute_derived_allowed is False
    assert TASK_SPECS["lotus_plantae"].redistribute_derived_allowed is False

    verified = verify_prepared_outputs(out_dir)
    assert len(verified) == 9

    # Tampering with a Parquet file must be caught on re-read verification
    (out_dir / "dili.parquet").write_bytes(b"corrupted")
    with pytest.raises(ValueError):
        verify_prepared_outputs(out_dir)


def test_cli_fetch_check_and_prepare_verify_roundtrip(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    raw_dir = tmp_path / "raw"
    out_dir = tmp_path / "out"
    manifest_tsv = _build_synthetic_raw_tree(raw_dir)

    assert fetch_main(["all", "--manifest", str(manifest_tsv), "--cache-dir", str(raw_dir), "--check"]) == 0
    assert (
        prepare_main(
            [
                "--group",
                "all",
                "--raw-dir",
                str(raw_dir),
                "--output-dir",
                str(out_dir),
                "--sources-manifest",
                str(manifest_tsv),
            ]
        )
        == 0
    )
    assert prepare_main(["--verify-only", "--output-dir", str(out_dir)]) == 0
    captured = capsys.readouterr().out
    assert "Verified 9 Parquet tables" in captured

    # Tampered raw file fails --check cleanly with exit code 1
    (raw_dir / "tdc/dili.csv").write_text("tampered\n", encoding="utf-8")
    assert fetch_main(["tdc", "--manifest", str(manifest_tsv), "--cache-dir", str(raw_dir), "--check"]) == 1
