"""Fetch (or recheck offline) the learning reference's pinned research inputs."""

import argparse
import csv
import hashlib
import os
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CACHE = HERE / "raw"


def verify(path: Path, size: int, checksum: str) -> None:
    actual_size = path.stat().st_size
    if actual_size != size:
        raise ValueError(f"{path}: expected {size} bytes, found {actual_size}")
    algorithm, expected = checksum.split(":")
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, algorithm).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: {algorithm} mismatch: expected {expected}, found {actual}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "group", choices=("all", "adore", "apistox", "lotus", "tdc"), default="all", nargs="?"
    )
    parser.add_argument("--check", action="store_true", help="verify existing files without network")
    args = parser.parse_args()
    os.umask(0o077)
    with (HERE / "sources.tsv").open(encoding="utf-8", newline="") as manifest:
        for row in csv.DictReader(manifest, delimiter="\t"):
            relative = Path(row["path"])
            if args.group != "all" and relative.parts[0] != args.group:
                continue
            destination = CACHE / relative
            if not destination.resolve().is_relative_to(CACHE.resolve()):
                raise ValueError(f"Outside the data cache: {relative}")
            size, checksum = int(row["bytes"]), row["publisher_checksum"]
            if args.check or destination.exists():
                verify(destination, size, checksum)
            else:
                CACHE.mkdir(mode=0o700, exist_ok=True)
                destination.parent.mkdir(mode=0o700, exist_ok=True)
                with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as tmp:
                    partial = Path(tmp.name)
                try:
                    subprocess.run(
                        ["curl", "-q", "--fail", "--location", "--silent", "--show-error",
                         "--proto", "=https", "--proto-redir", "=https", "--retry", "2",
                         "--connect-timeout", "20", "--max-time", "900", "--max-filesize",
                         str(size), "--output", str(partial), row["url"]], check=True,
                    )
                    verify(partial, size, checksum)
                    partial.replace(destination)
                finally:
                    partial.unlink(missing_ok=True)
            print(f"Verified {relative} ({size:,} bytes)", flush=True)


if __name__ == "__main__":
    main()
