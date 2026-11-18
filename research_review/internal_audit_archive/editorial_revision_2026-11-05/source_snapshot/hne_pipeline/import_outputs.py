"""Safely preserve a machine's output archive without replacing active source files."""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import stat
import tempfile
import zipfile


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def import_archive(archive, destination):
    """Extract into a new directory; reject traversal, links, duplicates and collisions."""
    archive, destination = Path(archive).resolve(), Path(destination).absolute()
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(f"Import destination already exists: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as source:
        members, seen = [], set()
        for member in source.infolist():
            path = PurePosixPath(member.filename)
            mode = member.external_attr >> 16
            if (path.is_absolute() or not path.parts or ".." in path.parts
                    or "\\" in member.filename or ":" in member.filename
                    or stat.S_ISLNK(mode)):
                raise ValueError(f"Unsafe ZIP member: {member.filename}")
            if str(path).casefold() in seen:
                raise ValueError(f"Duplicate ZIP member: {member.filename}")
            seen.add(str(path).casefold())
            members.append(member)
        required = sum(m.file_size for m in members)
        if required > shutil.disk_usage(destination.parent).free:
            raise OSError(f"Need {required} free bytes to import archive")
        staging = Path(tempfile.mkdtemp(prefix=destination.name + ".partial-",
                                        dir=destination.parent))
        try:
            files = []
            for member in members:
                target = staging.joinpath(*PurePosixPath(member.filename).parts)
                if member.is_dir():
                    target.mkdir(parents=True, exist_ok=True)
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                digest = hashlib.sha256()
                with source.open(member) as src, target.open("xb") as dst:
                    for chunk in iter(lambda: src.read(1024 * 1024), b""):
                        dst.write(chunk)
                        digest.update(chunk)
                files.append({"path": member.filename, "bytes": member.file_size,
                              "sha256": digest.hexdigest()})
            receipt = {"archive": str(archive), "archive_sha256": sha256(archive),
                       "imported_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                       "destination": str(destination), "n_files": len(files),
                       "uncompressed_bytes": required, "files": files}
            (staging / "import_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
            os.rename(staging, destination)
        except BaseException:
            shutil.rmtree(staging)
            raise
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--destination", type=Path)
    args = parser.parse_args()
    destination = args.destination or (Path(__file__).resolve().parents[1] / "data" /
                                       "imports" / args.archive.stem)
    receipt = import_archive(args.archive, destination)
    print(json.dumps({k: v for k, v in receipt.items() if k != "files"}, indent=2))


if __name__ == "__main__":
    main()
