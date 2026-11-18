"""Check the inputs a step will read against the SHA-256 recorded in its output README.

Every remediation output directory has a README with a list of `- `path`: sha256` lines. Before a
run, each listed input is hashed as the sandbox will see it: tracked files from the commit, ignored
files from the working tree. Hashes are cached by size and modification time.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

from . import gitutil

INPUT_LINE = re.compile(r"^- `([^`]+)`: ([0-9a-f]{64})\s*$")


def recorded_inputs(readme: str) -> dict[str, str]:
    """Inputs listed under '## Input SHA-256' (or any section before code hashes)."""
    found, section = {}, ""
    for line in readme.splitlines():
        if line.startswith("## "):
            section = line[3:].strip().lower()
            continue
        if section.startswith("code"):
            continue
        match = INPUT_LINE.match(line.strip())
        if match:
            found[match.group(1)] = match.group(2)
    return found


def readme_paths(out: str) -> list[str]:
    """The README of an output path and of its parents up to the suite folder."""
    parts = Path(out).parts
    paths = []
    for i in range(len(parts), 0, -1):
        paths.append(str(Path(*parts[:i]) / "README.md"))
    return paths


class HashCache:
    def __init__(self, path: Path):
        self.path = path
        try:
            self.data = json.loads(path.read_text())
        except (OSError, ValueError):
            self.data = {}
        self.dirty = False

    def file(self, path: Path) -> str:
        st = path.stat()
        key = str(path.resolve())
        stamp = [st.st_size, st.st_mtime_ns]
        cached = self.data.get(key)
        if cached and cached[0] == stamp:
            return cached[1]
        digest = hashlib.sha256()
        with open(path, "rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                digest.update(chunk)
        value = digest.hexdigest()
        self.data[key] = [stamp, value]
        self.dirty = True
        return value

    def save(self) -> None:
        if self.dirty:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.path.write_text(json.dumps(self.data))
            self.dirty = False


def check(repo: Path, commit: str, outputs: list[str], cache: HashCache, base: Path | None = None) -> list[dict]:
    """One row per recorded input of the given outputs: status match, mismatch or missing.

    `base` is the tree to hash ignored files from; it defaults to the working tree (repo)."""
    base = base or repo
    seen: dict[str, dict] = {}
    for out in outputs:
        for readme in readme_paths(out):
            text = gitutil.show(repo, commit, readme)
            if text is None:
                continue
            for path, expected in recorded_inputs(text.decode(errors="replace")).items():
                if path in seen:
                    continue
                row = {"input": path, "recorded": expected, "readme": readme}
                blob = gitutil.show(repo, commit, path) if gitutil.exists_at(repo, commit, path) else None
                if blob is not None:
                    actual, source = hashlib.sha256(blob).hexdigest(), "commit"
                else:
                    local = base / path
                    if local.is_file():
                        actual, source = cache.file(local), "working tree"
                    else:
                        actual, source = "", "absent"
                row.update(actual=actual, source=source,
                           status="missing" if not actual else ("match" if actual == expected else "mismatch"))
                seen[path] = row
            break  # the nearest README describes this output
    cache.save()
    return list(seen.values())
