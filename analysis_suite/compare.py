"""Compare a sandbox after a run with the files committed at its version.

Each changed file gets one verdict:
  identical      rewritten by the run with the same bytes (only counted, never listed)
  untouched      a tracked output the run did not rewrite (only counted)
  metadata       differs only in dates, commit lines, timings or sandbox paths
  tolerance      every number agrees within rtol/atol, and all text agrees
  differs        a value, a line or the shape changed
  binary         an image, PDF or other binary file changed; content not compared
  new            the file did not exist at the version
  missing        the file existed at the version and the run deleted it
"""
from __future__ import annotations

import csv
import difflib
import fnmatch
import io
import json
import math
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

from . import gitutil

TEXT_SUFFIXES = {".md", ".txt", ".log", ".tex", ".bib", ".sha256", ".R", ".py", ".sh", ".yaml", ".yml", ".toml", ".html"}
TABLE_SUFFIXES = {".csv": ",", ".tsv": "\t"}
VOLATILE_KEY = re.compile(
    r"(^|_)(date|dates|time|timestamp|at|seconds|secs|elapsed|duration|runtime|mtime|started|finished|"
    r"hostname|host|pid|git_commit|git_head|commit|head|python_executable|cwd|wall)$"
    r"|(^|_)(rss|memory|mem|peak_rss|max_rss)(_|$)", re.IGNORECASE)
VOLATILE_LINE = [
    (re.compile(r"^(\s*[-*]?\s*)(Date|Git HEAD|Commit read from \.git|Commit|Generated|Run at|Started|Finished)\s*:.*$",
                re.IGNORECASE), r"\1\2: <volatile>"),
    (re.compile(r"\d{4}-\d{2}-\d{2}[T _]\d{2}:\d{2}(:\d{2}(\.\d+)?)?([+-]\d{2}:?\d{2}|Z)?"), "<timestamp>"),
    (re.compile(r"\b\d{4}-\d{2}-\d{2}\b"), "<date>"),
    (re.compile(r"\b\d+(\.\d+)?\s*(s|sec|secs|seconds|min|minutes)\b"), "<duration>"),
    (re.compile(r"\b[0-9a-f]{40}\b"), "<sha>"),
]


@dataclass
class FileResult:
    path: str
    verdict: str
    detail: str = ""
    max_abs: float | None = None
    max_rel: float | None = None
    reference: str = ""


@dataclass
class Comparison:
    rtol: float
    atol: float
    groups: dict = field(default_factory=dict)      # output path -> {"tracked", "identical", "untouched"}
    files: list = field(default_factory=list)       # FileResult for every non-identical file
    unexpected: list = field(default_factory=list)  # changed paths outside every declared output

    def counts(self) -> dict:
        tally = {"identical": sum(g["identical"] for g in self.groups.values()),
                 "untouched": sum(g.get("untouched", 0) for g in self.groups.values())}
        for item in self.files:
            tally[item.verdict] = tally.get(item.verdict, 0) + 1
        return tally

    def verdict(self) -> str:
        c = self.counts()
        if c.get("differs") or c.get("missing"):
            return "not reproduced"
        if c.get("binary"):
            return "reproduced except binary files" if (c.get("identical") or c.get("metadata") or c.get("tolerance")) else "binary files only"
        if c.get("tolerance"):
            return "reproduced within tolerance"
        if c.get("identical") or c.get("metadata"):
            return "reproduced"
        if c.get("new"):
            return "new outputs only"
        if c.get("untouched"):
            return "no outputs rewritten"
        return "nothing to compare"

    def to_dict(self) -> dict:
        return {"rtol": self.rtol, "atol": self.atol, "verdict": self.verdict(), "counts": self.counts(),
                "groups": self.groups, "files": [asdict(f) for f in self.files], "unexpected": self.unexpected}


def _normalise_text(text: str, tree: str = "", repo: str = "") -> list[str]:
    lines = []
    for line in text.splitlines():
        for path in (tree, repo):
            if path:
                line = line.replace(path, "<repo>")
        for pattern, repl in VOLATILE_LINE:
            line = pattern.sub(repl, line)
        lines.append(line.rstrip())
    return lines


def _number(text):
    if isinstance(text, bool):
        return None
    if isinstance(text, (int, float)):
        return float(text)
    try:
        value = float(str(text).strip())
    except ValueError:
        return None
    return value


class _Numeric:
    def __init__(self, rtol: float, atol: float):
        self.rtol, self.atol = rtol, atol
        self.max_abs = 0.0
        self.max_rel = 0.0
        self.any_numeric_diff = False

    def same(self, a: float, b: float) -> bool:
        if math.isnan(a) and math.isnan(b):
            return True
        if math.isinf(a) or math.isinf(b) or math.isnan(a) or math.isnan(b):
            return a == b
        diff = abs(a - b)
        if diff:
            self.any_numeric_diff = True
            self.max_abs = max(self.max_abs, diff)
            self.max_rel = max(self.max_rel, diff / max(abs(a), abs(b)))
        return diff <= self.atol + self.rtol * max(abs(a), abs(b))


def compare_table(old: bytes, new: bytes, delimiter: str, rtol: float, atol: float) -> FileResult:
    a = list(csv.reader(io.StringIO(old.decode(errors="replace")), delimiter=delimiter))
    b = list(csv.reader(io.StringIO(new.decode(errors="replace")), delimiter=delimiter))
    if len(a) != len(b):
        return FileResult("", "differs", f"{len(a) - 1} rows before, {len(b) - 1} now")
    if a and b and a[0] != b[0]:
        return FileResult("", "differs", f"header changed: {a[0][:6]} -> {b[0][:6]}")
    num = _Numeric(rtol, atol)
    bad = []
    header = a[0] if a else []
    for r, (ra, rb) in enumerate(zip(a, b)):
        if len(ra) != len(rb):
            bad.append(f"row {r}: {len(ra)} cells before, {len(rb)} now")
            continue
        for c, (x, y) in enumerate(zip(ra, rb)):
            if x == y:
                continue
            fx, fy = _number(x), _number(y)
            if fx is not None and fy is not None:
                if not num.same(fx, fy):
                    bad.append(f"row {r} {header[c] if c < len(header) else c}: {x} -> {y}")
            elif _normalise_text(x) != _normalise_text(y):
                bad.append(f"row {r} {header[c] if c < len(header) else c}: {x!r} -> {y!r}")
        if len(bad) >= 5:
            break
    if bad:
        return FileResult("", "differs", "; ".join(bad[:5]), num.max_abs or None, num.max_rel or None)
    return FileResult("", "tolerance" if num.any_numeric_diff else "metadata",
                      "numbers within tolerance" if num.any_numeric_diff else "number formatting, dates or timings only",
                      num.max_abs or None, num.max_rel or None)


def _json_diff(a, b, num: _Numeric, path: str, out: list, volatile: list) -> None:
    if len(out) >= 5:
        return
    if isinstance(a, dict) and isinstance(b, dict):
        for key in sorted(set(a) | set(b)):
            sub = f"{path}.{key}" if path else str(key)
            if key not in a or key not in b:
                out.append(f"{sub}: {'added' if key not in a else 'removed'}")
            elif VOLATILE_KEY.search(str(key)) and a[key] != b[key]:
                volatile.append(sub)
            else:
                _json_diff(a[key], b[key], num, sub, out, volatile)
        return
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: length {len(a)} -> {len(b)}")
            return
        for i, (x, y) in enumerate(zip(a, b)):
            _json_diff(x, y, num, f"{path}[{i}]", out, volatile)
        return
    fa, fb = _number(a) if not isinstance(a, str) else None, _number(b) if not isinstance(b, str) else None
    if fa is not None and fb is not None:
        if not num.same(fa, fb):
            out.append(f"{path}: {a} -> {b}")
        return
    if a != b:
        if isinstance(a, str) and isinstance(b, str) and _normalise_text(a) == _normalise_text(b):
            volatile.append(path)
        else:
            out.append(f"{path}: {str(a)[:60]!r} -> {str(b)[:60]!r}")


def compare_json(old: bytes, new: bytes, rtol: float, atol: float) -> FileResult:
    try:
        a, b = json.loads(old), json.loads(new)
    except ValueError:
        return compare_text(old, new)
    num, out, volatile = _Numeric(rtol, atol), [], []
    _json_diff(a, b, num, "", out, volatile)
    if out:
        return FileResult("", "differs", "; ".join(out[:5]), num.max_abs or None, num.max_rel or None)
    if num.any_numeric_diff:
        return FileResult("", "tolerance", "numbers within tolerance", num.max_abs, num.max_rel)
    return FileResult("", "metadata", "only " + ", ".join(volatile[:4]) if volatile else "formatting only")


def _without_code_hashes(lines: list[str]) -> list[str]:
    """Drop a README's '## Code SHA-256' section, which later versions of write_readme add."""
    out, skipping = [], False
    for line in lines:
        if line.startswith("## "):
            skipping = line.strip().lower().startswith("## code sha-256")
        if not skipping:
            out.append(line)
    while out and not out[-1].strip():
        out.pop()
    return out


def compare_text(old: bytes, new: bytes, tree: str = "", repo: str = "") -> FileResult:
    a = _normalise_text(old.decode(errors="replace"), tree, repo)
    b = _normalise_text(new.decode(errors="replace"), tree, repo)
    if a == b:
        return FileResult("", "metadata", "dates, commits, timings or paths only")
    if _without_code_hashes(a) == _without_code_hashes(b):
        return FileResult("", "metadata", "code SHA-256 section added or changed; inputs and results unchanged")
    diff = [line for line in difflib.unified_diff(a, b, lineterm="", n=0) if line[:1] in "+-" and line[:3] not in ("+++", "---")]
    return FileResult("", "differs", " | ".join(d[:100] for d in diff[:4]))


def compare_arrays(old: bytes, new: bytes, rtol: float, atol: float) -> FileResult:
    import numpy as np
    try:
        a, b = np.load(io.BytesIO(old), allow_pickle=False), np.load(io.BytesIO(new), allow_pickle=False)
    except Exception as exc:  # noqa: BLE001 - any unreadable array is reported, not raised
        return FileResult("", "binary", f"could not read arrays ({type(exc).__name__})")
    pairs = {"": (a, b)} if isinstance(a, np.ndarray) else {k: (a[k], b[k]) for k in a.files if k in b.files}
    if not isinstance(a, np.ndarray) and set(a.files) != set(b.files):
        return FileResult("", "differs", f"arrays {sorted(a.files)} -> {sorted(b.files)}")
    max_abs = max_rel = 0.0
    for name, (x, y) in pairs.items():
        if x.shape != y.shape or x.dtype.kind != y.dtype.kind:
            return FileResult("", "differs", f"{name or 'array'}: shape {x.shape} -> {y.shape}")
        if x.dtype.kind in "fc":
            if not np.allclose(x, y, rtol=rtol, atol=atol, equal_nan=True):
                d = np.nanmax(np.abs(x - y)) if x.size else 0.0
                return FileResult("", "differs", f"{name or 'array'}: max abs diff {d:.3g}", float(d))
            if x.size:
                d = np.abs(x - y)
                d = d[~np.isnan(d)]
                if d.size:
                    max_abs = max(max_abs, float(d.max()))
                    denom = np.maximum(np.abs(x), np.abs(y))
                    with np.errstate(divide="ignore", invalid="ignore"):
                        rel = np.where(denom > 0, np.abs(x - y) / denom, 0.0)
                    max_rel = max(max_rel, float(np.nanmax(rel)))
        elif not np.array_equal(x, y):
            return FileResult("", "differs", f"{name or 'array'}: values changed")
    if max_abs == 0:
        return FileResult("", "metadata", "same arrays, different file bytes")
    return FileResult("", "tolerance", "arrays within tolerance", max_abs, max_rel)


def compare_images(old: bytes, new: bytes) -> FileResult:
    try:
        from PIL import Image
        import numpy as np
        a = np.asarray(Image.open(io.BytesIO(old)).convert("RGBA"))
        b = np.asarray(Image.open(io.BytesIO(new)).convert("RGBA"))
    except Exception:  # noqa: BLE001
        return FileResult("", "binary", "image bytes changed")
    if a.shape == b.shape and (a == b).all():
        return FileResult("", "metadata", "pixel-identical, metadata differs")
    share = float((a != b).any(axis=-1).mean()) if a.shape == b.shape else 1.0
    return FileResult("", "binary", f"pixels differ ({100 * share:.2f} percent of pixels)" if a.shape == b.shape
                      else f"size {a.shape[:2]} -> {b.shape[:2]}")


def classify(path: str, old: bytes, new: bytes, rtol: float, atol: float, tree: str = "", repo: str = "") -> FileResult:
    if old == new:
        return FileResult(path, "identical")
    suffix = Path(path).suffix
    if suffix in TABLE_SUFFIXES:
        result = compare_table(old, new, TABLE_SUFFIXES[suffix], rtol, atol)
    elif suffix == ".json":
        result = compare_json(old, new, rtol, atol)
    elif suffix in (".npz", ".npy"):
        result = compare_arrays(old, new, rtol, atol)
    elif suffix in (".png", ".jpg", ".jpeg"):
        result = compare_images(old, new)
    elif suffix in TEXT_SUFFIXES or suffix == "" or suffix == ".svg":
        try:
            old.decode("utf-8")
            new.decode("utf-8")
            result = compare_text(old, new, tree, repo)
        except UnicodeDecodeError:
            result = FileResult(path, "binary", "binary bytes changed")
    else:
        result = FileResult(path, "binary", f"{suffix or 'file'} bytes changed")
    result.path = path
    return result


def _owner(path: str, outputs: list[str]) -> str | None:
    best = None
    for out in outputs:
        if out == "" or path == out or path.startswith(out.rstrip("/") + "/"):
            if best is None or len(out) > len(best):
                best = out
    return best


def _ignored(path: str, patterns) -> bool:
    for pattern in patterns:
        if path == pattern or path.startswith(pattern.rstrip("/") + "/") or fnmatch.fnmatch(path, pattern):
            return True
    return False


def compare_sandbox(tree: Path, commit: str, outputs: list[str], rtol: float, atol: float,
                    compare_to: dict | None = None, repo: Path | None = None,
                    ignore: list[str] = (), since: float | None = None) -> Comparison:
    """Classify every change in the sandbox. `outputs` are the declared output paths of the steps run.

    Tracked output files that git reports unchanged are `identical` if the run rewrote them (modified
    after `since`) and `untouched` otherwise."""
    compare_to = compare_to or {}
    outputs = sorted(set(outputs))
    result = Comparison(rtol=rtol, atol=atol)
    for out in outputs:
        result.groups[out] = {"tracked": 0, "identical": 0, "untouched": 0}
    changed = set()
    for code, path in gitutil.status(tree):
        if _ignored(path, ignore):
            continue
        changed.add(path)
        owner = _owner(path, outputs)
        if owner is None:
            result.unexpected.append(path)
        new_file = tree / path
        if code == "??":
            mapped = next(((new, ref) for new, ref in compare_to.items() if path.startswith(new + "/")), None)
            if mapped:
                ref_path = mapped[1] + path[len(mapped[0]):]
                old = gitutil.show(tree, commit, ref_path)
                if old is None:
                    item = FileResult(path, "new", "no counterpart in the reference run", reference=ref_path)
                else:
                    item = classify(path, old, new_file.read_bytes(), rtol, atol, str(tree), str(repo or ""))
                    item.reference = ref_path
                    if owner is not None:
                        result.groups[owner]["tracked"] += 1
                        if item.verdict == "identical":
                            result.groups[owner]["identical"] += 1
                    if item.verdict == "identical":
                        continue
            else:
                item = FileResult(path, "new")
        elif "D" in code:
            item = FileResult(path, "missing", "deleted by the run")
        else:
            old = gitutil.show(tree, commit, path) or b""
            item = classify(path, old, new_file.read_bytes() if new_file.is_file() else b"", rtol, atol,
                            str(tree), str(repo or ""))
            if item.verdict == "identical":
                changed.discard(path)
                continue
        result.files.append(item)
    for out in outputs:
        if any(out == new or out.startswith(new + "/") for new in compare_to):
            continue
        group = result.groups[out]
        for path in gitutil.files_under(tree, commit, out):
            if _owner(path, outputs) != out or _ignored(path, ignore):
                continue
            group["tracked"] += 1
            if path in changed:
                continue
            try:
                rewritten = since is not None and (tree / path).stat().st_mtime >= since
            except OSError:
                rewritten = False
            group["identical" if rewritten or since is None else "untouched"] += 1
    _explain_hash_lists(tree, commit, result)
    order = {"differs": 0, "missing": 1, "binary": 2, "tolerance": 3, "new": 4, "metadata": 5}
    result.files.sort(key=lambda f: (order.get(f.verdict, 9), f.path))
    return result


def _hash_rows(data: bytes) -> dict | None:
    rows = list(csv.reader(io.StringIO(data.decode(errors="replace"))))
    if not rows or "path" not in rows[0] or "sha256" not in rows[0]:
        return None
    ip, ih = rows[0].index("path"), rows[0].index("sha256")
    return {r[ip]: r[ih] for r in rows[1:] if len(r) > max(ip, ih)}


def _explain_hash_lists(tree: Path, commit: str, result: Comparison) -> None:
    """A list of output hashes changes whenever a listed file does. If every changed row is a file judged
    metadata or tolerance in this comparison, the list itself is metadata."""
    benign = {f.path for f in result.files if f.verdict in ("metadata", "tolerance")}
    for item in result.files:
        if item.verdict != "differs" or "sha256" not in Path(item.path).name.lower() or not item.path.endswith(".csv"):
            continue
        old = _hash_rows(gitutil.show(tree, commit, item.path) or b"")
        new = _hash_rows((tree / item.path).read_bytes())
        if old is None or new is None or set(old) != set(new):
            continue
        base = str(Path(item.path).parent)
        changed = [k for k in old if old[k] != new[k]]
        if all(f"{base}/{k}" in benign for k in changed):
            item.verdict = "metadata"
            item.detail = (f"hash list; its {len(changed)} changed rows are files that differ only in metadata "
                           "or within tolerance")
