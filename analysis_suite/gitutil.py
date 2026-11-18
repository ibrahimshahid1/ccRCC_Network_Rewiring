"""Thin wrappers around the git command line. Nothing here commits, pushes, resets or stashes."""
from __future__ import annotations

import subprocess
from functools import lru_cache
from pathlib import Path


class GitError(RuntimeError):
    pass


def git(repo: Path, *args: str, binary: bool = False, check: bool = True):
    proc = subprocess.run(["git", "-C", str(repo), *args], capture_output=True)
    if check and proc.returncode != 0:
        raise GitError(f"git {' '.join(args)} failed: {proc.stderr.decode(errors='replace').strip()}")
    return proc.stdout if binary else proc.stdout.decode(errors="replace")


def resolve(repo: Path, ref: str) -> str:
    """Full commit hash for a ref, or GitError."""
    return git(repo, "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}").strip()


def try_resolve(repo: Path, ref: str) -> str | None:
    try:
        return resolve(repo, ref)
    except GitError:
        return None


@lru_cache(maxsize=64)
def _tree_files(repo: str, commit: str) -> tuple:
    names = git(Path(repo), "ls-tree", "-r", "-z", "--name-only", commit).split("\0")
    return tuple(sorted(filter(None, names)))


@lru_cache(maxsize=64)
def _tree_paths(repo: str, commit: str) -> frozenset:
    paths = set()
    for name in _tree_files(repo, commit):
        paths.add(name)
        parts = name.split("/")
        for i in range(1, len(parts)):
            paths.add("/".join(parts[:i]))
    return frozenset(paths)


def exists_at(repo: Path, commit: str, path: str) -> bool:
    """True if a file or directory is tracked at the commit."""
    return path.strip("/") in _tree_paths(str(repo), commit)


def files_under(repo: Path, commit: str, root: str) -> list[str]:
    """Tracked files at the commit under a directory, or the file itself; every file if root is empty."""
    root = root.strip("/")
    files = _tree_files(str(repo), commit)
    if not root:
        return list(files)
    return [p for p in files if p == root or p.startswith(root + "/")]


def show(repo: Path, commit: str, path: str) -> bytes | None:
    proc = subprocess.run(["git", "-C", str(repo), "show", f"{commit}:{path}"], capture_output=True)
    return proc.stdout if proc.returncode == 0 else None


def head(repo: Path) -> str:
    return resolve(repo, "HEAD")


def branch(repo: Path) -> str:
    return git(repo, "rev-parse", "--abbrev-ref", "HEAD").strip()


def dirty_paths(repo: Path) -> list[str]:
    out = git(repo, "status", "--porcelain=v1", "-z", "--untracked-files=no")
    return [entry[3:] for entry in out.split("\0") if entry]


def log(repo: Path, limit: int = 50) -> list[tuple[str, str, str]]:
    out = git(repo, "log", f"-{limit}", "--format=%H%x1f%ad%x1f%s", "--date=short")
    rows = []
    for line in out.splitlines():
        sha, date, subject = line.split("\x1f", 2)
        rows.append((sha, date, subject))
    return rows


def commit_date(repo: Path, commit: str) -> str:
    return git(repo, "show", "-s", "--format=%ad", "--date=short", commit).strip()


def commit_subject(repo: Path, commit: str) -> str:
    return git(repo, "show", "-s", "--format=%s", commit).strip()


def ignored_paths(repo: Path, roots: list[str]) -> list[str]:
    """Git-ignored paths under the roots in the working tree; wholly ignored directories end in '/'."""
    roots = [r for r in roots if (repo / r).exists()]
    if not roots:
        return []
    out = git(repo, "ls-files", "-z", "--others", "--ignored", "--exclude-standard", "--directory", "--", *roots)
    return [p for p in out.split("\0") if p]


def status(tree: Path) -> list[tuple[str, str]]:
    """(XY code, path) for every change in a worktree, untracked files listed one by one."""
    out = git(tree, "status", "--porcelain=v1", "-z", "--untracked-files=all", "--no-renames")
    entries = []
    for item in out.split("\0"):
        if item:
            entries.append((item[:2], item[3:]))
    return entries


def worktree_add(repo: Path, dest: Path, commit: str) -> None:
    git(repo, "worktree", "add", "--detach", "--quiet", str(dest), commit)


def worktree_remove(repo: Path, dest: Path) -> None:
    git(repo, "worktree", "remove", "--force", str(dest), check=False)
    git(repo, "worktree", "prune", check=False)
