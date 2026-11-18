"""Sandboxes: a shared clone checked out at one commit, plus the git-ignored inputs the analyses read.

Ignored inputs are cloned with APFS copy-on-write (`cp -c`), so a sandbox costs almost no disk on
macOS and a write inside it can never reach the working tree. Inputs listed under `link` are large
and read-only (embedding bags, tile coordinates) and are symlinked instead.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

from . import gitutil
from .registry import Registry, matches_skip


def _clone(src: Path, dst: Path) -> str:
    """Copy src to dst, by clone where the filesystem allows it. Returns 'clone' or 'copy'."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if sys.platform == "darwin":
        if subprocess.run(["cp", "-c", "-R", str(src), str(dst)], capture_output=True).returncode == 0:
            return "clone"
    elif subprocess.run(["cp", "--reflink=auto", "-R", str(src), str(dst)], capture_output=True).returncode == 0:
        return "copy"
    if src.is_dir():
        shutil.copytree(src, dst, symlinks=True, dirs_exist_ok=True)
    else:
        shutil.copy2(src, dst)
    return "copy"


def _size(path: Path) -> int:
    if path.is_symlink() or path.is_file():
        return path.lstat().st_size
    return sum(p.lstat().st_size for p in path.rglob("*") if p.is_file() and not p.is_symlink())


def _merge_dir(src: Path, dst: Path, skip: list[str], record: list) -> None:
    """Clone every file of src missing from dst; files the commit checked out are never replaced."""
    for item in sorted(src.iterdir()):
        if matches_skip(item.name, skip):
            continue
        target = dst / item.name
        if item.is_dir() and not item.is_symlink():
            if target.exists():
                _merge_dir(item, target, skip, record)
            else:
                record.append((item, target, _clone(item, target)))
        elif not target.exists() and not target.is_symlink():
            record.append((item, target, _clone(item, target)))


def create(repo: Path, commit: str, tree: Path, registry: Registry) -> dict:
    """Make the sandbox and return a record of what was brought in from the working tree."""
    if tree.exists():
        raise FileExistsError(f"Sandbox already exists: {tree}")
    tree.parent.mkdir(parents=True, exist_ok=True)
    # A shared clone borrows this repository's objects, so it is quick and small, and unlike a worktree it
    # has a real .git directory, which some scripts read directly.
    gitutil.git(repo, "clone", "--quiet", "--shared", "--no-checkout", str(repo), str(tree))
    gitutil.git(tree, "-c", "advice.detachedHead=false", "checkout", "--quiet", "--detach", commit)
    record: list = []
    for rel in gitutil.ignored_paths(repo, registry.clone):
        rel_path = rel.rstrip("/")
        if any(matches_skip(part, registry.skip) for part in Path(rel_path).parts):
            continue
        if any(rel_path == link or rel_path.startswith(link + "/") for link in registry.link):
            continue
        src, dst = repo / rel_path, tree / rel_path
        if not src.exists() and not src.is_symlink():
            continue
        if dst.exists() or dst.is_symlink():
            if src.is_dir() and dst.is_dir() and not src.is_symlink():
                _merge_dir(src, dst, registry.skip, record)
            continue
        record.append((src, dst, _clone(src, dst)))
    links = []
    for rel in registry.link:
        src, dst = repo / rel, tree / rel
        if not src.exists():
            continue
        if dst.is_symlink() or dst.exists():
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(src.resolve(), dst)
        links.append({"path": rel, "target": str(src.resolve())})
    cloned = [{"path": str(d.relative_to(tree)), "method": m, "bytes": _size(d)} for _, d, m in record]
    return {"tree": str(tree), "commit": commit, "cloned": cloned, "linked": links,
            "cloned_bytes": sum(c["bytes"] for c in cloned)}


def remove(repo: Path, tree: Path, links: list[str] = ("data/embeddings", "data/tiles")) -> None:
    """Delete a sandbox worktree. Linked inputs are unlinked first, so their targets are untouched."""
    if not tree.exists():
        gitutil.worktree_remove(repo, tree)
        return
    for rel in links:
        link = tree / rel
        if link.is_symlink():
            link.unlink()
    if (tree / ".git").is_file():  # sandboxes made as worktrees
        gitutil.worktree_remove(repo, tree)
    if tree.exists():
        shutil.rmtree(tree)
