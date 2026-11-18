"""The suite registry: versions, suites, steps and their options, read from suites.toml."""
from __future__ import annotations

import fnmatch
import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from . import gitutil

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
REGISTRY_FILE = HERE / "suites.toml"
FLAG_TEXT = {
    "long": "long-running",
    "network": "downloads from the internet",
    "needs_r": "needs Rscript",
    "needs_latex": "needs pdflatex, biber and latexmk",
    "writes_registry": "rewrites research_review/claims_registry.csv",
}
RUN_ALL_STEP = re.compile(r'^\s*\(\s*"([A-Za-z0-9_]+)"\s*,\s*\[', re.MULTILINE)


class RegistryError(ValueError):
    pass


@dataclass
class Option:
    name: str
    arg: str
    type: str
    default: object
    label: str = ""
    choices: list = field(default_factory=list)
    min: int | None = None
    max: int | None = None

    def parse(self, raw):
        """Validate a value given on the command line or interactively."""
        if self.type == "int":
            try:
                value = int(raw)
            except (TypeError, ValueError):
                raise RegistryError(f"{self.name}: expected an integer, got {raw!r}")
            if self.min is not None and value < self.min or self.max is not None and value > self.max:
                raise RegistryError(f"{self.name}: {value} is outside {self.min} to {self.max}")
            return value
        if self.type == "flag":
            if isinstance(raw, bool):
                return raw
            text = str(raw).strip().lower()
            if text in ("1", "true", "yes", "y", "on"):
                return True
            if text in ("0", "false", "no", "n", "off"):
                return False
            raise RegistryError(f"{self.name}: expected yes or no, got {raw!r}")
        if self.type == "choice":
            if raw not in self.choices:
                raise RegistryError(f"{self.name}: choose one of {', '.join(self.choices)}")
            return raw
        if self.type == "multi":
            values = raw if isinstance(raw, list) else [v.strip() for v in str(raw).split(",") if v.strip()]
            bad = [v for v in values if v not in self.choices]
            if bad or not values:
                raise RegistryError(f"{self.name}: choose from {', '.join(self.choices)}")
            return [v for v in self.choices if v in values]
        if self.type == "text":
            if not re.fullmatch(r"[\w .,:=+@/-]*", str(raw)):
                raise RegistryError(f"{self.name}: unsupported characters in {raw!r}")
            return str(raw)
        raise RegistryError(f"{self.name}: unknown option type {self.type}")

    def to_args(self, value) -> list[str]:
        if self.type == "flag":
            return [self.arg] if value else []
        if self.type == "multi":
            return [self.arg, ",".join(value)]
        return [self.arg, str(value)]

    def show(self, value) -> str:
        if self.type == "flag":
            return "yes" if value else "no"
        if self.type == "multi":
            return ",".join(value)
        return str(value)


@dataclass
class Step:
    suite: str
    id: str
    label: str
    argv: list[str]
    out: list[str]
    env: dict
    flags: list[str]
    options: list[Option]
    requires: list[str]
    blocked: str = ""

    @property
    def key(self) -> str:
        return f"{self.suite}.{self.id}"

    def option(self, name: str) -> Option:
        for opt in self.options:
            if opt.name == name:
                return opt
        raise RegistryError(f"{self.key} has no option {name!r}; it has {', '.join(o.name for o in self.options) or 'none'}")


@dataclass
class Suite:
    id: str
    label: str
    summary: str
    kind: str
    out_root: str
    steps: list[Step]
    options: list[Option]
    step_labels: dict
    compare_to: dict
    out: list[str]
    env: dict


@dataclass
class Version:
    id: str
    ref: str
    label: str
    summary: str


@dataclass
class Registry:
    python: str
    clone: list[str]
    link: list[str]
    skip: list[str]
    versions: list[Version]
    suites: list[Suite]

    def suite(self, suite_id: str) -> Suite:
        for suite in self.suites:
            if suite.id == suite_id:
                return suite
        raise RegistryError(f"No suite {suite_id!r}. Suites: {', '.join(s.id for s in self.suites)}")

    def version(self, ident: str, repo: Path = REPO) -> tuple[Version, str]:
        """A curated version by id, or any git ref; returns the version and its full commit hash."""
        for version in self.versions:
            if version.id == ident:
                sha = gitutil.try_resolve(repo, version.ref)
                if not sha:
                    raise RegistryError(f"Version {ident} points at {version.ref}, which is not in this repository")
                return version, sha
        sha = gitutil.try_resolve(repo, ident)
        if not sha:
            raise RegistryError(f"{ident!r} is neither a version id ({', '.join(v.id for v in self.versions)}) nor a git ref")
        for version in self.versions:
            if gitutil.try_resolve(repo, version.ref) == sha:
                return version, sha
        subject = gitutil.commit_subject(repo, sha)
        return Version(id=sha[:7], ref=sha, label=f"Commit {sha[:7]}", summary=subject), sha


def _options(raw: list) -> list[Option]:
    options = []
    for item in raw or []:
        opt = Option(name=item["name"], arg=item.get("arg", ""), type=item["type"], default=item.get("default"),
                     label=item.get("label", ""), choices=list(item.get("choices", [])),
                     min=item.get("min"), max=item.get("max"))
        opt.default = opt.parse(opt.default)
        options.append(opt)
    return options


def _out_path(out_root: str, path: str) -> str:
    if path.startswith("/"):
        return path.strip("/")
    return "/".join(p for p in (out_root.strip("/"), path.strip("/")) if p)


def load(path: Path = REGISTRY_FILE) -> Registry:
    data = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("schema") != 1:
        raise RegistryError("suites.toml: unsupported schema")
    sandbox = data.get("sandbox", {})
    versions = [Version(id=v["id"], ref=v["ref"], label=v["label"], summary=v.get("summary", ""))
                for v in data.get("versions", [])]
    suites = []
    for raw in data.get("suites", []):
        out_root = raw.get("out_root", "")
        suite_env = dict(raw.get("env", {}))
        suite_flags = list(raw.get("python_flags", []))
        steps, seen = [], set()
        for s in raw.get("steps", []):
            if s["id"] in seen:
                raise RegistryError(f"Duplicate step {raw['id']}.{s['id']}")
            seen.add(s["id"])
            flags = s.get("python_flags", suite_flags)
            if "argv" in s:
                argv = list(s["argv"])
            elif "module" in s:
                argv = ["{python}", *flags, "-m", s["module"]]
            else:
                argv = ["{python}", *flags, s["script"]]
            argv += list(s.get("args", []))
            requires = list(s.get("requires", [s["script"]] if "script" in s else []))
            env = dict(suite_env) if "env" not in s else ({**suite_env, **s["env"]} if s["env"] else {
                k: v for k, v in suite_env.items() if not k.endswith("_THREADS")})
            unknown = set(s.get("flags", [])) - set(FLAG_TEXT)
            if unknown:
                raise RegistryError(f"{raw['id']}.{s['id']}: unknown flags {sorted(unknown)}")
            steps.append(Step(suite=raw["id"], id=s["id"], label=s["label"], argv=argv,
                              out=[_out_path(out_root, p) for p in s.get("out", [])], env=env,
                              flags=list(s.get("flags", [])), options=_options(s.get("options")),
                              requires=requires, blocked=s.get("blocked", "")))
        suites.append(Suite(id=raw["id"], label=raw["label"], summary=raw.get("summary", ""),
                            kind=raw.get("kind", "steps"), out_root=out_root, steps=steps,
                            options=_options(raw.get("options")), step_labels=dict(raw.get("step_labels", {})),
                            compare_to=dict(raw.get("compare_to", {})),
                            out=[_out_path("", p) for p in raw.get("out", [])], env=suite_env))
    ids = [s.id for s in suites]
    if len(ids) != len(set(ids)):
        raise RegistryError("Duplicate suite ids")
    return Registry(python=data.get("python", ".venv/bin/python"), clone=list(sandbox.get("clone", [])),
                    link=list(sandbox.get("link", [])), skip=list(sandbox.get("skip", [])),
                    versions=versions, suites=suites)


def run_all_steps(repo: Path, commit: str, suite: Suite) -> list[Step]:
    """Steps of run_all.py as written at the commit, in its order."""
    text = gitutil.show(repo, commit, "run_all.py")
    if text is None:
        return []
    names = RUN_ALL_STEP.findall(text.decode(errors="replace"))
    steps = []
    for name in dict.fromkeys(names):
        steps.append(Step(suite=suite.id, id=name, label=suite.step_labels.get(name, name),
                          argv=[], out=list(suite.out), env=dict(suite.env), flags=[], options=[],
                          requires=["run_all.py"]))
    return steps


def steps_for(repo: Path, commit: str, suite: Suite) -> list[Step]:
    return run_all_steps(repo, commit, suite) if suite.kind == "run_all" else list(suite.steps)


def availability(repo: Path, commit: str, step: Step) -> str:
    """Empty string if the step can run at the commit, else the reason it cannot."""
    if step.blocked:
        return step.blocked
    missing = [p for p in step.requires if not gitutil.exists_at(repo, commit, p)]
    if missing:
        return f"not in this version ({missing[0]})"
    return ""


def matches_skip(name: str, patterns: list[str]) -> bool:
    return any(fnmatch.fnmatch(name, pattern) for pattern in patterns)
