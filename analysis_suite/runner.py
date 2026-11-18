"""Plan and execute a run of selected steps in a sandbox, then compare and write the report."""
from __future__ import annotations

import json
import os
import platform
import shutil
import signal
import subprocess
import sys
import time
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from . import compare, gitutil, inputs, sandbox
from .registry import REPO, Registry, RegistryError, Step, Suite, Version, availability, steps_for

RUNS_DIR = REPO / "results" / "suite_runs"
THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
               "NUMEXPR_NUM_THREADS")


@dataclass
class Plan:
    version: Version
    commit: str
    suite: Suite
    steps: list[Step]
    values: dict = field(default_factory=dict)          # step key -> {option: value}
    suite_values: dict = field(default_factory=dict)    # suite option -> value
    threads: int | None = None                          # None keeps each step's recorded setting
    allow_network: bool = False
    keep: bool = False
    rtol: float = 1e-9
    atol: float = 1e-12
    stop_on_error: bool = True
    note: str = ""

    def option_value(self, step: Step, name: str):
        return self.values.get(step.key, {}).get(name, step.option(name).default)


def make_plan(registry: Registry, version_id: str, suite_id: str, step_ids: list[str] | None,
              settings: dict[str, str] | None = None, repo: Path = REPO, **kwargs) -> Plan:
    """Resolve and validate a selection. `settings` maps 'step.option' or 'option' (suite) to raw values."""
    version, commit = registry.version(version_id, repo)
    suite = registry.suite(suite_id)
    available = steps_for(repo, commit, suite)
    if not available:
        raise RegistryError(f"Suite {suite.id} has no steps at {commit[:7]}")
    by_id = {s.id: s for s in available}
    if not step_ids or step_ids == ["all"]:
        chosen = [s for s in available if not availability(repo, commit, s)
                  and (kwargs.get("allow_network") or "network" not in s.flags)
                  and not (suite.kind == "run_all" and s.id == "prep")]
    else:
        unknown = [i for i in step_ids if i not in by_id]
        if unknown:
            raise RegistryError(f"Unknown steps in {suite.id}: {', '.join(unknown)}")
        chosen = [s for s in available if s.id in step_ids]
    if not chosen:
        raise RegistryError("No runnable steps selected")
    for step in chosen:
        reason = availability(repo, commit, step)
        if reason:
            raise RegistryError(f"{step.key} cannot run: {reason}")
        if "network" in step.flags and not kwargs.get("allow_network"):
            raise RegistryError(f"{step.key} downloads from the internet; pass --allow-network to include it")
    plan = Plan(version=version, commit=commit, suite=suite, steps=chosen, **kwargs)
    for key, raw in (settings or {}).items():
        if "." in key:
            sid, name = key.split(".", 1)
            if sid not in by_id:
                raise RegistryError(f"--set {key}: no step {sid!r} in {suite.id}")
            opt = by_id[sid].option(name)
            plan.values.setdefault(by_id[sid].key, {})[name] = opt.parse(raw)
        else:
            opt = next((o for o in suite.options if o.name == key), None)
            if opt is None:
                raise RegistryError(f"--set {key}: suite {suite.id} has no option {key!r}")
            plan.suite_values[key] = opt.parse(raw)
    return plan


def commands(plan: Plan, registry: Registry, tree: Path, repo: Path = REPO) -> list[tuple[Step, list[str], dict]]:
    """(step, argv, env additions) for each step, as they will run inside the sandbox at `tree`."""
    python = str((repo / registry.python).absolute())
    out_root = plan.suite.out_root
    sub = {"{python}": python, "{out_root}": out_root, "{run_dir}": out_root}

    def fill(text: str) -> str:
        for key, value in sub.items():
            text = text.replace(key, value)
        return text

    if plan.suite.kind == "run_all":
        argv = [python, "run_all.py", "--steps", ",".join(s.id for s in plan.steps)]
        for opt in plan.suite.options:
            argv += opt.to_args(plan.suite_values.get(opt.name, opt.default))
        argv += ["--note", f"analysis_suite {plan.version.id}"]
        env = {k: fill(v) for k, v in plan.suite.env.items()}
        return [(plan.steps[0], argv, env)] if plan.steps else []
    rows = []
    for step in plan.steps:
        argv = [fill(a) for a in step.argv]
        for opt in step.options:
            argv += opt.to_args(plan.option_value(step, opt.name))
        rows.append((step, argv, {k: fill(v) for k, v in step.env.items()}))
    return rows


def _env(extra: dict, threads: int | None) -> dict:
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)
    env.update(PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    for var in THREAD_VARS:
        if threads is None:
            env.pop(var, None)
    env.update(extra)
    if threads is not None:
        for var in THREAD_VARS:
            env[var] = str(threads)
    return env


def run_id(plan: Plan) -> str:
    return f"{datetime.now():%Y%m%d-%H%M%S}_{plan.suite.id}_{plan.commit[:7]}"


def preflight(plan: Plan) -> list[str]:
    """Problems that would stop the run before it starts."""
    problems = []
    flags = {f for s in plan.steps for f in s.flags}
    if "needs_r" in flags and not shutil.which("Rscript"):
        problems.append("Rscript is not on PATH")
    if "needs_latex" in flags:
        missing = [t for t in ("pdflatex", "biber", "latexmk") if not shutil.which(t)]
        if missing:
            problems.append(f"missing LaTeX tools: {', '.join(missing)}")
    python = REPO / ".venv" / "bin" / "python"
    if not python.exists():
        problems.append(f"{python} does not exist")
    return problems


def _durations_file() -> Path:
    return RUNS_DIR / "durations.json"


def load_durations() -> dict:
    try:
        return json.loads(_durations_file().read_text())
    except (OSError, ValueError):
        return {}


def _save_duration(key: str, seconds: float) -> None:
    data = load_durations()
    data[key] = round(seconds, 1)
    _durations_file().parent.mkdir(parents=True, exist_ok=True)
    _durations_file().write_text(json.dumps(data, indent=1, sort_keys=True))


class Printer:
    """Progress output; `follow` echoes every log line."""

    def __init__(self, follow: bool = False, stream=sys.stdout):
        self.follow = follow
        self.stream = stream

    def say(self, text: str) -> None:
        print(text, file=self.stream, flush=True)

    def line(self, step: Step, text: str) -> None:
        if self.follow:
            print(f"  {step.id} | {text}", end="" if text.endswith("\n") else "\n", file=self.stream, flush=True)


def _run_one(argv: list[str], cwd: Path, env: dict, log_path: Path, step: Step, out: Printer) -> tuple[int, float]:
    start = time.time()
    with open(log_path, "w", encoding="utf-8") as log:
        log.write(f"$ {' '.join(argv)}\n")
        log.flush()
        proc = subprocess.Popen(argv, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, errors="replace", start_new_session=True)
        try:
            for line in proc.stdout:
                log.write(line)
                out.line(step, line)
            proc.wait()
        except KeyboardInterrupt:
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
            log.write("\n[analysis_suite] cancelled by keyboard interrupt\n")
            raise
    return proc.returncode, time.time() - start


def _tail(path: Path, n: int = 15) -> str:
    try:
        return "\n".join(path.read_text(errors="replace").splitlines()[-n:])
    except OSError:
        return ""


def execute(plan: Plan, registry: Registry, out: Printer | None = None, repo: Path = REPO,
            runs_dir: Path | None = None) -> dict:
    out = out or Printer()
    runs_dir = runs_dir or RUNS_DIR
    rid = base = run_id(plan)
    n = 1
    while (runs_dir / rid).exists():
        n += 1
        rid = f"{base}-{n}"
    run_dir = runs_dir / rid
    tree = run_dir / "tree"
    logs = run_dir / "logs"
    logs.mkdir(parents=True)
    report = {
        "run_id": rid,
        "started": datetime.now().isoformat(timespec="seconds"),
        "version": {"id": plan.version.id, "label": plan.version.label, "commit": plan.commit,
                    "date": gitutil.commit_date(repo, plan.commit)},
        "suite": {"id": plan.suite.id, "label": plan.suite.label},
        "settings": {"threads": plan.threads if plan.threads is not None else "as recorded",
                     "rtol": plan.rtol, "atol": plan.atol, "allow_network": plan.allow_network,
                     "stop_on_error": plan.stop_on_error, "keep_sandbox": plan.keep, "note": plan.note,
                     "options": {k: v for k, v in plan.values.items()}, "suite_options": plan.suite_values},
        "environment": {"python": sys.version.split()[0], "platform": platform.platform(),
                        "interpreter": str((repo / registry.python).absolute()),
                        "working_tree_head": gitutil.head(repo)},
        "steps": [],
        "status": "running",
    }
    report_path = run_dir / "report.json"

    def save():
        report_path.write_text(json.dumps(report, indent=2, default=str))

    save()
    out.say(f"Run {rid}")
    out.say(f"  version {plan.version.id} ({plan.commit[:7]}), suite {plan.suite.id}, {len(plan.steps)} step(s)")
    status = "completed"
    started = None
    try:
        out.say("  preparing sandbox ...")
        t0 = time.time()
        made = sandbox.create(repo, plan.commit, tree, registry)
        report["sandbox"] = {"path": str(tree), "cloned_entries": len(made["cloned"]),
                             "cloned_bytes": made["cloned_bytes"], "linked": made["linked"],
                             "seconds": round(time.time() - t0, 1)}
        (run_dir / "sandbox_inputs.json").write_text(json.dumps(made, indent=1))
        out.say(f"  sandbox ready in {time.time() - t0:.1f}s ({len(made['cloned'])} ignored inputs cloned, "
                f"{len(made['linked'])} linked)")
        outputs = sorted({p for s in plan.steps for p in s.out})
        cache = inputs.HashCache(runs_dir / "hash_cache.json")
        checked = inputs.check(repo, plan.commit, outputs, cache, base=tree)
        report["inputs"] = {
            "checked": len(checked),
            "match": sum(r["status"] == "match" for r in checked),
            "mismatch": [r for r in checked if r["status"] == "mismatch"],
            "missing": [r for r in checked if r["status"] == "missing"],
        }
        bad = len(report["inputs"]["mismatch"]) + len(report["inputs"]["missing"])
        if checked:
            out.say(f"  inputs: {report['inputs']['match']} of {len(checked)} recorded inputs match their SHA-256"
                    + (f"; {bad} do not (see report)" if bad else ""))
        else:
            out.say("  inputs: these outputs record no input hashes")
        save()
        time.sleep(0.01)
        started = time.time()  # outputs with a later mtime were rewritten by the run
        for i, (step, argv, extra) in enumerate(commands(plan, registry, tree, repo), 1):
            name = "run_all" if plan.suite.kind == "run_all" else step.id
            log_path = logs / f"{i:02d}_{name}.log"
            label = ", ".join(s.id for s in plan.steps) if plan.suite.kind == "run_all" else step.label
            out.say(f"  [{i}/{1 if plan.suite.kind == 'run_all' else len(plan.steps)}] {name}: {label}")
            code, seconds = _run_one(argv, tree, _env(extra, plan.threads), log_path, step, out)
            entry = {"step": name, "label": label, "command": argv, "env": extra, "returncode": code,
                     "seconds": round(seconds, 1), "log": str(log_path.relative_to(run_dir))}
            report["steps"].append(entry)
            save()
            if code == 0:
                key = f"{plan.suite.id}.{name}"
                _save_duration(key, seconds)
                out.say(f"        ok in {seconds:.1f}s")
            else:
                out.say(f"        FAILED (exit {code}) after {seconds:.1f}s; last lines of {log_path}:")
                for line in _tail(log_path).splitlines():
                    out.say(f"          {line}")
                status = "failed"
                if plan.stop_on_error:
                    break
    except KeyboardInterrupt:
        status = "cancelled"
        out.say("  cancelled")
    except Exception as exc:  # noqa: BLE001 - recorded in the report; the sandbox is still compared and cleaned
        status = "error"
        report["error"] = f"{type(exc).__name__}: {exc}"
        out.say(f"  error: {report['error']}")
    report["status"] = status
    if tree.exists() and report["steps"]:
        out.say("  comparing outputs with the committed copies ...")
        ignore = [c["path"] for c in json.loads((run_dir / "sandbox_inputs.json").read_text())["cloned"]]
        ignore += [l["path"] for l in report.get("sandbox", {}).get("linked", [])]
        outputs = sorted({p for s in plan.steps for p in s.out})
        if plan.suite.kind == "run_all":
            ignore.append("results/run_*")
            records = sorted(tree.glob("results/run_*/metadata.json"))
            if records:
                shutil.copy2(records[-1], run_dir / "run_all_metadata.json")
                report["run_all_metadata"] = "run_all_metadata.json"
        result = compare.compare_sandbox(tree, plan.commit, outputs, plan.rtol, plan.atol,
                                         plan.suite.compare_to, repo, ignore=ignore, since=started)
        report["comparison"] = result.to_dict()
    report["finished"] = datetime.now().isoformat(timespec="seconds")
    save()
    write_markdown(report, run_dir / "report.md")
    if not plan.keep and tree.exists():
        sandbox.remove(repo, tree, registry.link)
        report["sandbox_removed"] = True
        save()
    return report


def write_markdown(report: dict, path: Path) -> None:
    v, s = report["version"], report["suite"]
    lines = [f"# Run {report['run_id']}", "",
             f"- Version: {v['label']} (`{v['commit'][:12]}`, {v['date']})",
             f"- Suite: {s['label']}",
             f"- Status: {report['status']}",
             f"- Started {report['started']}, finished {report.get('finished', '')}",
             f"- Threads: {report['settings']['threads']}; tolerance rtol {report['settings']['rtol']}, "
             f"atol {report['settings']['atol']}",
             f"- Python {report['environment']['python']} on {report['environment']['platform']}"]
    comp = report.get("comparison")
    if comp:
        lines += ["", f"## Reproducibility: {comp['verdict']}", ""]
        lines += ["| Verdict | Files |", "|---|---|"]
        for key in ("identical", "untouched", "metadata", "tolerance", "differs", "missing", "binary", "new"):
            if comp["counts"].get(key):
                lines.append(f"| {key} | {comp['counts'][key]} |")
        lines += ["", "| Output | Tracked files | Rewritten identically | Not rewritten |", "|---|---:|---:|---:|"]
        for out, g in comp["groups"].items():
            lines.append(f"| `{out or '.'}` | {g['tracked']} | {g['identical']} | {g.get('untouched', 0)} |")
        notable = [f for f in comp["files"] if f["verdict"] in ("differs", "missing", "binary", "tolerance")]
        if notable:
            lines += ["", "## Files that changed", ""]
            for f in notable[:200]:
                extra = f"; max abs {f['max_abs']:.3g}" if f.get("max_abs") else ""
                lines.append(f"- **{f['verdict']}** `{f['path']}`: {f['detail']}{extra}")
        if comp["unexpected"]:
            lines += ["", "## Writes outside the declared outputs", ""]
            lines += [f"- `{p}`" for p in comp["unexpected"][:100]]
    inp = report.get("inputs")
    if inp:
        lines += ["", "## Inputs", "", f"{inp['match']} of {inp['checked']} recorded inputs matched their SHA-256."
                  if inp["checked"] else "These outputs record no input hashes."]
        for row in inp["mismatch"] + inp["missing"]:
            lines.append(f"- {row['status']}: `{row['input']}` (recorded in `{row['readme']}`)")
    lines += ["", "## Steps", "", "| Step | Exit | Seconds | Log |", "|---|---:|---:|---|"]
    for st in report["steps"]:
        lines.append(f"| {st['step']} | {st['returncode']} | {st['seconds']} | `{st['log']}` |")
    if report.get("error"):
        lines += ["", f"Error: {report['error']}"]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def list_runs(runs_dir: Path | None = None) -> list[dict]:
    runs_dir = runs_dir or RUNS_DIR
    rows = []
    for path in sorted(runs_dir.glob("*/report.json")):
        try:
            rows.append(json.loads(path.read_text()))
        except ValueError:
            continue
    return rows
