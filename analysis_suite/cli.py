"""Command line for the analysis suites.

  python -m analysis_suite                      interactive: pick version, suite, steps and options
  python -m analysis_suite versions [--all]     curated versions (and every commit with --all)
  python -m analysis_suite list [-v V] [-s S]   suites and steps available at a version
  python -m analysis_suite show S.STEP [-v V]   one step: command, outputs, options, recorded inputs
  python -m analysis_suite check -s S [...]     hash the recorded inputs without running anything
  python -m analysis_suite run -s S [...]       run in a sandbox and compare with the committed outputs
  python -m analysis_suite runs                 past runs and their verdicts
  python -m analysis_suite report RUN_ID        print a run's report
  python -m analysis_suite clean RUN_ID|--all   remove kept sandboxes (reports stay)
  python -m analysis_suite backlog [...]        analyses still to do, from research_review/analysis_backlog.toml
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import tomllib
from pathlib import Path

from . import gitutil, inputs, runner, sandbox
from .registry import FLAG_TEXT, REPO, RegistryError, availability, load, steps_for

BACKLOG = REPO / "research_review" / "analysis_backlog.toml"
USE_COLOR = sys.stdout.isatty() and os.environ.get("NO_COLOR") is None


def paint(text: str, code: str) -> str:
    return f"\033[{code}m{text}\033[0m" if USE_COLOR else text


def bold(text):
    return paint(text, "1")


def dim(text):
    return paint(text, "2")


VERDICT_COLOR = {"reproduced": "32", "reproduced within tolerance": "32", "not reproduced": "31",
                 "reproduced except binary files": "33", "binary files only": "33"}


def _fmt_seconds(seconds) -> str:
    if seconds is None:
        return "not timed"
    seconds = float(seconds)
    if seconds < 90:
        return f"{seconds:.0f}s"
    if seconds < 5400:
        return f"{seconds / 60:.0f} min"
    return f"{seconds / 3600:.1f} h"


# ------------------------------------------------------------------------------------------------
# versions, list, show
# ------------------------------------------------------------------------------------------------

def cmd_versions(args, reg) -> int:
    head = gitutil.head(REPO)
    print(bold("Curated versions"))
    for v in reg.versions:
        sha = gitutil.try_resolve(REPO, v.ref)
        if not sha:
            print(f"  {v.id:24} {paint('missing', '31')} ({v.ref})")
            continue
        tag = " (HEAD)" if sha == head and v.ref != "HEAD" else ""
        print(f"  {bold(f'{v.id:24}')} {sha[:7]}  {gitutil.commit_date(REPO, sha)}  {v.label}{tag}")
        if v.summary:
            print(f"  {'':24} {dim(v.summary)}")
    if args.all:
        print()
        print(bold("All commits on this branch (any hash works as --version)"))
        for sha, date, subject in gitutil.log(REPO, args.limit):
            print(f"  {sha[:7]}  {date}  {subject}")
    dirty = gitutil.dirty_paths(REPO)
    if dirty:
        print()
        print(paint(f"Note: {len(dirty)} tracked file(s) have uncommitted changes. Runs use committed versions "
                    "only, so commit first to run them.", "33"))
    return 0


def _flags_text(step) -> str:
    return ", ".join(FLAG_TEXT[f] for f in step.flags)


def cmd_list(args, reg) -> int:
    version, commit = reg.version(args.version)
    durations = runner.load_durations()
    print(f"{bold(version.label)}  {commit[:7]}  {gitutil.commit_date(REPO, commit)}")
    for suite in reg.suites:
        if args.suite and suite.id != args.suite:
            continue
        steps = steps_for(REPO, commit, suite)
        runnable = [s for s in steps if not availability(REPO, commit, s)]
        print()
        state = f"{len(runnable)} of {len(steps)} steps runnable" if steps else "not in this version"
        print(f"{bold(suite.id)}  {suite.label}  {dim('(' + state + ')')}")
        if args.suite or args.verbose:
            if suite.summary:
                print(f"  {dim(suite.summary)}")
            for i, step in enumerate(steps, 1):
                reason = availability(REPO, commit, step)
                mark = paint("x", "31") if reason else " "
                timing = _fmt_seconds(durations[step.key]) if not reason and step.key in durations else ""
                print(f"  {mark} {i:2}. {step.id:30} {step.label}")
                details = [d for d in (_flags_text(step), timing and f"last run {timing}") if d]
                if details:
                    print(f"        {'':30} {dim('; '.join(details))}")
                if reason:
                    print(f"        {'':30} {paint('blocked: ' + reason, '31')}")
                for opt in step.options:
                    print(f"        {'':30} {dim(f'option {opt.name} = {opt.show(opt.default)}  ({opt.label})')}")
            for opt in suite.options:
                print(f"  {dim(f'suite option {opt.name} = {opt.show(opt.default)}  ({opt.label})')}")
    if not args.suite and not args.verbose:
        print()
        print(dim("Show steps with: list --suite ID, or list --verbose"))
    return 0


def _find_step(reg, commit, ref):
    if "." not in ref:
        raise RegistryError("Name a step as SUITE.STEP, for example stage5.s5b_cptac")
    sid, step_id = ref.split(".", 1)
    suite = reg.suite(sid)
    for step in steps_for(REPO, commit, suite):
        if step.id == step_id:
            return suite, step
    raise RegistryError(f"No step {step_id!r} in {sid} at {commit[:7]}")


def cmd_show(args, reg) -> int:
    version, commit = reg.version(args.version)
    suite, step = _find_step(reg, commit, args.step)
    plan = runner.Plan(version=version, commit=commit, suite=suite, steps=[step])
    tree = runner.RUNS_DIR / "<run id>" / "tree"
    print(bold(f"{step.key}: {step.label}"))
    print(f"  version   {version.label} ({commit[:7]})")
    reason = availability(REPO, commit, step)
    print(f"  status    {paint('blocked: ' + reason, '31') if reason else 'runnable'}")
    if step.flags:
        print(f"  flags     {_flags_text(step)}")
    for _, argv, env in runner.commands(plan, reg, tree):
        env_text = " ".join(f"{k}={v}" for k, v in env.items())
        print(f"  command   {(env_text + ' ') if env_text else ''}{' '.join(argv)}")
    print(f"  outputs   {', '.join(step.out) if step.out else '(none compared)'}")
    for opt in step.options:
        extra = f" choices {', '.join(opt.choices)}" if opt.choices else ""
        rng = f" range {opt.min} to {opt.max}" if opt.min is not None else ""
        print(f"  option    {opt.name} = {opt.show(opt.default)}  ({opt.label}){extra}{rng}")
    rows = inputs.check(REPO, commit, step.out, inputs.HashCache(runner.RUNS_DIR / "hash_cache.json"))
    if rows:
        good = sum(r["status"] == "match" for r in rows)
        print(f"  inputs    {good} of {len(rows)} recorded inputs match their SHA-256")
        for r in rows:
            if r["status"] != "match" or args.verbose:
                print(f"            {r['status']:8} {r['input']}  ({r['source']})")
    return 0


# ------------------------------------------------------------------------------------------------
# check, run
# ------------------------------------------------------------------------------------------------

def _settings(pairs) -> dict:
    settings = {}
    for pair in pairs or []:
        if "=" not in pair:
            raise RegistryError(f"--set expects STEP.OPTION=VALUE, got {pair!r}")
        key, value = pair.split("=", 1)
        settings[key.strip()] = value.strip()
    return settings


def _step_list(text):
    if not text:
        return None
    return [s.strip() for s in text.split(",") if s.strip()]


def cmd_check(args, reg) -> int:
    plan = runner.make_plan(reg, args.version, args.suite, _step_list(args.steps), allow_network=True)
    outputs = sorted({p for s in plan.steps for p in s.out})
    rows = inputs.check(REPO, plan.commit, outputs, inputs.HashCache(runner.RUNS_DIR / "hash_cache.json"))
    good = sum(r["status"] == "match" for r in rows)
    print(f"{plan.suite.id} at {plan.commit[:7]}: {good} of {len(rows)} recorded inputs match their SHA-256")
    for r in rows:
        if r["status"] != "match" or args.verbose:
            color = "32" if r["status"] == "match" else "31"
            print(f"  {paint(r['status'], color):8} {r['input']}  {dim(r['source'] + ', recorded in ' + r['readme'])}")
    return 0 if good == len(rows) else 1


def _print_plan(plan, reg) -> None:
    tree = runner.RUNS_DIR / "<run id>" / "tree"
    durations = runner.load_durations()
    print(bold("Plan"))
    print(f"  version   {plan.version.label} ({plan.commit[:7]}, {gitutil.commit_date(REPO, plan.commit)})")
    print(f"  suite     {plan.suite.label}")
    threads = ("as recorded per step" if plan.threads is None else
               f"{plan.threads} (OMP, MKL, OpenBLAS, vecLib and numexpr variables; script options such as "
               "--workers are set with --set)")
    print(f"  threads   {threads}; tolerance rtol {plan.rtol:g}, atol {plan.atol:g}; "
          f"{'keep' if plan.keep else 'remove'} sandbox afterwards")
    known = [durations.get(s.key) for s in plan.steps]
    if all(k is not None for k in known):
        print(f"  expected  about {_fmt_seconds(sum(known))} from earlier runs")
    elif any("long" in s.flags for s in plan.steps):
        print(f"  expected  {paint('includes long-running steps', '33')}")
    print(bold("Commands (run inside the sandbox)"))
    for step, argv, env in runner.commands(plan, reg, tree):
        env_text = " ".join(f"{k}={v}" for k, v in env.items())
        print(f"  {(env_text + ' ') if env_text else ''}{' '.join(argv)}")


def cmd_run(args, reg) -> int:
    plan = runner.make_plan(
        reg, args.version, args.suite, _step_list(args.steps), _settings(args.set),
        threads=args.threads, allow_network=args.allow_network, keep=args.keep, rtol=args.rtol,
        atol=args.atol, stop_on_error=not args.continue_on_error, note=args.note or "")
    problems = runner.preflight(plan)
    _print_plan(plan, reg)
    if problems:
        for p in problems:
            print(paint(f"cannot run: {p}", "31"))
        return 2
    if args.dry_run:
        print(dim("Dry run: nothing executed."))
        return 0
    report = runner.execute(plan, reg, runner.Printer(follow=args.follow))
    return _summarise(report)


def _summarise(report: dict) -> int:
    comp = report.get("comparison")
    run_dir = runner.RUNS_DIR / report["run_id"]
    print()
    print(bold(f"Status: {report['status']}"))
    if comp:
        verdict = comp["verdict"]
        print(bold("Reproducibility: ") + paint(verdict, VERDICT_COLOR.get(verdict, "0")))
        counts = ", ".join(f"{v} {k}" for k, v in comp["counts"].items() if v)
        print(f"  {counts}")
        for f in [f for f in comp["files"] if f["verdict"] in ("differs", "missing")][:10]:
            print(f"  {paint(f['verdict'], '31')} {f['path']}: {f['detail'][:140]}")
        if comp["unexpected"]:
            print(f"  {len(comp['unexpected'])} file(s) changed outside the declared outputs (listed in the report)")
    print(f"Report: {run_dir / 'report.md'}")
    if not report.get("sandbox_removed") and (run_dir / "tree").exists():
        print(f"Sandbox kept: {run_dir / 'tree'}  (remove with: python -m analysis_suite clean {report['run_id']})")
    if report["status"] != "completed":
        return 1
    return 1 if comp and comp["verdict"] == "not reproduced" else 0


# ------------------------------------------------------------------------------------------------
# runs, report, clean
# ------------------------------------------------------------------------------------------------

def cmd_runs(args, reg) -> int:
    rows = runner.list_runs()
    if not rows:
        print("No runs yet. Start one with: python -m analysis_suite run --suite stage5 --steps s5b_cptac")
        return 0
    for r in rows[-args.limit:]:
        comp = r.get("comparison") or {}
        verdict = comp.get("verdict", "-")
        kept = " (sandbox kept)" if (runner.RUNS_DIR / r["run_id"] / "tree").exists() else ""
        print(f"{r['run_id']:44} {r['status']:9} {paint(verdict, VERDICT_COLOR.get(verdict, '0'))}{kept}")
    return 0


def _run_dir(run_id: str) -> Path:
    path = runner.RUNS_DIR / run_id
    if not (path / "report.json").exists():
        matches = [p for p in runner.RUNS_DIR.glob(f"{run_id}*") if (p / "report.json").exists()]
        if len(matches) == 1:
            return matches[0]
        raise RegistryError(f"No run {run_id!r}")
    return path


def cmd_report(args, reg) -> int:
    path = _run_dir(args.run_id)
    if args.json:
        print((path / "report.json").read_text())
    else:
        print((path / "report.md").read_text() if (path / "report.md").exists() else (path / "report.json").read_text())
    return 0


def cmd_clean(args, reg) -> int:
    targets = [p for p in runner.RUNS_DIR.glob("*") if (p / "tree").exists()] if args.all else [_run_dir(args.run_id)]
    if not targets:
        print("No kept sandboxes.")
    for path in targets:
        if (path / "tree").exists():
            sandbox.remove(REPO, path / "tree", reg.link)
            print(f"removed {path / 'tree'} (report kept)")
    return 0


# ------------------------------------------------------------------------------------------------
# backlog
# ------------------------------------------------------------------------------------------------

def load_backlog(path: Path = BACKLOG) -> dict:
    return tomllib.loads(path.read_text(encoding="utf-8"))


def cmd_backlog(args, reg) -> int:
    data = load_backlog()
    items = data.get("analyses", [])
    if args.tier:
        items = [i for i in items if i["tier"].lower() == args.tier.lower()]
    if args.ready:
        items = [i for i in items if i["status"] == "ready"]
    print(bold(f"Analyses still to do ({len(items)})") + dim(f"  as of {data.get('as_of', '')}; full designs in "
                                                              "research_review/research_roadmap.pdf"))
    for i in items:
        status = paint(i["status"], "32" if i["status"] == "ready" else "33")
        print(f"  {str(i['rank']):>3} {bold(f"{i['id']:5}")} {i['title']}  [{i['tier']}, {status}]")
        if args.verbose:
            print(f"        {dim('changes: ' + i['claim'])}")
            print(f"        {dim('needs: ' + i['needs'])}")
            print(f"        {dim('waits on: ' + (', '.join(i['waits_on']) or 'nothing'))}")
    if not args.tier and not args.ready:
        decisions = data.get("decisions", [])
        print()
        print(bold(f"Decisions only you can make ({len(decisions)})"))
        for d in decisions:
            print(f"  {d['id']:4} {d['decision']}  {dim('releases ' + d['releases'])}")
        tasks = data.get("tasks", [])
        print()
        print(bold(f"Other work before submission ({len(tasks)})"))
        for t in tasks:
            print(f"  - {t['task']}  {dim('[' + t['status'] + ']')}")
        done = data.get("done", [])
        if done:
            print()
            print(dim(f"Done and removed from the list: {', '.join(d['id'] for d in done)}"))
    return 0


# ------------------------------------------------------------------------------------------------
# interactive
# ------------------------------------------------------------------------------------------------

def _ask(prompt: str, default: str = "") -> str:
    suffix = f" [{default}]" if default else ""
    try:
        answer = input(f"{prompt}{suffix}: ").strip()
    except EOFError:
        raise KeyboardInterrupt
    return answer or default


def _choose(title: str, options: list[tuple[str, str]], default: int = 1) -> int:
    print()
    print(bold(title))
    for i, (name, detail) in enumerate(options, 1):
        print(f"  {i:2}. {name}" + (f"  {dim(detail)}" if detail else ""))
    while True:
        raw = _ask("Choose a number", str(default))
        if raw.isdigit() and 1 <= int(raw) <= len(options):
            return int(raw) - 1
        print(paint(f"Enter a number from 1 to {len(options)}", "31"))


def _parse_selection(raw: str, n: int) -> list[int]:
    picked = []
    for part in raw.replace(" ", "").split(","):
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            picked.extend(range(int(a), int(b) + 1))
        else:
            picked.append(int(part))
    if not picked or any(i < 1 or i > n for i in picked):
        raise ValueError
    return sorted(set(picked))


def interactive(reg) -> int:
    print(bold("ccRCC analysis suites"))
    print(dim("Each run happens in a sandbox checkout of the version you pick and is compared with the "
              "outputs committed at that version. Nothing recorded is overwritten. Ctrl-C quits."))
    versions = [(v, gitutil.try_resolve(REPO, v.ref)) for v in reg.versions]
    versions = [(v, sha) for v, sha in versions if sha]
    opts = [(f"{v.label}", f"{sha[:7]}, {gitutil.commit_date(REPO, sha)}") for v, sha in versions]
    opts.append(("Another commit", "enter a hash"))
    k = _choose("Version", opts)
    if k == len(versions):
        ref = _ask("Commit hash or ref")
        version, commit = reg.version(ref)
    else:
        version, commit = reg.version(versions[k][0].id)
    suites = [(s, steps_for(REPO, commit, s)) for s in reg.suites]
    suites = [(s, st) for s, st in suites if any(not availability(REPO, commit, x) for x in st)]
    if not suites:
        print(paint("No suite has runnable steps at this version.", "31"))
        return 1
    k = _choose("Suite", [(s.label, f"{sum(not availability(REPO, commit, x) for x in st)} runnable steps")
                          for s, st in suites])
    suite, steps = suites[k]
    print()
    print(bold("Steps"))
    if suite.summary:
        print(f"  {dim(suite.summary)}")
    durations = runner.load_durations()
    for i, step in enumerate(steps, 1):
        reason = availability(REPO, commit, step)
        notes = [n for n in (_flags_text(step), "" if reason else (
            f"last run {_fmt_seconds(durations[step.key])}" if step.key in durations else "")) if n]
        line = f"  {i:2}. {step.id:30} {step.label}"
        if reason:
            line = paint(f"  {i:2}. {step.id:30} {step.label}  (blocked: {reason})", "2")
        print(line + (f"  {dim('; '.join(notes))}" if notes and not reason else ""))
    default_ids = [s.id for s in steps if not availability(REPO, commit, s) and "network" not in s.flags
                   and not (suite.kind == "run_all" and s.id == "prep")]
    while True:
        raw = _ask("Steps to run: 'all', or numbers like 1-4,7", "all")
        if raw == "all":
            chosen = default_ids
            break
        try:
            idx = _parse_selection(raw, len(steps))
        except ValueError:
            print(paint("Use numbers from the list, for example 1-3,6", "31"))
            continue
        blocked = [steps[i - 1].id for i in idx if availability(REPO, commit, steps[i - 1])]
        if blocked:
            print(paint(f"Blocked, cannot run: {', '.join(blocked)}", "31"))
            continue
        chosen = [steps[i - 1].id for i in idx]
        break
    allow_network = any("network" in s.flags for s in steps if s.id in chosen)
    if allow_network:
        allow_network = _ask("Some chosen steps download from the internet. Allow them? (yes/no)", "no").lower().startswith("y")
        if not allow_network:
            chosen = [c for c in chosen if "network" not in next(s for s in steps if s.id == c).flags]
    settings = {}
    for step in [s for s in steps if s.id in chosen]:
        for opt in step.options:
            while True:
                hint = f" ({', '.join(opt.choices)})" if opt.choices else (" (yes/no)" if opt.type == "flag" else "")
                raw = _ask(f"{step.id}: {opt.label}{hint}", opt.show(opt.default))
                try:
                    opt.parse(raw)
                    settings[f"{step.id}.{opt.name}"] = raw
                    break
                except RegistryError as exc:
                    print(paint(str(exc), "31"))
    for opt in suite.options:
        while True:
            raw = _ask(f"{opt.label} (yes/no)" if opt.type == "flag" else opt.label, opt.show(opt.default))
            try:
                opt.parse(raw)
                settings[opt.name] = raw
                break
            except RegistryError as exc:
                print(paint(str(exc), "31"))
    print()
    print(bold("Run settings"))
    while True:
        raw = _ask("CPU threads per step: 'recorded' keeps each step's original setting, or a number", "recorded")
        if raw == "recorded" or (raw.isdigit() and 1 <= int(raw) <= 64):
            threads = None if raw == "recorded" else int(raw)
            break
        print(paint("Enter 'recorded' or a number from 1 to 64", "31"))
    tol = _choose("Numeric tolerance for comparing outputs",
                  [("rtol 1e-9, atol 1e-12", "default; floating-point noise only"),
                   ("exact", "any change in any digit counts"),
                   ("rtol 1e-6, atol 1e-9", "allows BLAS and thread-order differences"),
                   ("rtol 1e-3, atol 1e-6", "loose; only for checking direction and size")])
    rtol, atol = [(1e-9, 1e-12), (0.0, 0.0), (1e-6, 1e-9), (1e-3, 1e-6)][tol]
    keep = _ask("Keep the sandbox afterwards to inspect outputs? (yes/no)", "no").lower().startswith("y")
    follow = _ask("Show every log line while running? (yes/no)", "no").lower().startswith("y")
    plan = runner.make_plan(reg, version.id if version.ref != commit else commit, suite.id, chosen, settings,
                            threads=threads, allow_network=allow_network, keep=keep, rtol=rtol, atol=atol)
    print()
    _print_plan(plan, reg)
    problems = runner.preflight(plan)
    if problems:
        for p in problems:
            print(paint(f"cannot run: {p}", "31"))
        return 2
    cli = ["python -m analysis_suite run", f"--version {version.id if version.ref != commit else commit[:12]}",
           f"--suite {suite.id}", f"--steps {','.join(chosen)}"]
    cli += [f"--set {k}={v}" for k, v in settings.items()]
    if threads is not None:
        cli.append(f"--threads {threads}")
    if allow_network:
        cli.append("--allow-network")
    if keep:
        cli.append("--keep")
    if (rtol, atol) != (1e-9, 1e-12):
        cli.append(f"--rtol {rtol:g} --atol {atol:g}")
    print(dim("Same run from the command line:"))
    print(dim("  " + " ".join(cli)))
    if not _ask("Start? (yes/no)", "yes").lower().startswith("y"):
        print("Not started.")
        return 0
    report = runner.execute(plan, reg, runner.Printer(follow=follow))
    return _summarise(report)


# ------------------------------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m analysis_suite",
                                     description="Run versioned ccRCC analysis suites in sandboxes and check "
                                                 "that they reproduce the committed outputs.")
    sub = parser.add_subparsers(dest="command")

    p = sub.add_parser("versions", help="list curated versions")
    p.add_argument("--all", action="store_true", help="also list every commit")
    p.add_argument("--limit", type=int, default=30)

    p = sub.add_parser("list", help="list suites and steps")
    p.add_argument("-v", "--version", default="head")
    p.add_argument("-s", "--suite")
    p.add_argument("--verbose", action="store_true")

    p = sub.add_parser("show", help="show one step")
    p.add_argument("step", help="SUITE.STEP, for example stage5.s5b_cptac")
    p.add_argument("-v", "--version", default="head")
    p.add_argument("--verbose", action="store_true")

    p = sub.add_parser("check", help="check recorded input hashes without running")
    p.add_argument("-v", "--version", default="head")
    p.add_argument("-s", "--suite", required=True)
    p.add_argument("--steps", help="comma-separated step ids (default: every runnable step)")
    p.add_argument("--verbose", action="store_true")

    p = sub.add_parser("run", help="run steps in a sandbox and compare outputs")
    p.add_argument("-v", "--version", default="head", help="version id, commit hash or ref (default head)")
    p.add_argument("-s", "--suite", required=True)
    p.add_argument("--steps", help="comma-separated step ids, or all (default: every runnable step)")
    p.add_argument("--set", action="append", metavar="STEP.OPTION=VALUE", help="set a step option; repeatable")
    p.add_argument("--threads", type=int, help="set OMP/MKL/OpenBLAS thread variables for every step "
                   "(default: as recorded); script options like --workers are set with --set")
    p.add_argument("--allow-network", action="store_true", help="allow steps that download")
    p.add_argument("--keep", action="store_true", help="keep the sandbox after the run")
    p.add_argument("--rtol", type=float, default=1e-9)
    p.add_argument("--atol", type=float, default=1e-12)
    p.add_argument("--continue-on-error", action="store_true")
    p.add_argument("--follow", action="store_true", help="echo every log line")
    p.add_argument("--dry-run", action="store_true", help="print the plan and commands only")
    p.add_argument("--note", help="free text stored in the report")

    p = sub.add_parser("runs", help="list past runs")
    p.add_argument("--limit", type=int, default=30)

    p = sub.add_parser("report", help="print a run's report")
    p.add_argument("run_id")
    p.add_argument("--json", action="store_true")

    p = sub.add_parser("clean", help="remove kept sandboxes; reports stay")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("run_id", nargs="?")
    g.add_argument("--all", action="store_true")

    p = sub.add_parser("backlog", help="analyses still to do")
    p.add_argument("--tier", help="Immediate, Near-term or Long-term")
    p.add_argument("--ready", action="store_true", help="only items that can start now")
    p.add_argument("--verbose", action="store_true")

    sub.add_parser("interactive", help="pick everything from menus (the default with no command)")
    return parser


COMMANDS = {"versions": cmd_versions, "list": cmd_list, "show": cmd_show, "check": cmd_check,
            "run": cmd_run, "runs": cmd_runs, "report": cmd_report, "clean": cmd_clean, "backlog": cmd_backlog}


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        reg = load()
        if args.command in (None, "interactive"):
            if not sys.stdin.isatty() and args.command is None:
                build_parser().print_help()
                return 0
            return interactive(reg)
        return COMMANDS[args.command](args, reg)
    except RegistryError as exc:
        print(paint(f"error: {exc}", "31"), file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print()
        return 130
