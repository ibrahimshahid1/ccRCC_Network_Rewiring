"""End-to-end: a throwaway git repository with one analysis, run through sandboxes."""
import json
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from analysis_suite import gitutil, registry, runner

SCRIPT = textwrap.dedent('''
    import argparse, hashlib, pathlib, datetime
    p = argparse.ArgumentParser()
    p.add_argument("--noise", default="0")
    a = p.parse_args()
    data = pathlib.Path("data/input.txt").read_text()
    value = float(data.strip()) * {factor} + float(a.noise)
    out = pathlib.Path("out")
    out.mkdir(exist_ok=True)
    (out / "result.csv").write_text(f"name,value\\nhr,{{value!r}}\\n")
    digest = hashlib.sha256(pathlib.Path("data/input.txt").read_bytes()).hexdigest()
    (out / "README.md").write_text(f"# out\\n\\nDate: {{datetime.datetime.now().isoformat()}}\\n\\n"
                                   f"## Input SHA-256\\n\\n- `data/input.txt`: {{digest}}\\n")
    rows = ["path,bytes,sha256"] + [f"{{f.name}},{{f.stat().st_size}},{{hashlib.sha256(f.read_bytes()).hexdigest()}}"
                                    for f in sorted(out.glob("*")) if f.name != "output_sha256.csv"]
    (out / "output_sha256.csv").write_text("\\n".join(rows) + "\\n")
''')

SUITES = textwrap.dedent('''
    schema = 1
    python = "{python}"
    [sandbox]
    clone = ["data"]
    link = []
    skip = ["__pycache__"]
    [[versions]]
    id = "v1"
    ref = "{v1}"
    label = "First"
    [[suites]]
    id = "demo"
    label = "Demo"
    out_root = "out"
    [[suites.steps]]
    id = "gen"
    label = "Generate"
    script = "gen.py"
    out = [""]
    options = [ {{ name = "noise", arg = "--noise", type = "text", default = "0", label = "Noise" }} ]
''')


def sh(cwd, *args):
    subprocess.run(args, cwd=cwd, check=True, capture_output=True)


@pytest.fixture()
def demo(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    sh(repo, "git", "init", "-q", "-b", "main")
    sh(repo, "git", "config", "user.email", "test@example.invalid")
    sh(repo, "git", "config", "user.name", "test")
    (repo / ".gitignore").write_text("data/\n__pycache__/\n")
    (repo / "data").mkdir()
    (repo / "data" / "input.txt").write_text("0.25\n")
    (repo / "gen.py").write_text(SCRIPT.format(factor=2))
    sh(repo, sys.executable, "gen.py")
    sh(repo, "git", "add", "-A")
    sh(repo, "git", "commit", "-q", "-m", "v1")
    v1 = gitutil.head(repo)
    (repo / "gen.py").write_text(SCRIPT.format(factor=3))
    sh(repo, "git", "commit", "-q", "-am", "v2 changes the analysis but not the committed outputs")
    toml = tmp_path / "suites.toml"
    toml.write_text(SUITES.format(python=sys.executable, v1=v1))
    return repo, registry.load(toml), v1, tmp_path / "runs"


def run(demo, version, settings=None, **kw):
    repo, reg, _, runs = demo
    plan = runner.make_plan(reg, version, "demo", ["gen"], settings, repo=repo, **kw)
    return runner.execute(plan, reg, runner.Printer(stream=open("/dev/null", "w")), repo=repo, runs_dir=runs)


def test_old_version_reproduces_and_working_tree_is_untouched(demo):
    repo = demo[0]
    before = gitutil.git(repo, "status", "--porcelain")
    report = run(demo, "v1")
    assert report["status"] == "completed"
    assert report["comparison"]["verdict"] == "reproduced", report["comparison"]
    assert report["comparison"]["counts"]["identical"] == 1      # result.csv rewritten identically
    assert report["comparison"]["counts"]["metadata"] == 2       # README (Date line) and its hash list
    assert report["inputs"]["match"] == 1
    assert gitutil.git(repo, "status", "--porcelain") == before
    assert report.get("sandbox_removed")
    run_dir = demo[3] / report["run_id"]
    assert not (run_dir / "tree").exists() and (run_dir / "report.md").exists()
    cloned = json.loads((run_dir / "sandbox_inputs.json").read_text())["cloned"]
    assert [c["path"] for c in cloned] == ["data"]
    assert gitutil.git(repo, "worktree", "list").count("\n") == 1


def test_changed_code_is_detected(demo):
    report = run(demo, "HEAD")
    comp = report["comparison"]
    assert comp["verdict"] == "not reproduced"
    assert any(f["path"] == "out/result.csv" and f["verdict"] == "differs" for f in comp["files"])


def test_tolerance_and_options(demo):
    assert run(demo, "v1", {"gen.noise": "1e-14"})["comparison"]["verdict"] == "reproduced within tolerance"
    assert run(demo, "v1", {"gen.noise": "1e-14"}, rtol=0.0, atol=0.0)["comparison"]["verdict"] == "not reproduced"


def test_changed_input_is_reported(demo):
    repo = demo[0]
    (repo / "data" / "input.txt").write_text("0.30\n")
    report = run(demo, "v1")
    assert report["inputs"]["mismatch"] and report["comparison"]["verdict"] == "not reproduced"


def test_failed_step_is_reported_and_cleaned(demo):
    repo = demo[0]
    (repo / "data" / "input.txt").write_text("not a number\n")
    report = run(demo, "v1", keep=False)
    assert report["status"] == "failed" and report["steps"][0]["returncode"] != 0
    assert not (demo[3] / report["run_id"] / "tree").exists()


def test_keep_then_clean(demo):
    repo, reg = demo[0], demo[1]
    report = run(demo, "v1", keep=True)
    tree = demo[3] / report["run_id"] / "tree"
    assert tree.exists() and (tree / "data" / "input.txt").exists()
    from analysis_suite import sandbox
    sandbox.remove(repo, tree, reg.link)
    assert not tree.exists() and (repo / "data" / "input.txt").exists()
