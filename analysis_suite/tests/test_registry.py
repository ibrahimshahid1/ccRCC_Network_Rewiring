import tomllib

import pytest

from analysis_suite import gitutil, inputs, registry, runner
from analysis_suite.cli import BACKLOG, build_parser

REG = registry.load()
HEAD = gitutil.head(registry.REPO)


def test_registry_loads_with_unique_ids():
    ids = [s.id for s in REG.suites]
    assert len(ids) == len(set(ids))
    assert {"pipeline", "stage1", "stage2", "stage3", "stage4", "stage5", "image", "writeups", "tests"} <= set(ids)
    for suite in REG.suites:
        step_ids = [s.id for s in suite.steps]
        assert len(step_ids) == len(set(step_ids)), suite.id


def test_every_unblocked_step_points_at_an_existing_file():
    for suite in REG.suites:
        for step in suite.steps:
            if step.blocked:
                continue
            for path in step.requires:
                assert (registry.REPO / path).exists(), f"{step.key}: {path}"


def test_blocked_steps_are_never_planned():
    with pytest.raises(registry.RegistryError):
        runner.make_plan(REG, "head", "stage2", ["s2f_slide_texture"])


def test_network_steps_need_permission():
    with pytest.raises(registry.RegistryError, match="allow-network"):
        runner.make_plan(REG, "head", "stage3", ["s3_fetch_cbio"])
    plan = runner.make_plan(REG, "head", "stage3", None)
    assert "s3_fetch_cbio" not in [s.id for s in plan.steps]


def test_option_defaults_reproduce_recorded_commands():
    plan = runner.make_plan(REG, "head", "stage1", ["d10_unconditional_h2", "mil_refits"])
    rows = {step.id: (argv, env) for step, argv, env in runner.commands(plan, REG, registry.REPO)}
    argv, env = rows["d10_unconditional_h2"]
    assert argv[-2:] == ["--workers", "3"] and env == {"OMP_NUM_THREADS": "2"}
    argv, _ = rows["mil_refits"]
    assert argv[-4:] == ["--threads", "4", "--stages", "repro,seeds,loso,perm,heads"]


def test_settings_are_validated():
    plan = runner.make_plan(REG, "head", "stage1", ["mil_refits"], {"mil_refits.stages": "perm,repro"})
    assert plan.option_value(plan.steps[0], "stages") == ["repro", "perm"]
    with pytest.raises(registry.RegistryError):
        runner.make_plan(REG, "head", "stage1", ["mil_refits"], {"mil_refits.stages": "everything"})
    with pytest.raises(registry.RegistryError):
        runner.make_plan(REG, "head", "stage1", ["d10_unconditional_h2"], {"d10_unconditional_h2.workers": "0"})
    with pytest.raises(registry.RegistryError):
        runner.make_plan(REG, "head", "stage1", ["d10_unconditional_h2"], {"d10_unconditional_h2.nope": "1"})


def test_stage_env_follows_recorded_commands():
    stage2 = REG.suite("stage2")
    steps = {s.id: s for s in stage2.steps}
    assert steps["s2a_third_cohort"].env == {"OMP_NUM_THREADS": "2"}
    assert steps["s2_triage"].env == {}
    assert steps["s2a_third_cohort"].argv[1] == "-I"
    assert steps["s2_mutation_checks"].argv[1] != "-I"


def test_run_all_steps_are_read_from_the_version():
    suite = REG.suite("pipeline")
    steps = registry.run_all_steps(registry.REPO, HEAD, suite)
    names = [s.id for s in steps]
    assert names[0] == "prep" and "cptac_external" in names and "benchmark" in names
    plan = runner.make_plan(REG, "head", "pipeline", ["cptac_external"])
    (_, argv, _), = runner.commands(plan, REG, registry.REPO)
    assert argv[1:4] == ["run_all.py", "--steps", "cptac_external"]


def test_default_selection_skips_prep():
    plan = runner.make_plan(REG, "head", "pipeline", None)
    assert "prep" not in [s.id for s in plan.steps]


def test_versions_resolve():
    version, sha = REG.version("original-2026-11-05")
    assert sha.startswith("e9af89c")
    with pytest.raises(registry.RegistryError):
        REG.version("no-such-version-or-ref")


def test_remediation_suites_are_absent_from_the_original_version():
    _, sha = REG.version("original-2026-11-05")
    stage5 = REG.suite("stage5")
    assert all(registry.availability(registry.REPO, sha, s) for s in stage5.steps)


def test_recorded_inputs_parser():
    text = ("# x\n\n## Input SHA-256\n\n- `ccrcc_data/a.csv`: " + "a" * 64 +
            "\n- `dir`: directory or unavailable\n\n## Code SHA-256\n\n- `code.py`: " + "b" * 64 + "\n")
    assert inputs.recorded_inputs(text) == {"ccrcc_data/a.csv": "a" * 64}


def test_backlog_has_required_fields():
    data = tomllib.loads(BACKLOG.read_text())
    assert data["analyses"] and data["decisions"]
    ids = [a["id"] for a in data["analyses"]]
    assert len(ids) == len(set(ids))
    for item in data["analyses"]:
        for key in ("id", "rank", "tier", "title", "claim", "needs", "waits_on", "status"):
            assert key in item, (item.get("id"), key)
        assert item["status"] in ("ready", "waiting", "blocked")
        assert item["tier"] in ("Immediate", "Near-term", "Long-term")


def test_parser_accepts_documented_commands():
    parser = build_parser()
    for argv in (["versions", "--all"], ["list", "-s", "stage5"], ["show", "stage5.s5b_cptac"],
                 ["run", "-s", "stage5", "--steps", "s5b_cptac", "--set", "x.y=1", "--dry-run"],
                 ["runs"], ["clean", "--all"], ["backlog", "--verbose"], ["check", "-s", "stage1"]):
        parser.parse_args(argv)
