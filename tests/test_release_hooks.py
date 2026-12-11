"""The tracked git hook, its installer and the CI workflow that run the case-identifier guard (.githooks/, .github/workflows/privacy-guard.yml).

Everything runs in temporary repositories: the installer is never run against this repository, and no git configuration of the user is read or changed.
"""
import os
import re
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
HOOKS = ROOT / ".githooks"
WORKFLOW = ROOT / ".github" / "workflows" / "privacy-guard.yml"
GUARD = ROOT / "scripts" / "check_no_case_identifiers.py"

# Assembled at run time so that this file never holds an identifier that the guard would flag
PARTS = ("TCGA", "ZZ", "9999")
PATIENT = "-".join(PARTS)
SHORT = "ZZ-9999"
LEAK = f"gene\tsample\nBRCA1\t{PATIENT}-10A-01W-0000-00\n"
CLEAN = "gene\tn\nBRCA1\t5\n"

# a git that reads nothing of the user's configuration and never asks for a signature
ENV = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1", "GIT_TERMINAL_PROMPT": "0"}
GIT = ["git", "-c", "commit.gpgsign=false", "-c", "user.email=t@example.org", "-c", "user.name=t"]

needs_bash = pytest.mark.skipif(shutil.which("bash") is None, reason="bash is not available")


def git(repo: Path, *args: str, check: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run([*GIT, "-C", str(repo), *args], capture_output=True, text=True, env=ENV, check=check)


def make_repo(tmp_path: Path, *, installed: bool = True, cohort: bool = True) -> Path:
    """A repository with copies of the guard and the hooks; `installed` runs the installer, `cohort` adds a synthetic cohort list (never tracked)."""
    repo = tmp_path / "repo"
    (repo / "scripts").mkdir(parents=True)
    (repo / ".githooks").mkdir()
    shutil.copy(GUARD, repo / "scripts" / GUARD.name)
    for hook in HOOKS.iterdir():
        shutil.copy(hook, repo / ".githooks" / hook.name)
    (repo / ".gitignore").write_text("/data/\n/.venv/\n/scripts/\n")                # the guard is run by the hook, it is not part of the commits that the tests make
    # the hook prefers the python of the repository: point it at the python that runs these tests
    python = repo / ".venv" / "bin" / "python"
    python.parent.mkdir(parents=True)
    python.write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n')
    python.chmod(python.stat().st_mode | stat.S_IXUSR)
    if cohort:
        listing = repo / "data" / "controlled_derived" / "samples.txt"
        listing.parent.mkdir(parents=True)
        listing.write_text(f"{PATIENT}-10A-01W-0000-00\n")
    git(repo, "init", "-q")
    if installed:
        subprocess.run(["bash", str(repo / ".githooks" / "install.sh")], cwd=repo, check=True, capture_output=True, env=ENV)
    return repo


def commit(repo: Path, message: str = "m") -> tuple[int, str]:
    r = git(repo, "commit", "-q", "-m", message, check=False)
    return r.returncode, r.stdout + r.stderr


def commits(repo: Path) -> int:
    r = git(repo, "rev-list", "--count", "HEAD", check=False)
    return int(r.stdout) if r.returncode == 0 else 0


# ---------------------------------------------------------------------------------------------------------------------------------
# the files themselves
# ---------------------------------------------------------------------------------------------------------------------------------
@needs_bash
@pytest.mark.parametrize("name", ["pre-commit", "install.sh"])
def test_the_hook_scripts_parse_are_executable_and_start_with_a_shebang(name):
    path = HOOKS / name
    assert path.is_file() and os.access(path, os.X_OK)
    assert path.read_text().startswith("#!/usr/bin/env bash\n")
    assert subprocess.run(["bash", "-n", str(path)], capture_output=True, text=True).returncode == 0


def test_the_hook_runs_the_guard_on_the_staged_blobs_and_never_falls_back_to_a_pass():
    text = (HOOKS / "pre-commit").read_text()
    assert "scripts/check_no_case_identifiers.py" in text and "--staged" in text
    assert re.search(r"^exec ", text, re.M)                                    # the exit status of the guard is the exit status of the hook
    assert "exit 1" in text                                                    # and without any python it refuses
    assert "--no-cohort-list" not in text                                      # on the maintainer's machine the short-id layer is meant to run


# ---------------------------------------------------------------------------------------------------------------------------------
# the installer
# ---------------------------------------------------------------------------------------------------------------------------------
@needs_bash
def test_the_installer_points_core_hooks_path_at_the_tracked_hooks_in_its_own_clone_only(tmp_path):
    real = subprocess.run(["git", "-C", str(ROOT), "config", "--local", "--get", "core.hooksPath"], capture_output=True, text=True, env=ENV).stdout
    repo = make_repo(tmp_path, installed=False)
    assert git(repo, "config", "--local", "--get", "core.hooksPath", check=False).stdout == ""
    run = subprocess.run(["bash", str(repo / ".githooks" / "install.sh")], cwd=repo, capture_output=True, text=True, env=ENV)
    assert run.returncode == 0 and "core.hooksPath is now .githooks" in run.stdout
    assert git(repo, "config", "--local", "--get", "core.hooksPath").stdout.strip() == ".githooks"
    again = subprocess.run(["bash", str(repo / ".githooks" / "install.sh")], cwd=repo, capture_output=True, text=True, env=ENV)
    assert again.returncode == 0                                               # running it twice changes nothing
    assert subprocess.run(["git", "-C", str(ROOT), "config", "--local", "--get", "core.hooksPath"], capture_output=True, text=True, env=ENV).stdout == real


@needs_bash
def test_the_installer_does_not_overwrite_another_hooks_path(tmp_path):
    repo = make_repo(tmp_path, installed=False)
    git(repo, "config", "core.hooksPath", "somewhere/else")
    run = subprocess.run(["bash", str(repo / ".githooks" / "install.sh")], cwd=repo, capture_output=True, text=True, env=ENV)
    assert run.returncode == 1 and "somewhere/else" in run.stderr and "not changing it" in run.stderr
    assert git(repo, "config", "--local", "--get", "core.hooksPath").stdout.strip() == "somewhere/else"


# ---------------------------------------------------------------------------------------------------------------------------------
# the hook in a commit
# ---------------------------------------------------------------------------------------------------------------------------------
@needs_bash
def test_a_clean_commit_passes_and_a_commit_with_an_identifier_is_refused_without_showing_it(tmp_path):
    repo = make_repo(tmp_path)
    (repo / "results").mkdir()
    (repo / "results" / "ok.tsv").write_text(CLEAN)
    git(repo, "add", "-A")
    assert commit(repo, "clean")[0] == 0 and commits(repo) == 1
    (repo / "results" / "bad.tsv").write_text(LEAK)
    git(repo, "add", "-A")
    code, output = commit(repo, "leak")
    assert code != 0 and commits(repo) == 1
    assert "results/bad.tsv: TCGA barcode" in output and PATIENT not in output
    git(repo, "reset", "-q", "results/bad.tsv")                                # unstage the leak and a clean commit goes through again
    (repo / "results" / "more.tsv").write_text(CLEAN)
    git(repo, "add", "results/more.tsv")
    assert commit(repo, "clean again")[0] == 0 and commits(repo) == 2


@needs_bash
def test_the_hook_scans_what_is_staged_not_what_the_working_tree_holds(tmp_path):
    repo = make_repo(tmp_path)
    (repo / "t.tsv").write_text(LEAK)
    git(repo, "add", "t.tsv")
    (repo / "t.tsv").write_text(CLEAN)                                         # fixed in the working tree, but the staged blob still leaks
    assert commit(repo)[0] != 0 and commits(repo) == 0
    git(repo, "add", "t.tsv")
    assert commit(repo)[0] == 0 and commits(repo) == 1
    (repo / "t.tsv").write_text(LEAK)                                          # dirty in the working tree only: nothing staged, nothing to refuse
    (repo / "other.tsv").write_text(CLEAN)
    git(repo, "add", "other.tsv")
    assert commit(repo, "other")[0] == 0 and commits(repo) == 2


@needs_bash
def test_the_hook_runs_the_short_id_layer_when_the_cohort_list_is_there(tmp_path):
    repo = make_repo(tmp_path)
    (repo / "notes.txt").write_text(f"carrier of the variant in patient {SHORT}\n")
    git(repo, "add", "notes.txt")
    code, output = commit(repo)
    assert code != 0 and "short-id layer active" in output and "cohort identifier (short form)" in output and SHORT not in output
    quiet = make_repo(tmp_path / "second", cohort=False)
    (quiet / "notes.txt").write_text(f"carrier of the variant in patient {SHORT}\n")
    git(quiet, "add", "notes.txt")
    code, output = commit(quiet)
    assert code == 0 and "short-id layer inactive" in output                   # without the list the local hook says so and accepts only what it can judge


@needs_bash
def test_the_hook_refuses_when_the_guard_or_python_is_missing(tmp_path):
    repo = make_repo(tmp_path)
    (repo / "ok.tsv").write_text(CLEAN)
    git(repo, "add", "ok.tsv")
    (repo / "scripts" / GUARD.name).unlink()
    code, _ = commit(repo)
    assert code != 0 and commits(repo) == 0                                    # a guard that cannot run is a refusal, not a pass
    # no python of the repository and none on the path
    shutil.copy(GUARD, repo / "scripts" / GUARD.name)
    (repo / ".venv" / "bin" / "python").unlink()
    bare = tmp_path / "bare_path"
    bare.mkdir()
    (bare / "git").symlink_to(shutil.which("git"))
    r = subprocess.run([shutil.which("bash"), str(repo / ".githooks" / "pre-commit")], cwd=repo, capture_output=True, text=True, env={**ENV, "PATH": str(bare)})
    assert r.returncode == 1 and "the commit is refused" in r.stderr


# ---------------------------------------------------------------------------------------------------------------------------------
# the CI workflow
# ---------------------------------------------------------------------------------------------------------------------------------
def test_the_workflow_runs_the_guard_and_the_tests_on_every_push_and_pull_request():
    text = WORKFLOW.read_text()
    assert re.search(r"^on:\n  push:\n  pull_request:\n", text, re.M)           # no branch filter: every push, every pull request
    assert re.search(r"^permissions:\n  contents: read$", text, re.M)          # nothing can be written with the token of the job
    run_lines = [line.split("run:", 1)[1].strip() for line in text.splitlines() if line.strip().startswith("run:")]
    assert "python -I scripts/check_no_case_identifiers.py --root . --no-cohort-list" in run_lines
    pytest_line = next(line for line in run_lines if line.startswith("python -m pytest"))
    named = re.findall(r"tests/\S+\.py", pytest_line)
    assert named and all((ROOT / n).is_file() for n in named) and "tests/test_release_hooks.py" in named and "tests/test_case_identifier_guard.py" in named
    installed = next(line for line in run_lines if "pip install" in line)
    assert all(package in installed for package in ("pytest", "pandas", "pyarrow", "pypdf", "openpyxl", "pyyaml"))     # the guard opens these formats
    assert "actions/checkout@" in text and "python-version:" in text


def test_the_workflow_says_that_it_runs_without_the_short_id_layer():
    text = WORKFLOW.read_text()
    assert "short-id layer inactive" in text and ".githooks/pre-commit" in text and "scripts/zenodo_release.py" in text


def test_the_workflow_is_valid_yaml_with_the_expected_jobs():
    yaml = pytest.importorskip("yaml")
    data = yaml.safe_load(WORKFLOW.read_text())
    triggers = data.get("on", data.get(True))                                  # YAML 1.1 reads the key "on" as a boolean
    assert set(triggers) == {"push", "pull_request"}
    steps = data["jobs"]["guard"]["steps"]
    assert data["jobs"]["guard"]["runs-on"] == "ubuntu-latest" and len(steps) >= 5
    assert any("check_no_case_identifiers.py" in step.get("run", "") and "--no-cohort-list" in step["run"] for step in steps)
