"""Only the newest image may take the "main" tag (scripts/image_is_current.sh).

Each test builds a small repository with a local "origin" remote, so nothing
is fetched from the network.
"""

import os
from pathlib import Path
import shutil
import subprocess

import pytest
import yaml

FDM = Path(__file__).resolve().parents[1]
SCRIPT = FDM / "scripts" / "image_is_current.sh"
WORKFLOW = FDM.parents[2] / ".github" / "workflows" / "flight-deck-image.yml"

pytestmark = pytest.mark.skipif(shutil.which("bash") is None or shutil.which("git") is None,
                                reason="needs bash and git")


def git(cwd, *args):
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t",
           "GIT_COMMITTER_EMAIL": "t@t", "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull}
    return subprocess.run(["git", *args], cwd=cwd, env=env, check=True, capture_output=True, text=True).stdout.strip()


class Repo:
    """A clone ("checkout") of a bare "origin" whose main can grow."""

    def __init__(self, tmp_path):
        self.origin, self.author, self.checkout = tmp_path / "origin.git", tmp_path / "author", tmp_path / "checkout"
        git(tmp_path, "init", "-q", "--bare", "-b", "main", str(self.origin))
        git(tmp_path, "init", "-q", "-b", "main", str(self.author))
        git(self.author, "remote", "add", "origin", str(self.origin))

    def commit(self, path):
        """Commit a change to ``path`` on main and push it; returns the commit."""
        target = self.author / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(target.read_text() + "x" if target.exists() else "x")
        git(self.author, "add", "-A")
        git(self.author, "commit", "-q", "-m", f"change {path}")
        git(self.author, "push", "-q", "origin", "main")
        return git(self.author, "rev-parse", "HEAD")

    def side_branch_commit(self, path):
        git(self.author, "checkout", "-q", "-b", "side")
        sha = self.commit_local(path)
        git(self.author, "push", "-q", "origin", "side")
        git(self.author, "checkout", "-q", "main")
        return sha

    def merge(self, branch, *paths):
        """Commit ``paths`` on a new branch off main and merge it with --no-ff, as a pull request
        merge does; returns (the branch's last commit, the merge commit)."""
        git(self.author, "checkout", "-q", "-b", branch)
        for path in paths:
            target = self.author / path
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(target.read_text() + branch if target.exists() else branch)
            git(self.author, "add", "-A")
            git(self.author, "commit", "-q", "-m", f"{branch}: change {path}")
        tip = git(self.author, "rev-parse", "HEAD")
        git(self.author, "checkout", "-q", "main")
        git(self.author, "merge", "-q", "--no-ff", "-m", f"Merge {branch}", branch)
        git(self.author, "push", "-q", "origin", "main")
        return tip, git(self.author, "rev-parse", "HEAD")

    def commit_local(self, path):
        (self.author / path).parent.mkdir(parents=True, exist_ok=True)
        (self.author / path).write_text("side")
        git(self.author, "add", "-A")
        git(self.author, "commit", "-q", "-m", "side")
        return git(self.author, "rev-parse", "HEAD")

    def check(self, commit, tmp_path):
        """Run the script as the workflow would, in a fresh checkout of ``commit``."""
        if self.checkout.exists():
            shutil.rmtree(self.checkout)
        git(tmp_path, "clone", "-q", str(self.origin), str(self.checkout))
        git(self.checkout, "fetch", "-q", "origin", commit)
        git(self.checkout, "checkout", "-q", "--detach", commit)
        output = tmp_path / "github_output"
        output.write_text("")
        result = subprocess.run(["bash", "-eo", "pipefail", str(SCRIPT)], cwd=self.checkout, capture_output=True,
                                text=True, env={**os.environ, "COMMIT": commit, "GITHUB_OUTPUT": str(output)}, timeout=60)
        assert result.returncode == 0, result.stdout + result.stderr
        assert output.read_text() in ("current=true\n", "current=false\n")
        return output.read_text().strip() == "current=true", result.stdout


IMAGE = "src/tools/flight_dynamics_model/spearhead/model.py"
AERO = "docs/information-note/phase-1/Aerodynamics/table.csv"
OTHER = "docs/reference-guide/notes.md"


def test_newest_image_commit_is_current_even_when_main_moved_on(tmp_path):
    repo = Repo(tmp_path)
    repo.commit(OTHER)
    image = repo.commit(IMAGE)
    repo.commit(OTHER)  # unrelated commits after it do not make it stale
    repo.commit(".github/workflows/docs-deploy.yml")
    assert repo.check(image, tmp_path)[0]


def test_older_run_never_replaces_a_newer_image(tmp_path):
    repo = Repo(tmp_path)
    old = repo.commit(IMAGE)
    newer = repo.commit(AERO)  # aerodynamic data is built into the image
    current, output = repo.check(old, tmp_path)
    assert not current and newer in output
    assert repo.check(newer, tmp_path)[0]
    workflow_change = repo.commit(".github/workflows/flight-deck-image.yml")
    assert not repo.check(newer, tmp_path)[0] and repo.check(workflow_change, tmp_path)[0]


def test_manual_run_on_an_unrelated_commit_leaves_main_alone(tmp_path):
    repo = Repo(tmp_path)
    image = repo.commit(IMAGE)
    docs = repo.commit(OTHER)
    current, output = repo.check(docs, tmp_path)
    assert not current and "does not change the image" in output
    # So a later re-run of the image commit is no rollback: main never held the docs commit.
    assert repo.check(image, tmp_path)[0]


def test_merge_commit_of_an_image_branch_is_current_and_its_branch_commits_are_not(tmp_path):
    repo = Repo(tmp_path)
    repo.commit(OTHER)
    branch_commit, merge = repo.merge("feature", OTHER, IMAGE)
    assert repo.check(merge, tmp_path)[0]
    current, output = repo.check(branch_commit, tmp_path)
    assert not current and merge in output
    repo.commit(OTHER)  # a documentation commit after the merge does not make it stale
    assert repo.check(merge, tmp_path)[0]


def test_newer_image_merge_replaces_an_older_one(tmp_path):
    repo = Repo(tmp_path)
    repo.commit(OTHER)
    _, first = repo.merge("first", IMAGE)
    _, second = repo.merge("second", AERO)
    current, output = repo.check(first, tmp_path)
    assert not current and second in output
    assert repo.check(second, tmp_path)[0]


def test_documentation_merge_never_replaces_the_newest_image(tmp_path):
    repo = Repo(tmp_path)
    repo.commit(OTHER)
    _, image_merge = repo.merge("image", IMAGE)
    docs_tip, docs_merge = repo.merge("docs", OTHER)
    assert repo.check(image_merge, tmp_path)[0]
    for commit in (docs_tip, docs_merge):
        current, output = repo.check(commit, tmp_path)
        assert not current and "does not change the image" in output


def test_commit_not_on_main_is_never_current(tmp_path):
    repo = Repo(tmp_path)
    repo.commit(IMAGE)
    side = repo.side_branch_commit(IMAGE)
    current, output = repo.check(side, tmp_path)
    assert not current and "not on main" in output


def test_failure_to_read_main_stops_the_run(tmp_path):
    repo = Repo(tmp_path)
    image = repo.commit(IMAGE)
    git(tmp_path, "clone", "-q", str(repo.origin), str(repo.checkout))
    result = subprocess.run(["bash", str(SCRIPT)], cwd=repo.checkout, capture_output=True, text=True,
                            env={**os.environ, "COMMIT": image, "REMOTE": "nowhere"}, timeout=60)
    assert result.returncode == 1 and "Could not fetch" in result.stdout


def test_image_sources_match_the_workflow_triggers():
    workflow = yaml.safe_load(WORKFLOW.read_text())
    triggers = workflow.get("on") or workflow.get(True)  # YAML 1.1 reads "on" as True
    paths = {path.removesuffix("/**") for path in triggers["push"]["paths"]}
    script = SCRIPT.read_text()
    listed = script[script.index("IMAGE_SOURCES=(") + len("IMAGE_SOURCES=("):script.index(")", script.index("IMAGE_SOURCES=("))]
    assert set(listed.split()) == paths
    assert {path.removesuffix("/**") for path in triggers["pull_request"]["paths"]} == paths


def test_main_runs_never_cancel_another_commits_run():
    workflow = yaml.safe_load(WORKFLOW.read_text())
    group = workflow["concurrency"]["group"]
    # Pull requests group by branch (a new push cancels the old run); main groups by commit.
    assert "github.event_name == 'pull_request' && github.ref || github.sha" in group
