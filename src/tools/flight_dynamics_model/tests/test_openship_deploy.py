"""The Openship deploy step (scripts/openship_deploy.sh) against a fake curl.

Nothing is sent anywhere: a fake ``curl`` on PATH answers from a plan and logs
every call, so the tests can count deploy calls and check the token never
appears on a command line or in the output.
"""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "openship_deploy.sh"
TOKEN = "secret-token-123"

pytestmark = pytest.mark.skipif(shutil.which("bash") is None or shutil.which("jq") is None,
                                reason="needs bash and jq")

FAKE_CURL = r'''#!PYTHON
import json, os, sys
args = sys.argv[1:]
plan = json.load(open(os.environ["FAKE_CURL_PLAN"]))
kind = "post" if "POST" in args else "get"
stdin = sys.stdin.read() if "--config" in args else ""
with open(os.environ["FAKE_CURL_LOG"], "a") as log:
    log.write(json.dumps({"kind": kind, "args": args, "stdin": stdin}) + "\n")
calls = [json.loads(line)["kind"] for line in open(os.environ["FAKE_CURL_LOG"])].count(kind)
answers = plan[kind]
answer = answers[min(calls, len(answers)) - 1]
if "body" in answer and "--output" in args:
    open(args[args.index("--output") + 1], "w").write(answer["body"])
if answer.get("exit", 0) in (0, 28):
    sys.stdout.write(str(answer.get("status", "000")))
sys.exit(answer.get("exit", 0))
'''.replace("PYTHON", sys.executable)


def git(cwd, *args):
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t",
           "GIT_COMMITTER_EMAIL": "t@t", "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull}
    return subprocess.run(["git", *args], cwd=cwd, env=env, check=True, capture_output=True, text=True).stdout.strip()


@pytest.fixture
def commits(tmp_path):
    """A checkout of COMMITS["expected"] whose local origin's main has an older and a newer commit."""
    origin, author, checkout = tmp_path / "origin.git", tmp_path / "author", tmp_path / "checkout"
    git(tmp_path, "init", "-q", "--bare", "-b", "main", str(origin))
    git(tmp_path, "init", "-q", "-b", "main", str(author))
    shas = {}
    for name in ("older", "expected", "newer"):
        (author / "file").write_text(name)
        git(author, "add", "file")
        git(author, "commit", "-q", "-m", name)
        shas[name] = git(author, "rev-parse", "HEAD")
    git(author, "push", "-q", str(origin), "main")
    # An unmerged branch built on the expected commit: newer, but not on main.
    git(author, "checkout", "-q", "-b", "side", shas["expected"])
    (author / "file").write_text("side")
    git(author, "commit", "-q", "-am", "side")
    shas["side"] = git(author, "rev-parse", "HEAD")
    git(author, "push", "-q", str(origin), "side")
    git(tmp_path, "clone", "-q", str(origin), str(checkout))
    git(checkout, "fetch", "-q", "origin", "side")  # the side commit is known locally
    git(checkout, "checkout", "-q", "--detach", shas["expected"])
    git(checkout, "update-ref", "-d", "refs/remotes/origin/main")
    shas["checkout"] = checkout
    return shas


def health(model, ok=True):
    return {"status": 200, "body": json.dumps({"ok": ok, "model": model})}


def deploy(tmp_path, commits, post=(), get=(), url="https://hooks.example/deploy", token=TOKEN, checks=3, before=None):
    """Run the script; ``before`` answers the check made before the call (default: an older commit).

    Returns the exit code, the output and the calls after that first check.
    """
    before = health(commits["older"]) if before is None else before
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    (bin_dir / "curl").write_text(FAKE_CURL)
    (bin_dir / "curl").chmod(0o755)
    gets = ([before] if url and token else []) + (list(get) or [{}])
    (tmp_path / "plan.json").write_text(json.dumps({"post": list(post) or [{}], "get": gets}))
    log = tmp_path / "calls.jsonl"
    log.write_text("")
    env = {**os.environ, "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
           "FAKE_CURL_PLAN": str(tmp_path / "plan.json"), "FAKE_CURL_LOG": str(log),
           "DEPLOY_HOOK_URL": url, "DEPLOY_HOOK_TOKEN": token, "EXPECTED_COMMIT": commits["expected"],
           "HEALTH_URL": "https://sim.example/healthz", "HEALTH_CHECKS": str(checks), "HEALTH_PAUSE_S": "0",
           "CONNECT_RETRY_PAUSE_S": "0", "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull}
    # GitHub runs steps with bash -e and, for "shell: bash", -o pipefail.
    result = subprocess.run(["bash", "-eo", "pipefail", str(SCRIPT)], env=env, cwd=commits["checkout"],
                            capture_output=True, text=True, timeout=60)
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    output = result.stdout + result.stderr
    assert TOKEN not in output
    assert all(TOKEN not in " ".join(call["args"]) for call in calls)  # the token only goes through stdin
    assert all(TOKEN in call["stdin"] for call in calls if call["kind"] == "post")
    assert "re-run this job" not in output  # never advise re-running an old job
    kinds = [call["kind"] for call in calls]
    if url and token:
        assert kinds[:1] == ["get"]  # the server is checked before any call
        kinds = kinds[1:]
    return result.returncode, output, kinds


ACCEPTED = {"status": 200, "body": '{"id": "d-1"}'}
PASSWORD = {"status": 401, "body": "<html>password</html>"}
BUSY = {"status": 502, "body": json.dumps({"code": "DEPLOYMENT_IN_PROGRESS"})}
LOST = {"exit": 28, "status": "000", "body": '{"partial'}


def test_missing_url_skips(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, url="")
    assert code == 0 and "skipping" in output and calls == []


def test_missing_token_fails(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, token="")
    assert code == 1 and "TOKEN is empty" in output and calls == []


def test_accepted_and_confirmed(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED],
                                 get=[health(commits["older"]), health(commits["expected"])])
    assert code == 0 and calls == ["post", "get", "get"] and "reports ok" in output
    assert "d-1" not in output  # answers are not printed


def test_accepted_behind_the_password_warns_without_calling_again(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[PASSWORD])
    assert code == 0 and calls == ["post", "get"] and "::warning::" in output and "behind the password" in output


def test_accepted_but_server_keeps_the_older_commit_fails(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health(commits["older"])])
    assert code == 1 and calls == ["post", "get", "get", "get"] and f"reports {commits['older']}" in output
    assert "re-run the run of the newest commit on main that changed the image" in output


def test_accepted_but_unrelated_commit_fails(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health("f" * 40)])
    assert code == 1 and calls.count("post") == 1 and "::error::" in output


def test_accepted_but_server_not_ok_fails(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health(commits["expected"], ok=False)])
    assert code == 1 and "(ok: false)" in output


def test_accepted_but_health_answer_is_not_json_fails(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[{"status": 200, "body": "<html>"}])
    assert code == 1 and "::error::" in output


def test_accepted_but_server_never_answers_fails(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[{"exit": 7}], checks=4)
    assert code == 1 and calls == ["post"] + ["get"]*4 and "gave no answer" in output


def test_newer_commit_on_main_supersedes_this_deploy(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health(commits["newer"])])
    assert code == 0 and calls == ["post", "get"] and "newer commit on main" in output and "::notice::" in output


def test_wrong_url_or_token_fails_without_retry(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[{"status": 404, "body": "nope"}])
    assert code == 1 and calls == ["post"] and "404" in output and "nope" not in output


def test_deploy_in_progress_warns_and_never_posts_again(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[BUSY], get=[health(commits["older"])])
    assert code == 0 and calls.count("post") == 1 and "still running" in output and "::warning::" in output
    code, output, calls = deploy(tmp_path, commits, post=[BUSY], get=[health(commits["older"]), health(commits["expected"])])
    assert code == 0 and calls == ["post", "get", "get"] and "reports ok" in output
    code, output, calls = deploy(tmp_path, commits, post=[BUSY], get=[PASSWORD])
    assert code == 0 and calls == ["post", "get"] and "::warning::" in output


def test_other_502_fails(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[{"status": 502, "body": '{"code": "UPSTREAM"}'}])
    assert code == 1 and calls == ["post"] and "HTTP 502" in output


def test_timeout_with_a_partial_answer_is_never_repeated(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[LOST], get=[health(commits["older"]), health(commits["expected"])])
    assert code == 0 and calls == ["post", "get", "get"] and "reports ok" in output
    code, output, calls = deploy(tmp_path, commits, post=[LOST], get=[PASSWORD])
    assert code == 1 and calls == ["post", "get"] and "unknown whether" in output


def test_connection_failure_without_an_answer_retries_the_unsent_request(tmp_path, commits):
    refused = {"exit": 7}
    code, output, calls = deploy(tmp_path, commits, post=[refused, ACCEPTED], get=[health(commits["expected"])])
    assert code == 0 and calls == ["post", "post", "get"]
    code, output, calls = deploy(tmp_path, commits, post=[refused])
    assert code == 1 and calls == ["post"] * 3 and "could not be reached" in output


def test_no_redeploy_when_the_server_already_runs_this_commit(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], before=health(commits["expected"]))
    assert code == 0 and calls == [] and "not redeploying" in output


def test_no_rollback_when_the_server_runs_a_newer_commit_from_main(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], before=health(commits["newer"]))
    assert code == 0 and calls == [] and "newer commit on main" in output


def test_unhealthy_or_side_branch_server_is_still_deployed(tmp_path, commits):
    for before in (health(commits["expected"], ok=False), health(commits["side"]),
                   {"status": 200, "body": json.dumps({"ok": "true", "model": commits["expected"]})}):
        code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health(commits["expected"])], before=before)
        assert code == 0 and calls == ["post", "get"]


def test_unmerged_newer_commit_does_not_count_as_deployed(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health(commits["side"])])
    assert code == 1 and calls == ["post", "get", "get", "get"] and "::error::" in output


def test_ok_must_be_a_json_boolean(tmp_path, commits):
    for ok in ("true", 1, None):
        body = {"status": 200, "body": json.dumps({"ok": ok, "model": commits["expected"]})}
        code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[body])
        assert code == 1 and "ok: false" in output


def test_unhealthy_newer_commit_is_not_a_successful_check(tmp_path, commits):
    code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health(commits["newer"], ok=False)])
    assert code == 1 and calls == ["post", "get", "get", "get"] and "::error::" in output


def test_model_must_be_a_full_commit_sha(tmp_path, commits):
    for model in ("HEAD", commits["newer"][:12], "--upload-pack=touch /tmp/x", commits["newer"].upper()):
        code, output, calls = deploy(tmp_path, commits, post=[ACCEPTED], get=[health(model)])
        assert code == 1 and "no valid commit" in output
