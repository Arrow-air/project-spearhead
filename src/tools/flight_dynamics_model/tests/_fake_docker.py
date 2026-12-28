"""A stand-in for the docker command in the validate_hosted_image.sh tests.

It implements only what the script's cold and warm steps and the failure-policy step
use. FAKE_DOCKER_MODE chooses what the validation "container" does:

  ok         writes a passing report and exits 0
  fail_exit  writes a passing report but exits 1 (a failed docker execution)
  missing    writes nothing and exits 0
  empty      writes an empty report.json
  malformed  writes broken JSON
  stale      writes a passing report of an earlier run
  incomplete writes a passing report not marked complete
  no_flight  drops the second flight of every two-flight scenario
  failed     the runner of one flight did not pass (exit 1, as the tool would)
  timeout    one scenario timed out (exit 1, as the tool would)
  slow       a 10-second slice below the threshold (exit 2, as the tool would)
  hang       the failure-policy server keeps running
"""

import json
import os
from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _validation_reports import make_report  # noqa: E402

STATE = Path(os.environ["FAKE_DOCKER_STATE"])
MODE = os.environ.get("FAKE_DOCKER_MODE", "ok")


def _option(args, name, default=None):
    return args[args.index(name) + 1] if name in args else default


def _new_id():
    count = len(list(STATE.glob("*.json")))
    return f"fake{count:04d}"


def start(container):
    args = json.loads((STATE / f"{container}.json").read_text())
    output = STATE / container / "validation"
    output.mkdir(parents=True)
    run_id, cache = _option(args, "--run-id"), _option(args, "--cache")
    scenarios = [args[i + 1] for i, value in enumerate(args) if value == "--scenario"]
    if MODE == "missing":
        return 0
    if MODE == "empty":
        (output / "report.json").write_text("")
        return 0
    if MODE == "malformed":
        (output / "report.json").write_text('{"tool": "preview_validation", "run_id": ')
        return 0
    options = {"failed": {"passed": False, "exit_code": 1}, "slow": {"slice_rtf": 0.9}}.get(MODE, {})
    report = make_report("run-earlier-0001-x" if MODE == "stale" else run_id, cache, scenarios, **options)
    if MODE == "incomplete":
        report["complete"] = False
    if MODE == "no_flight":
        for scenario in report["scenarios"]:
            if len(scenario["flights"]) == 2:
                scenario["flights"].pop()
    if MODE == "timeout":
        report["scenarios"][0]["timed_out"] = True
        from _validation_reports import pv
        report["verdict"] = pv.assess(report)
    (output / "report.json").write_text(json.dumps(report))
    (output / "summary.md").write_text("| Scenario | ... | Passed |\n|---|---|---|\n| x | ... | True |\n")
    if MODE == "fail_exit":
        return 1
    return report["verdict"]["exit_code"]


def main(args):
    command = args[0]
    if command == "create":
        container = _new_id()
        (STATE / f"{container}.json").write_text(json.dumps(args[1:]))
        print(container)
        return 0
    if command == "start":
        return start(args[-1])
    if command == "cp":
        source, destination = args[1], args[2]
        container = source.split(":", 1)[0]
        directory = STATE / container / "validation"
        if not directory.is_dir():
            print("Error: No such container:path", file=sys.stderr)
            return 1
        shutil.copytree(directory, destination, dirs_exist_ok=True)
        return 0
    if command == "run":
        container = _new_id()
        (STATE / f"{container}.json").write_text(json.dumps(args[1:]))
        print(container)
        return 0
    if command == "inspect":
        template = args[args.index("-f") + 1]
        if "Running" in template:
            print("true" if MODE == "hang" else "false")
        else:
            print("1")
        return 0
    if command == "logs":
        if MODE != "hang":
            print("spearhead._jit.JitUnavailable: kernel cache directory is not writable")
        return 0
    if command in ("rm", "ps"):
        return 0
    print(f"fake docker: unsupported command {command}", file=sys.stderr)
    return 125


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
