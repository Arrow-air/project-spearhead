"""Machine checks of hosted-image validation results (used by validate_hosted_image.sh).

Needs only the Python standard library, so it runs on the machine that drives Docker.
Markdown summaries are for people; every decision here is made from JSON.

    check_hosted_validation.py report REPORT.json --run-id ID --cache warm --scenario fbwa22 ...
        [--tool-exit-status N]
    check_hosted_validation.py healthz HEALTHZ.json
    check_hosted_validation.py jit STATUS.json
    check_hosted_validation.py memory MEMORY.log [--json OUT]

Exit status of ``report``: 0 passed (for a cold-cache stress test: functional checks
passed, performance reported only), 1 missing, malformed, stale, incomplete or
functionally failed, 2 performance failed, 3 performance not measured. The other
commands exit 0 when the check passes, 1 when it fails, 3 when the data is unavailable.
"""

import argparse
import copy
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import preview_validation as pv  # noqa: E402  (standard library only at import)

FLIGHT_FIELDS = {"preset": str, "exit_code": (int, type(None)), "passed": (bool, type(None)),
                 "completed_duration": bool, "simulated_after_release_s": (int, float),
                 "sustained_real_time_factor": (int, float, type(None)), "ten_second_slices": list,
                 "startup_wall_s": dict, "cpu_per_simulated_s": dict, "peak_memory_mb": dict,
                 "window_real_time_factor": (dict, type(None)), "analysis": (dict, type(None))}
SCENARIO_FIELDS = {"scenario": str, "flights": list, "expected_flights": list, "timed_out": bool,
                   "memory": dict, "compilation": dict}


def _load(path):
    """``(value, problem)`` for a JSON file that must exist and hold an object."""
    path = Path(path)
    if not path.is_file():
        return None, f"{path.name} is missing ({path})"
    text = path.read_text(errors="replace")
    if not text.strip():
        return None, f"{path.name} is empty"
    try:
        value = json.loads(text)
    except json.JSONDecodeError as error:
        return None, f"{path.name} is malformed JSON: {error}"
    if not isinstance(value, dict):
        return None, f"{path.name} does not hold a JSON object"
    return value, None


def _fields(entry, fields, label):
    problems = []
    for key, kinds in fields.items():
        if key not in entry:
            problems.append(f"{label}: field {key!r} is missing")
        elif not isinstance(entry[key], kinds) or (isinstance(entry[key], bool) and
                                                   bool not in (kinds if isinstance(kinds, tuple) else (kinds,))):
            problems.append(f"{label}: field {key!r} has an invalid value {entry[key]!r}")
    return problems


def check_report(path, *, run_id, cache, scenarios, tool_exit_status=None):
    """``(exit code, lines)`` for one preview_validation report."""
    report, problem = _load(path)
    if problem:
        return 1, [f"FAIL {problem}"]
    problems = []
    if report.get("tool") != "preview_validation" or report.get("report_version") != pv.REPORT_VERSION:
        problems.append(f"not a preview_validation report of version {pv.REPORT_VERSION}")
    if report.get("run_id") != run_id:
        problems.append(f"report belongs to run {report.get('run_id')!r}, expected {run_id!r} (stale or foreign report)")
    if report.get("complete") is not True:
        problems.append("report is incomplete: the validation run did not finish")
    if (report.get("cache") or {}).get("mode") != cache:
        problems.append(f"cache mode {(report.get('cache') or {}).get('mode')!r}, expected {cache!r}")
    found = report.get("scenarios")
    if not isinstance(found, list):
        problems.append("scenarios are missing")
        found = []
    names = [s.get("scenario") if isinstance(s, dict) else None for s in found]
    for name in scenarios:
        if name not in names:
            problems.append(f"scenario {name} is missing")
    for name in set(names):
        if name not in scenarios:
            problems.append(f"unexpected scenario {name}")
        elif names.count(name) > 1:
            problems.append(f"scenario {name} appears {names.count(name)} times")
    for scenario in found:
        if not isinstance(scenario, dict) or scenario.get("scenario") not in scenarios:
            continue
        name = scenario["scenario"]
        field_problems = _fields(scenario, SCENARIO_FIELDS, name)
        problems += field_problems
        if field_problems:
            continue
        expected = pv.scenario_flights(name)
        if scenario["expected_flights"] != expected:
            problems.append(f"{name}: expected flights recorded as {scenario['expected_flights']}, should be {expected}")
        presets = [f.get("preset") if isinstance(f, dict) else None for f in scenario["flights"]]
        if presets != expected:
            problems.append(f"{name}: flights {presets}, expected {expected}")
        for index, flight in enumerate(scenario["flights"]):
            if not isinstance(flight, dict):
                problems.append(f"{name}: flight {index} is not an object")
            else:
                problems += _fields(flight, FLIGHT_FIELDS, f"{name} flight {index}")
    lines = []
    if problems:  # the structure is not trustworthy: do not evaluate the measurements
        return 1, [f"FAIL {p}" for p in problems]
    verdict = pv.assess(copy.deepcopy(report))
    recorded = report.get("verdict") or {}
    for key in ("functional", "performance", "exit_code"):
        if recorded.get(key) != verdict[key]:
            problems.append(f"recorded verdict {key}={recorded.get(key)!r} disagrees with the measurements "
                            f"({verdict[key]!r})")
    problems += verdict["functional_reasons"]
    if tool_exit_status is not None and tool_exit_status != verdict["exit_code"]:
        problems.append(f"the validation process exited with status {tool_exit_status}; "
                        f"its report implies {verdict['exit_code']}")
    stress = cache == "cold"
    lines.append(f"{'FAIL' if problems else 'PASS'} functional ({len(scenarios)} scenarios, "
                 f"{sum(len(pv.scenario_flights(n)) for n in scenarios)} flights)")
    lines += [f"  - {p}" for p in problems]
    label = {"passed": "PASS", "failed": "FAIL", "not_measured": "UNVERIFIED", "not_applied": "INFO"}[verdict["performance"]]
    lines.append(f"{label} performance {verdict['performance']}" +
                 (" (cold-cache stress test: criteria not applied)" if stress else ""))
    for name in scenarios:
        for check in verdict["scenarios"][name]["performance"]["checks"]:
            lines.append(f"  {check['status']:>14}  {name}: {check['name']}: measured {check['measured']}, "
                         f"threshold {check['threshold']}" + (f" ({check['reason']})" if check.get("reason") else ""))
    if problems:
        return 1, lines
    if stress:
        return 0, lines
    return {"passed": 0, "failed": 2, "not_measured": 3}[verdict["performance"]], lines


def check_healthz(path):
    health, problem = _load(path)
    if problem:
        return 1, [f"FAIL {problem}"]
    kernels = health.get("kernels") or {}
    problems = [text for condition, text in (
        (health.get("ok") is True, f"ok is {health.get('ok')!r}"),
        (kernels.get("state") == "ready", f"kernels.state is {kernels.get('state')!r}"),
        (kernels.get("mode") == "compiled", f"kernels.mode is {kernels.get('mode')!r}")) if not condition]
    return (1 if problems else 0), [f"FAIL {p}" for p in problems] or [f"PASS healthz ready, compiled: {kernels}"]


def check_jit(path):
    status, problem = _load(path)
    if problem:
        return 1, [f"FAIL {problem}"]
    problems = [text for condition, text in (
        (status.get("mode") == "compiled", f"mode is {status.get('mode')!r}"),
        (status.get("requested") == "required", f"requested is {status.get('requested')!r}")) if not condition]
    return (1 if problems else 0), [f"FAIL {p}" for p in problems] or ["PASS kernels compiled, SPEARHEAD_JIT=required"]


def parse_memory_log(path):
    """Lines ``<epoch> <phase> v2|v1 key=value ...`` or ``<epoch> <phase> unavailable``."""
    samples = []
    for line in Path(path).read_text(errors="replace").splitlines():
        parts = line.split()
        if len(parts) < 3:
            continue
        sample = {"epoch_s": float(parts[0]) if parts[0].replace(".", "", 1).isdigit() else None,
                  "phase": parts[1], "version": parts[2]}
        for item in parts[3:]:
            key, _, value = item.partition("=")
            sample[key] = int(value) if value.isdigit() else None
        samples.append(sample)
    return samples


def summarize_memory(samples):
    usable = [s for s in samples if s["version"] in ("v1", "v2") and s.get("current") is not None]
    if not usable:
        return None
    phases = {}
    for sample in usable:
        phase = phases.setdefault(sample["phase"], {"samples": 0, "max_current_mb": 0., "max_anon_mb": None})
        phase["samples"] += 1
        phase["max_current_mb"] = max(phase["max_current_mb"], round(sample["current"]/2**20, 1))
        if sample.get("anon") is not None:
            phase["max_anon_mb"] = max(phase["max_anon_mb"] or 0., round(sample["anon"]/2**20, 1))
        if sample.get("peak") is not None:
            phase["container_peak_mb_at_end"] = round(sample["peak"]/2**20, 1)
    first, last = usable[0], usable[-1]
    limit = last.get("max")
    events = {key: (None if first.get(key) is None or last.get(key) is None else last[key] - first[key])
              for key in ("oom", "oom_kill")}
    return {"cgroup": last["version"], "samples": len(usable), "phases": phases,
            "container_peak_mb": None if last.get("peak") is None else round(last["peak"]/2**20, 1),
            "limit_mb": None if limit is None or limit >= 1 << 62 else round(limit/2**20, 1), "oom_events": events}


def check_memory(path, output=None):
    if not Path(path).is_file():
        return 3, [f"UNVERIFIED memory: {path} is missing"]
    summary = summarize_memory(parse_memory_log(path))
    if output is not None:
        Path(output).write_text(json.dumps(summary, indent=2) + "\n")
    if summary is None:
        return 3, ["UNVERIFIED memory: the container exposes no cgroup memory counters"]
    lines = [f"  {name}: highest {phase['max_current_mb']} MB ({phase['max_anon_mb']} MB anonymous)"
             for name, phase in summary["phases"].items()]
    kills = summary["oom_events"].get("oom_kill")
    if kills is None:
        return 3, ["UNVERIFIED memory: no OOM kill counter"] + lines
    count = kills + (summary["oom_events"].get("oom") or 0)
    head = (f"{'FAIL' if count else 'PASS'} memory: peak {summary['container_peak_mb']} MB of "
            f"{summary['limit_mb']} MB, OOM events {summary['oom_events']}")
    return (1 if count else 0), [head] + lines


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    report = commands.add_parser("report")
    report.add_argument("path", type=Path)
    report.add_argument("--run-id", required=True)
    report.add_argument("--cache", choices=("warm", "cold"), required=True)
    report.add_argument("--scenario", action="append", required=True)
    report.add_argument("--tool-exit-status", type=int)
    for name in ("healthz", "jit"):
        commands.add_parser(name).add_argument("path", type=Path)
    memory = commands.add_parser("memory")
    memory.add_argument("path", type=Path)
    memory.add_argument("--json", type=Path)
    args = parser.parse_args(argv)
    if args.command == "report":
        unknown = [n for n in args.scenario if n not in pv.SCENARIOS and n not in pv.OPTIONAL_SCENARIOS]
        if unknown:
            parser.error(f"unknown scenarios: {', '.join(unknown)}")
        code, lines = check_report(args.path, run_id=args.run_id, cache=args.cache, scenarios=args.scenario,
                                   tool_exit_status=args.tool_exit_status)
    elif args.command == "healthz":
        code, lines = check_healthz(args.path)
    elif args.command == "jit":
        code, lines = check_jit(args.path)
    else:
        code, lines = check_memory(args.path, args.json)
    print("\n".join(lines))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
