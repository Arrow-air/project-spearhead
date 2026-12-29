"""Did firmware and flight dynamics stay in step? Judged apart from speed and from the flight's outcome.

The firmware (ArduPilot ``SIM_JSON``) sends one servo packet per frame and waits for one sensor answer. The
answer carries the simulation time and sets the firmware clock, so a slow host only slows both down. The two
ways to lose that:

- **Stale answers.** After about a second without an answer the firmware sends the same packet again. If that
  repeat is answered as well, the firmware takes the second answer for its next frame. From then on every
  answer is one frame old: a permanent, invisible delay in all control loops. ``backend.serve`` therefore
  never answers a repeat that its answer already covers. The firmware clock shows any such delay: in step, a
  MAVLink message stamped by the firmware is read one frame after its stamp, and every stale answer adds a frame.
- **A late script.** The runner's stick commands travel over MAVLink, outside the frame exchange. If the runner
  is starved, the firmware flies on with old sticks, and after ``RC_OVERRIDE_TIME`` without any.

Verified needs both kinds of evidence over the whole released flight, from release to its end. Evidence from
before release never counts. A stretch without the firmware clock proves no fault, but leaves the flight not
assessed; a stretch without stick commands is itself a fault of the script.

The clock offset alone does not name its cause. The reading time is taken when the runner gets to the message, so
a runner that waits for the processor reads late by a frame or more while the firmware is in step. The smallest
offset of a second removes occasional waiting only. A request ahead of its answer, seen by the other thread,
confirms late sensor data; without it a lasting offset is reported as an observation.

What decides the state is kept exactly: one entry per second with an offset, one per pause in the evidence. Their
number is bounded by the simulated time. Limits apply only to what a report lists, never to what is judged.

Real-time factor and pauses are reported as performance only: a synchronized flight at half speed is valid.
"""

from bisect import bisect_right
import json
import math
from pathlib import Path

import numpy as np

EVENTS = "integrity-events.jsonl"
VERIFIED, WARNINGS, COMPROMISED, NOT_ASSESSED = "verified", "timing_warnings", "timing_compromised", "not_assessed"
LABELS = {VERIFIED: "Verified", WARNINGS: "Timing warnings", COMPROMISED: "Timing compromised", NOT_ASSESSED: "Not assessed"}
# The firmware repeats a packet after more than 1000 ms of 100 ms receive timeouts (SIM_JSON.cpp).
FIRMWARE_REPEAT_S = 1.1
# ArduPilot's default RC_OVERRIDE_TIME: older stick commands are discarded.
RC_OVERRIDE_TIME_S = 3.
# ArduPlane's default SCHED_LOOP_RATE; a flight that sets its own records it.
DEFAULT_LOOP_RATE_HZ = 50
# The runner sends sticks every 0.05 s of simulated time.
COMMAND_PERIOD_S = .05
# Half of the shortest scripted pulse (0.5 s, roll doublet): a later command can change what was flown. The
# firmware holds the last sticks meanwhile. Flights on a loaded computer showed gaps up to 0.125 s.
LATE_COMMAND_S = .25
WINDOW_S = 1.
# Fewer messages than this cannot separate a delay from the time it takes to read them (about 90 arrive per second).
WINDOW_MESSAGES = 10
# A stale answer never goes away by itself, a slow reader usually catches up. An offset this long is reported.
PERSISTENT_S = 3.
# The telemetry streams come at 10 Hz: a window seen up to this close to its edge is seen to its edge.
EDGE_S = .25
# Longest stretch without a usable clock window: one lost second is tolerated, two in a row are not.
CLOCK_GAP_S = 1.5
# Entries that a report lists. Counts, extremes and the state always come from all of them.
MAX_LISTED = 40
EDGES_MS = (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)


class Spread:
    """Count, extremes and a coarse histogram of durations; constant size for any flight length."""

    def __init__(self):
        self.count, self.total, self.maximum, self.maximum_at = 0, 0., 0., None
        self.bins = [0]*(len(EDGES_MS)+1)

    def add(self, seconds, at):
        self.count += 1
        self.total += seconds
        self.bins[bisect_right(EDGES_MS, seconds*1000)] += 1
        if seconds > self.maximum:
            self.maximum, self.maximum_at = seconds, at

    def as_dict(self, origin):
        return {"count": self.count, "mean_ms": 1000*self.total/self.count if self.count else None,
                "max_ms": 1000*self.maximum, "max_at_s": None if self.maximum_at is None else self.maximum_at-origin,
                "edges_ms": list(EDGES_MS), "histogram": self.bins}


class Coverage:
    """The stretches of released time with evidence, joined across pauses up to ``gap_s``.

    At most one stretch per ``gap_s`` of simulated time. Of the preparation only the last one is kept: it says
    how old the evidence was at release.
    """

    def __init__(self, gap_s):
        self.gap_s, self.spans = gap_s, []

    def add(self, start, end, released):
        if not released:
            self.spans = [[start, end]]
        elif self.spans and start-self.spans[-1][1] <= self.gap_s+1e-9:
            self.spans[-1][1] = max(self.spans[-1][1], end)
        else:
            self.spans.append([start, end])

    def gaps(self, start, end):
        """(from, to) of every longer pause that reaches into start-end; one can begin before ``start``."""
        found, last = [], start
        for first, final in [*self.spans, [end, end]]:
            first = min(first, end)
            if first > start and first-last > self.gap_s+1e-9:
                found.append((last, first))
            last = final if final <= start else max(last, final)
        return found


class Monitor:
    """Counters of one flight. The backend thread and the runner thread each write only their own fields."""

    def __init__(self, rate_hz):
        self.frame_s = 1/rate_hz
        # Backend thread.
        self.frames = self.released_frames = 0
        self.released_at = self.last_at = None
        self.repeats_covered = self.repeats_answered = 0
        self.ahead = []                       # [start, end, count]: new requests before the previous answer was sent
        self.pauses, self.pause_count = [], 0   # answers or requests later than the firmware's repeat time
        self.answer, self.request = Spread(), Spread()
        self._sent = None
        # Runner thread. Clock windows and commands of the released flight are counted apart.
        self.clock_messages = self.clock_windows = self.commands = 0
        self.offsets = []                     # (start, end, frames, offset): released windows, one frame late or more
        self.held_windows = self.held_offsets = 0
        self.largest_delay_s = None
        self.clock, self.sticks = Coverage(CLOCK_GAP_S), Coverage(LATE_COMMAND_S)
        self._window = self._minimum = self._first = self._latest = None
        self._messages = 0
        self._noticed, self._judged = False, None

    # ---- backend thread
    def exchanged(self, received, sent, at, released):
        self.frames += 1
        self.released_frames += released
        self.last_at = at
        if released:
            if self.released_at is None:
                self.released_at = at
            self.answer.add(sent-received, at)
            if self._sent is not None:
                self.request.add(received-self._sent, at)
        for side, duration in (("flight dynamics", sent-received), ("firmware", 0. if self._sent is None else received-self._sent)):
            if duration > 1. and released:
                self.pause_count += 1
                if len(self.pauses) < MAX_LISTED:
                    self.pauses.append((at, side, duration))
        self._sent = sent

    def request_ahead(self, at, released=None):
        """The firmware asked for the next frame before this one was answered. Before release it is not kept."""
        if not (self.released_at is not None if released is None else released):
            return
        if self.ahead and at-self.ahead[-1][1] <= WINDOW_S:
            self.ahead[-1][1] = at
            self.ahead[-1][2] += 1
        else:
            self.ahead.append([at, at, 1])

    # ---- runner thread
    def telemetry(self, message, at):
        """Compare the firmware's own stamp with the simulation time at which the message arrived."""
        stamp = message.get("time_boot_ms")
        if not stamp:
            return
        released = self.released_at is not None and at >= self.released_at
        self.clock_messages += released
        # A window never mixes messages from before and after the release.
        delay, window = at-stamp/1000, (released, math.floor(at/WINDOW_S))
        if window != self._window:
            self._close_window()
            self._window, self._minimum, self._messages, self._first = window, delay, 0, at
        elif delay < self._minimum:
            self._minimum = delay
        self._messages += 1
        self._latest = at

    def _close_window(self):
        # The smallest delay of a second is free of the reading delay of single messages.
        if self._window is None or self._messages < WINDOW_MESSAGES:
            return
        released, second = self._window
        frames = self.delay_frames(self._minimum)
        self.clock.add(self._first, self._latest, released)
        if not released:
            self.held_windows += 1
            self.held_offsets += frames > 0
            return
        self.clock_windows += 1
        self.largest_delay_s = self._minimum if self.largest_delay_s is None else max(self.largest_delay_s, self._minimum)
        if frames:
            # The observed part of the second, not the whole of it: a flight starts and ends inside one.
            start = second*WINDOW_S if self._first-second*WINDOW_S <= EDGE_S else self._first
            end = (second+1)*WINDOW_S if (second+1)*WINDOW_S-self._latest <= EDGE_S else self._latest
            # ``released_at`` ends the first free frame; the flight begins with that frame.
            self.offsets.append((max(start, self.released_at-self.frame_s), end, frames, self._minimum))

    def delay_frames(self, delay_s):
        """Whole frames beyond the one of a flight in step; a stamp cut to whole milliseconds adds under one more."""
        return max(0, math.floor(delay_s/self.frame_s+1e-3)-1)

    def command(self, at):
        """The runner sent stick commands at this simulation time."""
        self.commands += self.released_at is not None and at >= self.released_at
        self.sticks.add(at, at, self.released_at is not None and at >= self.released_at)

    def _offset_intervals(self, end_at):
        """Uninterrupted runs of windows with an offset. Any window in step, or not seen, ends a run."""
        runs = []
        for start, end, frames, offset in self.offsets:
            if start >= end_at:
                break
            window = (start, min(end, end_at), frames, offset)
            if runs and start-runs[-1][-1][1] <= WINDOW_S/2:
                runs[-1].append(window)
            else:
                runs.append([window])
        return runs

    @staticmethod
    def _sustained(run):
        """The largest offset in frames that a run held for ``PERSISTENT_S``; a short peak inside it does not count."""
        for level in sorted({window[2] for window in run}, reverse=True):
            since = None
            for start, end, frames, _ in run:
                since = None if frames < level else start if since is None else since
                if since is not None and end-since >= PERSISTENT_S-1e-6:
                    return level
        return 0

    def _clock_findings(self, release_at, end_at, loop_rate_hz):
        """(runs, findings) from the firmware clock and the requests ahead. The live warning uses the same judgement."""
        runs, findings, explained = [], [], []
        since = lambda a, b: (max(0., a-release_at), min(b, end_at)-release_at)
        ahead = [(a, b) for a, b, _ in list(self.ahead) if a < end_at]
        for run in self._offset_intervals(end_at):
            first, final, peak = run[0][0], run[-1][1], max(window[2] for window in run)
            confirmed = any(b >= first-WINDOW_S and a <= final for a, b in ahead)
            sustained = self._sustained(run)
            runs.append({"start_s": first-release_at, "end_s": final-release_at, "windows": len(run), "frames": peak,
                         "sustained_frames": sustained, "persistent": final-first >= PERSISTENT_S-1e-6, "confirmed": confirmed})
            judged, (start, end) = peak if confirmed else sustained, since(first, final)
            late, top = 1000*judged*self.frame_s, 1000*peak*self.frame_s
            if not judged:
                if peak*self.frame_s > COMMAND_PERIOD_S:
                    findings.append({"level": WARNINGS, "kind": "late_script", "start_s": start, "end_s": end, "delay_s": peak*self.frame_s,
                                     "text": f"The test script read firmware data up to {top:.0f} ms late from {start:.0f} to {end:.0f} s."})
                continue
            explained.append((first, final))
            level = COMPROMISED if self._compromising(judged*self.frame_s, loop_rate_hz) else WARNINGS
            if confirmed:
                text = f"The firmware worked with sensor data up to {late:.0f} ms old from {start:.0f} to {end:.0f} s."
            else:
                text = (f"The firmware clock was observed {late:.0f} ms late" + (f", at most {top:.0f} ms," if peak > judged else "") +
                        f" from {start:.0f} to {end:.0f} s.")
            findings.append({"level": level, "kind": "clock_offset", "start_s": start, "end_s": end, "frames": judged,
                             "largest_frames": peak, "delay_s": judged*self.frame_s, "confirmed": confirmed, "text": text})
        for a, b in ahead:
            # The clock measures the delay; without a measurement over that time its size is unknown.
            if not any(first-WINDOW_S <= b and a <= final+WINDOW_S for first, final in explained):
                start, end = since(a, b)
                findings.append({"level": COMPROMISED, "kind": "out_of_step", "start_s": start, "end_s": end,
                                 "text": f"The firmware ran ahead of the flight dynamics near {start:.1f} s."})
        return runs, findings

    def notice(self, release_at, *, loop_rate_hz=None):
        """A short live warning the first time the released flight's timing is compromised, else ``None``."""
        seen = self.clock_windows, len(self.sticks.spans)
        if self._noticed or release_at is None or seen == self._judged or not self.sticks.spans:
            return None
        self._judged = seen
        faults = []
        if self.clock_windows:
            # Up to the last complete window, and only requests ahead whose surroundings the clock has covered.
            covered = self.clock.spans[-1][1]
            faults = [f for f in self._clock_findings(release_at, covered, loop_rate_hz)[1] if f["level"] == COMPROMISED
                      and (f["kind"] != "out_of_step" or f["start_s"]+release_at <= covered-2*WINDOW_S)]
        lost = [b-a for a, b in self.sticks.gaps(release_at, self.sticks.spans[-1][1]) if b-a > RC_OVERRIDE_TIME_S]
        if faults:
            text = f"Simulation timing: {faults[-1]['text']}"
        elif lost:
            text = f"Simulation timing: no stick command reached the firmware for {lost[-1]:.1f} s."
        else:
            return None
        self._noticed = True
        return text+" This flight's result will not be reliable."

    @staticmethod
    def _compromising(delay_s, loop_rate_hz):
        return delay_s > 1/(loop_rate_hz or DEFAULT_LOOP_RATE_HZ)+1e-9

    def assess(self, release_at, end_at=None, *, loop_rate_hz=None):
        """The assessment of the released flight, ``release_at`` to ``end_at`` (without one: to the last frame).

        Call it when the runner has stopped reading. What happened before release or after the end is no
        evidence either way.
        """
        if release_at is None or not self.released_frames:
            return not_assessed("The aircraft was never released.")
        self._close_window()
        self._window = None
        end_at = self.last_at if end_at is None else end_at
        since = lambda a, b: (max(0., a-release_at), min(b, end_at)-release_at)
        controller = 1/(loop_rate_hz or DEFAULT_LOOP_RATE_HZ)
        runs, findings = self._clock_findings(release_at, end_at, loop_rate_hz)
        silent = self.sticks.gaps(release_at, end_at)
        for a, b in silent:
            gap, (start, end) = b-a, since(a, b)
            lost, final = gap > RC_OVERRIDE_TIME_S, b >= end_at
            when = f"from {start:.1f} s to the end" if final else f"for {gap:.1f} s near {start:.1f} s"
            findings.append({"level": COMPROMISED if lost else WARNINGS, "kind": "late_commands", "start_s": start, "end_s": end, "gap_s": gap,
                             "text": f"The test script sent no stick command {when}" +
                                     (", longer than the firmware keeps the last one." if lost else ".")})
        # Clock coverage counts from release; a pause before it is no concern of the flight.
        unseen = [(max(a, release_at), b) for a, b in self.clock.gaps(release_at, end_at) if b-max(a, release_at) > CLOCK_GAP_S]
        reasons = []
        if not self.clock_windows:
            reasons.append("The firmware clock was not observed during the flight.")
        elif unseen:
            reasons.append("The firmware clock was not observed " + ", ".join(
                f"from {a-release_at:.0f} to {b-release_at:.0f} s" for a, b in unseen[:3])+(" and later." if len(unseen) > 3 else "."))
        if not self.commands and not silent:
            reasons.append("No stick command was recorded during the flight.")
        # A fault that was seen stays, whatever else is missing. Missing evidence outweighs a warning.
        state = (COMPROMISED if any(f["level"] == COMPROMISED for f in findings) else NOT_ASSESSED if reasons else
                 WARNINGS if findings else VERIFIED)
        # Only the lists are shortened here; the worst entries stay, in the order of time.
        count = {level: sum(f["level"] == level for f in findings) for level in (COMPROMISED, WARNINGS)}
        listed = sorted(findings, key=lambda f: (f["level"] != COMPROMISED, f["start_s"]))[:MAX_LISTED]
        shown = sorted(sorted(runs, key=lambda r: (-r["persistent"], -r["frames"], -r["windows"]))[:MAX_LISTED], key=lambda r: r["start_s"])
        offsets = {"windows": sum(r["windows"] for r in runs), "intervals": len(runs),
                   "persistent_intervals": sum(r["persistent"] for r in runs),
                   "longest_interval_s": max((r["end_s"]-r["start_s"] for r in runs), default=0.),
                   "largest_frames": max((r["frames"] for r in runs), default=0),
                   "listed": shown, "truncated": len(runs) > len(shown),
                   "before_release": {"windows": self.held_offsets, "of_windows": self.held_windows}}
        ahead = [a for a in self.ahead if a[0] < end_at]
        pauses = [{"at_s": at-release_at, "side": side, "wall_s": wall} for at, side, wall in self.pauses if release_at <= at < end_at]
        flight_s = end_at-release_at
        return {"state": state, "label": LABELS[state], "reason": " ".join(reasons) or None, "findings": listed,
                "finding_count": count, "findings_truncated": len(findings) > len(listed),
                "evidence": {"frame_period_s": self.frame_s, "frames": self.frames, "released_frames": self.released_frames,
                             "controller_period_s": controller, "firmware_clock_windows": self.clock_windows,
                             "firmware_clock_messages": self.clock_messages, "stick_commands": self.commands,
                             "largest_clock_offset_s": self.largest_delay_s, "clock_offsets": offsets,
                             "requests_ahead": {"count": sum(a[2] for a in ahead), "intervals": len(ahead)},
                             "coverage": {"flight_s": flight_s,
                                          "firmware_clock_missing_s": [[a-release_at, b-release_at] for a, b in unseen[:MAX_LISTED]],
                                          "stick_commands_missing_s": [list(since(a, b)) for a, b in silent[:MAX_LISTED]],
                                          "stick_command_gaps": len(silent), "firmware_clock_gaps": len(unseen)},
                             "repeated_requests_covered": self.repeats_covered, "repeated_requests_answered": self.repeats_answered},
                "performance": {"pauses": pauses, "pause_count": self.pause_count, "answer_time": self.answer.as_dict(release_at),
                                "request_time": self.request.as_dict(release_at)}}


def warn_integrity(output, time_s, text):
    """Leave a live warning for the page."""
    with (Path(output) / EVENTS).open("a") as stream:
        stream.write(json.dumps({"time_s": time_s, "text": text})+"\n")


def not_assessed(reason):
    return {"state": NOT_ASSESSED, "label": LABELS[NOT_ASSESSED], "reason": reason, "findings": []}


UNEXPLAINED = "Late reading by the script and late sensor data look the same here."


def _texts(record, *levels):
    """The first three findings of these levels, how many more there are, and what a clock offset leaves open."""
    findings = [f for f in record.get("findings") or [] if f.get("level") in levels]
    texts = [str(f.get("text")) for f in findings]
    count = record.get("finding_count")
    more = (sum(count.get(level, 0) for level in levels) if isinstance(count, dict) else len(texts))-3
    unexplained = any(f.get("kind") == "clock_offset" and not f.get("confirmed", True) for f in findings)
    return texts[:3]+([f"And {more} more."] if more > 0 else [])+([UNEXPLAINED] if unexplained else [])


def qualification(report):
    """What a compromised assessment adds to an outcome, else ``None``. It never replaces the outcome."""
    record = recorded(report)
    if record["state"] != COMPROMISED:
        return None
    return "This flight's result is not reliable. "+" ".join(_texts(record, COMPROMISED))


def timing_text(report):
    """One line with the state and, unless verified, why and when."""
    record = recorded(report)
    reasons = ([str(record["reason"])] if record.get("reason") else [])+_texts(record, COMPROMISED, WARNINGS)
    return "Simulation timing: "+" ".join([record["label"].removeprefix("Timing ").capitalize()+".", *reasons])


def recorded(report):
    """The assessment in a report. Older reports carry none and are never called verified."""
    record = report.get("integrity") if isinstance(report, dict) else None
    if isinstance(record, dict) and record.get("state") in LABELS:
        if record["state"] == VERIFIED and "coverage" not in (record.get("evidence") or {}):
            return not_assessed("Recorded before the timing check covered the whole flight.")
        return record
    return not_assessed("Recorded before simulation timing was monitored.")
