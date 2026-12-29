"""Did firmware and flight dynamics stay in step? Judged apart from speed and from the flight's outcome.

The firmware (ArduPilot ``SIM_JSON``) sends one servo packet per frame and waits for one sensor answer. The
answer carries the simulation time and sets the firmware clock, so a slow host only slows both down. The two
ways to lose that:

- **Stale answers.** After about a second without an answer the firmware sends the same packet again. If that
  repeat is answered as well, the firmware takes the second answer for its next frame. From then on every
  answer is one frame old: a permanent, invisible delay in all control loops. ``backend.serve`` therefore
  never answers a repeat that its answer already covers. The firmware clock shows any such delay directly: in
  step, a MAVLink message stamped by the firmware arrives one frame after its stamp.
- **A late script.** The runner's stick commands travel over MAVLink, outside the frame exchange. If the runner
  is starved, the firmware flies on with old sticks, and after ``RC_OVERRIDE_TIME`` without any.

Verified needs both kinds of evidence over the whole released flight, from release to its end. Evidence from
before release never counts. A stretch without the firmware clock proves no fault, but leaves the flight not
assessed; a stretch without stick commands is itself a fault of the script.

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
# A stale answer never goes away by itself; a slow reader catches up. A delay this long is not a slow reader.
PERSISTENT_S = 3.
# Longest stretch without a usable clock window: one lost second is tolerated, two in a row are not.
CLOCK_GAP_S = 1.5
MAX_ITEMS = 40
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


def _extend(intervals, start, end, value, gap):
    """Append to a bounded interval list, joining neighbours; the list keeps its first and its latest items."""
    if intervals and start-intervals[-1][1] <= gap:
        intervals[-1][1], intervals[-1][2] = end, max(intervals[-1][2], value)
    elif len(intervals) < MAX_ITEMS:
        intervals.append([start, end, value])
    else:
        intervals[-1][1], intervals[-1][2] = end, max(intervals[-1][2], value)


class Coverage:
    """The stretches of simulated time with evidence: joined across pauses up to ``gap_s``, bounded in number."""

    def __init__(self, gap_s):
        self.gap_s, self.spans, self.full_at = gap_s, [], None

    def add(self, start, end, released_at=None):
        if self.full_at is not None:
            return
        if self.spans and start-self.spans[-1][1] <= self.gap_s+1e-9:
            self.spans[-1][1] = max(self.spans[-1][1], end)
            return
        if len(self.spans) >= MAX_ITEMS:
            # Of the preparation only the last stretch stays: a gap can reach across the release.
            earlier = self.spans if released_at is None else [span for span in self.spans if span[1] < released_at]
            self.spans = earlier[-1:]+self.spans[len(earlier):]
        if len(self.spans) >= MAX_ITEMS:
            self.full_at = start   # from here on nothing is followed, and nothing is claimed
        else:
            self.spans.append([start, end])

    def gaps(self, start, end):
        """(from, to) of every longer pause that reaches into start-end; one can begin before ``start``."""
        end = end if self.full_at is None else min(end, self.full_at)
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
        self.ahead = []                       # a new request before the previous answer was sent
        self.pauses = []                      # answers or requests later than the firmware's repeat time
        self.answer, self.request = Spread(), Spread()
        self._sent = None
        # Runner thread. Clock windows and commands of the released flight are counted apart.
        self.clock_messages = self.clock_windows = self.commands = 0
        self.delays = []                      # [start, end, largest delay in frames]
        self.largest_delay_s = None
        self.clock, self.sticks = Coverage(CLOCK_GAP_S), Coverage(LATE_COMMAND_S)
        self._window = self._minimum = self._first = self._latest = None
        self._messages = 0
        self._noticed = False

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
            if duration > 1. and len(self.pauses) < MAX_ITEMS:
                self.pauses.append((at, side, duration))
        self._sent = sent

    def request_ahead(self, at):
        _extend(self.ahead, at, at, 1, WINDOW_S)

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
        if released:
            self.clock_windows += 1
            self.largest_delay_s = self._minimum if self.largest_delay_s is None else max(self.largest_delay_s, self._minimum)
        self.clock.add(self._first, self._latest, self.released_at)
        frames = self.delay_frames(self._minimum)
        if frames:
            start, end = second*WINDOW_S, (second+1)*WINDOW_S
            if released:
                start = max(start, self.released_at)
            elif self.released_at is not None:
                end = min(end, self.released_at)
            _extend(self.delays, start, end, frames, WINDOW_S/2)

    def delay_frames(self, delay_s):
        """Whole frames beyond the one of a flight in step; a stamp cut to whole milliseconds adds under one more."""
        return max(0, math.floor(delay_s/self.frame_s+1e-3)-1)

    def command(self, at):
        """The runner sent stick commands at this simulation time."""
        self.commands += self.released_at is not None and at >= self.released_at
        self.sticks.add(at, at, self.released_at)

    def _stale(self, start, end):
        """A delay in the firmware, not in the reader: the firmware asked ahead, or the delay stays."""
        return any(b >= start-WINDOW_S and a <= end for a, b, _ in self.ahead) or end-start >= PERSISTENT_S-1e-6

    def notice(self, release_at, *, loop_rate_hz=None):
        """A short live warning the first time the released flight's timing is compromised, else ``None``."""
        if self._noticed or release_at is None:
            return None
        delayed = [d for d in self.delays if d[1] > release_at and self._stale(d[0], d[1])
                   and self._compromising(d[2]*self.frame_s, loop_rate_hz)]
        lost = [b-a for a, b in self.sticks.gaps(release_at, self.sticks.spans[-1][1])
                if b-a > RC_OVERRIDE_TIME_S] if self.sticks.spans else []
        if delayed:
            text = f"Simulation timing: the firmware works with sensor data {1000*delayed[-1][2]*self.frame_s:.0f} ms old."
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
        window = lambda items: [(a, b, value) for a, b, value in items if b > release_at and a < end_at]
        since = lambda a, b: (max(0., a-release_at), min(b, end_at)-release_at)
        controller = 1/(loop_rate_hz or DEFAULT_LOOP_RATE_HZ)
        findings = []
        for a, b, frames in window(self.delays):
            late, (start, end) = frames*self.frame_s, since(a, b)
            if not self._stale(a, b):
                if late > COMMAND_PERIOD_S:
                    findings.append({"level": WARNINGS, "kind": "late_script", "start_s": start, "end_s": end, "delay_s": late,
                                     "text": f"The test script read firmware data up to {1000*late:.0f} ms late from {start:.0f} to {end:.0f} s."})
                continue
            level = COMPROMISED if self._compromising(late, loop_rate_hz) else WARNINGS
            findings.append({"level": level, "kind": "sensor_delay", "start_s": start, "end_s": end, "frames": frames, "delay_s": late,
                             "text": f"The firmware worked with sensor data up to {1000*late:.0f} ms old from {start:.0f} to {end:.0f} s."})
        for a, b, _ in window(self.ahead):
            start, end = since(a, b)
            # The clock measures the delay; without a measurement over that time its size is unknown.
            if not any(f["kind"] == "sensor_delay" and f["start_s"]-WINDOW_S <= end and start <= f["end_s"]+WINDOW_S for f in findings):
                findings.append({"level": COMPROMISED, "kind": "out_of_step", "start_s": start, "end_s": end,
                                 "text": f"The firmware ran ahead of the flight dynamics near {start:.1f} s."})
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
        cut = [c.full_at for c in (self.clock, self.sticks) if c.full_at is not None and c.full_at < end_at]
        if cut:
            reasons.append(f"The evidence was interrupted too often to follow after {max(0., min(cut)-release_at):.0f} s.")
        # A fault that was seen stays, whatever else is missing. Missing evidence outweighs a warning.
        state = (COMPROMISED if any(f["level"] == COMPROMISED for f in findings) else NOT_ASSESSED if reasons else
                 WARNINGS if findings else VERIFIED)
        pauses = [{"at_s": at-release_at, "side": side, "wall_s": wall} for at, side, wall in self.pauses if release_at <= at < end_at]
        flight_s = end_at-release_at
        return {"state": state, "label": LABELS[state], "reason": " ".join(reasons) or None, "findings": findings,
                "evidence": {"frame_period_s": self.frame_s, "frames": self.frames, "released_frames": self.released_frames,
                             "controller_period_s": controller, "firmware_clock_windows": self.clock_windows,
                             "firmware_clock_messages": self.clock_messages, "stick_commands": self.commands,
                             "largest_clock_offset_s": self.largest_delay_s,
                             "coverage": {"flight_s": flight_s,
                                          "firmware_clock_missing_s": [[a-release_at, b-release_at] for a, b in unseen],
                                          "stick_commands_missing_s": [list(since(a, b)) for a, b in silent]},
                             "repeated_requests_covered": self.repeats_covered, "repeated_requests_answered": self.repeats_answered},
                "performance": {"pauses": pauses, "answer_time": self.answer.as_dict(release_at),
                                "request_time": self.request.as_dict(release_at)}}


def warn_integrity(output, time_s, text):
    """Leave a live warning for the page."""
    with (Path(output) / EVENTS).open("a") as stream:
        stream.write(json.dumps({"time_s": time_s, "text": text})+"\n")


def not_assessed(reason):
    return {"state": NOT_ASSESSED, "label": LABELS[NOT_ASSESSED], "reason": reason, "findings": []}


def qualification(report):
    """What a compromised assessment adds to an outcome, else ``None``. It never replaces the outcome."""
    record = recorded(report)
    if record["state"] != COMPROMISED:
        return None
    return "This flight's result is not reliable. "+" ".join(f["text"] for f in record["findings"] if f["level"] == COMPROMISED)


def timing_text(report):
    """One line with the state and, unless verified, why and when."""
    record = recorded(report)
    reasons = ([str(record["reason"])] if record.get("reason") else [])+[str(f.get("text")) for f in record.get("findings") or []][:3]
    return "Simulation timing: "+" ".join([record["label"].removeprefix("Timing ").capitalize()+".", *reasons])


def recorded(report):
    """The assessment in a report. Older reports carry none and are never called verified."""
    record = report.get("integrity") if isinstance(report, dict) else None
    if isinstance(record, dict) and record.get("state") in LABELS:
        if record["state"] == VERIFIED and "coverage" not in (record.get("evidence") or {}):
            return not_assessed("Recorded before the timing check covered the whole flight.")
        return record
    return not_assessed("Recorded before simulation timing was monitored.")
