"""The page's plain-JSON flight plots must equal the Plotly-built ones."""

import json
import math

import pytest

pytest.importorskip("plotly")

from spearhead.gui.sitl_page import sitl_figures  # noqa: E402
from spearhead.sitl.doublets import doublet_plan  # noqa: E402
from spearhead.sitl.hover_doublets import hover_doublet_plan  # noqa: E402


def rows(count, hold_until=5, pwm_low=1100):
    out = []
    for i in range(count):
        t = i/20
        state = [0, 0, -50-i/10, 20+math.sin(t), .5*math.cos(t), .3*math.sin(2*t), .05*math.sin(t), .02*math.cos(t),
                 .1+t/50, .01, .02*math.sin(3*t), .03]
        pwm = [1500+i % 7, 1480, 1300, 1510, 0 if t < 1 else pwm_low+i, 1600, 1650, 1700]
        control = {"de": .01*math.sin(t), "da": .02, "dr": None if i % 11 == 0 else -.01, "throttle": None if i % 13 == 0 else .4}
        out.append({"time_s": t, "hold": t < hold_until, "state": tuple(state), "pwm": tuple(pwm), "control": control})
    return out


def as_json(figures):
    return {name: (figure if isinstance(figure, dict) else figure.to_plotly_json()) for name, figure in figures.items()}


def same(snapshot):
    slow, fast = as_json(sitl_figures(snapshot)), sitl_figures(snapshot, fast=True)
    assert json.dumps(fast, sort_keys=True, default=list) == json.dumps(slow, sort_keys=True, default=list)


def test_fixed_wing_flight_with_trim_limits_and_release():
    same({"history": rows(400), "report": {"release_at_s": 5.0},
          "manifest": {"initial_state": [0]*12, "trim_control": {"de": .02}, "forward_trim": {"control": {"de": -.1}},
                       "control_model": {"assumed_travel_deg": {"elevator": 20, "aileron": 25, "rudder": 20}}}})


def test_flight_before_release_without_manifest():
    same({"history": rows(50, hold_until=99)})
    same({"history": []})


def test_hover_flight_with_lift_limits_and_out_of_range_samples():
    same({"history": rows(300, pwm_low=1000), "time_s": 15, "free_time_s": 10,
          "manifest": {"config": {"flight_regime": "hover"}, "trim_control": {"de": 0},
                       "parameter_overlay": {"Q_ENABLE": 1, "Q_M_PWM_MIN": 1100, "Q_M_PWM_MAX": 1940, "PTCH_TRIM_DEG": 0}}})


def test_doublet_plans():
    from dataclasses import asdict
    from tests.test_maneuvers import MAPPING, TRIM
    plan = doublet_plan("pitch_doublet", TRIM, MAPPING)
    same({"history": rows(200), "report": {"release_at_s": 2.0},
          "manifest": {"initial_state": [0]*12, "trim_control": asdict(TRIM), "doublet_plan": plan}})


def test_hover_doublet_with_pilot_readback():
    plan = hover_doublet_plan("pitch_doublet", {"Q_M_THST_HOVER": .474, "Q_A_ANGLE_MAX": 20})
    pilot = [{"time_s": i/10, "channels": (1500, 1500+i, 1500, 1500)} for i in range(100)]
    same({"history": rows(200), "pilot_inputs": pilot, "report": {"release_at_s": 2.0},
          "manifest": {"initial_state": [0]*12, "trim_control": {"de": 0, "da": 0, "dr": 0, "throttle": 0},
                       "doublet_plan": plan, "config": {"flight_regime": "hover"}}})


class FlyingManager:
    """A visitor's manager whose flight produces rows on demand (no firmware)."""

    def __init__(self, *, binary=None, python=None, root=None, port=0, mavlink_port=0):
        from pathlib import Path
        from tests.test_session_pool import FakeProcess
        self.FakeProcess = FakeProcess
        self.root = Path(root or "/tmp/flight-deck-test")
        self.port, self.mavlink_port, self.rc_in_port = port, mavlink_port, None
        self.process, self.error, self.observer, self.started = None, None, None, []
        self.rows, self.status = [], "READY"

    def start_configured(self, setup):
        self.process = self.FakeProcess()
        self.started.append(setup)
        self.rows, self.status = [], "FLYING"
        return self.directory

    @property
    def directory(self):
        return str(self.root / f"run-{len(self.started)}")

    def fly_to(self, t):
        while not self.rows or self.rows[-1]["time_s"] < t - 1e-9:
            self.rows.extend(rows(1))
            self.rows[-1] = {**self.rows[-1], "time_s": round(len(self.rows)/20, 3)}

    def end(self, status="PASSED", returncode=0):
        self.process.returncode, self.status = returncode, status

    def snapshot(self, *, include_history=True):
        active = self.process is not None and self.process.returncode is None
        history = list(self.rows) if include_history else list(self.rows[-600:])
        return {"active": active, "run_id": f"run-{len(self.started)}", "directory": self.directory,
                "status": self.status, "rows_seen": len(self.rows), "truth": self.rows[-1] if self.rows else None,
                "history": history, "notifications": [], "error": self.error}

    def stop(self):
        if self.process is not None and self.process.returncode is None:
            self.end("STOPPED", -2)

    def completed_runs(self):
        return {}


def _flying_pool(tmp_path, monkeypatch):
    from spearhead.gui import sitl_page
    from spearhead.gui.flight_setup import FlightSetup
    from spearhead.gui.session_pool import FlightPool, QueuedError
    builds = []
    real = sitl_page.sitl_figures
    monkeypatch.setattr(sitl_page, "sitl_figures", lambda view, fast=False: builds.append(view["directory"]) or real(view, fast=fast))
    pool = FlightPool(shared=False, root=tmp_path, max_flights=1, manager_factory=FlyingManager)
    from tests.test_session_pool import SETUP as setup
    pilot = pool.session("pilot")
    pilot.start_configured(setup)
    spectators = [pool.session(f"visitor-{i}") for i in range(2)]
    for visitor in spectators:
        with pytest.raises(QueuedError):
            visitor.start_configured(setup)
    return pool, pilot, spectators, builds


def show(page, pool, shown):
    """One page refresh: returns the plot key the page now shows."""
    from spearhead.gui.sitl_page import refreshed_figures
    fresh = refreshed_figures(page, pool.figure_cache, page.snapshot(include_history=False), shown)
    return shown if fresh is None else fresh[0]


def test_pilot_and_spectators_share_one_build_per_plot_version(tmp_path, monkeypatch):
    pool, pilot, spectators, builds = _flying_pool(tmp_path, monkeypatch)
    pages = [pilot, *spectators]
    assert all(page.snapshot()["spectating"] for page in spectators)  # watching the pilot's flight
    pilot.manager.fly_to(3.0)
    shown = [show(page, pool, None) for page in pages]
    assert len(set(shown)) == 1 and builds == [pilot.manager.directory]
    pilot.manager.fly_to(3.9)  # same 2 s plot step: nothing rebuilt or re-sent
    assert [show(page, pool, key) for page, key in zip(pages, shown)] == shown and len(builds) == 1
    pilot.manager.fly_to(4.2)
    shown = [show(page, pool, key) for page, key in zip(pages, shown)]
    assert len(set(shown)) == 1 and len(builds) == 2


def test_final_samples_are_plotted_when_a_flight_ends_between_plot_steps(tmp_path, monkeypatch):
    from spearhead.gui.sitl_page import refreshed_figures
    for status, code in [("PASSED", 0), ("STOPPED", -2), ("FAILED", 1)]:
        pool, pilot, spectators, builds = _flying_pool(tmp_path / status, monkeypatch)
        pilot.manager.fly_to(4.1)
        key = show(pilot, pool, None)
        pilot.manager.fly_to(5.3)  # still the same 2 s step ...
        assert show(pilot, pool, key) == key
        pilot.manager.end(status, code)  # ... and the run ends inside it
        final_key, figures = refreshed_figures(pilot, pool.figure_cache, pilot.snapshot(include_history=False), key)
        assert final_key[1:] == ("final", status, len(pilot.manager.rows))
        times = figures["Energy"]["data"][0]["x"]
        assert len(times) == len(pilot.manager.rows)  # every sample, including those after 4 s
        # Spectators stop watching a flight that has ended (the queue moves on).
        assert show(spectators[0], pool, key)[0] != final_key[0]


def test_plots_follow_a_new_recording_and_the_cache_stays_bounded(tmp_path, monkeypatch):
    pool, pilot, spectators, builds = _flying_pool(tmp_path, monkeypatch)
    pilot.manager.fly_to(2.0)
    key = show(pilot, pool, None)
    pilot.manager.end()
    pool.tick()
    pilot.manager.start_configured(None)  # the next run replaces the shown recording
    pilot.manager.fly_to(1.0)
    new_key = show(pilot, pool, key)
    assert new_key[0] != key[0]
    for step in range(20):
        pilot.manager.fly_to(2.0*step + 2.5)
        show(pilot, pool, None)
    assert len(pool.figure_cache._figures) <= pool.figure_cache.size


def test_plot_key_names_the_flight_and_its_version():
    from spearhead.gui.sitl_page import plot_key
    live = {"directory": "/d/run-1", "active": True, "truth": {"time_s": 5.9}}
    assert plot_key(live) == ("/d/run-1", "live", 2)
    assert plot_key({**live, "directory": "/d/run-2"}) != plot_key(live)
    done = {"directory": "/d/run-1", "active": False, "status": "STOPPED", "rows_seen": 120}
    assert plot_key(done) == ("/d/run-1", "final", "STOPPED", 120)


def page_interval(page, launching=False):
    """The refresh interval the page would pick for this visitor's current view."""
    from spearhead.gui.sitl_page import refresh_interval
    view = page.snapshot(include_history=False)
    spectating = bool(view.get("spectating"))
    return refresh_interval(own_active=view["active"] and not spectating, launching=launching,
                            spectating=spectating, queued=bool(view.get("queue_position")))


def test_refresh_intervals():
    from spearhead.gui.sitl_page import refresh_interval
    def rate(**state):
        return refresh_interval(**{"own_active": False, "launching": False, "spectating": False, "queued": False, **state})
    assert rate(own_active=True) == rate(launching=True) == .1
    assert rate(spectating=True, queued=True) == rate(queued=True) == rate(spectating=True) == .5
    assert rate() == 1.
    assert rate(launching=True, queued=True) == .1  # a click on Start shows its progress at once


def test_refresh_follows_queue_and_promotion(tmp_path, monkeypatch):
    pool, pilot, spectators, builds = _flying_pool(tmp_path, monkeypatch)
    pilot.manager.fly_to(1.0)
    waiting = spectators[0]
    assert page_interval(pilot) == .1 and page_interval(waiting) == .5          # pilot / watching while queued
    monkeypatch.setattr(pool, "spectated", lambda session: None)
    assert page_interval(waiting) == .5                                          # queued without a flight to watch
    monkeypatch.undo()
    pilot.manager.end()
    pool.tick()                                                                  # the queue promotes the first visitor
    assert waiting.active() and page_interval(waiting) == .1
    assert page_interval(pilot) == 1.                                            # finished flight
    waiting.manager.end()
    pool.tick()
    assert page_interval(waiting) == 1.
