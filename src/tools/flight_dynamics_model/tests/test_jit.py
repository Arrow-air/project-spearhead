"""Compiled kernels (Numba, when installed) must give the interpreter's results bit for bit.

The model runs the same kernel source in both modes (spearhead/_jit.py). These tests
compare the two forms of every kernel the physics uses, and the whole derivative in a
process with ``SPEARHEAD_JIT=0`` against this one. Without Numba both sides are
interpreted and the comparisons hold trivially; CI with Numba installed checks them.
"""

from dataclasses import replace
import json
import os
from pathlib import Path
import random
import subprocess
import sys

import numpy as np
import pytest

from spearhead import _jit
from spearhead._jit import python
from spearhead.aircraft import load_aircraft_config
from spearhead.deflections import load_deflection_database_cached

ROOT = Path(__file__).resolve().parents[1]
compiled = pytest.mark.skipif(not _jit.ENABLED, reason=f"kernels are interpreted ({_jit.REASON})")


def bits(values):
    return [float(v).hex() if isinstance(v, float) or type(v).__name__ == "float64" else v for v in values]


def interpreted_tables(tables):
    return tuple(t.tolist() if isinstance(t, np.ndarray) else
                 tuple(c.tolist() for c in t) if isinstance(t, tuple) else t for t in tables)


@compiled
def test_sparse_control_planes_compiled_equal_interpreted():
    from spearhead import _simplex
    params = load_aircraft_config("pt15")
    database = load_deflection_database_cached(params.deflection_database_path, params.aerodb_reference)
    floats, ints = database._packed[:2]
    py_floats, py_ints = floats.tolist(), ints.tolist()
    rng = random.Random(11)
    planes = sum(len(p) for p in database.planes.values())
    for _ in range(4000):
        plane = rng.randrange(planes)
        x0, x1 = rng.uniform(-8, 25), rng.uniform(-30, 30)
        assert bits(_simplex.interpolate(floats, ints, plane, x0, x1)) == bits(
            python(_simplex.interpolate)(py_floats, py_ints, plane, x0, x1))
        assert _simplex.contains(floats, ints, plane, x0, x1) == python(_simplex.contains)(py_floats, py_ints,
                                                                                            plane, x0, x1)
        extrapolate = rng.random() < .5
        try:
            expected = bits(python(_simplex.values_at)(py_floats, py_ints, plane, x0, x1, extrapolate))
        except ValueError as error:
            with pytest.raises(ValueError, match=str(error)):
                _simplex.values_at(floats, ints, plane, x0, x1, extrapolate)
        else:
            assert bits(_simplex.values_at(floats, ints, plane, x0, x1, extrapolate)) == expected


@compiled
def test_surface_increments_compiled_equal_interpreted():
    from spearhead.expanded_deflections import interaction_terms, surface_increments
    params = load_aircraft_config("pt15")
    database = load_deflection_database_cached(params.deflection_database_path, params.aerodb_reference)
    packed, py_packed = database._packed, interpreted_tables(database._packed)
    rng = random.Random(5)
    for _ in range(3000):
        angles = tuple(rng.choice((0., rng.uniform(-30, 30))) for _ in range(3))
        limits = tuple(rng.uniform(1, 45) for _ in range(3))
        args = (rng.uniform(-8, 25), angles, limits, rng.choice((10., 15., 25., rng.uniform(0, 40))),
                rng.random() < .5, rng.random() < .5)
        assert bits(surface_increments(*packed, *args)) == bits(python(surface_increments)(*py_packed, *args))
    for _, alpha, elevators, residuals in database._interaction_tables.values():
        py = interpreted_tables((alpha, elevators, residuals))
        for value in np.linspace(-10, 30, 401).tolist():
            assert bits(interaction_terms(value, alpha, elevators, residuals)) == bits(
                python(interaction_terms)(value, *py))


@compiled
def test_pusher_solve_compiled_equals_interpreted():
    from spearhead import pusher
    params = load_aircraft_config("pt15", aerodynamics="tail_update_2026_10_07")
    seen = []
    original = pusher._steady_rpm

    def both(data, maximum_rpm, xtol, rtol, maxiter):
        result = original(data, maximum_rpm, xtol, rtol, maxiter)
        py_data = data[:13] + interpreted_tables(data[13:])
        assert bits(result) == bits(python(original)(py_data, maximum_rpm, xtol, rtol, maxiter))
        seen.append(result)
        return result

    pusher._steady_rpm = both
    try:
        for throttle in np.linspace(0, 1, 21).tolist():
            for speed in np.linspace(-2, 40, 21).tolist():
                pusher.estimate_pusher(params.pusher_system, params.battery.voltage_v, throttle, speed, params.rho)
    finally:
        pusher._steady_rpm = original
    assert len(seen) > 300


DERIVATIVES = """
import json, sys
from dataclasses import replace
import numpy as np
from spearhead import _jit
from spearhead.aircraft import load_aircraft_config
from spearhead.controls import Control
from spearhead.dynamics import dynamics
from spearhead.propulsion import hover_trim_control
out = {"jit": _jit.ENABLED, "values": []}
for profile in ("pt15", "pt1_as_built"):
    params = load_aircraft_config(profile)
    trim = hover_trim_control(params)
    rng = np.random.default_rng(3)
    for _ in range(300):
        control = replace(trim, de=float(rng.uniform(-.5, .5)), da=float(rng.uniform(-.5, .5)),
                          dr=float(rng.uniform(-.5, .5)), throttle=float(rng.uniform(0, 1)),
                          lift_motor_throttles=tuple(rng.uniform(0, 1, 4).tolist()))
        x = np.r_[0., 0., -50., rng.uniform(-2, 30), rng.uniform(-4, 4), rng.uniform(-4, 8),
                  rng.uniform(-.6, .6, 2), rng.uniform(-3, 3), rng.uniform(-1, 1, 3)]
        wind = None if rng.uniform() < .5 else rng.uniform(-8, 8, 3)
        out["values"].append([float(v).hex() for v in dynamics(0., x, params, control, wind_ned=wind)])
json.dump(out, sys.stdout)
"""


def derivatives(interpreted):
    environment = dict(os.environ)
    if interpreted:
        environment["SPEARHEAD_JIT"] = "0"
    result = subprocess.run([sys.executable, "-c", DERIVATIVES], cwd=ROOT, env=environment, check=True,
                            capture_output=True, text=True)
    return json.loads(result.stdout)


def test_interpreted_fallback_gives_the_same_derivatives():
    interpreted, default = derivatives(True), derivatives(False)
    assert interpreted["jit"] is False and default["jit"] is _jit.ENABLED
    assert interpreted["values"] == default["values"]
