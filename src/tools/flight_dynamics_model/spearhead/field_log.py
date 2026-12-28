"""Decode a flight's DataFlash log into time-aligned signals for offline model validation.

Reads messages with pymavlink (needed only by ``read_dataflash``) and reconstructs, on one uniform
grid, the states and inputs the FDM needs: attitude, NED velocity, body rates, specific force,
motor and surface outputs and ESC terminal voltages. Conventions: body axes x forward, y right,
z down; NED velocity; radians; metres per second squared. Times are the log's ``TimeUS`` in seconds.

Every signal keeps its source and native rate in ``SOURCES``. Nothing is extrapolated: a span with a
gap longer than the per-signal limit raises. IMU data are low-pass filtered with a zero-phase
Butterworth filter before resampling, so filtering adds no lag; the cut-off is an explicit input and
its effect must be reported with any result that uses derivatives.
"""

from dataclasses import dataclass

import numpy as np
from scipy.signal import butter, sosfiltfilt
from scipy.spatial.transform import Rotation

G = 9.80665
MESSAGES = ("ATT", "RCOU", "ESC", "IMU", "XKF1", "XKF2", "GPS", "BARO", "BAT", "CTUN", "QTUN", "DCM", "AETR")
_INSTANCED = {"ESC": "Instance", "IMU": "I", "XKF1": "C", "XKF2": "C", "GPS": "I", "BARO": "I", "BAT": "Inst"}
# signal -> (message, nominal rate Hz, longest gap accepted s)
SOURCES = {
    "attitude": ("ATT", 25., .15), "velocity_ned": ("XKF1 core 0", 25., .15),
    "rates and specific force": ("IMU 0 minus the EKF3 core 0 bias states", 300., .05),
    "pwm": ("RCOU", 25., .15), "esc_voltage": ("ESC 4..7", 3.5, 1.6),
}


@dataclass(frozen=True)
class FlightLog:
    """``tables[(message, instance)][field]`` as float arrays (instance 0 when a message has none),
    each with a ``t`` column in seconds, and the last recorded value of every parameter."""

    tables: dict
    parameters: dict

    def table(self, message, instance=0):
        try:
            return self.tables[message, instance]
        except KeyError:
            raise ValueError(f"The log has no {message} instance {instance}") from None

    def sample(self, message, fields, t, *, gap, instance=0, unwrap_deg=()):
        """Linear interpolation inside bracketed samples; refuses gaps, resets and extrapolation."""
        table = self.table(message, instance)
        source = table["t"]
        if len(source) < 2 or np.any(np.diff(source) <= 0):
            raise ValueError(f"{message} has missing or non-monotone timestamps")
        j = np.searchsorted(source, t)
        j = np.where((j == 0) & (np.asarray(t) == source[0]), 1, j)
        if np.any(j == 0) or np.any(j == len(source)) or np.any(source[j]-source[j-1] > gap):
            raise ValueError(f"{message} has a gap longer than {gap} s in the requested span")
        columns = []
        for name in fields:
            values = table[name]
            if name in unwrap_deg:
                values = np.unwrap(values, period=360.)
            columns.append(np.interp(t, source, values))
        return np.column_stack(columns)


def read_dataflash(path, messages=MESSAGES):
    """Decode ``messages`` and all parameters of one .BIN file with pymavlink."""
    from pymavlink import DFReader
    reader = DFReader.DFReader_binary(str(path), zero_time_base=False)
    wanted, rows, names, parameters = set(messages), {}, {}, {}
    while (message := reader.recv_msg()) is not None:
        kind = message.get_type()
        if kind == "PARM":
            parameters[message.Name] = float(message.Value)
        elif kind in wanted:
            data = message.to_dict()
            key = kind, int(data[_INSTANCED[kind]]) if kind in _INSTANCED else 0
            if key not in rows:
                names[key] = [name for name, value in data.items() if isinstance(value, (int, float))]
                rows[key] = []
            rows[key].append([data[name] for name in names[key]])
    tables = {}
    for key, values in rows.items():
        array = np.asarray(values, dtype=float)
        tables[key] = {name: array[:, i] for i, name in enumerate(names[key])}
        tables[key]["t"] = tables[key]["TimeUS"]/1e6
    return FlightLog(tables, parameters)


@dataclass(frozen=True)
class Reconstruction:
    """States and inputs on the uniform grid ``t`` (rows are samples)."""

    t: np.ndarray
    euler: np.ndarray               # roll, pitch, unwrapped yaw (rad)
    velocity_ned: np.ndarray        # m/s
    rates: np.ndarray               # p, q, r (rad/s)
    rate_derivative: np.ndarray     # rad/s^2
    specific_force: np.ndarray      # body, m/s^2, at the IMU
    pwm: np.ndarray                 # C1..C14 (us)
    esc_voltage: np.ndarray         # ESC instances 4..7 (V)
    height: np.ndarray              # -XKF1 PD (m)
    cutoff_hz: float

    def interpolate(self, name, times):
        """Linear interpolation of one signal at any times inside the span; never extrapolates."""
        times = np.asarray(times, dtype=float)
        if np.any(times < self.t[0]-1e-9) or np.any(times > self.t[-1]+1e-9):
            raise ValueError("The time lies outside the reconstructed span")
        values = getattr(self, name)
        if values.ndim == 1:
            return np.interp(times, self.t, values)
        return np.stack([np.interp(times, self.t, column) for column in values.T], axis=-1)

    def euler_at(self, time):
        """Attitude at any time by constant-rate rotation between the neighbouring samples.

        Interpolating the three Euler angles separately is not a rotation about a fixed axis and is
        wrong near steep pitch and across the yaw wrap. Yaw is returned next to the sample's yaw.
        """
        if not self.t[0]-1e-9 <= time <= self.t[-1]+1e-9:
            raise ValueError("The time lies outside the reconstructed span")
        i = min(max(int(np.searchsorted(self.t, time, side="right"))-1, 0), len(self.t)-2)
        fraction = min(max((time-self.t[i])/(self.t[i+1]-self.t[i]), 0.), 1.)
        if fraction in (0., 1.):
            return self.euler[i+int(fraction)].copy()
        first, second = Rotation.from_euler("ZYX", self.euler[[i, i+1]][:, ::-1])
        yaw, pitch, roll = (first*Rotation.from_rotvec(fraction*(first.inv()*second).as_rotvec())).as_euler("ZYX")
        return np.array([roll, pitch, yaw+2*np.pi*np.round((self.euler[i, 2]-yaw)/(2*np.pi))])


def lowpass(values, rate_hz, cutoff_hz):
    """Fourth-order (two-pass) zero-phase Butterworth low-pass along the first axis."""
    sos = butter(2, cutoff_hz, fs=rate_hz, output="sos")
    return sosfiltfilt(sos, values, axis=0)


def reconstruct(log, start, end, *, step=.02, cutoff_hz=3., remove_bias=True, imu=0, core=0):
    """Rebuild states and inputs over [start, end] seconds of log time."""
    if not (np.isfinite([start, end, step, cutoff_hz]).all() and end > start and step > 0 and cutoff_hz > 0):
        raise ValueError("Expected a finite, increasing window and positive step and cut-off")
    t = np.arange(start, end+step*1e-6, step)
    attitude = np.radians(log.sample("ATT", ("Roll", "Pitch", "Yaw"), t, gap=.15, unwrap_deg=("Yaw",)))
    kinematics = log.sample("XKF1", ("VN", "VE", "VD", "PD"), t, gap=.15, instance=core)
    table = log.table("IMU", imu)
    pad = 3/cutoff_hz
    mask = (table["t"] >= start-pad) & (table["t"] <= end+pad)
    stamps = table["t"][mask]
    if len(stamps) < 10 or np.diff(stamps).max() > .05 or stamps[0] > start or stamps[-1] < end:
        raise ValueError("IMU data are missing in the requested span")
    rate = 1/np.median(np.diff(stamps))
    uniform = np.arange(stamps[0], stamps[-1], 1/rate)
    raw = np.column_stack([np.interp(uniform, stamps, table[name][mask])
                           for name in ("GyrX", "GyrY", "GyrZ", "AccX", "AccY", "AccZ")])
    if remove_bias:
        gyro, accel = log.table("XKF1", core), log.table("XKF2", core)
        raw[:, :3] -= np.radians(np.column_stack([np.interp(uniform, gyro["t"], gyro[n]) for n in ("GX", "GY", "GZ")]))
        raw[:, 3:] -= np.column_stack([np.interp(uniform, accel["t"], accel[n]) for n in ("AX", "AY", "AZ")])
    smooth = lowpass(raw, rate, cutoff_hz)
    derivative = np.gradient(smooth[:, :3], uniform, axis=0)

    def on_grid(values):
        return np.column_stack([np.interp(t, uniform, column) for column in values.T])
    pwm = log.sample("RCOU", [f"C{i}" for i in range(1, 15)], t, gap=.15)
    volts = np.column_stack([log.sample("ESC", ("Volt",), t, gap=1.6, instance=i)[:, 0] for i in range(4, 8)])
    return Reconstruction(t, attitude, kinematics[:, :3], on_grid(smooth[:, :3]), on_grid(derivative),
                          on_grid(smooth[:, 3:]), pwm, volts, -kinematics[:, 3], float(cutoff_hz))


@dataclass(frozen=True)
class SurfaceCalibration:
    """Surface angles from recorded PWM, using the recorded trims and endpoints.

    Travel at full output is not measured: 30 deg (ailerons) and 15 deg (ruddervators) are the
    owner's believed limits. Directions are the ones Log 54 commands (after its SERVO9/10_REVERSED
    change); they are properties of the airframe, so they do not follow the REVERSED parameter of
    another log. FDM signs: +da rolls right, +de is trailing edge down (nose down), +dr yaws right.
    """

    aileron_travel_deg: float = 30.
    ruddervator_travel_deg: float = 15.

    def angles(self, pwm, parameters):
        """(de, da, dr) in radians for C1..C14 rows."""
        def normalized(channel, sign):
            low, trim, high = (parameters[f"SERVO{channel}_{name}"] for name in ("MIN", "TRIM", "MAX"))
            offset = pwm[:, channel-1]-trim
            value = np.where(offset >= 0, offset/(high-trim), offset/(trim-low))
            return sign*np.where(pwm[:, channel-1] == 0, 0., np.clip(value, -1, 1))
        aileron = (normalized(9, -1)+normalized(10, -1))/2
        # Functions 80 (right, not reversed) and 79 (left, reversed): elevator is their mean and
        # rudder half their difference, both positive for ArduPilot's nose-up / yaw-right demand.
        right, left = normalized(13, 1), normalized(14, -1)
        nose_up, yaw_right = (right+left)/2, (left-right)/2
        travel = np.radians(self.ruddervator_travel_deg)
        return np.column_stack((-nose_up*travel, aileron*np.radians(self.aileron_travel_deg), yaw_right*travel))
