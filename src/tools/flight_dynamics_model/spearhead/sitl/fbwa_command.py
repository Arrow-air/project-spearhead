"""Sticks that make ArduPlane's FBWA hold a trimmed flight, and the script's move to them after a transition.

A solved trim is a pitch attitude and a share of the pusher channel. FBWA takes neither directly
(ArduPlane 4.7, ``mode_fbwa.cpp``, ``Attitude.cpp``, ``reverse_thrust.cpp``):

- **Throttle.** ``output_pilot_throttle`` uses the stick over its whole travel, without the dead zone:
  output = (RC3 - MIN)/(MAX - MIN), as a float. The pusher servo spans that output, and the profile's
  output limit is in the servo endpoints.
- **Pitch.** Demand = stick * PTCH_LIM_MAX (nose up) or PTCH_LIM_MIN (nose down) + PTCH_TRIM_DEG, plus
  KFF_THR2PTCH * throttle, which these flights set to 0.

The command is open loop. It is computed before the flight from the trim solver and does not see height,
speed or an injected failure, so whatever drift remains is the aircraft's and the firmware's.
"""

import numpy as np

# The post-transition command moves over the same time as the throttle ramp of the transition itself.
CRUISE_RAMP_S = 5.
CRUISE_TAS_M_S = 24.
FIXED_THROTTLE, TRIM_CRUISE = "fixed_throttle", "trim_cruise"
POST_TRANSITION = (FIXED_THROTTLE, TRIM_CRUISE)
# Stick ranges ArduPlane uses when an overlay does not set them (sitl_configs/plane_4_7.parm).
STICK = {"MIN": 1000., "MAX": 2000., "TRIM": 1500.}


def _stick(parameters, channel):
    values = {key: float(parameters.get(f"RC{channel}_{key}", default)) for key, default in STICK.items()}
    if parameters.get(f"RC{channel}_REVERSED", 0):
        raise ValueError(f"RC{channel} is reversed; the FBWA command assumes a normal stick")
    return values["MIN"], values["MAX"], values["TRIM"]


def throttle_pwm(parameters, share):
    """RC3 for a share (0-1) of the pusher channel in FBWA."""
    if not 0 <= share <= 1:
        raise ValueError("The forward trim needs more than the pusher channel gives")
    minimum, maximum, _ = _stick(parameters, 3)
    return minimum+(maximum-minimum)*share


def pitch_pwm(parameters, pitch_deg):
    """RC2 for a pitch attitude in FBWA."""
    if parameters.get("KFF_THR2PTCH", 0):
        raise ValueError("KFF_THR2PTCH adds pitch with throttle; the FBWA command assumes 0")
    demand = pitch_deg-float(parameters["PTCH_TRIM_DEG"])
    limit = float(parameters["PTCH_LIM_MAX_DEG"] if demand >= 0 else -parameters["PTCH_LIM_MIN_DEG"])
    if abs(demand) > limit:
        raise ValueError("The trim pitch is outside the FBWA pitch limits")
    minimum, maximum, centre = _stick(parameters, 2)
    return centre+(demand/limit)*(maximum-centre if demand >= 0 else centre-minimum)


def cruise_target(parameters, state, control, equivalent_airspeed_m_s):
    """Stick targets (us) for a forward trim, checked against the firmware's own limits."""
    minimum = float(parameters["AIRSPEED_MIN"])
    if equivalent_airspeed_m_s <= minimum:
        raise ValueError(f"The cruise trim is {equivalent_airspeed_m_s:.1f} m/s equivalent airspeed, at or below AIRSPEED_MIN ({minimum:g} m/s)")
    pitch = float(np.degrees(state[7]))
    return {"rc2_us": round(pitch_pwm(parameters, pitch)), "rc3_us": round(throttle_pwm(parameters, control.throttle)),
            "pitch_deg": pitch, "throttle": float(control.throttle), "elevator_deg": float(np.degrees(control.de))}


class PostTransition:
    """Moves the sticks from the transition command to the cruise target once the transition is really over.

    Begins when the firmware has reported the end of its transition, confirms FBWA and has its lift motors at
    armed idle: all present observations. A transition that timed out reports no end and never starts it. If
    the firmware takes up its transition again, or leaves FBWA, the script returns to the transition command.
    """

    def __init__(self, target, ramp_s=CRUISE_RAMP_S):
        self.target, self.ramp_s = target, ramp_s
        self.done = False
        self.started_at = self.start = None
        self.finished = False

    def firmware_message(self, text):
        """Follow the firmware's own transition messages; True when a cruise command was withdrawn."""
        if text == "Transition done":
            self.done = True
        elif text.startswith(("Transition started", "Transition airspeed wait", "Transition failed")):
            return self.withdraw()
        return False

    def withdraw(self):
        active, self.done, self.started_at, self.finished = self.started_at is not None, False, None, False
        return active

    def sticks(self, elapsed, transition_rc3, in_fbwa, lift_idle):
        """(RC2, RC3, event) for this moment; the transition command is returned untouched until the start."""
        event = None
        if self.started_at is None:
            if not (self.done and in_fbwa and lift_idle):
                return 1500, transition_rc3, None
            self.started_at, self.start, event = elapsed, (1500, transition_rc3), "cruise_command_started"
        fraction = min(1., max(0., (elapsed-self.started_at)/self.ramp_s))
        rc2, rc3 = (round(a+(b-a)*fraction) for a, b in zip(self.start, (self.target["rc2_us"], self.target["rc3_us"])))
        if fraction == 1. and not self.finished:
            self.finished, event = True, "cruise_command_reached"
        return rc2, rc3, event
