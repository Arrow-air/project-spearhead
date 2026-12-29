"""Load change from setting the tail panels to -2 deg instead of the database's +1.96 deg.

Source: aerodynamics note 0004 (assets/results.csv) and, for the current tail at 25 m/s and alpha 0,
Case008 of note 0003's control table. All cases: neutral surfaces, zero sideslip, body axes about the
CFD origin, about 30 N of actuator-disk thrust, run at 1.092 kg/m^3.

``PLANES`` holds the difference (-2 deg minus current) in Fx, Fz (N) and My (N m) per speed and alpha.
"matched" is the difference of two CFD cases. "interpolated" uses the linear dependence on incidence
between the 0 and -4 deg cases (22 m/s) or the +1.96 and -4 deg cases (17 and 28 m/s, no 0 deg case);
at 25 m/s, alpha 1 deg it is the mean of the -2 deg cases at 0 and 2 deg minus the current-tail case.
Checks against cases not used: the direct -2 deg case at 22 m/s, alpha 2 deg is missed by 0.8 N and
1.3 N m (0/-4 deg) or 0.6 N and 0.6 N m (+1.96/-4 deg), and the -2.96 deg case at alpha 0 by 1.0 N
and 0.4 N m. One -4 deg case moved 2.6 N m between 400 and 800 iterations, so +/-3 N m is a fair
error estimate for the moment.

Outside the listed alpha range of a speed plane, and outside 17-28 m/s, the nearest coefficient is held
and ``covered`` is False. This is a local correction: it says nothing about stall, sideslip, elevator
effectiveness at the new incidence or the thrust dependence of the tail flow.
"""

from dataclasses import dataclass
from functools import lru_cache

CFD_DENSITY = 1.092
DATASET = "tail_update_2026_10_07"  # the database these increments belong to
# speed (m/s): ((alpha deg, dFx N, dFz N, dMy N m, kind), ...)
PLANES = {
    17.: ((4., -.21724, 7.35419, 7.80083, "interpolated"),
          (6., -.20995, 5.60593, 7.54349, "interpolated")),
    22.: ((0., -.04371, 18.97309, 23.46772, "interpolated"),
          (2., -.00895, 18.08289, 21.54688, "matched"),
          (4., -.44574, 15.81848, 20.26687, "interpolated")),
    25.: ((0., -.01778, 29.39343, 34.71552, "matched"),
          (1., .40292, 28.64678, 33.05675, "interpolated")),
    28.: ((-1., -.11645, 35.10160, 41.56410, "interpolated"),
          (0., -.27504, 35.74712, 41.77795, "interpolated")),
}


@dataclass(frozen=True)
class TailIncrement:
    """Increments of (cfx, cfz, cmy) as a function of true airspeed and alpha."""

    planes: tuple   # ((speed, ((alpha, dcx, dcz, dcm), ...)), ...), both increasing
    kinds: tuple = ()   # per plane, the PLANES kind of each point

    def __post_init__(self):
        object.__setattr__(self, "_speeds", tuple(plane[0] for plane in self.planes))

    def at(self, speed_m_s, alpha_deg):
        """((dcx, dcz, dcm), covered). Runs in every integration stage, so it is written out."""
        speeds = self._speeds
        covered = speeds[0] <= speed_m_s <= speeds[-1]
        speed = min(max(speed_m_s, speeds[0]), speeds[-1])
        high = 0
        while speeds[high] < speed:
            high += 1
        (a0, a1, a2), inside_high = _in_plane(self.planes[high][1], alpha_deg)
        if speeds[high] == speed:
            return (a0, a1, a2), covered and inside_high
        low = high-1
        (b0, b1, b2), inside_low = _in_plane(self.planes[low][1], alpha_deg)
        fraction = (speed-speeds[low])/(speeds[high]-speeds[low])
        return ((b0+(a0-b0)*fraction, b1+(a1-b1)*fraction, b2+(a2-b2)*fraction), covered and inside_low and inside_high)

    def coverage(self, speed_m_s, alpha_deg):
        """How the value ``at`` returns was obtained: (kind, reasons).

        ``held`` is a boundary value used outside the CFD cases; the reasons name the bound. Inside,
        the kind is ``matched`` only if every contributing point is a difference of two CFD cases.
        """
        speeds = [plane[0] for plane in self.planes]
        reasons = ["speed below"] if speed_m_s < speeds[0] else ["speed above"] if speed_m_s > speeds[-1] else []
        speed = min(max(speed_m_s, speeds[0]), speeds[-1])
        high = next(i for i, value in enumerate(speeds) if value >= speed)
        contributing = []
        for i in {high} if speeds[high] == speed else {high-1, high}:
            alphas = [point[0] for point in self.planes[i][1]]
            if alpha_deg < alphas[0]:
                reasons.append("alpha below")
            elif alpha_deg > alphas[-1]:
                reasons.append("alpha above")
            else:
                j = next(k for k, value in enumerate(alphas) if value >= alpha_deg)
                contributing += [self.kinds[i][k] for k in ({j} if alphas[j] == alpha_deg else {j-1, j})]
        if reasons:
            return "held", tuple(dict.fromkeys(reasons))
        return ("matched" if set(contributing) == {"matched"} else "interpolated"), ()


def _in_plane(points, alpha):
    previous = points[0]
    if alpha <= previous[0]:
        return previous[1:], alpha == previous[0]
    for point in points:
        if alpha <= point[0]:
            a0, x0, y0, z0 = previous
            a1, x1, y1, z1 = point
            fraction = (alpha-a0)/(a1-a0)
            return (x0+(x1-x0)*fraction, y0+(y1-y0)*fraction, z0+(z1-z0)*fraction), True
        previous = point
    return points[-1][1:], False


@lru_cache(maxsize=4)
def minus_two_degrees(area, chord):
    """The increment table for a -2 deg tail, normalized at the CFD density and case speed."""
    planes = []
    for speed, rows in sorted(PLANES.items()):
        load = .5*CFD_DENSITY*speed**2*area
        planes.append((speed, tuple((alpha, fx/load, fz/load, my/(load*chord)) for alpha, fx, fz, my, _ in rows)))
    return TailIncrement(tuple(planes), tuple(tuple(row[4] for row in rows) for _, rows in sorted(PLANES.items())))
