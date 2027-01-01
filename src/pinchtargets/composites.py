"""Composite curves and grand composite curve.

Composite curve
---------------
For the hot streams, sort their end temperatures T_0 < T_1 < ... < T_m.  The
enthalpy change of the hot composite in [T_{j-1}, T_j] is

    dH_j = (sum of CP of hot streams present) * (T_j - T_{j-1})     [kW]

and the curve is the cumulative sum H(T).  The hot composite starts at H = 0.
The cold composite is built the same way from the cold streams and starts at
H = Q_C,min, which places it so that the two curves overlap by the maximum
heat recovery and approach to dTmin at the pinch.

Grand composite curve
---------------------
The grand composite curve (GCC) is the feasible heat cascade R(T*) of the
problem table plotted against shifted temperature.  R(T*_top) = Q_H,min,
R(T*_bottom) = Q_C,min and R = 0 at the pinch.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

from .problem_table import PinchTargets, _T_MERGE

__all__ = [
    "CompositeCurves",
    "Approach",
    "composite_curves",
    "grand_composite_curve",
    "minimum_approach",
]


@dataclass(frozen=True)
class CompositeCurves:
    """Hot and cold composite curves as piecewise-linear arrays.

    Temperatures ascend; enthalpies are cumulative and non-decreasing.  A
    temperature range with no stream of that kind appears as two points with
    the same enthalpy (a vertical step on a T-H diagram).

    Attributes
    ----------
    hot_T, hot_H:
        Hot composite: temperature [deg C] and enthalpy [kW], H starts at 0.
    cold_T, cold_H:
        Cold composite: temperature [deg C] and enthalpy [kW], H starts at
        Q_C,min.
    shifted:
        True if temperatures are shifted temperatures T*.
    """

    hot_T: np.ndarray
    hot_H: np.ndarray
    cold_T: np.ndarray
    cold_H: np.ndarray
    shifted: bool


@dataclass(frozen=True)
class Approach:
    """Closest vertical approach between the composite curves.

    Attributes
    ----------
    delta_t:
        Minimum of T_hot(H) - T_cold(H) over the overlapping enthalpy range
        [K]; ``nan`` if the curves do not overlap.
    enthalpy:
        Enthalpy at which it occurs [kW].
    t_hot, t_cold:
        Curve temperatures there [deg C].
    """

    delta_t: float
    enthalpy: float
    t_hot: float
    t_cold: float


def _composite(segments: Sequence[tuple[float, float, float]]) -> tuple[np.ndarray, np.ndarray]:
    """Cumulative enthalpy curve for (t_low, t_high, cp) segments, H(T_min) = 0."""
    if not segments:
        return np.empty(0), np.empty(0)
    raw = sorted({t for lo, hi, _ in segments for t in (lo, hi)})
    temps: list[float] = []
    for t in raw:
        if not temps or t - temps[-1] > _T_MERGE:
            temps.append(t)
    enth = [0.0]
    for j in range(1, len(temps)):
        mid = 0.5 * (temps[j - 1] + temps[j])
        cp = sum(c for lo, hi, c in segments if lo < mid < hi)
        enth.append(enth[-1] + cp * (temps[j] - temps[j - 1]))
    return np.asarray(temps, dtype=float), np.asarray(enth, dtype=float)


def composite_curves(targets: PinchTargets, shifted: bool = False) -> CompositeCurves:
    """Hot and cold composite curves positioned at the energy targets.

    Parameters
    ----------
    targets:
        Result of :func:`pinchtargets.problem_table`.
    shifted:
        If True, return curves in shifted temperature T*; they then touch
        (zero vertical gap) at the pinch.  If False (default), return real
        stream temperatures; with a global dTmin the curves approach to
        exactly dTmin at the pinch.
    """
    hot: list[tuple[float, float, float]] = []
    cold: list[tuple[float, float, float]] = []
    for s in targets.streams:
        lo, hi = s.shifted(targets.dtmin) if shifted else (s.t_low, s.t_high)
        (hot if s.is_hot else cold).append((lo, hi, s.cp))
    hot_T, hot_H = _composite(hot)
    cold_T, cold_H = _composite(cold)
    if cold_H.size:
        cold_H = cold_H + targets.cold_utility
    return CompositeCurves(hot_T, hot_H, cold_T, cold_H, shifted)


def grand_composite_curve(targets: PinchTargets) -> tuple[np.ndarray, np.ndarray]:
    """Grand composite curve.

    Returns
    -------
    (T_shifted, R):
        Shifted temperatures, descending [deg C], and the net heat flow
        R(T*) [kW].  ``R[0]`` is the minimum hot utility, ``R[-1]`` the
        minimum cold utility, and R = 0 at each pinch.
    """
    return np.array(targets.shifted_temps), np.array(targets.cascade)


def _one_sided_T(h: float, H: np.ndarray, T: np.ndarray, side: str) -> float:
    """Temperature of a composite at enthalpy ``h``, as a one-sided limit.

    ``side="left"`` gives lim T(h - 0), ``side="right"`` gives lim T(h + 0).
    They differ only where the curve has a vertical step (repeated H).
    """
    if side == "left":
        # first index with H[i] >= h
        i = int(np.searchsorted(H, h, side="left"))
        i = min(max(i, 0), len(H) - 1)
        if H[i] == h or i == 0:
            return float(T[i])
        h0, h1 = H[i - 1], H[i]
        return float(T[i - 1] + (T[i] - T[i - 1]) * (h - h0) / (h1 - h0))
    # last index with H[i] <= h
    i = int(np.searchsorted(H, h, side="right")) - 1
    i = min(max(i, 0), len(H) - 1)
    if H[i] == h or i == len(H) - 1:
        return float(T[i])
    h0, h1 = H[i], H[i + 1]
    return float(T[i] + (T[i + 1] - T[i]) * (h - h0) / (h1 - h0))


def minimum_approach(curves: CompositeCurves) -> Approach:
    """Smallest vertical temperature gap between hot and cold composites.

    The gap g(H) = T_hot(H) - T_cold(H) is piecewise linear on the enthalpy
    range where both curves exist, so its minimum lies at a breakpoint of one
    of the curves.  Both one-sided limits are evaluated at every breakpoint
    so that vertical steps in the curves are handled correctly.

    For actual-temperature curves from a problem with a pinch and a global
    dTmin the result equals dTmin; for shifted curves it equals zero.  For a
    threshold problem the gap may exceed dTmin.
    """
    nan = float("nan")
    if curves.hot_H.size == 0 or curves.cold_H.size == 0:
        return Approach(nan, nan, nan, nan)
    span = max(curves.hot_H[-1], curves.cold_H[-1], 1.0)
    # Breakpoints of the two curves that coincide in exact arithmetic can
    # differ by round-off.  Snap them to common values so that coincident
    # vertical steps are compared on the same side.
    hot_H, cold_H = _snap(curves.hot_H, curves.cold_H, 1e-9 * span)
    h_lo = max(hot_H[0], cold_H[0])
    h_hi = min(hot_H[-1], cold_H[-1])
    if h_hi - h_lo <= 1e-9 * span:
        return Approach(nan, nan, nan, nan)

    knots = np.unique(
        np.concatenate(
            (
                [h_lo, h_hi],
                hot_H[(hot_H > h_lo) & (hot_H < h_hi)],
                cold_H[(cold_H > h_lo) & (cold_H < h_hi)],
            )
        )
    )
    best = Approach(float("inf"), nan, nan, nan)
    for h in knots:
        sides = []
        if h > h_lo:
            sides.append("left")
        if h < h_hi:
            sides.append("right")
        for side in sides:
            th = _one_sided_T(h, hot_H, curves.hot_T, side)
            tc = _one_sided_T(h, cold_H, curves.cold_T, side)
            if th - tc < best.delta_t:
                best = Approach(th - tc, float(h), th, tc)
    return best


def _snap(a: np.ndarray, b: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray]:
    """Replace values of ``a`` and ``b`` lying within ``tol`` of each other by
    a common representative (the smallest member of each cluster)."""
    merged = np.sort(np.concatenate((a, b)))
    reps = [merged[0]]
    for v in merged[1:]:
        if v - reps[-1] > tol:
            reps.append(v)
    reps_arr = np.asarray(reps)

    def snap(x: np.ndarray) -> np.ndarray:
        idx = np.searchsorted(reps_arr, x, side="right") - 1
        return reps_arr[np.clip(idx, 0, len(reps_arr) - 1)]

    return snap(a), snap(b)
