"""Problem Table Algorithm (Linnhoff and Flower, 1978).

Steps
-----
1. Shift temperatures so that heat may flow between any hot and cold stream
   found at the same shifted temperature T*:

       T* = T - dTmin/2   (hot streams)
       T* = T + dTmin/2   (cold streams)

   (a per-stream contribution replaces dTmin/2 when one is given).

2. Sort the distinct shifted temperatures in descending order,
   T*_0 > T*_1 > ... > T*_n.  In interval i (between T*_{i-1} and T*_i) the
   net heat surplus is

       dH_i = (sum CP_hot - sum CP_cold)_i * (T*_{i-1} - T*_i)      [kW]

   where the sums run over the streams present in the interval.
   dH_i > 0 is a surplus, dH_i < 0 a deficit.

3. Cascade the surpluses downwards starting from zero external heat:

       R'_0 = 0,    R'_k = sum_{i<=k} dH_i

   A negative R'_k would mean heat flowing from low to high temperature.

4. The minimum hot utility makes every heat flow non-negative:

       Q_H,min = -min_k R'_k  (>= 0),   R_k = R'_k + Q_H,min
       Q_C,min = R_n

   A pinch is an interior temperature where R_k = 0.

The overall energy balance Q_C,min - Q_H,min = sum(Q_hot) - sum(Q_cold)
follows directly from R_n = Q_H,min + sum_i dH_i.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np

from .streams import Stream

__all__ = ["Interval", "PinchTargets", "problem_table"]

# Shifted temperatures closer than this [K] are treated as one temperature.
_T_MERGE = 1e-9


@dataclass(frozen=True)
class Interval:
    """One shifted-temperature interval of the problem table.

    Attributes
    ----------
    t_upper, t_lower:
        Shifted temperatures bounding the interval [deg C].
    cp_hot, cp_cold:
        Sum of CP of the hot / cold streams present [kW/K].
    surplus:
        Net heat surplus (cp_hot - cp_cold) * (t_upper - t_lower) [kW];
        negative for a deficit.
    streams:
        Names of the streams present in the interval.
    """

    t_upper: float
    t_lower: float
    cp_hot: float
    cp_cold: float
    surplus: float
    streams: tuple[str, ...]

    @property
    def delta_t(self) -> float:
        """Interval width t_upper - t_lower [K]."""
        return self.t_upper - self.t_lower

    @property
    def net_cp(self) -> float:
        """sum CP_hot - sum CP_cold [kW/K]."""
        return self.cp_hot - self.cp_cold


@dataclass(frozen=True)
class PinchTargets:
    """Result of the problem table algorithm.

    Attributes
    ----------
    streams:
        The input streams.
    dtmin:
        Global minimum temperature difference [K].
    shifted_temps:
        Shifted interval boundary temperatures, descending [deg C],
        length n + 1.
    intervals:
        The n temperature intervals, top to bottom.
    infeasible_cascade:
        Heat flows R'_k with zero hot utility [kW], length n + 1.
    cascade:
        Feasible heat flows R_k = R'_k + Q_H,min [kW], length n + 1.  This is
        the grand composite curve evaluated at ``shifted_temps``.
    hot_utility, cold_utility:
        Minimum hot and cold utility targets [kW].
    pinch_indices:
        Indices into ``shifted_temps`` of the pinch points (interior points
        with zero heat flow).  Empty for a threshold problem.
    tol:
        Absolute heat-flow tolerance used to decide "zero" [kW].
    """

    streams: tuple[Stream, ...]
    dtmin: float
    shifted_temps: np.ndarray
    intervals: tuple[Interval, ...]
    infeasible_cascade: np.ndarray
    cascade: np.ndarray
    hot_utility: float
    cold_utility: float
    pinch_indices: tuple[int, ...]
    tol: float

    # ------------------------------------------------------------------
    @property
    def hot_streams(self) -> tuple[Stream, ...]:
        return tuple(s for s in self.streams if s.is_hot)

    @property
    def cold_streams(self) -> tuple[Stream, ...]:
        return tuple(s for s in self.streams if s.is_cold)

    @property
    def total_hot_duty(self) -> float:
        """Sum of hot stream duties [kW]."""
        return float(sum(s.duty for s in self.hot_streams))

    @property
    def total_cold_duty(self) -> float:
        """Sum of cold stream duties [kW]."""
        return float(sum(s.duty for s in self.cold_streams))

    @property
    def heat_recovery(self) -> float:
        """Maximum process-to-process heat recovery [kW].

        Q_rec = sum(Q_hot) - Q_C,min = sum(Q_cold) - Q_H,min
        """
        return self.total_hot_duty - self.cold_utility

    @property
    def pinch_temps_shifted(self) -> tuple[float, ...]:
        """Shifted pinch temperature(s), descending [deg C]."""
        return tuple(float(self.shifted_temps[i]) for i in self.pinch_indices)

    @property
    def pinch_temp_shifted(self) -> float | None:
        """Highest shifted pinch temperature, or ``None`` if there is no pinch."""
        p = self.pinch_temps_shifted
        return p[0] if p else None

    @property
    def uniform_dt(self) -> bool:
        """True if no stream carries an individual dT contribution."""
        return all(s.dt_contribution is None for s in self.streams)

    @property
    def pinch_temps_hot(self) -> tuple[float, ...]:
        """Hot-stream pinch temperature(s), T* + dTmin/2 [deg C].

        Exact when all streams use the global dTmin (``uniform_dt``).  With
        individual contributions the real temperature at the pinch differs
        from stream to stream (T* + contribution).
        """
        return tuple(t + 0.5 * self.dtmin for t in self.pinch_temps_shifted)

    @property
    def pinch_temps_cold(self) -> tuple[float, ...]:
        """Cold-stream pinch temperature(s), T* - dTmin/2 [deg C]."""
        return tuple(t - 0.5 * self.dtmin for t in self.pinch_temps_shifted)

    @property
    def is_threshold(self) -> bool:
        """True if there is no pinch (only one utility, or none, is needed)."""
        return len(self.pinch_indices) == 0

    @property
    def utility_regime(self) -> str:
        """``"hot and cold"``, ``"hot only"``, ``"cold only"`` or ``"none"``."""
        hot = self.hot_utility > self.tol
        cold = self.cold_utility > self.tol
        if hot and cold:
            return "hot and cold"
        if hot:
            return "hot only"
        if cold:
            return "cold only"
        return "none"

    # ------------------------------------------------------------------
    def to_dict(self) -> dict:
        """Plain-Python summary suitable for JSON output."""
        return {
            "dtmin_K": self.dtmin,
            "hot_utility_kW": self.hot_utility,
            "cold_utility_kW": self.cold_utility,
            "heat_recovery_kW": self.heat_recovery,
            "total_hot_duty_kW": self.total_hot_duty,
            "total_cold_duty_kW": self.total_cold_duty,
            "utility_regime": self.utility_regime,
            "is_threshold": self.is_threshold,
            "pinch_shifted_C": list(self.pinch_temps_shifted),
            "pinch_hot_C": list(self.pinch_temps_hot),
            "pinch_cold_C": list(self.pinch_temps_cold),
            "shifted_temps_C": [float(t) for t in self.shifted_temps],
            "cascade_kW": [float(r) for r in self.cascade],
            "intervals": [
                {
                    "t_upper_C": iv.t_upper,
                    "t_lower_C": iv.t_lower,
                    "cp_hot_kW_per_K": iv.cp_hot,
                    "cp_cold_kW_per_K": iv.cp_cold,
                    "surplus_kW": iv.surplus,
                    "streams": list(iv.streams),
                }
                for iv in self.intervals
            ],
        }

    def summary(self) -> str:
        """Multi-line text summary of the targets."""
        lines = [
            f"dTmin                      : {self.dtmin:g} K",
            f"Minimum hot utility        : {self.hot_utility:.3f} kW",
            f"Minimum cold utility       : {self.cold_utility:.3f} kW",
            f"Maximum heat recovery      : {self.heat_recovery:.3f} kW",
            f"Total hot / cold duty      : {self.total_hot_duty:.3f} / "
            f"{self.total_cold_duty:.3f} kW",
        ]
        if self.is_threshold:
            lines.append(
                f"Pinch                      : none (threshold problem, "
                f"utility needed: {self.utility_regime})"
            )
        else:
            for ts, th, tc in zip(
                self.pinch_temps_shifted, self.pinch_temps_hot, self.pinch_temps_cold
            ):
                lines.append(
                    f"Pinch                      : shifted {ts:.2f} C "
                    f"(hot {th:.2f} C / cold {tc:.2f} C)"
                )
            if not self.uniform_dt:
                lines.append(
                    "  note: individual dT contributions are in use; hot/cold pinch "
                    "temperatures above assume dTmin/2 per stream."
                )
        return "\n".join(lines)

    def table(self) -> str:
        """The problem table as fixed-width text.

        Columns: interval bounds (shifted), width, sum of hot and cold CP,
        net surplus (+) or deficit (-), and the heat flow leaving the
        interval in the infeasible (zero hot utility) and feasible cascades.
        """
        head = (
            f"{'T* upper':>9} {'T* lower':>9} {'dT':>7} {'CP hot':>11} {'CP cold':>11} "
            f"{'surplus':>12} {'cascade0':>12} {'cascade':>12}  streams"
        )
        units = (
            f"{'[C]':>9} {'[C]':>9} {'[K]':>7} {'[kW/K]':>11} {'[kW/K]':>11} "
            f"{'[kW]':>12} {'[kW]':>12} {'[kW]':>12}"
        )
        rule = "-" * len(head)
        lines = [head, units, rule]
        lines.append(
            f"{'':>9} {self.shifted_temps[0]:>9.2f} {'':>7} {'':>11} {'':>11} {'':>12} "
            f"{self.infeasible_cascade[0]:>12.3f} {self.cascade[0]:>12.3f}  (top)"
        )
        for k, iv in enumerate(self.intervals, start=1):
            mark = "  <- pinch" if k in self.pinch_indices else ""
            lines.append(
                f"{iv.t_upper:>9.2f} {iv.t_lower:>9.2f} {iv.delta_t:>7.2f} "
                f"{iv.cp_hot:>11.3f} {iv.cp_cold:>11.3f} {iv.surplus:>+12.3f} "
                f"{self.infeasible_cascade[k]:>12.3f} {self.cascade[k]:>12.3f}  "
                f"{','.join(iv.streams)}{mark}"
            )
        return "\n".join(lines)


def _unique_descending(values: Iterable[float]) -> np.ndarray:
    """Sort descending and merge values closer than ``_T_MERGE``."""
    ordered = sorted(values, reverse=True)
    out: list[float] = []
    for v in ordered:
        if not out or out[-1] - v > _T_MERGE:
            out.append(v)
    return np.asarray(out, dtype=float)


def problem_table(streams: Iterable[Stream], dtmin: float = 10.0) -> PinchTargets:
    """Run the problem table algorithm.

    Parameters
    ----------
    streams:
        Process streams (any mix of hot and cold; one kind alone is allowed).
    dtmin:
        Global minimum temperature difference between hot and cold streams
        [K], >= 0.  Streams with their own ``dt_contribution`` ignore it.

    Returns
    -------
    PinchTargets
        Utility targets, heat cascade, intervals and pinch location(s).
    """
    streams = tuple(streams)
    if not streams:
        raise ValueError("at least one stream is required")
    for s in streams:
        if not isinstance(s, Stream):
            raise TypeError(f"expected Stream, got {type(s).__name__}")
    dtmin = float(dtmin)
    if not np.isfinite(dtmin) or dtmin < 0.0:
        raise ValueError(f"dtmin must be a finite number >= 0, got {dtmin}")

    bounds = [s.shifted(dtmin) for s in streams]  # (low, high) shifted
    temps = _unique_descending(t for pair in bounds for t in pair)
    n = len(temps) - 1

    intervals: list[Interval] = []
    surplus = np.zeros(n)
    for i in range(n):
        t_up, t_lo = float(temps[i]), float(temps[i + 1])
        mid = 0.5 * (t_up + t_lo)
        cp_hot = 0.0
        cp_cold = 0.0
        present: list[str] = []
        for s, (lo, hi) in zip(streams, bounds):
            if lo < mid < hi:
                present.append(s.name)
                if s.is_hot:
                    cp_hot += s.cp
                else:
                    cp_cold += s.cp
        surplus[i] = (cp_hot - cp_cold) * (t_up - t_lo)
        intervals.append(
            Interval(t_up, t_lo, cp_hot, cp_cold, float(surplus[i]), tuple(present))
        )

    infeasible = np.concatenate(([0.0], np.cumsum(surplus)))
    scale = max(1.0, sum(s.duty for s in streams))
    tol = 1e-9 * scale

    hot_utility = float(-infeasible.min())
    if hot_utility < tol:
        hot_utility = 0.0
    cascade = infeasible + hot_utility
    # remove round-off at the zero points
    cascade[np.abs(cascade) <= tol] = 0.0
    cold_utility = float(cascade[-1])

    pinch_indices = tuple(int(k) for k in range(1, n) if cascade[k] == 0.0)

    cascade.setflags(write=False)
    infeasible.setflags(write=False)
    temps.setflags(write=False)
    return PinchTargets(
        streams=streams,
        dtmin=dtmin,
        shifted_temps=temps,
        intervals=tuple(intervals),
        infeasible_cascade=infeasible,
        cascade=cascade,
        hot_utility=hot_utility,
        cold_utility=cold_utility,
        pinch_indices=pinch_indices,
        tol=tol,
    )
