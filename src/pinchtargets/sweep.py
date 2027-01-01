"""Sensitivity of the energy targets to dTmin.

For a fixed stream set the minimum hot utility Q_H,min(dTmin) is a
non-decreasing, piecewise-linear function of dTmin, and the cold utility
follows from the energy balance

    Q_C,min = Q_H,min + sum(Q_hot) - sum(Q_cold).

Below a "threshold" dTmin a problem may need only one utility, in which case
the targets stay constant until the threshold is passed.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

from .problem_table import problem_table
from .streams import Stream

__all__ = ["SweepResult", "dtmin_sweep"]


@dataclass(frozen=True)
class SweepResult:
    """Energy targets over a range of dTmin values.

    Attributes
    ----------
    dtmin:
        dTmin values [K].
    hot_utility, cold_utility:
        Minimum utilities at each dTmin [kW].
    heat_recovery:
        Maximum process-to-process heat recovery at each dTmin [kW].
    pinch_shifted:
        Highest shifted pinch temperature [deg C]; ``nan`` where the problem
        has no pinch (threshold problem).
    n_pinches:
        Number of pinch points at each dTmin.
    """

    dtmin: np.ndarray
    hot_utility: np.ndarray
    cold_utility: np.ndarray
    heat_recovery: np.ndarray
    pinch_shifted: np.ndarray
    n_pinches: np.ndarray

    @property
    def pinch_hot(self) -> np.ndarray:
        """Hot-stream pinch temperature T* + dTmin/2 [deg C]."""
        return self.pinch_shifted + 0.5 * self.dtmin

    @property
    def pinch_cold(self) -> np.ndarray:
        """Cold-stream pinch temperature T* - dTmin/2 [deg C]."""
        return self.pinch_shifted - 0.5 * self.dtmin

    def table(self) -> str:
        """The sweep as fixed-width text."""
        head = (
            f"{'dTmin':>7} {'Q_hot':>12} {'Q_cold':>12} {'recovery':>12} "
            f"{'pinch T*':>9} {'hot':>8} {'cold':>8}"
        )
        units = (
            f"{'[K]':>7} {'[kW]':>12} {'[kW]':>12} {'[kW]':>12} "
            f"{'[C]':>9} {'[C]':>8} {'[C]':>8}"
        )
        lines = [head, units, "-" * len(head)]
        for i in range(len(self.dtmin)):
            if np.isnan(self.pinch_shifted[i]):
                pinch = f"{'none':>9} {'-':>8} {'-':>8}"
            else:
                pinch = (
                    f"{self.pinch_shifted[i]:>9.2f} {self.pinch_hot[i]:>8.2f} "
                    f"{self.pinch_cold[i]:>8.2f}"
                )
            lines.append(
                f"{self.dtmin[i]:>7.2f} {self.hot_utility[i]:>12.3f} "
                f"{self.cold_utility[i]:>12.3f} {self.heat_recovery[i]:>12.3f} {pinch}"
            )
        return "\n".join(lines)


def dtmin_sweep(streams: Iterable[Stream], dtmin_values: Sequence[float]) -> SweepResult:
    """Run the problem table for several dTmin values.

    Parameters
    ----------
    streams:
        Process streams.  Streams with an individual ``dt_contribution`` keep
        it; only the global dTmin is varied.
    dtmin_values:
        dTmin values to evaluate [K], each >= 0.
    """
    streams = tuple(streams)
    values = np.atleast_1d(np.asarray(dtmin_values, dtype=float))
    if values.size == 0:
        raise ValueError("dtmin_values is empty")
    qh = np.empty(values.size)
    qc = np.empty(values.size)
    rec = np.empty(values.size)
    pinch = np.full(values.size, np.nan)
    count = np.zeros(values.size, dtype=int)
    for i, d in enumerate(values):
        res = problem_table(streams, float(d))
        qh[i] = res.hot_utility
        qc[i] = res.cold_utility
        rec[i] = res.heat_recovery
        count[i] = len(res.pinch_indices)
        if res.pinch_indices:
            pinch[i] = res.pinch_temps_shifted[0]
    return SweepResult(values, qh, qc, rec, pinch, count)
