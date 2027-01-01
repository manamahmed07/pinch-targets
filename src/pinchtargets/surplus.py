"""Surplus heat below the pinch and heat-engine targeting.

Background
----------
Below the pinch a process is a net heat source: after maximum
process-to-process heat recovery it must reject Q_C,min to cold utility.
A heat engine that takes this heat, converts part of it to work W and
rejects the rest to ambient is "appropriately placed" (Townsend and
Linnhoff, 1983): the hot utility is unchanged and the cold utility falls by
W, so the work is produced from heat that would be rejected anyway.  An
engine that takes heat from above the pinch and rejects it below the pinch
(across the pinch) gives no such benefit.

What is truly surplus, and at what temperature
----------------------------------------------
Let R(T*) be the grand composite curve (GCC) below the pinch, R = 0 at the
pinch and R = Q_C,min at the lowest temperature.  Where R decreases with
falling temperature the process has a local deficit that is covered by
surplus from higher temperature (a "pocket").  Heat removed from the process
at shifted temperatures above T* can therefore be at most

    E(T*) = min_{T' <= T*} R(T')                                    [kW]

since removing more would leave a negative heat flow somewhere below.
E(T*) is the pocket-free GCC: it is non-decreasing with falling temperature,
E(T*_pinch) = 0 and E(T*_bottom) = Q_C,min.  It is the heat-rejection profile
that delivers every kW at the highest temperature allowed by the cascade.

Source temperature
------------------
Shifted temperature T* corresponds to a real hot-stream temperature
T_src = T* + dTmin/2 (for a global dTmin).  An engine working fluid that
receives the heat must be colder by some ``engine_dt`` >= 0.

Exergy and power
----------------
For heat dQ released linearly in temperature between T_h and T_l (kelvin,
engine side) the exergy relative to ambient T0 is

    dEx = dQ * (1 - T0 * ln(T_h / T_l) / (T_h - T_l))              [kW]

which is the work of a reversible engine following the temperature glide
and rejecting at T0.  The power estimate is

    W = eta_II * Ex

with a user-supplied second-law (exergetic) efficiency eta_II.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .problem_table import PinchTargets

__all__ = [
    "DEFAULT_SECOND_LAW_EFFICIENCY",
    "SurplusSegment",
    "SurplusHeat",
    "surplus_envelope",
    "surplus_heat",
]

#: Illustrative assumption only.  Real second-law efficiencies of low-grade
#: heat-to-power plant depend on cycle, working fluid, scale and source
#: temperature; replace this with a value justified for your case.
DEFAULT_SECOND_LAW_EFFICIENCY = 0.5

_KELVIN_OFFSET = 273.15


@dataclass(frozen=True)
class SurplusSegment:
    """Heat available over one source-temperature range.

    Attributes
    ----------
    t_source_high, t_source_low:
        Real hot-side (process) temperatures bounding the segment, in the
        unit of the stream data.
    heat:
        Heat released between the two temperatures [kW].
    exergy:
        Exergy of that heat relative to T0, evaluated at the engine-side
        temperature (source minus ``engine_dt``) [kW].  Zero if not usable.
    usable:
        False if the segment lies below the cut-off temperature (ambient
        plus ``engine_dt``, or ``min_source_temp`` if higher).
    """

    t_source_high: float
    t_source_low: float
    heat: float
    exergy: float
    usable: bool

    @property
    def carnot_factor(self) -> float:
        """Exergy per unit heat, exergy / heat [-]."""
        return self.exergy / self.heat if self.heat > 0.0 else 0.0


@dataclass(frozen=True)
class SurplusHeat:
    """Surplus-heat profile below the pinch and heat-engine target.

    Attributes
    ----------
    targets:
        The pinch targets the profile was derived from.
    t0:
        Ambient (dead-state) temperature, in the unit of the stream data.
    eta_second_law:
        Second-law efficiency applied to the exergy [-].
    eta_is_default:
        True if ``eta_second_law`` is the built-in illustrative default
        rather than a value supplied by the user.
    engine_dt:
        Temperature difference between process source and engine working
        fluid [K].
    min_source_temp:
        Lowest source temperature considered usable, or ``None``.
    source_shift:
        Shift from shifted to real hot-side temperature [K].
    temp_unit:
        ``"C"`` or ``"K"``.
    shifted_temps, cumulative_heat:
        Pocket-free GCC below the pinch: shifted temperature, descending,
        and the cumulative heat E(T*) available above it [kW].
    segments:
        The profile as segments with non-zero heat, highest temperature
        first.
    total_heat:
        Total surplus heat [kW]; equals the minimum cold utility.
    usable_heat:
        Heat in the usable segments [kW].
    exergy:
        Exergy of the usable heat [kW].
    power:
        ``eta_second_law * exergy`` [kW].
    """

    targets: PinchTargets
    t0: float
    eta_second_law: float
    eta_is_default: bool
    engine_dt: float
    min_source_temp: float | None
    source_shift: float
    temp_unit: str
    shifted_temps: np.ndarray
    cumulative_heat: np.ndarray
    segments: tuple[SurplusSegment, ...]
    total_heat: float
    usable_heat: float
    exergy: float
    power: float

    @property
    def source_temps(self) -> np.ndarray:
        """Real hot-side temperatures of the profile, ``shifted_temps + source_shift``."""
        return self.shifted_temps + self.source_shift

    @property
    def unusable_heat(self) -> float:
        """Surplus heat below the cut-off temperature [kW]."""
        return self.total_heat - self.usable_heat

    @property
    def thermal_efficiency(self) -> float:
        """First-law efficiency of the engine target, power / usable_heat [-]."""
        return self.power / self.usable_heat if self.usable_heat > 0.0 else 0.0

    @property
    def carnot_factor(self) -> float:
        """Exergy per unit usable heat (efficiency of a reversible engine) [-]."""
        return self.exergy / self.usable_heat if self.usable_heat > 0.0 else 0.0

    @property
    def mean_source_temp(self) -> float:
        """Thermodynamic mean temperature of the usable heat, engine side.

        T_m = T0 / (1 - Ex / Q), in the unit of the stream data; ``nan`` if
        there is no usable heat.
        """
        if self.usable_heat <= 0.0:
            return float("nan")
        offset = _KELVIN_OFFSET if self.temp_unit == "C" else 0.0
        t0_k = self.t0 + offset
        return t0_k / (1.0 - self.carnot_factor) - offset

    @property
    def cold_utility_with_engine(self) -> float:
        """Cold utility left for the process plus engine [kW].

        The engine rejects (usable_heat - power) to ambient, so the total
        heat rejection falls from Q_C,min to Q_C,min - power.
        """
        return self.total_heat - self.power

    def to_dict(self) -> dict:
        """Plain-Python summary suitable for JSON output."""
        return {
            "t0": self.t0,
            "temp_unit": self.temp_unit,
            "eta_second_law": self.eta_second_law,
            "eta_second_law_is_illustrative_default": self.eta_is_default,
            "engine_dt_K": self.engine_dt,
            "min_source_temp": self.min_source_temp,
            "total_surplus_heat_kW": self.total_heat,
            "usable_heat_kW": self.usable_heat,
            "exergy_kW": self.exergy,
            "power_kW": self.power,
            "thermal_efficiency": self.thermal_efficiency,
            "cold_utility_with_engine_kW": self.cold_utility_with_engine,
            "segments": [
                {
                    "t_source_high": s.t_source_high,
                    "t_source_low": s.t_source_low,
                    "heat_kW": s.heat,
                    "exergy_kW": s.exergy,
                    "usable": s.usable,
                }
                for s in self.segments
            ],
        }

    def table(self) -> str:
        """The surplus-heat profile as fixed-width text."""
        u = self.temp_unit
        head = (
            f"{'T src high':>10} {'T src low':>10} {'heat':>12} {'cum. heat':>12} "
            f"{'exergy':>12} {'Ex/Q':>7}  usable"
        )
        units = (
            f"{'[' + u + ']':>10} {'[' + u + ']':>10} {'[kW]':>12} {'[kW]':>12} "
            f"{'[kW]':>12} {'[-]':>7}"
        )
        lines = [head, units, "-" * len(head)]
        cum = 0.0
        for s in self.segments:
            cum += s.heat
            lines.append(
                f"{s.t_source_high:>10.2f} {s.t_source_low:>10.2f} {s.heat:>12.3f} "
                f"{cum:>12.3f} {s.exergy:>12.3f} {s.carnot_factor:>7.3f}  "
                f"{'yes' if s.usable else 'no'}"
            )
        if not self.segments:
            lines.append("(no surplus heat below the pinch)")
        return "\n".join(lines)

    def summary(self) -> str:
        """Multi-line text summary of the heat-engine target."""
        u = self.temp_unit
        lines = [
            f"Ambient temperature T0     : {self.t0:g} {u}",
            f"Engine-side dT             : {self.engine_dt:g} K",
        ]
        if self.min_source_temp is not None:
            lines.append(f"Minimum source temperature : {self.min_source_temp:g} {u}")
        lines += [
            f"Surplus heat below pinch   : {self.total_heat:.3f} kW",
            f"  of which usable          : {self.usable_heat:.3f} kW",
            f"Exergy of usable heat      : {self.exergy:.3f} kW",
            f"Second-law efficiency      : {self.eta_second_law:g}"
            + (" (illustrative default, not machine data)" if self.eta_is_default else ""),
            f"Power target               : {self.power:.3f} kW",
            f"First-law efficiency       : {100.0 * self.thermal_efficiency:.2f} %",
            f"Cold utility with engine   : {self.cold_utility_with_engine:.3f} kW",
        ]
        return "\n".join(lines)


def surplus_envelope(targets: PinchTargets) -> tuple[np.ndarray, np.ndarray]:
    """Pocket-free grand composite curve below the pinch.

    Returns
    -------
    (T_shifted, E):
        Shifted temperatures, descending from the (lowest) pinch to the
        bottom of the cascade [deg C], and E(T*) = min_{T' <= T*} R(T') [kW],
        the largest heat that can be withdrawn from the process above T*
        without creating a negative heat flow.  ``E[0] = 0`` and
        ``E[-1] = Q_C,min``.  Points where a pocket closes are inserted, so
        the arrays describe E exactly (piecewise linear).

    Notes
    -----
    For a threshold problem that needs only cold utility the whole
    temperature range is "below the pinch".  If no cold utility is needed
    the result is a single point with zero heat.
    """
    temps = np.asarray(targets.shifted_temps, dtype=float)
    casc = np.asarray(targets.cascade, dtype=float)
    start = int(np.flatnonzero(casc == 0.0)[-1]) if np.any(casc == 0.0) else 0
    T = temps[start:]
    R = casc[start:]

    m = float(R[-1])
    pts: list[tuple[float, float]] = [(float(T[-1]), m)]
    for k in range(len(T) - 2, -1, -1):
        # segment from T[k+1] (lower) up to T[k]; m = min of R at and below T[k+1]
        if R[k] < m:
            frac = (m - R[k + 1]) / (R[k] - R[k + 1])
            if frac > 1e-12:
                pts.append((float(T[k + 1] + frac * (T[k] - T[k + 1])), m))
            m = float(R[k])
        pts.append((float(T[k]), m))
    pts.reverse()
    t_arr = np.asarray([p[0] for p in pts])
    e_arr = np.asarray([p[1] for p in pts])
    return t_arr, e_arr


def _exergy_of_glide(q: float, t_high_k: float, t_low_k: float, t0_k: float) -> float:
    """Exergy [kW] of heat q [kW] released linearly between two temperatures [K].

    Ex = q * (1 - T0 * ln(Th/Tl) / (Th - Tl)); the isothermal limit
    q * (1 - T0/T) is used when Th and Tl coincide.
    """
    if t_high_k - t_low_k < 1e-9:
        return q * (1.0 - t0_k / t_high_k)
    return q * (1.0 - t0_k * math.log(t_high_k / t_low_k) / (t_high_k - t_low_k))


def surplus_heat(
    targets: PinchTargets,
    t0: float | None = None,
    eta_second_law: float | None = None,
    engine_dt: float = 0.0,
    min_source_temp: float | None = None,
    source_shift: float | None = None,
    temp_unit: str = "C",
) -> SurplusHeat:
    """Surplus-heat profile below the pinch and the power a heat engine could produce.

    Parameters
    ----------
    targets:
        Result of :func:`pinchtargets.problem_table`.
    t0:
        Ambient (dead-state) temperature in the unit of the stream data.
        Default 25 deg C (298.15 K).
    eta_second_law:
        Second-law efficiency, W = eta_II * exergy, 0..1.  If omitted,
        :data:`DEFAULT_SECOND_LAW_EFFICIENCY` (0.5) is used; that value is
        an illustrative assumption, not a property of any particular
        machine, and the result is flagged accordingly.
    engine_dt:
        Temperature difference between the process heat source and the
        engine working fluid [K], >= 0.  With 0 (default) the exergy is that
        of the heat at the process temperature, an upper bound.  Setting it
        to ``targets.dtmin`` keeps the same minimum approach in the engine's
        heat exchangers as in the process network.
    min_source_temp:
        Optional lowest source temperature a heat engine is allowed to use
        (e.g. a practical limit of the chosen cycle).  Heat below it is
        reported but not counted as usable.
    source_shift:
        Shift from shifted to real hot-side temperature [K]; default
        ``targets.dtmin / 2``.  Give it explicitly if the streams below the
        pinch carry individual dT contributions.
    temp_unit:
        ``"C"`` (default) or ``"K"``: unit of the stream temperatures, of
        ``t0`` and of ``min_source_temp``.

    Returns
    -------
    SurplusHeat
    """
    if temp_unit not in ("C", "K"):
        raise ValueError("temp_unit must be 'C' or 'K'")
    offset = _KELVIN_OFFSET if temp_unit == "C" else 0.0
    if t0 is None:
        t0 = 25.0 if temp_unit == "C" else 298.15
    t0 = float(t0)
    t0_k = t0 + offset
    if not math.isfinite(t0_k) or t0_k <= 0.0:
        raise ValueError(f"ambient temperature must be above absolute zero, got {t0} {temp_unit}")
    eta_is_default = eta_second_law is None
    if eta_second_law is None:
        eta_second_law = DEFAULT_SECOND_LAW_EFFICIENCY
    if not 0.0 <= eta_second_law <= 1.0:
        raise ValueError(f"eta_second_law must lie in [0, 1], got {eta_second_law}")
    if not math.isfinite(engine_dt) or engine_dt < 0.0:
        raise ValueError(f"engine_dt must be >= 0, got {engine_dt}")
    shift = 0.5 * targets.dtmin if source_shift is None else float(source_shift)

    t_shift, cum = surplus_envelope(targets)
    t_src = t_shift + shift
    total = float(cum[-1])

    # Source temperature below which heat cannot drive an engine.
    t_cut = t0 + engine_dt
    if min_source_temp is not None:
        t_cut = max(t_cut, float(min_source_temp))

    tol = targets.tol
    segments: list[SurplusSegment] = []

    def add(t_hi: float, t_lo: float, q: float) -> None:
        if q <= tol:
            return
        usable = t_lo >= t_cut
        ex = 0.0
        if usable:
            ex = _exergy_of_glide(
                q, t_hi - engine_dt + offset, t_lo - engine_dt + offset, t0_k
            )
        segments.append(SurplusSegment(t_hi, t_lo, q, ex, usable))

    for j in range(len(t_src) - 1):
        t_hi, t_lo = float(t_src[j]), float(t_src[j + 1])
        q = float(cum[j + 1] - cum[j])
        if t_lo < t_cut < t_hi:
            q_above = q * (t_hi - t_cut) / (t_hi - t_lo)
            add(t_hi, t_cut, q_above)
            add(t_cut, t_lo, q - q_above)
        else:
            add(t_hi, t_lo, q)

    usable_heat = float(sum(s.heat for s in segments if s.usable))
    exergy = float(sum(s.exergy for s in segments if s.usable))
    return SurplusHeat(
        targets=targets,
        t0=t0,
        eta_second_law=float(eta_second_law),
        eta_is_default=eta_is_default,
        engine_dt=float(engine_dt),
        min_source_temp=None if min_source_temp is None else float(min_source_temp),
        source_shift=shift,
        temp_unit=temp_unit,
        shifted_temps=t_shift,
        cumulative_heat=cum,
        segments=tuple(segments),
        total_heat=total,
        usable_heat=usable_heat,
        exergy=exergy,
        power=float(eta_second_law) * exergy,
    )
