"""Stream data model and file loaders.

A process stream is described by a supply temperature, a target temperature
and a constant heat-capacity flowrate

    CP = m_dot * c_p            [kW/K]

so that its duty is

    Q = CP * |T_supply - T_target|      [kW]

A stream that must be cooled (T_supply > T_target) is a *hot* stream; a stream
that must be heated (T_supply < T_target) is a *cold* stream.

Temperatures are in degrees Celsius throughout the package.  The problem table
itself only uses temperature differences, so kelvin input also works there,
but the exergy calculation in :mod:`pinchtargets.surplus` needs to know the
unit (it has a ``temp_unit`` argument).
"""

from __future__ import annotations

import csv
import json
import math
import numbers
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

__all__ = [
    "Stream",
    "load_streams",
    "load_streams_csv",
    "load_streams_json",
    "streams_from_records",
]


@dataclass(frozen=True)
class Stream:
    """A process stream with constant heat-capacity flowrate.

    Parameters
    ----------
    name:
        Label used in tables.
    supply_temp:
        Temperature at which the stream is available [deg C].
    target_temp:
        Temperature the stream must reach [deg C].
    cp:
        Heat-capacity flowrate CP = m_dot * c_p [kW/K], strictly positive.
    dt_contribution:
        Optional individual contribution of this stream to the minimum
        temperature difference [K].  A hot stream with contribution ``a`` and
        a cold stream with contribution ``b`` may approach each other to
        ``a + b``.  ``None`` (default) means "use half of the global dTmin".

    Notes
    -----
    A stream whose CP varies strongly with temperature (or that changes
    phase) should be entered as several consecutive ``Stream`` segments, each
    with its own constant CP.  Isothermal streams (pure latent heat at one
    temperature) are not supported directly; give them a small temperature
    change, e.g. 1 K, and use :meth:`from_duty`.
    """

    name: str
    supply_temp: float
    target_temp: float
    cp: float
    dt_contribution: float | None = None

    def __post_init__(self) -> None:
        for label, value in (
            ("supply_temp", self.supply_temp),
            ("target_temp", self.target_temp),
            ("cp", self.cp),
        ):
            if isinstance(value, (bool, str)) or not isinstance(value, numbers.Real):
                raise TypeError(f"stream {self.name!r}: {label} must be a number")
            if not math.isfinite(value):
                raise ValueError(f"stream {self.name!r}: {label} must be finite")
            object.__setattr__(self, label, float(value))
        if self.supply_temp == self.target_temp:
            raise ValueError(
                f"stream {self.name!r}: supply and target temperatures are equal. "
                "Isothermal streams are not supported; give the stream a small "
                "temperature change (e.g. 1 K) and specify its duty."
            )
        if self.cp <= 0.0:
            raise ValueError(f"stream {self.name!r}: cp must be positive, got {self.cp}")
        if self.dt_contribution is not None:
            if not math.isfinite(self.dt_contribution) or self.dt_contribution < 0.0:
                raise ValueError(
                    f"stream {self.name!r}: dt_contribution must be >= 0, "
                    f"got {self.dt_contribution}"
                )
            object.__setattr__(self, "dt_contribution", float(self.dt_contribution))

    # ------------------------------------------------------------------
    @classmethod
    def from_duty(
        cls,
        name: str,
        supply_temp: float,
        target_temp: float,
        duty: float,
        dt_contribution: float | None = None,
    ) -> "Stream":
        """Create a stream from its duty instead of its CP.

        CP = duty / |T_supply - T_target|, with ``duty`` in kW (positive).
        """
        if supply_temp == target_temp:
            raise ValueError(
                f"stream {name!r}: supply and target temperatures are equal; "
                "cannot derive CP from a duty."
            )
        if not math.isfinite(duty) or duty <= 0.0:
            raise ValueError(f"stream {name!r}: duty must be positive, got {duty}")
        cp = duty / abs(supply_temp - target_temp)
        return cls(name, supply_temp, target_temp, cp, dt_contribution)

    # ------------------------------------------------------------------
    @property
    def is_hot(self) -> bool:
        """True if the stream must be cooled (T_supply > T_target)."""
        return self.supply_temp > self.target_temp

    @property
    def is_cold(self) -> bool:
        """True if the stream must be heated (T_supply < T_target)."""
        return self.supply_temp < self.target_temp

    @property
    def kind(self) -> str:
        """``"hot"`` or ``"cold"``."""
        return "hot" if self.is_hot else "cold"

    @property
    def duty(self) -> float:
        """Heat released (hot) or required (cold), Q = CP * |dT| [kW], positive."""
        return self.cp * abs(self.supply_temp - self.target_temp)

    @property
    def t_high(self) -> float:
        """Higher of the two end temperatures [deg C]."""
        return max(self.supply_temp, self.target_temp)

    @property
    def t_low(self) -> float:
        """Lower of the two end temperatures [deg C]."""
        return min(self.supply_temp, self.target_temp)

    def contribution(self, dtmin: float) -> float:
        """Temperature shift applied to this stream [K].

        ``dt_contribution`` if given, otherwise ``dtmin / 2``.
        """
        return self.dt_contribution if self.dt_contribution is not None else 0.5 * dtmin

    def shifted(self, dtmin: float) -> tuple[float, float]:
        """Shifted (low, high) temperatures [deg C].

        Hot streams are moved down and cold streams up by the stream's
        contribution, so that heat transfer at equal *shifted* temperature
        corresponds to the allowed real temperature difference:

            T* = T - dT_contribution    (hot)
            T* = T + dT_contribution    (cold)
        """
        c = self.contribution(dtmin)
        if self.is_hot:
            return self.t_low - c, self.t_high - c
        return self.t_low + c, self.t_high + c


# ----------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------
_ALIASES: dict[str, str] = {
    "name": "name",
    "stream": "name",
    "id": "name",
    "supply_temp": "supply_temp",
    "supply_temperature": "supply_temp",
    "t_supply": "supply_temp",
    "tsupply": "supply_temp",
    "ts": "supply_temp",
    "tin": "supply_temp",
    "t_in": "supply_temp",
    "target_temp": "target_temp",
    "target_temperature": "target_temp",
    "t_target": "target_temp",
    "ttarget": "target_temp",
    "tt": "target_temp",
    "tout": "target_temp",
    "t_out": "target_temp",
    "cp": "cp",
    "mcp": "cp",
    "heat_capacity_flowrate": "cp",
    "duty": "duty",
    "q": "duty",
    "heat_load": "duty",
    "dt_contribution": "dt_contribution",
    "dtmin_contribution": "dt_contribution",
    "dt_cont": "dt_contribution",
}


def _normalise_key(key: str) -> str:
    k = key.strip().lower()
    # drop unit suffixes such as "cp [kW/K]" or "supply_temp (C)"
    for opener in ("[", "("):
        if opener in k:
            k = k.split(opener, 1)[0].strip()
    k = k.replace(" ", "_").replace("-", "_")
    return _ALIASES.get(k, k)


def _to_float(value: Any, field: str, row_label: str) -> float | None:
    if value is None:
        return None
    if isinstance(value, str):
        value = value.strip()
        if value == "":
            return None
    try:
        return float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{row_label}: cannot read {field}={value!r} as a number") from exc


def streams_from_records(records: Iterable[Mapping[str, Any]]) -> list[Stream]:
    """Build streams from dict-like records.

    Recognised keys (case-insensitive, a few aliases accepted): ``name``,
    ``supply_temp`` (``Ts``), ``target_temp`` (``Tt``), ``cp``, ``duty`` and
    ``dt_contribution``.  Each record needs ``cp`` or ``duty``; if both are
    given they must agree to within 0.1 %.
    """
    streams: list[Stream] = []
    for i, raw in enumerate(records, start=1):
        rec = {_normalise_key(str(k)): v for k, v in raw.items() if k is not None}
        name = str(rec.get("name") or f"S{i}").strip()
        label = f"stream record {i} ({name})"
        ts = _to_float(rec.get("supply_temp"), "supply_temp", label)
        tt = _to_float(rec.get("target_temp"), "target_temp", label)
        if ts is None or tt is None:
            raise ValueError(f"{label}: supply_temp and target_temp are required")
        cp = _to_float(rec.get("cp"), "cp", label)
        duty = _to_float(rec.get("duty"), "duty", label)
        dtc = _to_float(rec.get("dt_contribution"), "dt_contribution", label)
        if cp is None and duty is None:
            raise ValueError(f"{label}: give either cp [kW/K] or duty [kW]")
        if cp is None:
            stream = Stream.from_duty(name, ts, tt, float(duty), dtc)  # type: ignore[arg-type]
        else:
            stream = Stream(name, ts, tt, cp, dtc)
            if duty is not None and abs(stream.duty - duty) > 1e-3 * max(abs(duty), 1e-12):
                raise ValueError(
                    f"{label}: cp and duty are inconsistent "
                    f"(cp*|dT| = {stream.duty:g} kW, duty = {duty:g} kW)"
                )
        streams.append(stream)
    if not streams:
        raise ValueError("no streams found")
    return streams


def load_streams_csv(path: str | Path) -> list[Stream]:
    """Load streams from a CSV file with a header row.

    Example::

        name,supply_temp,target_temp,cp
        H1,170,60,3.0
        C1,20,135,2.0

    Blank lines and lines starting with ``#`` are ignored.  See
    :func:`streams_from_records` for the accepted column names.
    """
    text = Path(path).read_text(encoding="utf-8-sig")
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    reader = csv.DictReader(lines, skipinitialspace=True)
    return streams_from_records(list(reader))


def load_streams_json(path: str | Path) -> list[Stream]:
    """Load streams from a JSON file.

    The file holds either a list of stream objects or an object with a
    ``"streams"`` list.  See :func:`streams_from_records` for the keys.
    """
    data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if isinstance(data, Mapping):
        if "streams" not in data:
            raise ValueError("JSON object must contain a 'streams' list")
        data = data["streams"]
    if not isinstance(data, Sequence) or isinstance(data, (str, bytes)):
        raise ValueError("JSON stream data must be a list of objects")
    return streams_from_records(data)


def load_streams(path: str | Path) -> list[Stream]:
    """Load streams from ``.csv`` or ``.json`` (chosen by file extension)."""
    suffix = Path(path).suffix.lower()
    if suffix == ".json":
        return load_streams_json(path)
    if suffix in (".csv", ".txt", ""):
        return load_streams_csv(path)
    raise ValueError(f"unsupported stream file type: {suffix!r} (use .csv or .json)")
