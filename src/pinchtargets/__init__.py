"""pinch-targets: pinch analysis energy targets and surplus-heat targeting.

Typical use::

    from pinchtargets import Stream, problem_table, surplus_heat

    streams = [
        Stream("H1", 170, 60, 3.0),
        Stream("H2", 150, 30, 1.5),
        Stream("C1", 20, 135, 2.0),
        Stream("C2", 80, 140, 4.0),
    ]
    targets = problem_table(streams, dtmin=10)
    print(targets.summary())
    print(surplus_heat(targets, t0=25.0).summary())

Units: temperatures in deg C, heat-capacity flowrates in kW/K, heat flows in kW.
"""

from .composites import (
    Approach,
    CompositeCurves,
    composite_curves,
    grand_composite_curve,
    minimum_approach,
)
from .problem_table import Interval, PinchTargets, problem_table
from .streams import (
    Stream,
    load_streams,
    load_streams_csv,
    load_streams_json,
    streams_from_records,
)
from .surplus import (
    DEFAULT_SECOND_LAW_EFFICIENCY,
    SurplusHeat,
    SurplusSegment,
    surplus_envelope,
    surplus_heat,
)
from .sweep import SweepResult, dtmin_sweep

__version__ = "0.1.0"

__all__ = [
    "Approach",
    "CompositeCurves",
    "DEFAULT_SECOND_LAW_EFFICIENCY",
    "Interval",
    "PinchTargets",
    "Stream",
    "SurplusHeat",
    "SurplusSegment",
    "SweepResult",
    "__version__",
    "composite_curves",
    "dtmin_sweep",
    "grand_composite_curve",
    "load_streams",
    "load_streams_csv",
    "load_streams_json",
    "minimum_approach",
    "problem_table",
    "streams_from_records",
    "surplus_envelope",
    "surplus_heat",
]
