"""Command-line interface.

Example::

    pinch-targets streams.csv --dtmin 10
    pinch-targets streams.csv --dtmin 10 --surplus --t0 20 --eta 0.45
    pinch-targets streams.json --sweep 5 10 15 20 --json
"""

from __future__ import annotations

import argparse
import json
import sys
from typing import Sequence

from . import __version__
from .problem_table import problem_table
from .streams import Stream, load_streams
from .surplus import DEFAULT_SECOND_LAW_EFFICIENCY, surplus_heat
from .sweep import dtmin_sweep

__all__ = ["main", "build_parser"]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pinch-targets",
        description=(
            "Pinch analysis energy targets from a stream table (CSV or JSON): "
            "problem table, minimum utilities, pinch, and optionally the surplus "
            "heat below the pinch with a heat-engine power target."
        ),
    )
    p.add_argument("streams", help="stream file (.csv or .json); temperatures in deg C, CP in kW/K")
    p.add_argument("--dtmin", type=float, default=10.0, help="minimum temperature difference [K] (default 10)")
    p.add_argument(
        "--sweep",
        type=float,
        nargs="+",
        metavar="DT",
        help="also tabulate the targets for these dTmin values [K]",
    )
    p.add_argument(
        "--surplus",
        action="store_true",
        help="report the surplus-heat profile below the pinch and the heat-engine target",
    )
    p.add_argument("--t0", type=float, default=25.0, help="ambient temperature [deg C] (default 25)")
    p.add_argument(
        "--eta",
        type=float,
        default=None,
        help=(
            "second-law efficiency of the heat engine, power = eta * exergy "
            f"(default {DEFAULT_SECOND_LAW_EFFICIENCY:g}, an illustrative assumption)"
        ),
    )
    p.add_argument(
        "--engine-dt",
        type=float,
        default=0.0,
        help="temperature difference between process source and engine working fluid [K] (default 0)",
    )
    p.add_argument(
        "--min-source-temp",
        type=float,
        default=None,
        help="lowest source temperature a heat engine may use [deg C]",
    )
    p.add_argument("--json", action="store_true", help="print results as JSON instead of tables")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return p


def _stream_table(streams: Sequence[Stream], dtmin: float) -> str:
    w = max(4, max(len(s.name) for s in streams))
    head = (
        f"{'name':<{w}} {'type':<5} {'T supply':>9} {'T target':>9} {'CP':>9} "
        f"{'duty':>10} {'shift':>7}"
    )
    units = (
        f"{'':<{w}} {'':<5} {'[C]':>9} {'[C]':>9} {'[kW/K]':>9} {'[kW]':>10} {'[K]':>7}"
    )
    lines = [head, units, "-" * len(head)]
    for s in streams:
        lines.append(
            f"{s.name:<{w}} {s.kind:<5} {s.supply_temp:>9.2f} {s.target_temp:>9.2f} "
            f"{s.cp:>9.3f} {s.duty:>10.3f} {s.contribution(dtmin):>7.2f}"
        )
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the ``pinch-targets`` command.  Returns the exit code."""
    args = build_parser().parse_args(argv)
    try:
        streams = load_streams(args.streams)
        targets = problem_table(streams, args.dtmin)
        surplus = None
        if args.surplus:
            surplus = surplus_heat(
                targets,
                t0=args.t0,
                eta_second_law=args.eta,
                engine_dt=args.engine_dt,
                min_source_temp=args.min_source_temp,
            )
        sweep = dtmin_sweep(streams, args.sweep) if args.sweep else None
    except (OSError, ValueError, TypeError) as exc:
        print(f"pinch-targets: error: {exc}", file=sys.stderr)
        return 2

    if args.json:
        out = targets.to_dict()
        if surplus is not None:
            out["surplus"] = surplus.to_dict()
        if sweep is not None:
            out["sweep"] = {
                "dtmin_K": sweep.dtmin.tolist(),
                "hot_utility_kW": sweep.hot_utility.tolist(),
                "cold_utility_kW": sweep.cold_utility.tolist(),
                "pinch_shifted_C": [
                    None if p != p else float(p) for p in sweep.pinch_shifted
                ],
            }
        print(json.dumps(out, indent=2))
        return 0

    print(f"Streams ({len(streams)})")
    print(_stream_table(streams, args.dtmin))
    print()
    print("Targets")
    print(targets.summary())
    print()
    print("Problem table (shifted temperatures; surplus + / deficit -)")
    print(targets.table())
    if sweep is not None:
        print()
        print("dTmin sweep")
        print(sweep.table())
    if surplus is not None:
        print()
        print("Surplus heat below the pinch (pockets removed) and heat-engine target")
        print(surplus.table())
        print()
        print(surplus.summary())
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
