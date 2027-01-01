"""How much of a plant's waste heat is really available for power generation?

A common first estimate adds up the heat (or exergy) of every hot stream that
is currently cooled.  That overstates the resource, because much of that heat
can be, and should first be, recovered into the process.  This example
compares the two views for an illustrative plant (invented numbers, see
examples/data/process_plant.csv):

1. exergy of all hot streams taken individually (no heat integration);
2. exergy of the heat that is still surplus below the pinch after maximum
   process-to-process heat recovery, with pockets of the grand composite
   curve removed.

It then shows how the heat-engine power target responds to the engine-side
temperature difference, a minimum usable source temperature and the assumed
second-law efficiency.

Run from the repository root:

    python examples/waste_heat_to_power.py
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))  # allow running without installing

from pinchtargets import load_streams, problem_table, surplus_heat  # noqa: E402

T0_C = 25.0  # ambient temperature, deg C
DTMIN = 20.0  # K


def stream_exergy(cp: float, t_high_c: float, t_low_c: float, t0_c: float) -> float:
    """Exergy [kW] of cooling a constant-CP stream: CP*((Th-Tl) - T0*ln(Th/Tl))."""
    th, tl, t0 = t_high_c + 273.15, t_low_c + 273.15, t0_c + 273.15
    return cp * ((th - tl) - t0 * math.log(th / tl))


def main() -> None:
    streams = load_streams(HERE / "data" / "process_plant.csv")
    targets = problem_table(streams, dtmin=DTMIN)

    print(f"Illustrative process plant, dTmin = {DTMIN:g} K, T0 = {T0_C:g} C")
    print("=" * 72)
    print(targets.summary())
    print()
    print("Problem table")
    print(targets.table())

    # --- view 1: all hot streams, no heat integration -----------------
    naive_heat = sum(s.duty for s in targets.hot_streams)
    naive_exergy = sum(
        stream_exergy(s.cp, s.t_high, s.t_low, T0_C) for s in targets.hot_streams
    )

    # --- view 2: surplus below the pinch after heat recovery ----------
    base = surplus_heat(targets, t0=T0_C)
    print()
    print("Surplus heat below the pinch (pockets removed)")
    print(base.table())

    print()
    print("Waste-heat resource: before and after heat integration")
    print(f"{'':<44} {'heat [kW]':>10} {'exergy [kW]':>12}")
    print(f"{'All hot streams, cooled to target':<44} {naive_heat:>10.1f} {naive_exergy:>12.1f}")
    print(
        f"{'Surplus below pinch after heat recovery':<44} "
        f"{base.total_heat:>10.1f} {base.exergy:>12.1f}"
    )
    print(
        f"{'Ratio':<44} {base.total_heat / naive_heat:>10.2f} "
        f"{base.exergy / naive_exergy:>12.2f}"
    )

    # --- sensitivity of the power target ------------------------------
    print()
    print("Heat-engine power target (engine placed entirely below the pinch)")
    head = (
        f"{'engine dT':>9} {'T src min':>9} {'eta_II':>7} {'usable Q':>9} "
        f"{'exergy':>8} {'power':>8} {'eta_I':>7} {'Q_cold':>8}"
    )
    units = (
        f"{'[K]':>9} {'[C]':>9} {'[-]':>7} {'[kW]':>9} {'[kW]':>8} {'[kW]':>8} "
        f"{'[%]':>7} {'[kW]':>8}"
    )
    print(head)
    print(units)
    print("-" * len(head))
    cases = [
        (0.0, None, 1.0),   # reversible limit at process temperature
        (0.0, None, 0.5),
        (10.0, None, 0.5),
        (10.0, 80.0, 0.5),
        (10.0, 80.0, 0.4),
        (20.0, 100.0, 0.4),
    ]
    for engine_dt, t_min, eta in cases:
        res = surplus_heat(
            targets,
            t0=T0_C,
            eta_second_law=eta,
            engine_dt=engine_dt,
            min_source_temp=t_min,
        )
        t_min_txt = "-" if t_min is None else f"{t_min:.0f}"
        print(
            f"{engine_dt:>9.0f} {t_min_txt:>9} {eta:>7.2f} {res.usable_heat:>9.1f} "
            f"{res.exergy:>8.1f} {res.power:>8.1f} {100 * res.thermal_efficiency:>7.2f} "
            f"{res.cold_utility_with_engine:>8.1f}"
        )
    print()
    print(
        "The second-law efficiencies above are illustrative assumptions, not\n"
        "machine data.  Q_cold is the cold utility left after the engine; the hot\n"
        f"utility stays at {targets.hot_utility:.1f} kW in every case."
    )

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        from pinchtargets.plotting import plot_composite_curves, plot_grand_composite
    except ImportError:
        print("\nmatplotlib not installed; skipping plots.")
        return

    out = HERE / "output"
    out.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    plot_composite_curves(targets, ax=axes[0])
    plot_grand_composite(targets, ax=axes[1])
    fig.tight_layout()
    path = out / "waste_heat_to_power.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"\nPlot written to {path.relative_to(HERE.parent).as_posix()}")


if __name__ == "__main__":
    main()
