"""Energy targets for the classic four-stream problem.

Stream data: Kemp, "Pinch Analysis and Process Integration", 2nd ed. (2007).
Expected at dTmin = 10 K: hot utility 20 kW, cold utility 60 kW, pinch at a
shifted temperature of 85 C (hot 90 C / cold 80 C).

Run from the repository root:

    python examples/four_stream.py
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))  # allow running without installing

from pinchtargets import (  # noqa: E402
    composite_curves,
    dtmin_sweep,
    grand_composite_curve,
    load_streams,
    minimum_approach,
    problem_table,
)


def main() -> None:
    streams = load_streams(HERE / "data" / "four_stream.csv")
    targets = problem_table(streams, dtmin=10.0)

    print("Four-stream problem, dTmin = 10 K")
    print("=" * 60)
    print(targets.summary())
    print()
    print("Problem table")
    print(targets.table())

    cc = composite_curves(targets)
    print()
    print("Hot composite curve            Cold composite curve")
    print(f"{'T [C]':>8} {'H [kW]':>10}          {'T [C]':>8} {'H [kW]':>10}")
    rows = max(len(cc.hot_T), len(cc.cold_T))
    for i in range(rows):
        left = f"{cc.hot_T[i]:>8.1f} {cc.hot_H[i]:>10.1f}" if i < len(cc.hot_T) else " " * 19
        right = f"{cc.cold_T[i]:>8.1f} {cc.cold_H[i]:>10.1f}" if i < len(cc.cold_T) else ""
        print(f"{left}          {right}")

    gap = minimum_approach(cc)
    print()
    print(
        f"Closest approach of the composite curves: {gap.delta_t:.3f} K at "
        f"H = {gap.enthalpy:.1f} kW (hot {gap.t_hot:.1f} C, cold {gap.t_cold:.1f} C)"
    )

    t_star, r = grand_composite_curve(targets)
    print()
    print("Grand composite curve")
    print(f"{'T* [C]':>8} {'R [kW]':>10}")
    for t, q in zip(t_star, r):
        print(f"{t:>8.1f} {q:>10.1f}")

    print()
    print("Targets versus dTmin")
    print(dtmin_sweep(streams, [0, 5, 10, 15, 20, 25, 30]).table())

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
    path = out / "four_stream.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"\nPlot written to {path.relative_to(HERE.parent).as_posix()}")


if __name__ == "__main__":
    main()
