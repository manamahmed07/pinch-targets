"""Optional matplotlib helpers (``pip install pinch-targets[plot]``).

matplotlib is imported inside the functions, so the rest of the package
works without it.
"""

from __future__ import annotations

from typing import Any

from .composites import composite_curves, grand_composite_curve
from .problem_table import PinchTargets
from .surplus import surplus_envelope

__all__ = ["plot_composite_curves", "plot_grand_composite"]


def _axes(ax: Any) -> Any:
    if ax is not None:
        return ax
    import matplotlib.pyplot as plt

    _, ax = plt.subplots(figsize=(6.4, 4.4))
    return ax


def plot_composite_curves(targets: PinchTargets, ax: Any = None, shifted: bool = False) -> Any:
    """Plot the hot and cold composite curves (temperature vs enthalpy).

    Returns the matplotlib ``Axes``.
    """
    ax = _axes(ax)
    cc = composite_curves(targets, shifted=shifted)
    if cc.hot_H.size:
        ax.plot(cc.hot_H, cc.hot_T, color="#c0392b", marker="o", ms=3, label="hot composite")
    if cc.cold_H.size:
        ax.plot(cc.cold_H, cc.cold_T, color="#2c5f9e", marker="o", ms=3, label="cold composite")
    ax.set_xlabel("Enthalpy flow H [kW]")
    ax.set_ylabel("Shifted temperature T* [deg C]" if shifted else "Temperature T [deg C]")
    ax.set_title(
        f"Composite curves, dTmin = {targets.dtmin:g} K\n"
        f"Q_H,min = {targets.hot_utility:.1f} kW, Q_C,min = {targets.cold_utility:.1f} kW",
        fontsize=10,
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", frameon=False)
    return ax


def plot_grand_composite(targets: PinchTargets, ax: Any = None, show_surplus: bool = True) -> Any:
    """Plot the grand composite curve (shifted temperature vs net heat flow).

    With ``show_surplus`` the pocket-free curve below the pinch
    (:func:`pinchtargets.surplus_envelope`) is drawn as a dashed line.

    Returns the matplotlib ``Axes``.
    """
    ax = _axes(ax)
    t, r = grand_composite_curve(targets)
    ax.plot(r, t, color="#333333", marker="o", ms=3, label="grand composite")
    if show_surplus and targets.cold_utility > targets.tol:
        te, e = surplus_envelope(targets)
        ax.plot(e, te, color="#d35400", ls="--", lw=1.5, label="surplus heat (pockets removed)")
    for tp in targets.pinch_temps_shifted:
        ax.axhline(tp, color="#888888", lw=0.8, ls=":")
    ax.set_xlabel("Net heat flow R [kW]")
    ax.set_ylabel("Shifted temperature T* [deg C]")
    ax.set_title(f"Grand composite curve, dTmin = {targets.dtmin:g} K", fontsize=10)
    ax.set_xlim(left=0.0)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", frameon=False)
    return ax
