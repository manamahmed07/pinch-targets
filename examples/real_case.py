"""Published plant data: Wonji-Shoa steam turbine cogeneration plant (Ethiopia).

Stream tables and pinch targets are taken, unchanged, from

    Sharew, S.S., Di Pretoro, A., Yimam, A., Negny, S., Montastruc, L. (2024).
    Combining Exergy and Pinch Analysis for the Operating Mode Optimization of
    a Steam Turbine Cogeneration Plant in Wonji-Shoa, Ethiopia.
    Entropy 26(6), 453.  https://doi.org/10.3390/e26060453  (CC BY 4.0)

(see data/SOURCES.md).  The paper simulates an existing 31.5 MW plant in
ProSimPlus using factory operating data and reports, for three operating
scenarios and dTmin = 10 degC, the minimum hot and cold utility, the maximum
energy recovery and the pinch temperature.

This script

1. runs the published stream tables through the problem table algorithm and
   compares the result with the published targets;
2. checks the published tables for internal consistency;
3. runs the surplus-heat / heat-engine targeting on the same data.

Run from the repository root:

    python examples/real_case.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))  # allow running without installing

from pinchtargets import (  # noqa: E402
    Stream,
    composite_curves,
    minimum_approach,
    problem_table,
    surplus_heat,
)

DATA = ROOT / "data"
SCENARIOS = {
    "I": "Grid ON, Factory ON",
    "II": "Grid ON, Factory OFF",
    "III": "Grid OFF, Factory ON",
}
DTMIN = 10.0  # K, as stated in the paper
T0_C = 25.0   # reference temperature used in the paper's exergy analysis


def _rows(path: Path) -> list[dict[str, str]]:
    lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def load_scenario(scenario: str, basis: str = "duty") -> list[Stream]:
    """Streams of one scenario, converted from MW to kW.

    ``basis="duty"`` (default) builds each stream from the published heat
    load Q and temperatures, so CP = Q / |Tin - Tout|.  ``basis="cp"`` uses
    the published m*Cp column instead.  The two differ because the published
    temperatures are rounded: several condensing streams have a temperature
    change of 0.01-0.02 degC, for which m*Cp * dT is not a reliable duty.
    """
    streams = []
    for r in _rows(DATA / f"wonji_shoa_scenario_{scenario}.csv"):
        t_in, t_out = float(r["t_in_C"]), float(r["t_out_C"])
        if basis == "duty":
            streams.append(Stream.from_duty(r["stream"], t_in, t_out, 1000.0 * float(r["q_MW"])))
        else:
            streams.append(Stream(r["stream"], t_in, t_out, 1000.0 * float(r["mcp_MW_per_C"])))
    return streams


def load_published() -> dict[str, dict[str, float]]:
    return {
        r["scenario"]: {k: float(v) for k, v in r.items() if k != "scenario"}
        for r in _rows(DATA / "wonji_shoa_published_targets.csv")
    }


def main() -> None:
    published = load_published()

    print("Wonji-Shoa cogeneration plant (Sharew et al., Entropy 2024), dTmin = 10 K")
    print("=" * 78)

    # ------------------------------------------------------------------
    print("\n1. Published targets versus this package (streams built from Q and temperatures)")
    head = f"{'scenario':<9} {'quantity':<26} {'published':>10} {'computed':>10} {'diff':>8} {'diff %':>7}"
    print(head)
    print("-" * len(head))
    results = {}
    for sc in SCENARIOS:
        res = problem_table(load_scenario(sc), DTMIN)
        results[sc] = res
        pub = published[sc]
        rows = [
            ("min hot utility [MW]", pub["hot_min_MW"], res.hot_utility / 1e3),
            ("min cold utility [MW]", pub["cold_min_MW"], res.cold_utility / 1e3),
            ("max energy recovery [MW]", pub["max_energy_recovery_MW"], res.heat_recovery / 1e3),
            ("pinch, shifted [C]", pub["pinch_temperature_C"], res.pinch_temps_shifted[0]),
        ]
        for name, p, c in rows:
            print(f"{sc:<9} {name:<26} {p:>10.2f} {c:>10.3f} {c - p:>+8.3f} {100 * (c - p) / p:>+7.2f}")
        print()

    # ------------------------------------------------------------------
    print("2. Consistency of the published numbers")
    head = (
        f"{'scenario':<9} {'sum Q hot':>10} {'Cold max':>9} {'sum Q cold':>11} {'Hot max':>8} "
        f"{'Hot max - recovery':>19} {'Hot min':>8}"
    )
    print(head)
    print(f"{'':<9} {'(table)':>10} {'(publ.)':>9} {'(table)':>11} {'(publ.)':>8} {'(publ.)':>19} {'(publ.)':>8}")
    print("-" * len(head))
    for sc, res in results.items():
        pub = published[sc]
        print(
            f"{sc:<9} {res.total_hot_duty / 1e3:>10.2f} {pub['cold_max_MW']:>9.2f} "
            f"{res.total_cold_duty / 1e3:>11.2f} {pub['hot_max_MW']:>8.2f} "
            f"{pub['hot_max_MW'] - pub['max_energy_recovery_MW']:>19.2f} {pub['hot_min_MW']:>8.2f}"
        )
    print(
        "All values in MW.  (table): sums of the Q column of the stream tables A1-A3;\n"
        "(publ.): Tables 3 and 4 of the paper.  'Cold max' / 'Hot max' are the cooling /\n"
        "heating duties without heat recovery, i.e. the total hot / cold stream duty.\n"
        "The energy balance requires Hot min = Hot max - recovery."
    )

    # ------------------------------------------------------------------
    print("\n3. Sensitivity to the choice of column (m*Cp instead of Q)")
    head = f"{'scenario':<9} {'Q_H,min [MW]':>13} {'Q_C,min [MW]':>13} {'pinch T* [C]':>13}"
    print(head)
    print("-" * len(head))
    for sc in SCENARIOS:
        res = problem_table(load_scenario(sc, basis="cp"), DTMIN)
        print(
            f"{sc:<9} {res.hot_utility / 1e3:>13.2f} {res.cold_utility / 1e3:>13.2f} "
            f"{res.pinch_temps_shifted[0]:>13.2f}"
        )

    # ------------------------------------------------------------------
    print("\n4. Closest approach of the composite curves")
    for sc, res in results.items():
        gap = minimum_approach(composite_curves(res))
        print(
            f"scenario {sc:<4} {gap.delta_t:.3f} K at hot {gap.t_hot:.2f} C / cold {gap.t_cold:.2f} C"
        )

    # ------------------------------------------------------------------
    print("\n5. Surplus heat below the pinch, Scenario I (T0 = 25 C)")
    base = surplus_heat(results["I"], t0=T0_C, eta_second_law=1.0)
    print(base.table())

    print("\n6. Heat below the pinch by temperature level and heat-engine target")
    print("   (engine-side dT = 10 K, source >= 100 C, second-law efficiency 0.5:")
    print("    an illustrative assumption, not machine data)")
    head = (
        f"{'scenario':<9} {'Q_C,min':>9} {'>= 100 C':>9} {'< 100 C':>9} {'exergy':>9} "
        f"{'power':>8} {'eta_I':>7}"
    )
    units = f"{'':<9} {'[MW]':>9} {'[MW]':>9} {'[MW]':>9} {'[MW]':>9} {'[MW]':>8} {'[%]':>7}"
    print(head)
    print(units)
    print("-" * len(head))
    for sc, res in results.items():
        sh = surplus_heat(
            res, t0=T0_C, eta_second_law=0.5, engine_dt=10.0, min_source_temp=100.0
        )
        print(
            f"{sc:<9} {sh.total_heat / 1e3:>9.2f} {sh.usable_heat / 1e3:>9.2f} "
            f"{sh.unusable_heat / 1e3:>9.2f} {sh.exergy / 1e3:>9.2f} {sh.power / 1e3:>8.2f} "
            f"{100 * sh.thermal_efficiency:>7.2f}"
        )
    print(
        "\nReading the result: the stream tables do not name the streams.  Going by\n"
        "temperature level, the heat at 134-138 C is at the plant's low-pressure steam\n"
        "level (the paper describes a 2.6 bar extraction that supplies the sugar\n"
        "factory) and the heat at 46 C is at condenser level.  Steam delivered to the\n"
        "factory is useful heat, not waste heat, so the '>= 100 C' column must not be\n"
        "read as recoverable waste heat without checking the system boundary."
    )


if __name__ == "__main__":
    main()
