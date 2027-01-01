"""Test against published plant data (runs offline from the files in data/).

Source: Sharew, Di Pretoro, Yimam, Negny and Montastruc (2024), "Combining
Exergy and Pinch Analysis for the Operating Mode Optimization of a Steam
Turbine Cogeneration Plant in Wonji-Shoa, Ethiopia", Entropy 26(6), 453,
https://doi.org/10.3390/e26060453 (CC BY 4.0).  See data/SOURCES.md.

The stream tables (Appendix A, Tables A1-A3) and the published targets
(Tables 3 and 4) are stored unchanged.  Published values are printed to two
decimals, so a computed value "agrees" if it lies within 0.006 MW (half a
unit in the last printed digit, plus a small margin for the rounding of the
tabulated inputs).  The pinch temperature is printed as an integer.

Scenario II is different: its published utility targets are not consistent
with its own stream table and totals (shown by the tests below), so the
comparison there is reported with the actual deviation rather than being
forced to agree.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from pinchtargets import (
    Stream,
    composite_curves,
    minimum_approach,
    problem_table,
    surplus_envelope,
    surplus_heat,
)

DATA = Path(__file__).resolve().parents[1] / "data"
SCENARIOS = ("I", "II", "III")
DTMIN = 10.0          # K, Section 4.1 of the paper
PRINT_TOL_MW = 0.006  # see module docstring


def _rows(name: str) -> list[dict[str, str]]:
    text = (DATA / name).read_text(encoding="utf-8")
    return list(csv.DictReader([ln for ln in text.splitlines() if not ln.startswith("#")]))


def _streams(scenario: str, basis: str = "duty") -> list[Stream]:
    """Streams in kW built from the published Q [MW] (or m*Cp) and temperatures."""
    out = []
    for r in _rows(f"wonji_shoa_scenario_{scenario}.csv"):
        t_in, t_out = float(r["t_in_C"]), float(r["t_out_C"])
        if basis == "duty":
            out.append(Stream.from_duty(r["stream"], t_in, t_out, 1000.0 * float(r["q_MW"])))
        else:
            out.append(Stream(r["stream"], t_in, t_out, 1000.0 * float(r["mcp_MW_per_C"])))
    return out


@pytest.fixture(scope="module")
def published() -> dict[str, dict[str, float]]:
    return {
        r["scenario"]: {k: float(v) for k, v in r.items() if k != "scenario"}
        for r in _rows("wonji_shoa_published_targets.csv")
    }


@pytest.fixture(scope="module")
def results() -> dict:
    return {sc: problem_table(_streams(sc), DTMIN) for sc in SCENARIOS}


# ----------------------------------------------------------------------
# The committed data are what the paper prints
# ----------------------------------------------------------------------
def test_stream_tables_have_the_published_shape():
    expected = {"I": (20, 13, 7), "II": (18, 12, 6), "III": (11, 6, 5)}  # rows, hot, cold
    for sc, (n, n_hot, n_cold) in expected.items():
        rows = _rows(f"wonji_shoa_scenario_{sc}.csv")
        assert len(rows) == n
        assert sum(r["type"] == "Hot" for r in rows) == n_hot
        assert sum(r["type"] == "Cold" for r in rows) == n_cold
        for r in rows:
            # the published type agrees with the direction of the temperature change
            is_hot = float(r["t_in_C"]) > float(r["t_out_C"])
            assert (r["type"] == "Hot") == is_hot
            assert r["state"] in {"L", "V", "LV"}
            assert float(r["q_MW"]) > 0.0 and float(r["mcp_MW_per_C"]) > 0.0


def test_sources_file_documents_the_data():
    text = (DATA / "SOURCES.md").read_text(encoding="utf-8")
    assert "10.3390/e26060453" in text
    assert "2026-12-31" in text
    assert "CC BY" in text


@pytest.mark.parametrize("scenario", ["I", "III"])
def test_table_sums_match_published_totals(scenario, published, results):
    """Sum of the Q column = 'Maximum' column of Table 3 (Scenarios I and III)."""
    res, pub = results[scenario], published[scenario]
    assert res.total_hot_duty / 1e3 == pytest.approx(pub["cold_max_MW"], abs=PRINT_TOL_MW)
    assert res.total_cold_duty / 1e3 == pytest.approx(pub["hot_max_MW"], abs=PRINT_TOL_MW)


# ----------------------------------------------------------------------
# Published targets versus the problem table algorithm
# ----------------------------------------------------------------------
@pytest.mark.parametrize("scenario", ["I", "III"])
def test_utility_targets_match_published(scenario, published, results):
    res, pub = results[scenario], published[scenario]
    assert res.hot_utility / 1e3 == pytest.approx(pub["hot_min_MW"], abs=PRINT_TOL_MW)
    assert res.cold_utility / 1e3 == pytest.approx(pub["cold_min_MW"], abs=PRINT_TOL_MW)
    assert res.heat_recovery / 1e3 == pytest.approx(
        pub["max_energy_recovery_MW"], abs=PRINT_TOL_MW
    )


@pytest.mark.parametrize("scenario", SCENARIOS)
def test_pinch_temperature_matches_published(scenario, published, results):
    """The published (integer) pinch temperature is the shifted temperature."""
    res, pub = results[scenario], published[scenario]
    assert len(res.pinch_temps_shifted) == 1
    assert res.pinch_temps_shifted[0] == pytest.approx(pub["pinch_temperature_C"], abs=0.5)
    assert round(res.pinch_temps_shifted[0]) == pub["pinch_temperature_C"]


def test_scenario_I_pinch_is_set_by_the_cold_stream_starting_at_180C(results):
    res = results["I"]
    assert res.pinch_temps_shifted == (185.0,)
    assert res.pinch_temps_hot == (190.0,) and res.pinch_temps_cold == (180.0,)


def test_scenario_II_recovery_matches_and_utilities_deviate(published, results):
    """Scenario II: heat recovery and pinch agree with the paper; the utility
    targets deviate by -0.41 MW (hot) and +1.12 MW (cold).

    The deviation is recorded, not tuned away.  It is bounded here only to
    catch regressions; see the next test for its origin.
    """
    res, pub = results["II"], published["II"]
    assert res.heat_recovery / 1e3 == pytest.approx(
        pub["max_energy_recovery_MW"], abs=PRINT_TOL_MW
    )
    # computed values (regression) ...
    assert res.hot_utility / 1e3 == pytest.approx(108.321, abs=0.001)
    assert res.cold_utility / 1e3 == pytest.approx(80.777, abs=0.001)
    # ... and their deviation from the published ones
    assert res.hot_utility / 1e3 - pub["hot_min_MW"] == pytest.approx(-0.409, abs=0.001)
    assert res.cold_utility / 1e3 - pub["cold_min_MW"] == pytest.approx(1.117, abs=0.001)
    assert abs(res.hot_utility / 1e3 / pub["hot_min_MW"] - 1.0) < 0.005
    assert abs(res.cold_utility / 1e3 / pub["cold_min_MW"] - 1.0) < 0.015


def test_published_numbers_are_self_consistent_except_scenario_II(published, results):
    """Energy balance of the published values: minimum = maximum - recovery.

    Holds to the printed precision for Scenarios I and III.  For Scenario II
    the published values miss it by about 2 MW and the published totals
    differ from the sums of the published stream table, which is why exact
    agreement with that scenario's utility targets cannot be expected.
    """
    for sc in ("I", "III"):
        pub = published[sc]
        assert pub["hot_max_MW"] - pub["max_energy_recovery_MW"] == pytest.approx(
            pub["hot_min_MW"], abs=0.011
        )
        assert pub["cold_max_MW"] - pub["max_energy_recovery_MW"] == pytest.approx(
            pub["cold_min_MW"], abs=0.011
        )
    pub = published["II"]
    assert pub["hot_max_MW"] - pub["max_energy_recovery_MW"] - pub["hot_min_MW"] == pytest.approx(
        2.03, abs=0.011
    )
    assert pub["cold_max_MW"] - pub["max_energy_recovery_MW"] - pub[
        "cold_min_MW"
    ] == pytest.approx(2.03, abs=0.011)
    res = results["II"]
    assert pub["cold_max_MW"] - res.total_hot_duty / 1e3 == pytest.approx(0.92, abs=0.01)
    assert pub["hot_max_MW"] - res.total_cold_duty / 1e3 == pytest.approx(2.44, abs=0.01)


def test_duty_column_is_the_reliable_one_for_condensing_streams():
    """With temperatures rounded to 0.01 C, m*Cp*dT can be off by a factor of
    two for streams that change temperature by 0.01-0.02 C (Scenario II,
    stream 5), so streams are built from Q and the temperatures."""
    row = next(r for r in _rows("wonji_shoa_scenario_II.csv") if r["stream"] == "5")
    dt = abs(float(row["t_in_C"]) - float(row["t_out_C"]))
    assert float(row["mcp_MW_per_C"]) * dt == pytest.approx(2.0 * float(row["q_MW"]), rel=1e-3)

    # For Scenario I (three-decimal temperatures) either column gives the
    # published hot utility; the cold utility moves by 0.08 MW.
    by_cp = problem_table(_streams("I", basis="cp"), DTMIN)
    assert by_cp.hot_utility / 1e3 == pytest.approx(135.76, abs=0.01)
    assert by_cp.cold_utility / 1e3 == pytest.approx(63.28, abs=0.1)


# ----------------------------------------------------------------------
# The rest of the package on plant-scale data
# ----------------------------------------------------------------------
@pytest.mark.parametrize("scenario", SCENARIOS)
def test_energy_balance_and_composites_on_real_data(scenario, results):
    res = results[scenario]
    hot = sum(s.duty for s in res.hot_streams)
    cold = sum(s.duty for s in res.cold_streams)
    assert res.cold_utility - res.hot_utility == pytest.approx(hot - cold, rel=1e-12)
    gap = minimum_approach(composite_curves(res))
    assert gap.delta_t == pytest.approx(DTMIN, abs=1e-6)
    assert gap.t_hot - 0.5 * DTMIN == pytest.approx(res.pinch_temps_shifted[0], abs=1e-6)


@pytest.mark.parametrize("scenario", SCENARIOS)
def test_surplus_heat_on_real_data(scenario, results):
    res = results[scenario]
    t, e = surplus_envelope(res)
    assert t[0] == res.pinch_temps_shifted[0]
    assert e[0] == 0.0
    assert e[-1] == pytest.approx(res.cold_utility, rel=1e-12)

    sh = surplus_heat(res, t0=25.0, eta_second_law=1.0)
    assert sum(s.heat for s in sh.segments) == pytest.approx(res.cold_utility, rel=1e-9)
    assert sh.usable_heat == pytest.approx(res.cold_utility, rel=1e-9)  # all above 25 C
    # second-law bound with the hot-side pinch temperature as the hottest source
    t_max_k = res.pinch_temps_hot[0] + 273.15
    assert 0.0 < sh.exergy < sh.usable_heat * (1.0 - 298.15 / t_max_k)

    # splitting at 100 C conserves heat
    cut = surplus_heat(res, t0=25.0, min_source_temp=100.0)
    assert cut.usable_heat + cut.unusable_heat == pytest.approx(res.cold_utility, rel=1e-12)
    assert 0.0 < cut.usable_heat < res.cold_utility


def test_scenario_I_surplus_by_temperature_level(results):
    """Hand check of the heat available at 100 C and above in Scenario I.

    Below the pinch the cascade reaches 50 152.9 kW at T* = 119.09 C and never
    falls below 43 678.1 kW further down (its value at T* = 41.09 C, just
    above the condensing streams 19 and 25).  So 43 678.1 kW can be withdrawn
    above 100 C and the rest, 63 275.6 - 43 678.1 = 19 597.5 kW, is only
    available at the 46 C level of streams 19 and 25.
    """
    res = results["I"]
    sh = surplus_heat(res, t0=25.0, min_source_temp=100.0)
    assert sh.usable_heat == pytest.approx(43678.1, abs=0.1)
    assert sh.unusable_heat == pytest.approx(19597.5, abs=0.1)
    low = [s for s in sh.segments if not s.usable]
    assert len(low) == 1
    assert low[0].t_source_high == pytest.approx(46.085, abs=1e-6)
    assert low[0].t_source_low == pytest.approx(46.08, abs=0.01)
