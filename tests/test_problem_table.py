"""Problem table algorithm: textbook benchmarks and general properties."""

from __future__ import annotations

import numpy as np
import pytest

from pinchtargets import Stream, problem_table

from conftest import random_streams


# ----------------------------------------------------------------------
# Benchmark 1: four-stream problem, Kemp (2007), dTmin = 10 K
# ----------------------------------------------------------------------
def test_kemp_four_stream_targets(four_streams):
    res = problem_table(four_streams, dtmin=10.0)
    assert res.hot_utility == pytest.approx(20.0, abs=1e-9)
    assert res.cold_utility == pytest.approx(60.0, abs=1e-9)
    assert res.pinch_temps_shifted == (85.0,)
    assert res.pinch_temps_hot == (90.0,)
    assert res.pinch_temps_cold == (80.0,)
    assert not res.is_threshold
    assert res.utility_regime == "hot and cold"
    assert res.heat_recovery == pytest.approx(450.0, abs=1e-9)


def test_kemp_four_stream_problem_table(four_streams):
    res = problem_table(four_streams, dtmin=10.0)
    np.testing.assert_allclose(res.shifted_temps, [165, 145, 140, 85, 55, 25], atol=1e-12)
    np.testing.assert_allclose(
        [iv.surplus for iv in res.intervals], [60.0, 2.5, -82.5, 75.0, -15.0], atol=1e-9
    )
    np.testing.assert_allclose(
        res.infeasible_cascade, [0.0, 60.0, 62.5, -20.0, 55.0, 40.0], atol=1e-9
    )
    np.testing.assert_allclose(res.cascade, [20.0, 80.0, 82.5, 0.0, 75.0, 60.0], atol=1e-9)
    # stream population of the interval just above the pinch
    assert res.intervals[2].streams == ("H1", "H2", "C1", "C2")
    assert res.intervals[2].cp_hot == pytest.approx(4.5)
    assert res.intervals[2].cp_cold == pytest.approx(6.0)


def test_kemp_four_stream_energy_balance(four_streams):
    res = problem_table(four_streams, dtmin=10.0)
    assert res.total_hot_duty == pytest.approx(510.0)
    assert res.total_cold_duty == pytest.approx(470.0)
    assert res.cold_utility - res.hot_utility == pytest.approx(40.0, abs=1e-9)


# ----------------------------------------------------------------------
# Benchmark 2: four-stream problem of Linnhoff and Hindmarsh (1983),
# dTmin = 20 K: Q_H = 107.5 kW, Q_C = 40 kW, pinch at 90 C (hot) / 70 C (cold)
# ----------------------------------------------------------------------
def test_linnhoff_hindmarsh_four_stream():
    streams = [
        Stream("1", 150.0, 60.0, 2.0),
        Stream("2", 90.0, 60.0, 8.0),
        Stream("3", 20.0, 125.0, 2.5),
        Stream("4", 25.0, 100.0, 3.0),
    ]
    res = problem_table(streams, dtmin=20.0)
    assert res.hot_utility == pytest.approx(107.5, abs=1e-9)
    assert res.cold_utility == pytest.approx(40.0, abs=1e-9)
    assert res.pinch_temps_shifted == (80.0,)
    assert res.pinch_temps_hot == (90.0,)
    assert res.pinch_temps_cold == (70.0,)
    # hand-computed interval balances (shifted 140,135,110,80,50,35,30)
    np.testing.assert_allclose(
        [iv.surplus for iv in res.intervals],
        [10.0, -12.5, -105.0, 135.0, -82.5, -12.5],
        atol=1e-9,
    )


# ----------------------------------------------------------------------
# General properties
# ----------------------------------------------------------------------
@pytest.mark.parametrize("seed", range(40))
def test_energy_balance_random(seed):
    """Q_C,min - Q_H,min = sum(hot duties) - sum(cold duties)."""
    rng = np.random.default_rng(seed)
    streams = random_streams(rng, integer_grid=bool(seed % 2))
    dtmin = float(rng.choice([0.0, 5.0, 10.0, 20.0, 37.5]))
    res = problem_table(streams, dtmin)
    hot = sum(s.duty for s in streams if s.is_hot)
    cold = sum(s.duty for s in streams if s.is_cold)
    scale = max(hot, cold)
    assert res.cold_utility - res.hot_utility == pytest.approx(hot - cold, abs=1e-9 * scale)
    assert res.hot_utility >= 0.0 and res.cold_utility >= 0.0
    assert np.all(res.cascade >= 0.0)
    # utilities can never exceed the total duty they serve
    assert res.hot_utility <= cold + 1e-9 * scale
    assert res.cold_utility <= hot + 1e-9 * scale
    # cascade ends are the utilities; every pinch has zero heat flow
    assert res.cascade[0] == pytest.approx(res.hot_utility)
    assert res.cascade[-1] == pytest.approx(res.cold_utility)
    for k in res.pinch_indices:
        assert res.cascade[k] == 0.0


def _hot_utility_direct(streams, dtmin):
    """Hot utility from first principles, without a cascade.

    Heat cannot flow from a lower to a higher shifted temperature, so above
    any temperature T* the cold demand must be covered by the hot supply
    above T* plus hot utility:

        Q_H,min = max(0, max over T* of [Q_cold(>T*) - Q_hot(>T*)])

    The bracket is piecewise linear in T*, so only stream end temperatures
    need checking.
    """
    ends = sorted({t for s in streams for t in s.shifted(dtmin)})
    best = 0.0
    for t_star in ends:
        deficit = 0.0
        for s in streams:
            lo, hi = s.shifted(dtmin)
            q_above = s.cp * max(0.0, hi - max(lo, t_star))
            deficit += -q_above if s.is_hot else q_above
        best = max(best, deficit)
    return best


@pytest.mark.parametrize("seed", range(40))
def test_hot_utility_matches_direct_formulation(seed):
    rng = np.random.default_rng(4000 + seed)
    streams = random_streams(rng, integer_grid=bool(seed % 2))
    dtmin = float(rng.choice([0.0, 7.0, 10.0, 25.0]))
    res = problem_table(streams, dtmin)
    scale = max(sum(s.duty for s in streams), 1.0)
    assert res.hot_utility == pytest.approx(_hot_utility_direct(streams, dtmin), abs=1e-9 * scale)


@pytest.mark.parametrize("seed", range(10))
def test_result_independent_of_stream_order(seed):
    rng = np.random.default_rng(100 + seed)
    streams = random_streams(rng)
    a = problem_table(streams, 10.0)
    b = problem_table(list(reversed(streams)), 10.0)
    assert a.hot_utility == pytest.approx(b.hot_utility, abs=1e-9)
    assert a.cold_utility == pytest.approx(b.cold_utility, abs=1e-9)
    assert a.pinch_temps_shifted == pytest.approx(b.pinch_temps_shifted)


def test_splitting_a_stream_into_segments_changes_nothing(four_streams):
    """A stream entered as two consecutive segments gives identical targets."""
    split = [
        Stream("H1a", 170.0, 110.0, 3.0),
        Stream("H1b", 110.0, 60.0, 3.0),
        *four_streams[1:],
    ]
    a = problem_table(four_streams, 10.0)
    b = problem_table(split, 10.0)
    assert b.hot_utility == pytest.approx(a.hot_utility)
    assert b.cold_utility == pytest.approx(a.cold_utility)
    assert b.pinch_temps_shifted == a.pinch_temps_shifted


# ----------------------------------------------------------------------
# Threshold problems and multiple pinches
# ----------------------------------------------------------------------
def test_threshold_cold_utility_only():
    """Hot stream hot enough to do all the heating: no hot utility, no pinch."""
    streams = [Stream("H", 300.0, 50.0, 2.0), Stream("C", 30.0, 100.0, 1.0)]
    res = problem_table(streams, dtmin=10.0)
    assert res.hot_utility == 0.0
    assert res.cold_utility == pytest.approx(500.0 - 70.0)
    assert res.is_threshold
    assert res.pinch_temps_shifted == ()
    assert res.pinch_temp_shifted is None
    assert res.utility_regime == "cold only"
    assert "threshold" in res.summary()
    assert res.table()  # renders without error


def test_threshold_hot_utility_only():
    """Cold stream cold enough to absorb all hot heat: no cold utility, no pinch."""
    streams = [Stream("H", 200.0, 150.0, 1.0), Stream("C", 20.0, 120.0, 2.0)]
    res = problem_table(streams, dtmin=10.0)
    assert res.cold_utility == 0.0
    assert res.hot_utility == pytest.approx(200.0 - 50.0)
    assert res.is_threshold
    assert res.utility_regime == "hot only"


def test_four_stream_becomes_threshold_at_small_dtmin(four_streams):
    res = problem_table(four_streams, dtmin=5.0)
    assert res.hot_utility == 0.0
    assert res.cold_utility == pytest.approx(40.0)
    assert res.is_threshold


def test_only_hot_streams():
    res = problem_table([Stream("H1", 200.0, 50.0, 2.0), Stream("H2", 120.0, 40.0, 1.0)], 10.0)
    assert res.hot_utility == 0.0
    assert res.cold_utility == pytest.approx(380.0)
    assert res.is_threshold


def test_only_cold_streams():
    res = problem_table([Stream("C1", 20.0, 150.0, 2.0)], 10.0)
    assert res.hot_utility == pytest.approx(260.0)
    assert res.cold_utility == 0.0
    assert res.is_threshold


def test_no_heat_recovery_possible():
    """Hot stream entirely colder than the cold stream: both duties go to utility.

    The zero of the cascade lies between the two streams, so a pinch is
    reported there.
    """
    streams = [Stream("H", 60.0, 30.0, 2.0), Stream("C", 100.0, 200.0, 1.0)]
    res = problem_table(streams, dtmin=10.0)
    assert res.hot_utility == pytest.approx(100.0)
    assert res.cold_utility == pytest.approx(60.0)
    assert res.heat_recovery == pytest.approx(0.0)


def test_multiple_pinches():
    """Constructed so that the feasible cascade is 10, 0, 10, 0, 5 kW.

    Shifted temperatures 100, 90, 80, 70, 60 C; interval balances
    -10, +10, -10, +5 kW.
    """
    streams = [
        Stream("C", 55.0, 95.0, 1.0),    # shifted 60 -> 100, present everywhere
        Stream("Ha", 95.0, 85.0, 2.0),   # shifted 90 -> 80
        Stream("Hb", 75.0, 65.0, 1.5),   # shifted 70 -> 60
    ]
    res = problem_table(streams, dtmin=10.0)
    np.testing.assert_allclose(res.cascade, [10.0, 0.0, 10.0, 0.0, 5.0], atol=1e-12)
    assert res.hot_utility == pytest.approx(10.0)
    assert res.cold_utility == pytest.approx(5.0)
    assert res.pinch_temps_shifted == (90.0, 70.0)
    assert res.pinch_temp_shifted == 90.0
    assert res.summary().count("Pinch") == 2


# ----------------------------------------------------------------------
# Individual dT contributions
# ----------------------------------------------------------------------
def test_explicit_contributions_equal_to_half_dtmin(four_streams):
    explicit = [
        Stream(s.name, s.supply_temp, s.target_temp, s.cp, dt_contribution=5.0)
        for s in four_streams
    ]
    a = problem_table(four_streams, 10.0)
    b = problem_table(explicit, dtmin=999.0)  # global value unused
    assert b.hot_utility == pytest.approx(a.hot_utility)
    assert b.cold_utility == pytest.approx(a.cold_utility)
    assert b.pinch_temps_shifted == a.pinch_temps_shifted
    assert not b.uniform_dt and a.uniform_dt


def test_asymmetric_and_penalised_contributions(four_streams):
    """Asymmetric contributions 8 K (hot) + 2 K (cold) sum to the same 10 K
    approach, so they must reproduce the dTmin = 10 K targets."""
    asym = [
        Stream(s.name, s.supply_temp, s.target_temp, s.cp, 8.0 if s.is_hot else 2.0)
        for s in four_streams
    ]
    base = problem_table(four_streams, 10.0)
    res = problem_table(asym, 10.0)
    assert res.hot_utility == pytest.approx(base.hot_utility)
    assert res.cold_utility == pytest.approx(base.cold_utility)
    # all shifted temperatures move down by 3 K relative to the symmetric case
    assert res.pinch_temps_shifted == (82.0,)

    # giving only H1 a larger contribution (gas-side film, say) costs energy
    penalised = [
        Stream("H1", 170.0, 60.0, 3.0, dt_contribution=15.0),
        *four_streams[1:],
    ]
    worse = problem_table(penalised, 10.0)
    assert worse.hot_utility > base.hot_utility
    assert worse.cold_utility - worse.hot_utility == pytest.approx(40.0)


# ----------------------------------------------------------------------
# Input validation
# ----------------------------------------------------------------------
def test_invalid_inputs():
    with pytest.raises(ValueError):
        problem_table([], 10.0)
    with pytest.raises(ValueError):
        problem_table([Stream("H", 100.0, 50.0, 1.0)], dtmin=-1.0)
    with pytest.raises(TypeError):
        problem_table([("H", 100, 50, 1)], 10.0)  # type: ignore[list-item]


def test_to_dict_round_trips_key_numbers(four_streams):
    d = problem_table(four_streams, 10.0).to_dict()
    assert d["hot_utility_kW"] == pytest.approx(20.0)
    assert d["cold_utility_kW"] == pytest.approx(60.0)
    assert d["pinch_shifted_C"] == [85.0]
    assert len(d["intervals"]) == 5
