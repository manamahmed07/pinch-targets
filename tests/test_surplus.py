"""Surplus heat below the pinch, exergy and heat-engine target."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pinchtargets import (
    DEFAULT_SECOND_LAW_EFFICIENCY,
    Stream,
    problem_table,
    surplus_envelope,
    surplus_heat,
)

from conftest import random_streams

K = 273.15


def glide_exergy(cp: float, t_high_c: float, t_low_c: float, t0_c: float) -> float:
    """Analytical exergy of cooling a constant-CP stream [kW]:

    Ex = integral CP (1 - T0/T) dT = CP * ((Th - Tl) - T0 ln(Th/Tl)), T in K.
    """
    th, tl, t0 = t_high_c + K, t_low_c + K, t0_c + K
    return cp * ((th - tl) - t0 * math.log(th / tl))


# ----------------------------------------------------------------------
# Pocket removal
# ----------------------------------------------------------------------
def test_four_stream_envelope_by_hand(four_streams):
    """Below the pinch the GCC is 0 kW (85 C) -> 75 kW (55 C) -> 60 kW (25 C).

    The 15 kW deficit of the lowest interval is covered by the 15 kW released
    between T* = 61 C and 55 C (net CP 2.5 kW/K), so only the 60 kW released
    between T* = 85 C and 61 C is surplus.
    """
    res = problem_table(four_streams, 10.0)
    t, e = surplus_envelope(res)
    np.testing.assert_allclose(t, [85.0, 61.0, 55.0, 25.0], atol=1e-9)
    np.testing.assert_allclose(e, [0.0, 60.0, 60.0, 60.0], atol=1e-9)


def test_four_stream_surplus_and_exergy(four_streams):
    res = problem_table(four_streams, 10.0)
    sh = surplus_heat(res, t0=25.0)
    assert sh.total_heat == pytest.approx(res.cold_utility) == pytest.approx(60.0)
    assert len(sh.segments) == 1
    seg = sh.segments[0]
    assert seg.t_source_high == pytest.approx(90.0)  # hot-side pinch temperature
    assert seg.t_source_low == pytest.approx(66.0)
    assert seg.heat == pytest.approx(60.0)
    expected = glide_exergy(2.5, 90.0, 66.0, 25.0)  # 60 kW over 24 K -> CP 2.5
    assert sh.exergy == pytest.approx(expected, rel=1e-12)
    assert sh.power == pytest.approx(DEFAULT_SECOND_LAW_EFFICIENCY * expected, rel=1e-12)
    assert sh.cold_utility_with_engine == pytest.approx(60.0 - sh.power)


def test_envelope_of_constructed_pockets():
    """Cascade below the pinch built as 0, 100, 40, 90, 70 kW.

    E = min of R at and below each temperature: 0, 40, 40, 70, 70 with
    pocket closures at R = 40 (in the first interval) and R = 70 (third).
    """
    # shifted grid 200 (pinch), 180, 160, 140, 120 with interval balances
    # +100, -60, +50, -20; a cold stream above 200 creates the pinch.
    streams = [
        Stream("Cpinch", 195.0, 245.0, 1.0),  # shifted 200 -> 250: -50 (sets Q_H = 50 kW)
        Stream("Ha", 205.0, 185.0, 5.0),      # shifted 200 -> 180: +100
        Stream("Ca", 155.0, 175.0, 3.0),      # shifted 160 -> 180: -60
        Stream("Hb", 165.0, 145.0, 2.5),      # shifted 160 -> 140: +50
        Stream("Cb", 115.0, 135.0, 1.0),      # shifted 120 -> 140: -20
    ]
    res = problem_table(streams, 10.0)
    np.testing.assert_allclose(res.cascade, [50.0, 0.0, 100.0, 40.0, 90.0, 70.0], atol=1e-9)
    assert res.pinch_temps_shifted == (200.0,)

    t, e = surplus_envelope(res)
    # closures: R = 40 on 200->180 at T* = 200 - 20*0.4 = 192; R = 70 on
    # 160->140 at T* = 160 - 20*(30/50) = 148
    np.testing.assert_allclose(t, [200.0, 192.0, 180.0, 160.0, 148.0, 140.0, 120.0], atol=1e-9)
    np.testing.assert_allclose(e, [0.0, 40.0, 40.0, 40.0, 70.0, 70.0, 70.0], atol=1e-9)

    sh = surplus_heat(res, t0=25.0)
    assert [round(s.heat, 9) for s in sh.segments] == [40.0, 30.0]
    assert sh.segments[0].t_source_high == pytest.approx(205.0)
    assert sh.segments[0].t_source_low == pytest.approx(197.0)
    assert sh.segments[1].t_source_high == pytest.approx(165.0)
    assert sh.segments[1].t_source_low == pytest.approx(153.0)
    expected = glide_exergy(5.0, 205.0, 197.0, 25.0) + glide_exergy(2.5, 165.0, 153.0, 25.0)
    assert sh.exergy == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("seed", range(40))
def test_envelope_properties_random(seed):
    rng = np.random.default_rng(7000 + seed)
    streams = random_streams(rng, integer_grid=bool(seed % 2))
    res = problem_table(streams, float(rng.choice([5.0, 10.0, 20.0])))
    t, e = surplus_envelope(res)
    scale = max(res.total_hot_duty, 1.0)
    tol = 1e-9 * scale

    assert e[0] == pytest.approx(0.0, abs=tol)
    assert e[-1] == pytest.approx(res.cold_utility, abs=tol)
    assert np.all(np.diff(t) < 0.0)
    assert np.all(np.diff(e) >= -tol)  # heat only accumulates downwards

    # brute force: E(T) = min over T' <= T of the GCC, on a dense grid that
    # contains every breakpoint
    t_gcc = np.asarray(res.shifted_temps)[::-1]  # ascending
    r_gcc = np.asarray(res.cascade)[::-1]
    grid = np.unique(np.concatenate((t_gcc, t, np.linspace(t[-1], t[0], 2001))))
    grid = grid[(grid >= t[-1]) & (grid <= t[0])]
    running_min = np.minimum.accumulate(np.interp(grid, t_gcc, r_gcc))
    np.testing.assert_allclose(np.interp(grid, t[::-1], e[::-1]), running_min, atol=1e-7 * scale)

    # surplus heat integrates to the cold utility
    sh = surplus_heat(res, t0=-50.0)  # ambient below every stream: all usable
    assert sum(s.heat for s in sh.segments) == pytest.approx(res.cold_utility, abs=1e-6 * scale)
    assert sh.total_heat == pytest.approx(res.cold_utility, abs=tol)
    assert sh.usable_heat == pytest.approx(res.cold_utility, abs=1e-6 * scale)


# ----------------------------------------------------------------------
# Exergy against closed-form results
# ----------------------------------------------------------------------
def test_single_hot_stream_exergy_is_analytical():
    """One hot stream, no cold stream: the whole stream is surplus and its
    exergy is CP*((Th - Tl) - T0 ln(Th/Tl))."""
    res = problem_table([Stream("H", 200.0, 50.0, 2.0)], dtmin=10.0)
    sh = surplus_heat(res, t0=25.0, eta_second_law=1.0)
    assert sh.total_heat == pytest.approx(300.0)
    expected = glide_exergy(2.0, 200.0, 50.0, 25.0)
    assert sh.exergy == pytest.approx(expected, rel=1e-12)
    assert sh.power == pytest.approx(expected, rel=1e-12)
    # thermodynamic mean temperature Tm = Q / dS = (Th - Tl) / ln(Th/Tl)
    tm = 150.0 / math.log((200.0 + K) / (50.0 + K)) - K
    assert sh.mean_source_temp == pytest.approx(tm, rel=1e-12)
    assert sh.carnot_factor == pytest.approx(1.0 - (25.0 + K) / (tm + K), rel=1e-12)


def test_exergy_matches_numerical_quadrature():
    """Exergy = integral of (1 - T0/T) dQ along the surplus-heat profile,
    evaluated here with a midpoint rule on 4000 steps per segment."""
    rng = np.random.default_rng(9000)
    t0_c = 10.0
    checked = 0
    worst = 0.0
    for _ in range(40):
        res = problem_table(random_streams(rng), 10.0)
        sh = surplus_heat(res, t0=t0_c)
        if sh.usable_heat == 0.0:
            continue
        numeric = 0.0
        for s in sh.segments:
            if not s.usable:
                continue
            edges = np.linspace(s.t_source_low, s.t_source_high, 4001) + K
            mid = 0.5 * (edges[:-1] + edges[1:])
            numeric += float(np.sum(s.heat / 4000.0 * (1.0 - (t0_c + K) / mid)))
        assert sh.exergy == pytest.approx(numeric, rel=1e-7)
        worst = max(worst, abs(sh.exergy - numeric) / numeric)
        checked += 1
    assert checked >= 20
    assert worst < 1e-7


def test_default_efficiency_is_flagged_as_illustrative(four_streams):
    res = problem_table(four_streams, 10.0)
    default = surplus_heat(res)
    explicit = surplus_heat(res, eta_second_law=0.5)
    assert default.eta_is_default and not explicit.eta_is_default
    assert default.eta_second_law == DEFAULT_SECOND_LAW_EFFICIENCY == 0.5
    assert "illustrative" in default.summary()
    assert "illustrative" not in explicit.summary()
    assert default.power == explicit.power


def test_dtmin_does_not_change_source_temperatures_of_a_lone_stream():
    for dtmin in (0.0, 10.0, 40.0):
        sh = surplus_heat(problem_table([Stream("H", 200.0, 50.0, 2.0)], dtmin), t0=25.0)
        assert sh.segments[0].t_source_high == pytest.approx(200.0)
        assert sh.segments[-1].t_source_low == pytest.approx(50.0)


def test_engine_dt_lowers_exergy_analytically():
    res = problem_table([Stream("H", 200.0, 50.0, 2.0)], dtmin=10.0)
    sh = surplus_heat(res, t0=25.0, engine_dt=10.0)
    expected = glide_exergy(2.0, 190.0, 40.0, 25.0)  # working fluid 10 K colder
    assert sh.exergy == pytest.approx(expected, rel=1e-12)
    assert sh.exergy < surplus_heat(res, t0=25.0).exergy


def test_heat_below_ambient_is_not_usable():
    res = problem_table([Stream("H", 80.0, 10.0, 1.0)], dtmin=10.0)
    sh = surplus_heat(res, t0=25.0)
    assert sh.total_heat == pytest.approx(70.0)
    assert sh.usable_heat == pytest.approx(55.0)
    assert sh.unusable_heat == pytest.approx(15.0)
    assert sh.exergy == pytest.approx(glide_exergy(1.0, 80.0, 25.0, 25.0), rel=1e-12)
    assert [s.usable for s in sh.segments] == [True, False]
    assert sh.segments[1].exergy == 0.0


def test_min_source_temperature_cut():
    res = problem_table([Stream("H", 200.0, 50.0, 2.0)], dtmin=10.0)
    sh = surplus_heat(res, t0=25.0, min_source_temp=90.0)
    assert sh.usable_heat == pytest.approx(2.0 * 110.0)
    assert sh.exergy == pytest.approx(glide_exergy(2.0, 200.0, 90.0, 25.0), rel=1e-12)
    # the cut that binds is the larger of ambient + engine_dt and the limit
    sh2 = surplus_heat(res, t0=25.0, engine_dt=80.0, min_source_temp=90.0)
    assert sh2.usable_heat == pytest.approx(2.0 * (200.0 - 105.0))


def test_kelvin_input_gives_same_result(four_streams):
    res_c = problem_table(four_streams, 10.0)
    in_kelvin = [
        Stream(s.name, s.supply_temp + K, s.target_temp + K, s.cp) for s in four_streams
    ]
    res_k = problem_table(in_kelvin, 10.0)
    a = surplus_heat(res_c, t0=25.0)
    b = surplus_heat(res_k, t0=25.0 + K, temp_unit="K")
    c = surplus_heat(res_k, temp_unit="K")  # default ambient 298.15 K
    assert b.exergy == pytest.approx(a.exergy, rel=1e-12)
    assert c.exergy == pytest.approx(a.exergy, rel=1e-12)
    assert b.segments[0].t_source_high == pytest.approx(90.0 + K)


@pytest.mark.parametrize("seed", range(20))
def test_second_law_bounds_random(seed):
    rng = np.random.default_rng(8000 + seed)
    res = problem_table(random_streams(rng), 10.0)
    sh = surplus_heat(res, t0=15.0, eta_second_law=0.6, engine_dt=5.0)
    assert 0.0 <= sh.usable_heat <= sh.total_heat + 1e-9
    assert sh.power == pytest.approx(0.6 * sh.exergy)
    assert sh.exergy >= 0.0
    if sh.usable_heat > 0.0:
        t_max = max(s.t_source_high for s in sh.segments if s.usable) - 5.0 + K
        carnot = 1.0 - (15.0 + K) / t_max
        assert sh.exergy <= sh.usable_heat * carnot + 1e-9
        assert sh.thermal_efficiency <= 0.6 * carnot + 1e-12
        for s in sh.segments:
            assert s.exergy >= 0.0


# ----------------------------------------------------------------------
# Edge cases and validation
# ----------------------------------------------------------------------
def test_no_cold_utility_means_no_surplus():
    streams = [Stream("H", 200.0, 150.0, 1.0), Stream("C", 20.0, 120.0, 2.0)]
    res = problem_table(streams, 10.0)
    assert res.cold_utility == 0.0
    sh = surplus_heat(res)
    assert sh.total_heat == 0.0 and sh.power == 0.0 and sh.segments == ()
    assert math.isnan(sh.mean_source_temp)
    assert "no surplus heat" in sh.table()


def test_surplus_starts_below_the_lowest_pinch():
    """With two pinches the region between them is self-sufficient."""
    streams = [
        Stream("C", 55.0, 95.0, 1.0),
        Stream("Ha", 95.0, 85.0, 2.0),
        Stream("Hb", 75.0, 65.0, 1.5),
    ]
    res = problem_table(streams, 10.0)
    assert res.pinch_temps_shifted == (90.0, 70.0)
    t, e = surplus_envelope(res)
    np.testing.assert_allclose(t, [70.0, 60.0])
    np.testing.assert_allclose(e, [0.0, 5.0])
    sh = surplus_heat(res, t0=25.0)
    assert sh.segments[0].t_source_high == pytest.approx(75.0)
    assert sh.total_heat == pytest.approx(5.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(eta_second_law=1.5),
        dict(eta_second_law=-0.1),
        dict(engine_dt=-1.0),
        dict(t0=-300.0),
        dict(temp_unit="F"),
    ],
)
def test_invalid_arguments(four_streams, kwargs):
    res = problem_table(four_streams, 10.0)
    with pytest.raises(ValueError):
        surplus_heat(res, **kwargs)


def test_tables_and_dict_render(four_streams):
    sh = surplus_heat(problem_table(four_streams, 10.0), t0=25.0, min_source_temp=70.0)
    assert "usable" in sh.table()
    assert "Power target" in sh.summary()
    d = sh.to_dict()
    assert d["total_surplus_heat_kW"] == pytest.approx(60.0)
    assert d["usable_heat_kW"] == pytest.approx(2.5 * 20.0)
