"""Composite curves, grand composite curve and closest approach."""

from __future__ import annotations

import numpy as np
import pytest

from pinchtargets import (
    Stream,
    composite_curves,
    grand_composite_curve,
    minimum_approach,
    problem_table,
)

from conftest import random_streams


def test_four_stream_composite_arrays(four_streams):
    """Hand-computed composite curves of the Kemp four-stream problem.

    Hot: 30-60 C CP 1.5, 60-150 C CP 4.5, 150-170 C CP 3.0.
    Cold: 20-80 C CP 2.0, 80-135 C CP 6.0, 135-140 C CP 4.0, offset Q_C = 60 kW.
    """
    cc = composite_curves(problem_table(four_streams, 10.0))
    np.testing.assert_allclose(cc.hot_T, [30, 60, 150, 170])
    np.testing.assert_allclose(cc.hot_H, [0, 45, 450, 510])
    np.testing.assert_allclose(cc.cold_T, [20, 80, 135, 140])
    np.testing.assert_allclose(cc.cold_H, [60, 180, 510, 530])
    assert not cc.shifted


def test_four_stream_closest_approach_is_dtmin_at_pinch(four_streams):
    res = problem_table(four_streams, 10.0)
    gap = minimum_approach(composite_curves(res))
    assert gap.delta_t == pytest.approx(10.0, abs=1e-9)
    assert gap.t_hot == pytest.approx(90.0)
    assert gap.t_cold == pytest.approx(80.0)
    assert gap.enthalpy == pytest.approx(180.0)

    shifted = minimum_approach(composite_curves(res, shifted=True))
    assert shifted.delta_t == pytest.approx(0.0, abs=1e-9)
    assert shifted.t_hot == pytest.approx(85.0)
    assert shifted.t_cold == pytest.approx(85.0)


@pytest.mark.parametrize("dtmin", [10.0, 12.5, 20.0, 30.0])
def test_four_stream_approach_tracks_dtmin(four_streams, dtmin):
    res = problem_table(four_streams, dtmin)
    assert not res.is_threshold
    assert minimum_approach(composite_curves(res)).delta_t == pytest.approx(dtmin, abs=1e-9)


def _streams_touch_at_a_pinch(res) -> bool:
    """True if hot and cold streams are both present next to some pinch.

    Only then do the composite curves actually meet at the pinch.  A zero of
    the cascade can also occur in a temperature range where one kind of
    stream is absent (e.g. all remaining hot streams are colder than every
    cold stream); the curves then stay further apart than dTmin.
    """
    for k in res.pinch_indices:
        for iv in (res.intervals[k - 1], res.intervals[k]):
            if iv.cp_hot > 0.0 and iv.cp_cold > 0.0:
                return True
    return False


def test_closest_approach_random_problems():
    """Actual curves never come closer than dTmin and reach exactly dTmin at a
    pinch; shifted curves touch (gap 0) there."""
    rng = np.random.default_rng(2024)
    n_contact = 0
    n_threshold = 0
    for case in range(300):
        streams = random_streams(rng, integer_grid=bool(case % 2))
        dtmin = float(rng.choice([5.0, 10.0, 20.0, 35.0]))
        res = problem_table(streams, dtmin)
        gap = minimum_approach(composite_curves(res))
        gap_shifted = minimum_approach(composite_curves(res, shifted=True))
        if np.isnan(gap.delta_t):
            # no enthalpy overlap: no heat recovery at all
            assert res.heat_recovery == pytest.approx(0.0, abs=1e-6)
            continue
        assert gap.delta_t >= dtmin - 1e-7
        assert gap_shifted.delta_t >= -1e-7
        assert gap.delta_t - gap_shifted.delta_t == pytest.approx(dtmin, abs=1e-7)
        if _streams_touch_at_a_pinch(res):
            n_contact += 1
            assert gap.delta_t == pytest.approx(dtmin, abs=1e-7)
            assert gap_shifted.delta_t == pytest.approx(0.0, abs=1e-7)
        if res.is_threshold:
            n_threshold += 1
    # make sure both branches were really exercised
    assert n_contact >= 50
    assert n_threshold >= 20


@pytest.mark.parametrize("seed", range(20))
def test_composite_end_points(seed):
    rng = np.random.default_rng(500 + seed)
    streams = random_streams(rng)
    res = problem_table(streams, 10.0)
    cc = composite_curves(res)
    scale = max(res.total_hot_duty, res.total_cold_duty)
    assert cc.hot_H[0] == 0.0
    assert cc.hot_H[-1] == pytest.approx(res.total_hot_duty, abs=1e-9 * scale)
    assert cc.cold_H[0] == pytest.approx(res.cold_utility, abs=1e-9 * scale)
    # cold curve overshoots the hot curve by the hot utility
    assert cc.cold_H[-1] - cc.hot_H[-1] == pytest.approx(res.hot_utility, abs=1e-9 * scale)
    assert np.all(np.diff(cc.hot_T) > 0) and np.all(np.diff(cc.cold_T) > 0)
    assert np.all(np.diff(cc.hot_H) >= 0) and np.all(np.diff(cc.cold_H) >= 0)
    assert cc.hot_T[0] == min(s.t_low for s in res.hot_streams)
    assert cc.hot_T[-1] == max(s.t_high for s in res.hot_streams)


def test_composite_with_temperature_gap_has_vertical_step():
    streams = [
        Stream("H1", 200.0, 150.0, 2.0),
        Stream("H2", 100.0, 50.0, 1.0),
        Stream("C", 20.0, 60.0, 1.0),
    ]
    cc = composite_curves(problem_table(streams, 10.0))
    np.testing.assert_allclose(cc.hot_T, [50, 100, 150, 200])
    np.testing.assert_allclose(cc.hot_H, [0, 50, 50, 150])  # step between 100 and 150 C


def test_gcc_ends_equal_utility_targets(four_streams):
    res = problem_table(four_streams, 10.0)
    t, r = grand_composite_curve(res)
    assert r[0] == pytest.approx(res.hot_utility) == pytest.approx(20.0)
    assert r[-1] == pytest.approx(res.cold_utility) == pytest.approx(60.0)
    np.testing.assert_allclose(t, [165, 145, 140, 85, 55, 25])
    np.testing.assert_allclose(r, [20, 80, 82.5, 0, 75, 60])
    assert np.all(np.diff(t) < 0)


@pytest.mark.parametrize("seed", range(20))
def test_gcc_ends_equal_utility_targets_random(seed):
    rng = np.random.default_rng(900 + seed)
    res = problem_table(random_streams(rng), float(rng.choice([5.0, 10.0, 25.0])))
    t, r = grand_composite_curve(res)
    assert r[0] == pytest.approx(res.hot_utility)
    assert r[-1] == pytest.approx(res.cold_utility)
    assert r.min() == 0.0
    assert len(t) == len(r) == len(res.intervals) + 1


def test_gcc_equals_horizontal_gap_between_shifted_composites(four_streams):
    """R(T*) = H_cold(T*) - H_hot(T*) for the shifted composite curves."""
    res = problem_table(four_streams, 10.0)
    cc = composite_curves(res, shifted=True)
    t, r = grand_composite_curve(res)
    h_hot = np.interp(t, cc.hot_T, cc.hot_H)
    h_cold = np.interp(t, cc.cold_T, cc.cold_H)
    np.testing.assert_allclose(h_cold - h_hot, r, atol=1e-9)


def test_minimum_approach_without_overlap_is_nan():
    only_hot = problem_table([Stream("H", 100.0, 50.0, 1.0)], 10.0)
    assert np.isnan(minimum_approach(composite_curves(only_hot)).delta_t)
