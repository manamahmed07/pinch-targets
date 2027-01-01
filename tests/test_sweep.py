"""dTmin sweep."""

from __future__ import annotations

import numpy as np
import pytest

from pinchtargets import dtmin_sweep, problem_table

from conftest import random_streams


def test_four_stream_sweep_hand_values(four_streams):
    """Hand-computed targets of the four-stream problem.

    dTmin = 20 K: shifted temperatures 160,150,145,140,90,50,30,20 C and
    interval balances +30,-5,-15,-75,+100,-10,+15 kW give Q_H = 65 kW,
    Q_C = 105 kW and a pinch at T* = 90 C.
    """
    sw = dtmin_sweep(four_streams, [0.0, 5.0, 10.0, 20.0])
    np.testing.assert_allclose(sw.hot_utility, [0.0, 0.0, 20.0, 65.0], atol=1e-9)
    np.testing.assert_allclose(sw.cold_utility, [40.0, 40.0, 60.0, 105.0], atol=1e-9)
    np.testing.assert_allclose(sw.heat_recovery, [470.0, 470.0, 450.0, 405.0], atol=1e-9)
    assert np.isnan(sw.pinch_shifted[0]) and np.isnan(sw.pinch_shifted[1])
    np.testing.assert_allclose(sw.pinch_shifted[2:], [85.0, 90.0])
    np.testing.assert_allclose(sw.pinch_hot[2:], [90.0, 100.0])
    np.testing.assert_allclose(sw.pinch_cold[2:], [80.0, 80.0])
    assert list(sw.n_pinches) == [0, 0, 1, 1]
    assert "none" in sw.table()


def test_sweep_matches_single_runs(four_streams):
    values = [3.0, 10.0, 17.0]
    sw = dtmin_sweep(four_streams, values)
    for i, d in enumerate(values):
        res = problem_table(four_streams, d)
        assert sw.hot_utility[i] == res.hot_utility
        assert sw.cold_utility[i] == res.cold_utility


@pytest.mark.parametrize("seed", range(30))
def test_utilities_non_decreasing_with_dtmin(seed):
    rng = np.random.default_rng(3000 + seed)
    streams = random_streams(rng, integer_grid=bool(seed % 2))
    grid = np.linspace(0.0, 60.0, 61)
    sw = dtmin_sweep(streams, grid)
    scale = max(sum(s.duty for s in streams), 1.0)
    assert np.all(np.diff(sw.hot_utility) >= -1e-9 * scale)
    assert np.all(np.diff(sw.cold_utility) >= -1e-9 * scale)
    assert np.all(np.diff(sw.heat_recovery) <= 1e-9 * scale)
    # the difference of the utilities does not depend on dTmin
    diff = sw.cold_utility - sw.hot_utility
    np.testing.assert_allclose(diff, diff[0], atol=1e-9 * scale)


def test_empty_sweep_rejected(four_streams):
    with pytest.raises(ValueError):
        dtmin_sweep(four_streams, [])
