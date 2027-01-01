"""Shared fixtures and helpers for the test suite."""

from __future__ import annotations

import numpy as np
import pytest

from pinchtargets import Stream


@pytest.fixture
def four_streams() -> list[Stream]:
    """Four-stream problem from Kemp (2007); temperatures in C, CP in kW/K."""
    return [
        Stream("H1", 170.0, 60.0, 3.0),
        Stream("H2", 150.0, 30.0, 1.5),
        Stream("C1", 20.0, 135.0, 2.0),
        Stream("C2", 80.0, 140.0, 4.0),
    ]


def random_streams(rng: np.random.Generator, integer_grid: bool = True) -> list[Stream]:
    """A random mix of hot and cold streams.

    With ``integer_grid`` temperatures fall on a 5 K grid so that coincident
    stream end temperatures (a common source of edge cases) occur often.
    """
    n_hot = int(rng.integers(1, 5))
    n_cold = int(rng.integers(1, 5))
    streams: list[Stream] = []
    for kind, count in (("H", n_hot), ("C", n_cold)):
        for i in range(count):
            if integer_grid:
                a, b = rng.choice(np.arange(20, 405, 5), size=2, replace=False)
            else:
                a, b = rng.uniform(20.0, 400.0, size=2)
                if abs(a - b) < 1.0:
                    b = a + 5.0
            hi, lo = float(max(a, b)), float(min(a, b))
            cp = float(np.round(rng.uniform(0.5, 10.0), 2))
            if kind == "H":
                streams.append(Stream(f"H{i + 1}", hi, lo, cp))
            else:
                streams.append(Stream(f"C{i + 1}", lo, hi, cp))
    return streams
