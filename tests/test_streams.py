"""Stream data model and file loaders."""

from __future__ import annotations

import json

import numpy as np
import pytest

from pinchtargets import (
    Stream,
    load_streams,
    load_streams_csv,
    load_streams_json,
    streams_from_records,
)


def test_hot_and_cold_classification():
    hot = Stream("H", 170, 60, 3.0)
    cold = Stream("C", 20, 135, 2.0)
    assert hot.is_hot and not hot.is_cold and hot.kind == "hot"
    assert cold.is_cold and not cold.is_hot and cold.kind == "cold"
    assert hot.duty == pytest.approx(330.0)
    assert cold.duty == pytest.approx(230.0)
    assert (hot.t_low, hot.t_high) == (60.0, 170.0)


def test_from_duty_gives_cp():
    s = Stream.from_duty("H", 200.0, 100.0, duty=500.0)
    assert s.cp == pytest.approx(5.0)
    assert s.duty == pytest.approx(500.0)


def test_shifted_temperatures_global_and_individual():
    hot = Stream("H", 170, 60, 3.0)
    cold = Stream("C", 20, 135, 2.0)
    assert hot.shifted(10.0) == (55.0, 165.0)
    assert cold.shifted(10.0) == (25.0, 140.0)
    gas = Stream("G", 300, 100, 1.0, dt_contribution=15.0)
    assert gas.shifted(10.0) == (85.0, 285.0)  # own contribution overrides dTmin/2


def test_numpy_scalars_are_accepted():
    s = Stream("H", np.float64(100.0), np.int64(50), np.float32(2.0))
    assert isinstance(s.cp, float) and s.duty == pytest.approx(100.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(supply_temp=100.0, target_temp=100.0, cp=1.0),  # isothermal
        dict(supply_temp=100.0, target_temp=50.0, cp=0.0),
        dict(supply_temp=100.0, target_temp=50.0, cp=-1.0),
        dict(supply_temp=float("nan"), target_temp=50.0, cp=1.0),
        dict(supply_temp=100.0, target_temp=50.0, cp=float("inf")),
        dict(supply_temp=100.0, target_temp=50.0, cp=1.0, dt_contribution=-1.0),
    ],
)
def test_invalid_streams_rejected(kwargs):
    with pytest.raises(ValueError):
        Stream("bad", **kwargs)


def test_non_numeric_rejected():
    with pytest.raises(TypeError):
        Stream("bad", "100", 50.0, 1.0)  # type: ignore[arg-type]


def test_csv_loader(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text(
        "# comment line\n"
        "Name, Ts [C], Tt [C], CP [kW/K], duty, dt_contribution\n"
        "H1, 170, 60, 3.0, , \n"
        "\n"
        "H2, 150, 30, , 180, \n"
        "C1, 20, 135, 2.0, 230, 7.5\n",
        encoding="utf-8",
    )
    streams = load_streams_csv(p)
    assert [s.name for s in streams] == ["H1", "H2", "C1"]
    assert streams[0].cp == 3.0
    assert streams[1].cp == pytest.approx(1.5)  # derived from duty
    assert streams[2].dt_contribution == 7.5
    assert streams[0].dt_contribution is None
    assert load_streams(p) == streams


def test_json_loader_both_layouts(tmp_path):
    records = [
        {"name": "H1", "supply_temp": 170, "target_temp": 60, "cp": 3.0},
        {"name": "C1", "Ts": 20, "Tt": 135, "duty": 230.0},
    ]
    p1 = tmp_path / "a.json"
    p1.write_text(json.dumps(records), encoding="utf-8")
    p2 = tmp_path / "b.json"
    p2.write_text(json.dumps({"streams": records}), encoding="utf-8")
    s1 = load_streams_json(p1)
    s2 = load_streams(p2)
    assert s1 == s2
    assert s1[1].cp == pytest.approx(2.0)


def test_inconsistent_cp_and_duty_rejected():
    with pytest.raises(ValueError, match="inconsistent"):
        streams_from_records(
            [{"name": "H", "supply_temp": 100, "target_temp": 50, "cp": 2.0, "duty": 500}]
        )


def test_missing_cp_and_duty_rejected():
    with pytest.raises(ValueError, match="cp"):
        streams_from_records([{"name": "H", "supply_temp": 100, "target_temp": 50}])


def test_unsupported_extension(tmp_path):
    p = tmp_path / "s.xlsx"
    p.write_text("x")
    with pytest.raises(ValueError):
        load_streams(p)
