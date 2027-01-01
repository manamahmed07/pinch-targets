"""Command-line interface and optional plotting helpers."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from pinchtargets.cli import main

ROOT = Path(__file__).resolve().parents[1]
FOUR_CSV = ROOT / "examples" / "data" / "four_stream.csv"
FOUR_JSON = ROOT / "examples" / "data" / "four_stream.json"


def test_cli_prints_targets_and_problem_table(capsys):
    assert main([str(FOUR_CSV), "--dtmin", "10"]) == 0
    out = capsys.readouterr().out
    assert "Minimum hot utility        : 20.000 kW" in out
    assert "Minimum cold utility       : 60.000 kW" in out
    assert "shifted 85.00 C (hot 90.00 C / cold 80.00 C)" in out
    assert "Problem table" in out
    assert "-82.500" in out and "+75.000" in out


def test_cli_json_output(capsys):
    assert main([str(FOUR_JSON), "--dtmin", "10", "--surplus", "--sweep", "10", "20", "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["hot_utility_kW"] == pytest.approx(20.0)
    assert data["cold_utility_kW"] == pytest.approx(60.0)
    assert data["pinch_shifted_C"] == [85.0]
    assert data["surplus"]["total_surplus_heat_kW"] == pytest.approx(60.0)
    assert data["sweep"]["hot_utility_kW"] == pytest.approx([20.0, 65.0])


def test_cli_surplus_and_sweep_tables(capsys):
    code = main(
        [str(FOUR_CSV), "--surplus", "--t0", "25", "--eta", "0.4", "--sweep", "5", "10"]
    )
    assert code == 0
    out = capsys.readouterr().out
    assert "dTmin sweep" in out
    assert "Power target" in out
    assert "Second-law efficiency      : 0.4" in out


def test_cli_reports_missing_file(capsys, tmp_path):
    assert main([str(tmp_path / "nope.csv")]) == 2
    assert "error" in capsys.readouterr().err


def test_cli_reports_bad_data(capsys, tmp_path):
    p = tmp_path / "bad.csv"
    p.write_text("name,supply_temp,target_temp,cp\nH1,100,100,2\n", encoding="utf-8")
    assert main([str(p)]) == 2
    assert "Isothermal" in capsys.readouterr().err


def test_module_entry_point():
    env = dict(os.environ)
    env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
    proc = subprocess.run(
        [sys.executable, "-m", "pinchtargets", str(FOUR_CSV), "--dtmin", "10"],
        capture_output=True,
        text=True,
        env=env,
        timeout=60,
    )
    assert proc.returncode == 0, proc.stderr
    assert "Minimum hot utility        : 20.000 kW" in proc.stdout


def test_plot_helpers_run(four_streams, tmp_path):
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from pinchtargets import problem_table
    from pinchtargets.plotting import plot_composite_curves, plot_grand_composite

    res = problem_table(four_streams, 10.0)
    fig, axes = plt.subplots(1, 2)
    ax1 = plot_composite_curves(res, ax=axes[0])
    ax2 = plot_grand_composite(res, ax=axes[1])
    assert len(ax1.lines) == 2
    assert len(ax2.lines) >= 2
    out = tmp_path / "p.png"
    fig.savefig(out)
    plt.close(fig)
    assert out.stat().st_size > 0
