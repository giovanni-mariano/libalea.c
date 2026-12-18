# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import runpy
import subprocess
import sys
from pathlib import Path

import pytest


SCRIPT = Path(__file__).resolve().parents[3] / "tests/reference/plot_camera_spectrum.py"
HEADER = ("view", "species", "low_mev", "high_mev", "mc_per_s", "mc_se_per_s",
          "rr_per_s", "rr_se_per_s", "difference_per_s", "combined_se_per_s", "z",
          "order_shift_per_s", "order_shift_se_per_s")


@pytest.fixture
def comparison_rows():
    rows = []
    for view, factor in (("upper", 1), ("lower", .95)):
        for species, windows in (
            ("neutron", [(0.1, 10, .37, .04), (10, 14, .09, .01), (14, 14.2, 2.4, .13)]),
            ("photon", [(0.1, .5, 0, None), (.5, 2, .08, .1), (2, 20, .24, .03)]),
        ):
            for low, high, rate, se in windows:
                # The signed comparison columns are provided by the upstream CSV.
                rows.append([view, species, low, high, rate * factor, se,
                             rate * .91 * factor + .01, .008, "", "", "", -.002, .001])
    return rows[::-1]


def write_comparison(tmp_path, rows):
    path = tmp_path / "comparison.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADER)
        writer.writerows(rows)
    return path


@pytest.fixture
def plot_script(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    return runpy.run_path(str(SCRIPT))


def test_spectrum_cli(tmp_path, comparison_rows):
    pytest.importorskip("matplotlib")
    comparison = write_comparison(tmp_path, comparison_rows)
    png = tmp_path / "spectrum.png"
    result = subprocess.run([sys.executable, str(SCRIPT), str(comparison), str(png)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    content = png.read_bytes()
    assert content.startswith(b"\x89PNG\r\n\x1a\n")
    width = int.from_bytes(content[16:20], byteorder="big")
    height = int.from_bytes(content[20:24], byteorder="big")
    assert width >= 1600 and height >= 1000


def test_spectrum_intervals(tmp_path, comparison_rows, plot_script):
    matplotlib = pytest.importorskip("matplotlib")
    comparison = write_comparison(tmp_path, comparison_rows)
    fig = plot_script["make_figure"](plot_script["read_comparison"](comparison))
    fig.canvas.draw()
    upper_n, upper_p, lower_n, lower_p = fig.axes
    for top, bottom, scale, bands in (
        (upper_n, lower_n, "log", ["[0.1, 10)", "[10, 14)", "[14, 14.2)"]),
        (upper_p, lower_p, "linear", ["[0.1, 0.5)", "[0.5, 2)", "[2, 20)"]),
    ):
        assert top.get_xscale() == bottom.get_xscale() == scale
        assert top.get_xlim() == bottom.get_xlim()
        for ax in (top, bottom):
            assert [tick.get_text() for tick in ax.get_yticklabels()] == bands
            assert ax.yaxis_inverted()
            assert len(ax.containers) == 6

    missing, rr, wide = upper_p.containers[:3]
    marker = missing.lines[0]
    assert marker.get_xdata()[0] == 0
    assert matplotlib.colors.to_rgba(marker.get_markerfacecolor()) == (1, 1, 1, 1)
    assert not missing.has_xerr
    assert rr.has_xerr
    segment, = wide.lines[2][0].get_segments()
    assert segment[:, 0] == pytest.approx([.08 - .1, .08 + .1])
    assert upper_p.get_xlim()[0] < segment[0, 0]


@pytest.mark.parametrize(("problem", "message"), [
    ("missing", "missing band"),
    ("duplicate", "duplicate band"),
    ("window", "unexpected band"),
    ("invalid_se", "mc_se_per_s must be nonnegative"),
])
def test_bad_comparison(tmp_path, comparison_rows, plot_script, problem, message):
    row = comparison_rows.pop()
    comparison_rows.extend({
        "missing": [],
        "duplicate": [row, row],
        "window": [row[:3] + [10.1] + row[4:]],
        "invalid_se": [row[:5] + [-1] + row[6:]],
    }[problem])
    comparison = write_comparison(tmp_path, comparison_rows)
    with pytest.raises(ValueError, match=message):
        plot_script["read_comparison"](comparison)
