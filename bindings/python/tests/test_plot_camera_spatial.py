# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import runpy
import subprocess
import sys
from pathlib import Path

import pytest


SCRIPT = Path(__file__).resolve().parents[3] / "tests/reference/plot_camera_spatial.py"
HEADER = ("level", "view", "species", "low_mev", "high_mev", "rr_per_s", "rr_se_per_s",
          "previous_level", "shift_per_s", "shift_se_per_s", "mc_per_s", "mc_se_per_s", "z",
          "repeat_per_s", "repeat_se_per_s", "repeat_z")


@pytest.fixture
def comparison_rows(axes_only):
    last_level, last_previous = ("x2", "base") if axes_only else ("x2z2", "z2")
    rows = []
    for view, factor in (("upper", 1.0), ("lower", .5)):
        for species, bands in (
            ("neutron", [(0.1, 10, .4), (10, 14, .1), (14, 14.2, 2.4)]),
            ("photon", [(0.1, .5, .15), (.5, 2, .5), (2, 20, .25)]),
        ):
            for index, (low, high, rate) in enumerate(bands):
                base = factor * rate
                first = base * (-.20 + .19 * index)
                second = base * (.08 - .09 * index)
                channel = (view, species, low, high)
                last_base = base if axes_only else base + first
                for level, rr, previous, shift, se in (
                    ("base", base, "", "", ""),
                    ("z2", base + first, "base", first, .04 * base),
                    (last_level, last_base + second, last_previous, second, .02 * base),
                ):
                    rows.append(dict(zip(HEADER, (level, *channel, rr, .3 * base, previous, shift, se,
                                                  rr * 1.1, "", "", rr * 1.2, "", ""))))
    return rows[::-1]


@pytest.fixture(params=[False, True], ids=["sequential", "axes-only"])
def axes_only(request):
    return request.param


def write_comparison(tmp_path, rows):
    path = tmp_path / "comparison.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=HEADER)
        writer.writeheader()
        writer.writerows(rows)
    return path


@pytest.fixture
def plot_script(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    return runpy.run_path(str(SCRIPT))


def test_base_normalized_shifts(tmp_path, comparison_rows, plot_script, axes_only):
    shifts = plot_script["read_comparison"](write_comparison(tmp_path, comparison_rows), axes_only=axes_only)
    last_level = "x2" if axes_only else "x2z2"
    assert len(shifts) == 24
    assert shifts["z2", "upper", "neutron", .1, 10] == pytest.approx((-20, 4))
    assert shifts[last_level, "upper", "neutron", .1, 10] == pytest.approx((8, 2))
    assert shifts["z2", "lower", "photon", 2, 20] == pytest.approx((18, 4))
    assert shifts[last_level, "lower", "photon", 2, 20] == pytest.approx((-10, 2))


def test_spatial_figure(tmp_path, comparison_rows, plot_script, axes_only):
    pytest.importorskip("matplotlib")
    shifts = plot_script["read_comparison"](write_comparison(tmp_path, comparison_rows), axes_only=axes_only)
    fig = plot_script["make_figure"](shifts, axes_only=axes_only)
    fig.canvas.draw()
    direction = "Each refined mesh minus base" if axes_only else "Current mesh minus previous mesh"
    assert any(label.get_text().startswith(direction) for label in fig.texts)
    assert [label.get_text() for label in fig.legends[0].get_texts()] == [
        "base → z2", "base → x2" if axes_only else "z2 → x2z2"
    ]
    neutron, photon = fig.axes
    assert neutron.get_xlim() == photon.get_xlim()
    assert neutron.get_ylim() == photon.get_ylim()
    for ax, bands in (
        (neutron, ("[0.1, 10)", "[10, 14)", "[14, 14.2)")),
        (photon, ("[0.1, 0.5)", "[0.5, 2)", "[2, 20)")),
    ):
        assert [label.get_text() for label in ax.get_yticklabels()] == [
            f"{view}  ·  {band}" for view in ("Upper", "Lower") for band in bands
        ]
        assert len(ax.containers) == 12
        assert tuple(ax.lines[0].get_xdata()) == (0, 0)
    first, second = neutron.containers[:2]
    for interval, point, endpoints in (
        (first, -20, [-24, -16]),
        (second, 8, [6, 10]),
    ):
        assert interval.lines[0].get_xdata()[0] == pytest.approx(point)
        segment, = interval.lines[2][0].get_segments()
        assert segment[:, 0] == pytest.approx(endpoints)
    assert first.lines[0].get_ydata()[0] < 0 < second.lines[0].get_ydata()[0]


def test_spatial_cli(tmp_path, comparison_rows, axes_only):
    pytest.importorskip("matplotlib")
    comparison = write_comparison(tmp_path, comparison_rows)
    png = tmp_path / "spatial.png"
    options = ["--axes-only"] if axes_only else []
    result = subprocess.run([sys.executable, str(SCRIPT), *options, str(comparison), str(png)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    content = png.read_bytes()
    assert content.startswith(b"\x89PNG\r\n\x1a\n")
    assert int.from_bytes(content[16:20], byteorder="big") >= 1600
    assert int.from_bytes(content[20:24], byteorder="big") >= 900


@pytest.mark.parametrize(("problem", "message"), [
    ("missing", "missing channel"),
    ("duplicate", "duplicate channel"),
    ("zero_base", "base RR rate must be positive"),
    ("wrong_previous", "expected previous level"),
    ("wrong_schedule", "unexpected channel"),
    ("invalid_se", "paired standard error must be nonnegative"),
])
def test_invalid_spatial_comparison(tmp_path, comparison_rows, plot_script, axes_only, problem, message):
    if problem == "missing":
        comparison_rows.pop()
    elif problem == "duplicate":
        comparison_rows.append(comparison_rows[-1])
    elif problem == "wrong_schedule":
        axes_only = not axes_only
    else:
        level, field, value = {
            "zero_base": ("base", "rr_per_s", 0),
            "wrong_previous": (("x2", "previous_level", "z2") if axes_only else
                               ("x2z2", "previous_level", "base")),
            "invalid_se": ("z2", "shift_se_per_s", -.01),
        }[problem]
        row = next(row for row in comparison_rows if row["level"] == level)
        row[field] = value
    comparison = write_comparison(tmp_path, comparison_rows)
    with pytest.raises(ValueError, match=message):
        plot_script["read_comparison"](comparison, axes_only=axes_only)
