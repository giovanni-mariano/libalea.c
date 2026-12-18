# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import json
import runpy
import subprocess
import sys
from pathlib import Path

import pytest


SCRIPT = Path(__file__).resolve().parents[3] / "tests/reference/plot_camera_spatial_attempts.py"


@pytest.fixture
def plot_script(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    return runpy.run_path(str(SCRIPT))


@pytest.fixture
def records(plot_script):
    attempts = []
    for seed in range(9401, 9409):
        scale = seed - 9400
        for level, factor in (("base", 1), ("z2", 1.1 + .2 / scale), ("x2", .88), ("x2z2", 1)):
            rates = []
            for index, (view, species, (low, high)) in enumerate(plot_script["CHANNELS"], 1):
                direct = 30 if species == "neutron" and low == 14 else 0
                scattered = factor * scale * index
                rates.append(dict(view=view, species=species, low_mev=low, high_mev=high,
                                  direct_per_s=direct, scattered_per_s=scattered,
                                  total_per_s=direct + scattered))
            attempts.append(dict(level=level, seed=seed, ray_count=32768, status="ok", rates=rates[::-1]))
    return attempts[::-1]


def write_attempts(tmp_path, records):
    path = tmp_path / "attempts.jsonl"
    path.write_text("".join(json.dumps(record) + "\n" for record in records), encoding="utf-8")
    return path


def test_complete_attempts(tmp_path, records, plot_script):
    attempts = plot_script["read_attempts"](write_attempts(tmp_path, records))
    assert len(attempts) == 32
    for channel in (("upper", "neutron", (14, 14.2)), ("lower", "photon", (.5, 2))):
        for seed in (9401, 9408):
            base = attempts["base", seed]
            for level, shift in (("z2", 10 + 20 / (seed - 9400)), ("x2", -12), ("x2z2", 0)):
                assert plot_script["paired_shift"](base, attempts[level, seed], channel) == pytest.approx(shift)


def test_incomplete_heatmaps(tmp_path, records, plot_script):
    pytest.importorskip("matplotlib")
    by_case = {(record["level"], record["seed"]): record for record in records}
    del by_case["x2z2", 9408]
    del by_case["base", 9405]
    by_case["z2", 9406]["status"] = "invalid"
    by_case["base", 9407]["status"] = "nonconverged"
    by_case["base", 9401]["rates"][-1]["scattered_per_s"] = 0
    by_case["x2", 9402]["rates"].pop()
    attempts = plot_script["read_attempts"](write_attempts(tmp_path, by_case.values()))
    fig = plot_script["make_figure"](attempts)
    fig.canvas.draw()

    z2, x2, x2z2, colorbar = fig.axes
    for ax, title in zip((z2, x2, x2z2), ("z2 vs base", "x2 vs base", "x2z2 vs base")):
        assert ax.get_title(loc="left") == title
        assert [label.get_text() for label in ax.get_xticklabels()] == [f"{i:02d}" for i in range(1, 9)]
        image, = ax.images
        assert image.get_array().shape == (12, 8)
        assert image.get_clim() == pytest.approx((-30, 30))
        assert image.get_array().mask[:, [4, 6]].all()
    assert len(z2.get_yticklabels()) == 12
    assert z2.get_yticklabels()[0].get_text() == "Upper neutron  ·  [0.1, 10)"
    assert z2.get_yticklabels()[-1].get_text() == "Lower photon  ·  [2, 20)"

    for ax, row, col, mark in ((z2, 0, 0, "!"), (x2, 0, 1, "–"), (z2, 4, 5, "×"),
                               (x2, 2, 6, "N"), (x2z2, 11, 7, "–")):
        assert ax.images[0].get_array().mask[row, col]
        assert any(text.get_position() == (col, row) and text.get_text() == mark for text in ax.texts)
    assert x2z2.images[0].get_array()[1, 0] == 0

    renderer = fig.canvas.get_renderer()
    note = next(text for text in fig.texts if text.get_text().startswith("Gray cells"))
    gap = colorbar.xaxis.label.get_window_extent(renderer).y0 - note.get_window_extent(renderer).y1
    assert gap / fig.dpi >= .1


@pytest.mark.parametrize(("problem", "message"), [
    ("duplicate", "duplicate solve"),
    ("ray_count", "unexpected solve schedule"),
    ("rate", "invalid scattered rate"),
])
def test_invalid_attempts(tmp_path, records, plot_script, problem, message):
    if problem == "duplicate":
        records.append(records[0])
    elif problem == "ray_count":
        records[0]["ray_count"] = 4096
    else:
        records[0]["rates"][0]["scattered_per_s"] = -1
    with pytest.raises(ValueError, match=message):
        plot_script["read_attempts"](write_attempts(tmp_path, records))


def test_attempt_plot_cli(tmp_path, records):
    pytest.importorskip("matplotlib")
    path = write_attempts(tmp_path, records[1:])
    png = tmp_path / "attempts.png"
    result = subprocess.run([sys.executable, str(SCRIPT), str(path), str(png)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
