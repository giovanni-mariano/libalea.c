# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Independent line geometry and convergence checks for the D037 notebook."""
import importlib
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope="module")
def cv():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[3] / "examples/python"))
        yield importlib.import_module("camera_validation")


def test_axis_and_aperture_limits(cv):
    raw, block, panel = cv._paths(3., 0., .45, 0., .45)
    assert raw == pytest.approx(1e6 * .13**2 / (4 * 3.7**2))
    assert block == panel == 0
    assert cv._paths(3., 0., -.9, 0., .45)[0] == 0
    assert cv._paths(-5., 0., .45, 0., .45)[0] == 0


def test_partial_chords_and_penetration(cv):
    # A horizontal transverse slope of 0.2 exits the bore 1.45 cm from the disk.
    raw, block, panel = cv._paths(3., .74, .45, 0., .45)
    assert block == pytest.approx(.25*np.sqrt(1.04))
    assert panel == pytest.approx(.5*np.sqrt(1.04))
    signals = list(cv._signals(3., .74, .45, 0., .45))
    assert signals[1] == pytest.approx(raw*np.exp(-1.35*block-.8*panel))
    assert signals[1] == signals[5]
    assert signals[4] == 0
    # Leave the bore in the panel only.
    signals = list(cv._signals(3., .592, .45, 0., .45))
    assert signals[0] > signals[1] > 0
    assert signals[4] == signals[5] == 0


def test_scan_and_direct_limits(cv):
    z, profiles = cv.vertical_scan(128)
    widths = [np.diff(cv.interval(z, p))[0] for p in profiles[:5]]
    assert np.all(np.diff(widths) < 0)
    assert widths[-1] == pytest.approx(.966, abs=.015)
    with pytest.raises(ValueError):
        cv.interval(z, np.ones_like(z))
    runs = [cv._direct(10, s, (2, 4, 16, 32)) for s in cv.SCALES]
    maps = np.array([r["values"] for r in runs])
    assert np.all(np.diff(maps, axis=0) <= 1e-12)
    volume = cv.camera._plasma_volume_grid(10)[2]
    rates = (maps*volume).sum(axis=(1, 2))/volume.sum()
    np.testing.assert_allclose(rates, [35.70, 23.04, 12.65, 11.42], rtol=.03)


def test_reference_rebinning(cv):
    # A spatially constant Green function stays constant after volume averaging.
    volume = cv.camera._plasma_volume_grid(40)[2]
    ref = np.broadcast_to(7 * volume / volume.sum(), (2, 6, 40, 40))
    for n in (10, 20, 40):
        v = cv.camera._plasma_volume_grid(n)[2]
        run = dict(n=n, scale=1., values=7.*(v > 0))
        result = cv.compare(run, ref)
        assert result["rate"] == pytest.approx(7)
        assert result["relative"] < 1e-10
        assert result["noise"] == 0
