# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import importlib
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

REFERENCE = Path(__file__).resolve().parents[3] / "tests/reference"


@pytest.fixture(scope="module")
def direct():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(REFERENCE))
        yield importlib.import_module("camera_direct")


def test_metal_lengths(direct):
    # An axial ray stays inside the upper bore.
    assert direct.metal_length(0.2, 1.7, 0., 0.45, 0., 0.) == 0
    # An oblique ray from z=.32 leaves the upper bore at s=.64 and enters
    # the lower bore at s=1.92. Each slab must clip its own bore interval.
    ray = (0., 0.32, 0., -0.25)
    stretch = np.sqrt(1 + 0.25**2)
    assert direct.metal_length(0.2, 1.7, *ray) == pytest.approx((1.7 - 0.64)*stretch)
    assert direct.metal_length(1.7, 2.2, *ray) == pytest.approx((1.92 - 1.7)*stretch)


def test_acceptance(direct):
    dx = 6.7 - 3.
    axial = direct._ray_weights(3., 3., 0., 0.45, 0., 0.45)
    assert axial == pytest.approx(1e6*0.13**2 / (4*dx**2))
    y = dx * np.array([0.26, 0.28])
    accepted, rejected = direct._ray_weights(np.hypot(3., y), 3., y, 0.45, 0., 0.45)
    assert accepted > 0
    assert rejected == 0


def test_cli_smoke():
    output = subprocess.check_output(
        [sys.executable, str(REFERENCE / "camera_direct.py"), "--samples", "10000", "--seed", "412"],
        text=True,
    )
    rate, plus_minus, error, units = output.split()
    assert (plus_minus, units) == ("±", "counts/s")
    assert float(rate) == pytest.approx(31, abs=2)
    assert 0 < float(error) < 2
