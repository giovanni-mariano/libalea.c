# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import numpy as np
import pytest

import pyalea


def _box(**changes):
    return dict(dict(kind="box", lo=[-2, -2, -2], hi=[2, 2, 2],
                     cuts=[[], [], [-0.5, 0.75]]), **changes)


def _setup(mesh, volumes):
    system = pyalea.System()
    _, _, inside = system.box_surface(1, -2, 2, -2, 2, -2, 2)
    _, _, above = system.box_surface(2, -2, 2, -2, 2, 2, 3)
    system.add_cell(17, inside)
    system.add_cell(23, above)
    detector = dict(center=[0, 0, 2.75], normal=[0, 0, -1], radius=0.1, mu_min=0.9,
                    radial_bins=1, disk_azimuths=1, cosine_bins=1, direction_azimuths=1,
                    max_distance=4.5, response=[1, 0], volumes=[*volumes, 8, 8])
    return system, dict(neutron_groups=1, photon_groups=1, materials=[], cell_material=[-1, -1],
                        meshes=[mesh, dict(kind="z", center=[0, 0, 2.5], cuts=[0])],
                        detectors=[detector])


def test_refinement_box_matches_z_mesh_and_preserves_cell_order():
    system, config = _setup(_box(), [24, 20, 20])
    reference = dict(config, meshes=[dict(kind="z", cuts=[-0.5, 0.75]), config["meshes"][1]])
    expected = pyalea.direct_green(system, reference)
    assert expected.shape == (1, 5, 2)
    assert (expected[0, :, 0] > 0).all()
    actual = pyalea.direct_green(system, config)
    np.testing.assert_allclose(actual, expected, rtol=1e-14)


@pytest.mark.parametrize("strided", [False, True])
def test_refinement_box_copies_arrays_before_later_conversion(strided):
    cut_storage = np.array([0.75, 99.0, -0.5, 99.0] if strided else [-0.5, 0.75])
    cuts = cut_storage[2::-2] if strided else cut_storage.view()
    cuts.setflags(write=False)
    lo = np.array([-2, 99, -2, 99, -2])[::2]
    hi = np.array([2, 2, 2], dtype=">f8")
    system, config = _setup(_box(lo=lo, hi=hi, cuts=[[], [], cuts]), [24, 20, 20])
    expected = pyalea.direct_green(system, config)

    class ZeroTotal:
        def __float__(self):
            lo[:] = 0
            hi[:] = 0
            cut_storage[:] = 100
            return 0.0

    config["materials"] = [dict(neutron_total=[ZeroTotal()], photon_total=[0],
                                neutron_transfer=[[[0]]], photon_transfer=[[[0]]])]
    config["cell_material"][0] = 0
    actual = pyalea.direct_green(system, config)
    assert (cut_storage == 100).all()
    np.testing.assert_array_equal(actual, expected)


def test_refinement_box_merges_outside_segments_into_final_local_region():
    box = _box(lo=[-2, -2, -0.5], hi=[2, 2, 0.75], cuts=[[], [], [0]], remainder=True)
    system, config = _setup(box, [8, 12, 44])
    _, reference = _setup(dict(kind="z", cuts=[-0.5, 0, 0.75]), [24, 8, 12, 20])
    expected = pyalea.direct_green(system, reference)
    assert (expected[0, :, 0] > 0).all()
    # Undo Green normalization before merging the two outside slabs.
    integrated = expected * np.array(reference["detectors"][0]["volumes"])[None, :, None]
    merged = integrated[:, [1, 2, 0, 4, 5], :].copy()
    merged[:, 2, :] += integrated[:, 3, :]
    actual = pyalea.direct_green(system, config)
    np.testing.assert_allclose(
        actual * np.array(config["detectors"][0]["volumes"])[None, :, None], merged, rtol=1e-14,
    )

    box["remainder"] = False
    config["detectors"][0]["volumes"] = [8, 12, 8, 8]
    with pytest.raises(RuntimeError, match="direct_green failed"):
        pyalea.direct_green(system, config)


@pytest.mark.parametrize("changes, error, match", [
    (dict(lo=[-2, -2]), ValueError, "lo"),
    (dict(hi=[2, 2, np.inf]), ValueError, "hi"),
    (dict(lo=[0, 0, 0], hi=[0, 0, 0], cuts=[[], [], []]), ValueError, "box bounds"),
    (dict(hi=[2, 2, -3]), ValueError, "invalid coupled model"),
    (dict(cuts=None), TypeError, "box cuts"),
    (dict(cuts=[[], []]), ValueError, "one entry per axis"),
    (dict(cuts=[0, [], []]), ValueError, "box x cuts"),
    (dict(cuts=[[], [[0]], []]), ValueError, "box y cuts"),
    (dict(cuts=[[], [], [np.nan]]), ValueError, "box z cuts"),
    (dict(cuts=[[], [], [0.75, -0.5]]), ValueError, "invalid coupled model"),
    (dict(cuts=[[], [], [2]]), ValueError, "invalid coupled model"),
    (dict(remainder=1), TypeError, "remainder"),
])
def test_refinement_box_rejects_malformed_inputs(changes, error, match):
    system, config = _setup(_box(**changes), [24, 20, 20])
    with pytest.raises(error, match=match):
        pyalea.direct_green(system, config)


@pytest.mark.parametrize("field", ["lo", "hi", "cuts"])
def test_refinement_box_requires_bounds_and_cuts(field):
    box = _box()
    del box[field]
    system, config = _setup(box, [24, 20, 20])
    with pytest.raises(KeyError, match=field):
        pyalea.direct_green(system, config)
