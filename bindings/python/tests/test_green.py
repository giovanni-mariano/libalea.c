# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0

import numpy as np
import pytest

import pyalea


@pytest.fixture
def matrix():
    shift = np.array([
        [[1, -1], [0, 0], [0, 0]],
        [[1, 1], [0, 0], [0, 0]],
    ])
    return {
        "direct": np.arange(1, 13, dtype=np.float32).reshape(2, 3, 2)[..., ::-1],
        "scattered": np.stack((8 + shift, 8 - shift)),
        "volumes": np.array([[2, 3, 4], [5, 6, 7]], dtype=">f8"),
        "neutron_groups": np.int64(1),
        "photon_groups": 1,
        "first_seed": np.uint64(2**64 - 1),
        "metadata": "données · γ 🌡\n",
    }


def assert_owned_float64(array, shape):
    assert isinstance(array, np.ndarray)
    assert array.shape == shape
    assert array.dtype == np.float64
    assert array.flags.owndata
    assert array.flags.c_contiguous


def test_green_round_trip(tmp_path, matrix):
    path = tmp_path / "response.grn"
    assert pyalea.green_matrix_write(path=path, matrix=matrix) is None
    loaded = pyalea.green_matrix_read(path=path, max_bytes=path.stat().st_size)
    path.unlink()

    assert loaded.keys() == matrix.keys()
    for key in ("direct", "scattered", "volumes"):
        assert_owned_float64(loaded[key], matrix[key].shape)
        np.testing.assert_array_equal(loaded[key], matrix[key])
    for key in ("neutron_groups", "photon_groups", "first_seed"):
        assert type(loaded[key]) is int
        assert loaded[key] == matrix[key]
    assert loaded["metadata"] == matrix["metadata"]

    assert pyalea.green_matrix_write(path, loaded) is None
    rate = pyalea.green_matrix_fold(pyalea.green_matrix_read(path), [[[1, 1], [0, 0], [0, 0]]])
    np.testing.assert_array_equal(rate["mean"], [[38, 155]])
    np.testing.assert_array_equal(rate["standard_error"], [[0, 10]])


def test_green_fold_preserves_sample_correlation(matrix):
    del matrix["metadata"]
    density = np.array([
        [[1, 1], [0, 0], [0, 0]],
        [[2, 0], [0, 1], [0, 0]],
    ], dtype=np.float32)[..., ::-1]
    result = pyalea.green_matrix_fold(matrix=matrix, density=density)

    assert set(result) == {"mean", "standard_error"}
    for array in result.values():
        assert_owned_float64(array, (2, 2))
    np.testing.assert_array_equal(result["mean"], [[38, 155], [72, 258]])
    # In the first profile the two group deviations cancel for the first
    # tally and reinforce for the second.
    np.testing.assert_array_equal(result["standard_error"], [[0, 10], [4, 10]])


def test_green_single_sample(matrix):
    matrix["scattered"] = matrix["scattered"][:1]
    result = pyalea.green_matrix_fold(matrix, [[[1, 1], [0, 0], [0, 0]]])
    np.testing.assert_array_equal(result["mean"], [[38, 165]])
    assert np.isnan(result["standard_error"]).all()


@pytest.mark.parametrize(("field", "value", "exception"), [
    ("direct", np.zeros((2, 3)), ValueError),
    ("direct", np.zeros((0, 3, 2)), ValueError),
    ("scattered", np.zeros((0, 2, 3, 2)), ValueError),
    ("scattered", np.zeros((2, 3, 2, 2)), ValueError),
    ("volumes", np.zeros((3, 2)), ValueError),
    ("neutron_groups", 2, ValueError),
    ("neutron_groups", 0, ValueError),
    ("photon_groups", 1.0, TypeError),
    ("photon_groups", 2**128, OverflowError),
    ("first_seed", -1, OverflowError),
    ("first_seed", 2**64, OverflowError),
    ("volumes", np.full((2, 3), -1.0), ValueError),
])
def test_green_rejects_invalid_matrix(tmp_path, matrix, field, value, exception):
    matrix[field] = value
    path = tmp_path / "invalid.grn"
    with pytest.raises(exception):
        pyalea.green_matrix_write(path, matrix)
    assert not path.exists()
    with pytest.raises(exception):
        pyalea.green_matrix_fold(matrix, np.zeros((1, 3, 2)))


def test_green_rejects_missing_field_and_nonfinite_rows(tmp_path, matrix):
    with pytest.raises(KeyError, match="direct"):
        pyalea.green_matrix_write(tmp_path / "invalid.grn", {
            key: value for key, value in matrix.items() if key != "direct"
        })
    matrix["scattered"] = matrix["scattered"].astype(np.float64)
    matrix["scattered"][0, 0, 0, 0] = np.inf
    with pytest.raises(ValueError):
        pyalea.green_matrix_write(tmp_path / "invalid.grn", matrix)
    with pytest.raises(OverflowError):
        pyalea.green_matrix_fold(matrix, np.zeros((1, 3, 2)))


@pytest.mark.parametrize("density", [
    np.zeros((3, 2)),
    np.zeros((0, 3, 2)),
    np.zeros((1, 2, 3)),
    np.full((1, 3, 2), -1.0),
    np.full((1, 3, 2), np.nan),
])
def test_green_rejects_invalid_density(matrix, density):
    with pytest.raises(ValueError):
        pyalea.green_matrix_fold(matrix, density)


def test_green_requires_zero_emission_for_excluded_region(matrix):
    matrix["volumes"][0, 2] = 0
    density = np.array([[[1, 1], [0, 0], [0, 0]]], dtype=np.float64)
    np.testing.assert_array_equal(pyalea.green_matrix_fold(matrix, density)["mean"], [[38, 155]])
    density[0, 2, 1] = 1
    with pytest.raises(ValueError):
        pyalea.green_matrix_fold(matrix, density)


@pytest.mark.parametrize(("metadata", "exception"), [
    (b"bytes", TypeError),
    ("", ValueError),
    ("before\x00after", ValueError),
    ("\ud800", UnicodeEncodeError),
])
def test_green_rejects_invalid_metadata_on_write(tmp_path, matrix, metadata, exception):
    matrix["metadata"] = metadata
    with pytest.raises(exception):
        pyalea.green_matrix_write(tmp_path / "invalid.grn", matrix)


def test_green_requires_metadata_on_write(tmp_path, matrix):
    del matrix["metadata"]
    with pytest.raises(KeyError, match="metadata"):
        pyalea.green_matrix_write(tmp_path / "invalid.grn", matrix)


@pytest.mark.parametrize(("byte", "exception"), [(0, ValueError), (0xFF, UnicodeDecodeError)])
def test_green_rejects_invalid_metadata_on_read(tmp_path, matrix, byte, exception):
    path = tmp_path / "invalid.grn"
    pyalea.green_matrix_write(path, matrix)
    data = bytearray(path.read_bytes())
    data[64] = byte  # Metadata starts after the magic and seven uint64 fields.
    checksum = 14695981039346656037
    for value in data[:-8]:
        checksum = ((checksum ^ value) * 1099511628211) & (2**64 - 1)
    data[-8:] = checksum.to_bytes(8, "little")
    path.write_bytes(data)
    with pytest.raises(exception):
        pyalea.green_matrix_read(path)


def test_green_read_paths_limits_and_corruption(tmp_path, matrix):
    path = tmp_path / "response.grn"
    with pytest.raises(FileNotFoundError):
        pyalea.green_matrix_read(path)
    pyalea.green_matrix_write(path, matrix)
    for limit in (-1, 2**128, path.stat().st_size - 1):
        with pytest.raises(OverflowError):
            pyalea.green_matrix_read(path, max_bytes=limit)
    with pytest.raises(TypeError):
        pyalea.green_matrix_read(path, max_bytes=1.5)
    with pytest.raises(ValueError, match="null"):
        pyalea.green_matrix_read(str(path) + "\x00ignored")
    with pytest.raises(ValueError, match="null"):
        pyalea.green_matrix_write(str(path) + "\x00ignored", matrix)

    data = bytearray(path.read_bytes())
    data[-1] ^= 0x80
    path.write_bytes(data)
    with pytest.raises(ValueError):
        pyalea.green_matrix_read(path)
