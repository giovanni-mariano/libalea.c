# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0

import importlib
import json
from pathlib import Path

import pyalea
import pytest


ROOT = Path(__file__).resolve().parents[3]
NEUTRON_IDS = ("26056.00c", "24052.00c", "28058.00c", "74184.00c")
PHOTON_IDS = ("26000.14p", "24000.14p", "28000.14p", "74000.14p")


@pytest.fixture
def camera_ace(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "examples/python"))
    return importlib.import_module("camera_ace")


@pytest.fixture
def metadata():
    return json.loads((ROOT / "plan/tokamak_camera_materials.json").read_text())["metadata"]


@pytest.fixture
def data_root(tmp_path):
    root = tmp_path / "nuclear data"
    neutron = root / "Lib80x"
    neutron.mkdir(parents=True)
    neutron_lines = ["# bare Lib80x entries", "26056.01c 55.45 unused 0 1 1 10"]
    for table_id in NEUTRON_IDS:
        (neutron / table_id).write_text(f"preamble\n{table_id} 55.45 2.53e-8\n")
        neutron_lines.append(f"{table_id} 55.45 {table_id} 0 1 2 10 +\n 0 0 2.53e-8")
    (neutron / "xsdir").write_text("\n".join(neutron_lines) + "\n")

    photon = root / "eprdata14/eprdata14"
    (photon / "eprdata14").mkdir(parents=True)
    photon_file = "eprdata14/tables.ace"
    (photon / photon_file).write_text("".join(
        f"{table_id} 55.36 0\nfiller\n" for table_id in PHOTON_IDS
    ))
    photon_lines = ["atomic weight ratios", "directory"]
    photon_lines.extend(
        f"{table_id} 55.36 {photon_file} 0 1 {2 * index + 1} 10 0 0 0"
        for index, table_id in enumerate(PHOTON_IDS)
    )
    (photon / "xsdir").write_text("\n".join(photon_lines) + "\n")
    return root


def test_camera_xsdir_contains_only_exact_entries(
    camera_ace, data_root, metadata, tmp_path, monkeypatch
):
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path))
    monkeypatch.chdir(tmp_path)
    with camera_ace.camera_xsdir(data_root.name, metadata) as xsdir:
        assert isinstance(xsdir, pyalea.XsDir)
        assert xsdir.count == 8
        assert xsdir.find("26056.01c") is None
        for table_id in NEUTRON_IDS:
            entry = xsdir.find(table_id)
            assert entry["zaid"] == table_id
            assert entry["address"] == 2
            assert entry["temperature"] == pytest.approx(2.53e-8)
        for index, table_id in enumerate(PHOTON_IDS):
            entry = xsdir.find(table_id)
            assert entry["zaid"] == table_id
            assert entry["address"] == 2 * index + 1
        temporary, = tmp_path.glob("camera-ace-*")
        assert (temporary / "xsdir").is_file()
    assert not temporary.exists()


@pytest.mark.parametrize("hardlink_available", [True, False])
def test_camera_xsdir_staging_without_symlinks(
    camera_ace, data_root, metadata, tmp_path, monkeypatch, hardlink_available
):
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path))
    hardlinks = []
    copies = []
    copyfile = camera_ace.shutil.copyfile

    def deny_symlink(*args, **kwargs):
        raise PermissionError("symbolic link privilege is unavailable")

    def hardlink(source, destination):
        hardlinks.append(source)
        if not hardlink_available:
            raise OSError("hardlinks are unavailable")
        # Model a successful hardlink without depending on the test filesystem.
        copyfile(source, destination)

    def copy(source, destination):
        copies.append(source)
        copyfile(source, destination)

    monkeypatch.setattr(Path, "symlink_to", deny_symlink)
    monkeypatch.setattr(camera_ace.os, "link", hardlink)
    monkeypatch.setattr(camera_ace.shutil, "copyfile", copy)

    with camera_ace.camera_xsdir(data_root, metadata) as xsdir:
        temporary, = tmp_path.glob("camera-ace-*")
        photon_source = data_root / "eprdata14/eprdata14/eprdata14/tables.ace"
        photon_name, = {xsdir.find(table_id)["filename"] for table_id in PHOTON_IDS}
        assert (temporary / photon_name).read_bytes() == photon_source.read_bytes()
        assert len(list(temporary.glob("ace-*"))) == 5
    expected_sources = {
        photon_source.resolve(),
        *((data_root / "Lib80x" / table_id).resolve() for table_id in NEUTRON_IDS),
    }
    assert len(hardlinks) == len(expected_sources)
    assert set(hardlinks) == expected_sources
    assert copies == ([] if hardlink_available else hardlinks)
    assert not temporary.exists()


def test_camera_xsdir_cleans_up_on_error(
    camera_ace, data_root, metadata, tmp_path, monkeypatch
):
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path))
    with pytest.raises(RuntimeError, match="transport failed"):
        with camera_ace.camera_xsdir(data_root, metadata):
            temporary, = tmp_path.glob("camera-ace-*")
            raise RuntimeError("transport failed")
    assert not temporary.exists()


def test_camera_xsdir_rejects_missing_exact_table(camera_ace, data_root, metadata):
    xsdir = data_root / "Lib80x/xsdir"
    xsdir.write_text(xsdir.read_text().replace("26056.00c 55.45", "26056.02c 55.45"))
    with pytest.raises(ValueError, match=r"Lib80x/xsdir.*missing.*26056\.00c"):
        with camera_ace.camera_xsdir(data_root, metadata):
            pytest.fail("accepted a different evaluation of Fe-56")


def test_camera_xsdir_rejects_duplicate_table(camera_ace, data_root, metadata):
    xsdir = data_root / "Lib80x/xsdir"
    with xsdir.open("a") as stream:
        stream.write("26056.00c 55.45 unused 0 1 1 10\n")
    with pytest.raises(ValueError, match=r"Lib80x/xsdir.*duplicate.*26056\.00c"):
        with camera_ace.camera_xsdir(data_root, metadata):
            pytest.fail("accepted an ambiguous entry")


def test_camera_xsdir_rejects_wrong_ace_header(camera_ace, data_root, metadata):
    xsdir = data_root / "eprdata14/eprdata14/xsdir"
    xsdir.write_text(xsdir.read_text().replace("0 1 1 10", "0 1 3 10"))
    with pytest.raises(ValueError, match=r"line 3 has 24000\.14p, expected 26000\.14p"):
        with camera_ace.camera_xsdir(data_root, metadata):
            pytest.fail("accepted an address pointing to a different ACE table")
