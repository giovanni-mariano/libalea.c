# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0

"""Select the evaluated ACE tables used by the material camera."""

import os
import re
import shutil
import stat
from contextlib import contextmanager
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory

import pyalea


def _selected_entries(xsdir_path, table_ids):
    datapath = xsdir_path.parent
    entries = {}
    fields = []
    with xsdir_path.open(encoding="ascii") as xsdir:
        for raw_line in xsdir:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            name, sep, value = line.partition("=")
            if sep and name.strip().lower() == "datapath":
                # ALEA resolves an explicit relative datapath from the cwd.
                datapath = Path(value.strip()).absolute()
                continue
            fields.extend(line.removesuffix("+").split())
            if line.endswith("+"):
                continue
            if fields and fields[0] in table_ids:
                table_id = fields[0]
                if table_id in entries:
                    raise ValueError(f"{xsdir_path} contains duplicate entry {table_id}")
                entries[table_id] = fields
            fields = []
    missing = table_ids.difference(entries)
    if missing:
        raise ValueError(f"{xsdir_path} is missing ACE tables {', '.join(sorted(missing))}")
    return datapath, entries


def _stage_ace(source, destination):
    try:
        destination.symlink_to(source)
        return
    except (OSError, NotImplementedError):
        pass

    # A Windows read-only hardlink can require changing the shared file's
    # attributes to remove the link. Copy such files instead.
    attributes = getattr(source.stat(), "st_file_attributes", 0)
    if not attributes & stat.FILE_ATTRIBUTE_READONLY:
        try:
            os.link(source, destination)
            return
        except (OSError, NotImplementedError):
            pass
    shutil.copyfile(source, destination)


def _stage_table(directory, datapath, fields, xsdir_path, staged):
    table_id = fields[0]
    if len(fields) < 7 or fields[4] != "1":
        raise ValueError(f"{xsdir_path} needs an ASCII ACE entry for {table_id}")
    address = int(fields[5])
    if address < 1:
        raise ValueError(f"{xsdir_path} has an invalid ACE address for {table_id}")

    source = (datapath / fields[2]).resolve(strict=True)
    with source.open("rb") as ace:
        header = next(islice(ace, address - 1, address), b"").split(maxsplit=1)
    if not header or header[0] != table_id.encode("ascii"):
        actual = header[0].decode("ascii", errors="replace") if header else "no header"
        raise ValueError(f"{source} line {address} has {actual}, expected {table_id}")

    # Short relative filenames keep the merged xsdir valid even when data_root
    # contains spaces. The ACE data stay in their original files.
    if source not in staged:
        name = f"ace-{len(staged)}"
        _stage_ace(source, directory / name)
        staged[source] = name
    fields[2] = staged[source]
    return " ".join(fields)


@contextmanager
def camera_xsdir(data_root, metadata):
    """Yield a PyAlea XsDir for the eight tables in the camera metadata dict.

    Use the yielded directory within the context. The temporary xsdir and its
    staged ASCII ACE files are removed on exit.
    """
    root = Path(data_root).absolute()
    composition = [
        proxy for material in metadata["materials"] for proxy in material["composition"]
    ]
    libraries = (
        ("neutron_ace_id", "Lib80x/xsdir", "c"),
        ("photoatomic_ace_id", "eprdata14/eprdata14/xsdir", "p"),
    )
    with TemporaryDirectory(prefix="camera-ace-") as temporary:
        directory = Path(temporary)
        rows = ["directory"]
        staged = {}
        for key, relative_xsdir, suffix in libraries:
            table_ids = {proxy[key] for proxy in composition}
            if len(table_ids) != 4 or any(
                not re.fullmatch(r"[0-9]+\.[0-9]+" + suffix, table_id) for table_id in table_ids
            ):
                raise ValueError(f"Camera metadata requires four distinct {key} values")
            xsdir_path = root / relative_xsdir
            datapath, entries = _selected_entries(xsdir_path, table_ids)
            rows.extend(
                _stage_table(directory, datapath, fields, xsdir_path, staged)
                for fields in entries.values()
            )
        merged = directory / "xsdir"
        merged.write_text("\n".join(rows) + "\n", encoding="ascii")
        # The native xsdir parser uses '/' to locate its relative data files.
        yield pyalea.XsDir(merged.as_posix())
