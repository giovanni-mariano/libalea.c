#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Smoke-test examples in a temporary directory.

The Python material camera uses plan/tokamak_camera_materials.json.

python3 tools/check_examples.py --lua bin/alea
PYTHONPATH=<binding package directory> python3 tools/check_examples.py --python
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lua", type=Path, help="Path to the alea CLI")
    parser.add_argument("--python", action="store_true", help="Test the imported pyalea package")
    args = parser.parse_args()
    if not args.lua and not args.python:
        parser.error("select --lua and/or --python")
    root = Path(__file__).resolve().parents[1]
    material_example = "07_material_camera.py"
    material_check = root / "tests/nucdata/check_camera_material.py"
    failures = []
    with tempfile.TemporaryDirectory(prefix="alea-examples-") as directory:
        env = dict(os.environ, ALEA_EXAMPLE_OUTPUT=directory)
        commands = []
        if args.lua:
            cli = str(args.lua.resolve())
            for path in sorted((root / "examples/lua").glob("*.lua")):
                if int(path.name[:2]) >= 19:  # Require user-supplied ACE data.
                    continue
                command = [cli, str(path)]
                if "Standalone: yes" not in path.read_text():
                    command.append(str(Path(directory) / "alea_shielded_sphere.i"))
                commands.append((path.name, command))
        if args.python:
            for path in sorted((root / "examples/python").glob("[0-9][0-9]_*.py")):
                command = [sys.executable, str(path)]
                if path.name == material_example:
                    coefficients = str(root / "plan/tokamak_camera_materials.json")
                    commands.append((material_check.name,
                                     [sys.executable, str(material_check), coefficients]))
                    command.extend([coefficients, str(Path(directory) / "materials")])
                else:
                    command.append(directory)
                commands.append((path.name, command))
        for name, command in commands:
            if name == material_example and material_check.name in failures:
                print(f"{name}: SKIP (coefficient check failed)", flush=True)
                continue
            try:
                result = subprocess.run(command, env=env, capture_output=True,
                                        text=True, timeout=60)
                if result.returncode:
                    failures.append(name)
                    print(result.stdout + result.stderr)
                print(f"{name}: {'PASS' if not result.returncode else 'FAIL'}", flush=True)
            except subprocess.TimeoutExpired:
                failures.append(name)
                print(f"{name}: TIMEOUT", flush=True)
    return bool(failures)


if __name__ == "__main__":
    sys.exit(main())
