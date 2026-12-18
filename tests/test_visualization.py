import os
from pathlib import Path
import struct
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]


def invoke(directory, *args, python=sys.executable):
    env = dict(os.environ, QROBOT_VIEWER_PYTHON=python)
    env.pop("DISPLAY", None)
    return subprocess.run([sys.executable, ROOT / "bin/q-robot", *args],
                          env=env, cwd=directory, text=True, capture_output=True, timeout=30)


def test_render_requires_output(tmp_path):
    assert "--renderer" in invoke(tmp_path, "render", "--help").stdout
    result = invoke(tmp_path, "render", "POSCAR")
    assert result.returncode == 2 and "--output" in result.stderr


def test_view_dispatch(tmp_path):
    assert invoke(tmp_path, "view", "missing").returncode == 2
    probe = tmp_path / "viewer python"
    probe.write_text('#!/bin/sh\nprintf "%s\\n" "$P4VASP_HOME" "$PYTHONPATH" "$@"\nexit 7\n')
    probe.chmod(0o755)
    source = tmp_path / "my POSCAR"
    source.touch()
    result = invoke(tmp_path, "view", source.name, python=str(probe))
    assert result.returncode == 7
    home = ROOT / "viewer"
    assert result.stdout.splitlines() == list(map(str, [
        home, home / "lib", home / "p4v.py", source.absolute()]))


def test_render_png(tmp_path):
    pytest.importorskip("cairo")
    (tmp_path / "POSCAR").write_text(
        "C\n1\n4 0 0\n0 4 0\n0 0 4\nC\n1\nDirect\n0.5 0.5 0.5\n")
    args = ("render", "POSCAR", "-o", "test image.png", "--size", "96x64", "--no-clobber")
    result = invoke(tmp_path, *args)
    assert result.returncode == 0, result.stderr
    path = tmp_path / "test image.png"
    png = path.read_bytes()
    assert png.startswith(b"\x89PNG\r\n\x1a\n")
    assert struct.unpack(">II", png[16:24]) == (96, 64)
    assert invoke(tmp_path, *args).returncode != 0
    assert path.read_bytes() == png
