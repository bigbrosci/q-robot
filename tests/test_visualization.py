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
    (tmp_path / "get_abc").mkdir()
    for args, expected in [
        ((), []),
        ((source.name,), [source]),
        ((source.name, "."), [source, tmp_path]),
        (("view", source.name), [source]),
        (("./get_abc",), [tmp_path / "get_abc"]),
        (("view", "get_abc"), [tmp_path / "get_abc"]),
    ]:
        result = invoke(tmp_path, *args, python=str(probe))
        assert result.returncode == 7
        home = ROOT / "viewer"
        assert result.stdout.splitlines() == list(map(str, [
            home, os.pathsep.join((str(home / "lib"), str(ROOT))), home / "p4v.py", *expected]))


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
    assert invoke(tmp_path, *args[1:]).returncode != 0
    assert path.read_bytes() == png
    for output in (("-o", "short.png"), ("--output=short.png",), ("-oshort.png",)):
        result = invoke(tmp_path, "POSCAR", *output, "--size", "96x64")
        assert result.returncode == 0, result.stderr
        assert (tmp_path / "short.png").read_bytes() == png
    assert invoke(tmp_path, "POSCAR", "-o").returncode == 2
    assert invoke(tmp_path, "missing.cif").returncode == 2


def test_action_owns_output_flag(tmp_path):
    result = invoke(tmp_path, "--dry-run", "reformat", "-o", "out")
    assert result.returncode == 0 and "-o out" in result.stdout
    result = invoke(tmp_path, "run", "--dry-run", "reformat", "-o", "out")
    assert result.returncode == 0 and "-o out" in result.stdout


@pytest.mark.parametrize("filename,contents", [
    ("water @1.XYZ", "3\nwater\nO 0 0 0\nH .76 .59 0\nH -.76 .59 0\n"),
    ("iron.gen", "1 S\nFe\n1 1 1 1 1\n0 0 0\n5 0 0\n0 5 0\n0 0 5\n"),
    ("crystal.cssr", "5 5 5\n90 90 90 SPGR = 1 P 1 OPT = 1\n2 0\n0 Fe1 O1\n"
                     "1 Fe 0.0 0.0 0.0\n2 O 0.5 0.5 0.5\n"),
])
def test_structure_import(tmp_path, filename, contents, monkeypatch):
    pytest.importorskip("cairo")
    science = os.getenv("QROBOT_SCIENCE_PYTHON")
    if not science:
        pytest.importorskip("ase")
        if filename.endswith(".cssr"):
            pytest.importorskip("pymatgen")
        monkeypatch.setenv("QROBOT_SCIENCE_PYTHON", sys.executable)
    source = tmp_path / filename
    source.write_text(contents)
    args = (filename, "--size", "120x96", "-o", "out.png")
    result = invoke(tmp_path, *args)
    assert result.returncode == 0, result.stderr
    assert source.read_text() == contents
    output = tmp_path / "out.png"
    initial = output.read_bytes()
    assert initial.startswith(b"\x89PNG")
    result = invoke(tmp_path, *args, "--no-cell")
    assert result.returncode == 0, result.stderr
    assert (initial == output.read_bytes()) == filename.endswith(".XYZ")
    assert set(tmp_path.iterdir()) == {source, output}
