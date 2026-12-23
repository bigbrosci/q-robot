"""Browser input checks against ASE. The viewer itself needs no Python or Node."""
import json
from io import StringIO
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest
from ase.io import read

ROOT = Path(__file__).resolve().parents[1]
NODE = shutil.which("node")


def test_web_launcher(tmp_path):
    result = subprocess.run([sys.executable, ROOT / "bin/qr", "web", "--path"], cwd=tmp_path,
                            text=True, capture_output=True, check=True)
    page = Path(result.stdout.strip())
    assert page == ROOT / "web/index.html" and page.is_file()
    assert "connect-src 'none'" in page.read_text()
    for asset in ("vendor/3Dmol-min.js", "batch.js", "samples.js", "viewer.js", "structure.js", "style.css", "robot.svg"):
        assert (page.parent / asset).is_file()


def parse(text, name):
    if not NODE:
        pytest.skip("JavaScript checks require Node")
    return subprocess.run([NODE, "-e", """
        const parse = require("./web/structure.js");
        const data = parse(require("fs").readFileSync(0, "utf8"), process.argv[1]);
        console.log(JSON.stringify(data));
    """, name], input=text, text=True, cwd=ROOT, capture_output=True)


@pytest.mark.parametrize("scale", ["1.5", "-48", "1 2 3"])
@pytest.mark.parametrize("mode", ["Direct", "Cartesian"])
def test_poscar_matches_ase(scale, mode):
    text = f"""skew
{scale}
2 0 0
1 3 0
0 1 4
Si O
1 2
Selective dynamics
{mode}
0 0 0 F T F
0.1 0.2 0.3 T T T
0.5 0.5 0.5 F F F
"""
    result = parse(text, "POSCAR")
    assert result.returncode == 0, result.stderr
    model = json.loads(result.stdout)
    atoms = read(StringIO(text), format="vasp")
    assert [row[0] for row in model["atoms"]] == atoms.get_chemical_symbols()
    np.testing.assert_allclose([row[1:] for row in model["atoms"]], atoms.positions)
    np.testing.assert_allclose(model["cell"], atoms.cell.array)


def test_xyz_and_invalid_input():
    xyz = '1\nLattice="2 0 0 1 3 0 0 1 4"\nC 0.1 0.2 0.3\n'
    model = json.loads(parse(xyz, "test.xyz").stdout)
    assert model["atoms"] == [["C", .1, .2, .3]]
    assert model["cell"][1] == [1, 3, 0]
    for data in ("2\n\nO 0 0 0", "1\n\nH 0 Inf 0", "10001\n\n", "1\n\nXx 1 2 3"):
        assert parse(data, "test.xyz").returncode != 0


def test_community_navigation_and_offline_data():
    import re
    from web.build_library import bundle
    assert (ROOT / "web/library.js").read_text() == bundle()
    gui = (ROOT / "viewer/lib/p4vasp/gtk4/window.py").read_text().split("SECTIONS = (")[1].split("\n)")[0]
    desktop = re.findall(r"\('([a-z]+)', tr\('([^']+)'\)", gui)
    web = (ROOT / "web/navigation.js").read_text()
    sidebar = re.findall(r'\["([a-z]+)","([^"]+)",', web.split("const professional")[0])
    assert len(sidebar) == 12
    assert sidebar == sorted(desktop, key=lambda item: item[0] in {"model", "input", "run", "analysis", "ai"})
    for filename in ("QQgroup_I.jpg", "QQgroup_VI.jpg", "WeChat.jpg", "public-account.jpg"):
        assert (ROOT / "web/support" / filename).read_bytes() == (ROOT / "viewer/data/support" / filename).read_bytes()


def test_guest_window(monkeypatch):
    import runpy
    calls = []
    monkeypatch.setattr(subprocess, "Popen", lambda args, **kwargs: calls.append(args))
    monkeypatch.setattr(shutil, "which", lambda _: "google-chrome")
    monkeypatch.setattr(sys, "argv", ["qr", "web", "--guest"])
    with pytest.raises(SystemExit) as done:
        runpy.run_path(str(ROOT / "bin/q-robot"), run_name="__main__")
    assert done.value.code == 0
    assert calls[0][1:] == ["--guest", "--new-window", (ROOT / "web/index.html").as_uri()]


@pytest.mark.skipif(not NODE, reason="JavaScript checks require Node")
def test_edit_and_export_geometry():
    source = """skew
2
2 0 0
1 3 0
0 1 4
Pt C O
1 1 1
Selective dynamics
Direct
0 0 0 F F F
0.25 0 0 T F T
0.75 0 0 T T T
"""
    result = subprocess.run([NODE, "-e", """
        const parse = require("./web/structure.js");
        const frame = parse(require("fs").readFileSync(0, "utf8"), "POSCAR");
        const selection = new Set([1,2]);
        frame.atoms = parse.transformAtoms(frame.atoms, selection, {move:[0,0,1.5]});
        frame.atoms = parse.transformAtoms(frame.atoms, selection, {axis:2, degrees:90});
        console.log(parse.exportGeometry(frame).text);
    """], input=source, text=True, cwd=ROOT, capture_output=True, check=True)
    saved = read(StringIO(result.stdout), format="vasp")
    assert saved.get_chemical_symbols() == ["Pt", "C", "O"]
    np.testing.assert_allclose(saved.positions, [[0, 0, 0], [2, -1, 1.5], [2, 1, 1.5]])
    np.testing.assert_allclose(saved.cell.array, read(StringIO(source), format="vasp").cell.array)
    assert json.loads(parse(result.stdout, "POSCAR").stdout)["flags"] == ["FFF", "TFT", "TTT"]
