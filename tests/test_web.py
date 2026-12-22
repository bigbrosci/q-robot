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
    for asset in ("vendor/3Dmol-min.js", "samples.js", "viewer.js", "structure.js", "style.css", "robot.svg"):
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
