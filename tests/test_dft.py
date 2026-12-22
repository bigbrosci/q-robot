"""Cross-check the independent Python and browser measurements."""
import json
from pathlib import Path
from itertools import product
import shutil
import subprocess
import sys

from ase import Atoms
from ase.geometry import find_mic
from ase.io import write
import numpy as np
import pytest

from brain.dft import report
from brain.surface import surface_report

ROOT = Path(__file__).resolve().parents[1]
NODE = shutil.which("node")


def test_surface_mic():
    cell = np.array([[2., 0, 1], [1.8, 1, .9], [-3, 2, 12]])
    n = np.cross(*cell[:2])
    n /= np.linalg.norm(n)
    positions = [[0., 0., 0.], .49 * (cell[0]+cell[1]) + 9*n]
    data = surface_report(cell, positions, [0, 1])
    pair = data["pair"]
    assert pair["signed_height_A"] == pytest.approx(9)
    # Drop the nonperiodic vector. Its in-plane components must not affect wrapping.
    mic, length = find_mic(positions[1], [*cell[:2], [0,0,0]], pbc=[True, True, False])
    assert length == pytest.approx(min(np.linalg.norm(positions[1]+m*cell[0]+n*cell[1])
                                      for m,n in product(range(-10,11), repeat=2)))
    assert pair["distance_A"] == pytest.approx(length)
    np.testing.assert_allclose(positions[1]+np.array(pair["image_shift_ab"]) @ cell[:2], mic)
    assert data["largest_gap_A"] == pytest.approx(9)
    assert data["area_A2"] == pytest.approx(np.sqrt(5))
    for invalid in [[1,1], [-1,0], [0,2]]:
        with pytest.raises(ValueError):
            surface_report(cell, positions, invalid)


@pytest.mark.skipif(not NODE, reason="requires Node")
def test_cross_platform_geometry():
    rng = np.random.default_rng(101)
    models = []
    for _ in range(24):
        rotation = np.linalg.qr(rng.normal(size=(3,3)))[0]
        cell = np.array([[4,0,0],[3.8,1.,0],[2,3,15]]) @ rotation
        pos = rng.uniform(-2,2,(4,3)) @ cell
        models.append(dict(schema="qrobot.structure.v1", cell=cell.tolist(),
                           atoms=[["Pt", *row] for row in pos.tolist()]))
    script = """
        const slab = require('./web/surface.js');
        const {readReport} = require('./web/structure.js');
        const inputs = JSON.parse(require('fs').readFileSync(0, 'utf8'));
        console.log(JSON.stringify(inputs.map(x => slab.measure(readReport(JSON.stringify(x)),[0,1]))));
    """
    js = subprocess.run([NODE, "-e", script], cwd=ROOT, text=True, input=json.dumps(models),
                        capture_output=True, check=True)
    for model, browser in zip(models, json.loads(js.stdout)):
        pos = np.array([row[1:] for row in model["atoms"]])
        local = surface_report(model["cell"], pos, [0,1])
        for key in ("area_A2", "repeat_A", "largest_gap_A", "nuclear_span_A"):
            assert browser[key] == pytest.approx(local[key])
        for key in local["pair"]:
            assert browser["pair"][key] == pytest.approx(local["pair"][key])
        a,b,_ = np.array(model["cell"])
        delta = pos[1]-pos[0]
        _, length = find_mic(delta, [a,b,[0,0,0]], pbc=[1,1,0])
        brute = min(np.linalg.norm(delta+m*a+n*b) for m,n in product(range(-24,25), repeat=2))
        assert browser["pair"]["distance_A"] == pytest.approx(brute)
        assert browser["pair"]["distance_A"] == pytest.approx(length)


def test_report_cli(tmp_path):
    path = tmp_path / "POSCAR"
    path.write_text("Pt CO\n1\n4 0 0\n0 5 0\n0 0 18\nPt C O\n1 1 1\nSelective dynamics\n"
                    "Cartesian\n0 0 1 F F F\n0 0 3 T T F\n0 0 4 T T T\n")
    before = path.read_bytes()
    cmd = [sys.executable, ROOT / "bin/qr", "--read-only", "dft", path, "--pair", "0", "1"]
    output = subprocess.run(cmd, text=True, capture_output=True, cwd=tmp_path, check=True)
    data = json.loads(output.stdout)
    assert data["flags"] == ["FFF","TTF","TTT"]
    assert data["surface"]["pair"]["signed_height_A"] == 2
    assert data["surface"]["largest_gap_A"] == 15
    assert path.read_bytes() == before and list(tmp_path.iterdir()) == [path]
    with pytest.raises(ValueError):
        report(path, quantities=["energy"])


@pytest.mark.parametrize("fmt,name", [("espresso-in","sample.pwi"), ("aims","geometry.in"),
                                     ("castep-cell","test.cell"), ("cif","sample.cif")])
def test_geometry_readers(tmp_path, fmt, name):
    path = tmp_path / name
    atoms = Atoms("PtC", [[0,0,0],[0,0,2]], cell=[4,5,18], pbc=True)
    kwargs = {"pseudopotentials":{"Pt":"pt.UPF","C":"c.UPF"}} if fmt=="espresso-in" else {}
    write(path, atoms, format=fmt, **kwargs)
    data = report(path, pair=[0,1])
    assert [a[0] for a in data["atoms"]] == ["Pt","C"]
    assert data["surface"]["pair"]["distance_A"] == pytest.approx(2)


def test_real_py4vasp_reader(tmp_path, monkeypatch):
    pytest.importorskip("py4vasp")
    h5py = pytest.importorskip("h5py")
    path = tmp_path / "vaspout.h5"
    with h5py.File(path, "w") as out:
        for key, value in zip(("major","minor","patch"),(6,5,0)):
            out["version/"+key] = value
        out["results/positions/ion_types"] = [b"Pt", b"C"]
        out["results/positions/number_ion_types"] = [1,1]
        group = out.create_group("intermediate/ion_dynamics")
        group["energies_tags"] = [b"free energy    TOTEN", b"energy(sigma->0)"]
        group["energies"] = [[-2.,-1.8],[-3.,-2.9]]
        group["scale"] = 1.
        group["lattice_vectors"] = [np.diag([3.,3.,12.])]*2
        group["position_ions"] = [[[0.,0.,0.],[0.,0.,.15]]]*2
        group["forces"] = np.ones((2,2,3))
    data = report(tmp_path, quantities=["energy","force"], history=True, pair=[0,1])
    np.testing.assert_allclose(data["quantities"]["energy"]["energy(sigma->0)"], [-1.8,-2.9])
    assert data["quantities"]["force"]["forces"].shape == (2,3)
    assert report(path, quantities=["energy"])["quantities"]["energy"]["free energy    TOTEN"] == -3.
    assert data["surface"]["pair"]["distance_A"] == pytest.approx(1.8)
    monkeypatch.syspath_prepend(str(ROOT/"viewer/lib"))
    from p4vasp.ase_import import read_structure
    assert read_structure({"path":path})["atoms"] == 2
