from io import StringIO
import json
from pathlib import Path
import subprocess
import sys

from ase.build import bulk
from ase.io import read
import numpy as np
import pytest
from scipy.spatial.distance import pdist

from brain.wulff import DATA, build, nearest


@pytest.mark.parametrize("symbol", DATA["metals"])
def test_nearest_shell_and_poscar(symbol):
    record = DATA["metals"][symbol]
    kind, a = record["lattice"], record["lattice_A"]
    # Independent cubic lattice enumeration. Calculate when each lattice
    # point enters the Wulff body for all permutations and signs of hkl.
    sites = bulk(symbol, kind, a=a, cubic=True).repeat((11,11,11)).positions - 5*a
    half_units = np.rint(2*sites/a).astype(int)
    folded = np.sort(abs(half_units), axis=1)[:, ::-1]
    entry = np.zeros(len(sites))
    assert len(record["surface_J_m2"]) >= 12
    for name, gamma in record["surface_J_m2"].items():
        hkl = np.array(list(map(int, name)))
        projection = folded @ hkl
        spacing = np.gcd.reduce(projection)
        threshold = (projection-spacing/2) / (np.linalg.norm(hkl)*gamma)
        entry = np.maximum(entry, threshold)
    levels, counts = np.unique(entry, return_counts=True)
    index = np.argmin(abs(counts.cumsum()-300))
    reference = half_units[entry <= levels[index]]
    result = build(symbol, atoms=300)
    cluster = read(StringIO(result["poscar"]), format="vasp")
    assert len(cluster) == result["atoms"] == len(reference)
    coords = (cluster.positions-cluster.cell.lengths()/2)*2/a
    assert set(map(tuple, np.rint(coords).astype(int))) == set(map(tuple, reference))
    assert set(cluster.get_chemical_symbols()) == {symbol}
    np.testing.assert_allclose(cluster.positions.min(axis=0), 8)
    np.testing.assert_allclose(cluster.cell.lengths()-cluster.positions.max(axis=0), 8)
    assert pdist(cluster.positions).max()/10 == pytest.approx(result["diameter_nm"])


def test_matching():
    assert nearest(300, [330, 295]) == 295
    assert nearest(300, [305, 295]) == 295
    assert build("Cu", atoms=321)["atoms"] == 321
    for target in (1.8, 2.0):
        result = build("Pt", diameter=target)
        below, above = result["candidates"]
        assert below <= target <= above
        assert result["diameter_nm"] == min([below, above], key=lambda d: abs(d-target))
        assert pdist(read(StringIO(result["poscar"]), format="vasp").positions).max()/10 == pytest.approx(result["diameter_nm"])


@pytest.mark.parametrize("kwargs", [{}, {"atoms":0}, {"atoms":3.4}, {"diameter":float("nan")},
                                    {"atoms":300, "diameter":2}, {"atoms":300, "vacuum":-1}])
def test_invalid(kwargs):
    with pytest.raises(ValueError):
        build("Pt", **kwargs)


def test_launcher(tmp_path):
    cmd = [sys.executable, Path(__file__).resolve().parents[1]/"bin/qr", "wulff", "Cu", "--atoms", "300"]
    result = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True, check=True)
    assert json.loads(result.stdout)["atoms"] == 321
    assert len(read(tmp_path/"POSCAR", format="vasp")) == 321
    (tmp_path/"POSCAR").write_text("original")
    assert subprocess.run(cmd, cwd=tmp_path, capture_output=True).returncode != 0
    assert (tmp_path/"POSCAR").read_text() == "original"
