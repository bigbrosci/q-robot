"""Exercise the isolated science worker using a distorted neutral water molecule."""
import json
from pathlib import Path
import subprocess
import sys

import pytest

pytest.importorskip('rdkit.Chem.rdDetermineBonds')
pytest.importorskip('ase')
from ase.io import read

ROOT = Path(__file__).resolve().parents[1]
WATER = """Water
1.0
12 0 0
0 12 0
0 0 12
O H
1 2
Selective dynamics
Cartesian
5 5 5 F F F
6.1 5 5 T T T
4.7 5.95 5 T T T
"""


def worker(tmp_path, source, *args):
    (tmp_path / 'POSCAR').write_text(source)
    proc = subprocess.run([sys.executable, '-I', str(ROOT / 'viewer/bin/mlip_relax.py'),
                           'POSCAR', '--model', 'uff', '--json', *args],
                          cwd=tmp_path, capture_output=True, text=True, timeout=60)
    result = json.loads(proc.stdout)
    assert result['ok'] == (proc.returncode == 0)
    return result


def test_uff_preserves_order_cell_and_fixed_atoms(tmp_path):
    result = worker(tmp_path, WATER)['result']
    assert result['backend'] == 'rdkit-uff' and result['converged']
    assert result['fmax_final_eV_per_A'] < .05 and result['e_final_eV'] < result['e_initial_eV']
    initial, final = read(tmp_path / 'POSCAR'), read(result['output'])
    assert initial.get_chemical_symbols() == final.get_chemical_symbols()
    assert final.cell.array == pytest.approx(initial.cell.array)
    assert final.positions[0] == pytest.approx(initial.positions[0])
    assert final.constraints[0].get_indices().tolist() == [0]
    assert len(read(result['trajectory'], index=':')) == result['steps'] + 1
    assert (tmp_path / 'POSCAR').read_text() == WATER


def test_uff_rejects_periodic_bonds_and_cell_optimization(tmp_path):
    assert 'fixed cell' in worker(tmp_path, WATER, '--cell')['error']
    periodic = WATER.replace('12 0 0', '1.8 0 0')
    assert 'periodic' in worker(tmp_path, periodic)['error']
    assert not (tmp_path / 'POSCAR_mlip').exists()
