"""Regression tests for the 2026-12 systematic upgrade (see PROJECT_MEMORY.md)."""

from pathlib import Path
import os
import subprocess
import sys

import numpy as np
import pytest

from brain import outcar

ROOT = Path(__file__).resolve().parents[1]
ase = pytest.importorskip('ase')
from ase import Atoms  # noqa: E402
from ase.io import read, write  # noqa: E402


def mode_line(index, cm, mev, imaginary=False):
    tag = 'f/i=' if imaginary else 'f  ='
    return f'{index:4d} {tag}  1.000 THz  6.283 2PiTHz {cm:9.4f} cm-1 {mev:9.4f} meV\n'


def freq_outcar(path, blocks=2, ibrion=5):
    """A frequency OUTCAR whose mode list is printed ``blocks`` times (NWRITE=3)."""
    modes = [(2349.0, 291.2), (1333.0, 165.3), (667.0, 82.7), (667.0, 82.7), (30.0, 3.7)]
    header = ('vasp.6.4\n' + outcar.LOOK_SEPARATE + '\n' + '\n' * 19
              + f'Startparameter\n IBRION = {ibrion}; NSW = 1\n' + outcar.LOOK_SEPARATE + '\n')
    body = ''
    for _ in range(blocks):
        body += 'Eigenvectors and eigenvalues of the dynamical matrix\n'
        body += ''.join(mode_line(i + 1, cm, mev) for i, (cm, mev) in enumerate(modes))
        body += mode_line(len(modes) + 1, 50.0, 6.2, imaginary=True)
    path.write_text(header + body)
    return modes


# --- frequencies -----------------------------------------------------------

@pytest.mark.parametrize('blocks', [1, 2])
def test_mode_block_keeps_degenerate_and_drops_nwrite3_repeat(tmp_path, blocks):
    path = tmp_path / 'OUTCAR'
    modes = freq_outcar(path, blocks)
    parsed = outcar.get_vibrational_modes(path)
    real = [m for m in parsed if not m.imaginary]
    assert [m.wavenumber_cm for m in real] == [cm for cm, _ in modes]  # both 667 bends kept
    assert [m.wavenumber_cm for m in parsed if m.imaginary] == [50.0]
    assert len(outcar.get_frequencies(path)[0]) == blocks * len(modes)  # raw reader unchanged


def test_zpe_counts_each_mode_once(tmp_path, capsys):
    from actions.thermochemistry.zpe import main as zpe_main
    path = tmp_path / 'OUTCAR'
    modes = freq_outcar(path, blocks=2)
    assert zpe_main(['-i', str(path)]) == 0
    expected = sum(mev for _, mev in modes) / 2000.0
    assert f'ZPE: {expected:.6f} eV' in capsys.readouterr().out


def test_zpe_shell_matches_python(tmp_path):
    path = tmp_path / 'OUTCAR'
    modes = freq_outcar(path, blocks=2)
    result = subprocess.run(['bash', str(ROOT / 'actions/thermochemistry/zpe.sh'), str(path)],
                            capture_output=True, text=True, check=True)
    assert float(result.stdout) == pytest.approx(sum(m for _, m in modes) / 2000.0, abs=1e-3)


def test_gs_species_keeps_degenerate_modes(tmp_path):
    from actions.thermochemistry.get_GS_species import vibrational_energies
    calc = tmp_path / 'CO2_gas'
    calc.mkdir()
    modes = freq_outcar(calc / 'OUTCAR_freq', blocks=2)
    energies = vibrational_energies(calc)
    assert len(energies) == len(modes)
    assert energies[2] == energies[3]


def test_entropy_cli(tmp_path):
    path = tmp_path / 'OUTCAR'
    freq_outcar(path)
    result = subprocess.run([sys.executable, str(ROOT / 'actions/thermochemistry/entropy.py'), '300', '-i', str(path)],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert 'Temperature (K):\t300.0' in result.stdout


def test_campbell_sellers_sign_and_units():
    from ase.units import kB
    from actions.thermochemistry.get_entropy import campbell_sellers_entropy
    s_gas = 0.002  # eV/K
    assert campbell_sellers_entropy(s_gas) == pytest.approx(0.7 * s_gas - 3.3 * kB)
    assert campbell_sellers_entropy(s_gas) < 0.7 * s_gas


def test_species_free_energy_subtracts_ts(tmp_path):
    from actions.thermochemistry.get_species_entropy import harmonic_terms
    (tmp_path / 'freq').mkdir()
    (tmp_path / 'OUTCAR').write_text('energy(sigma->0) = -10.0\n')
    freq_outcar(tmp_path / 'freq' / 'OUTCAR')
    energy, zpe, ts, g = harmonic_terms(tmp_path, 298.15)
    assert ts > 0
    assert g == pytest.approx(energy + zpe - ts)


# --- magnetization -----------------------------------------------------------

def test_get_mag_reports_tot_column_once(tmp_path):
    (tmp_path / 'OUTCAR').write_text(
        'magnetization (x)\n\n# of ion s p d tot\n----------------\n'
        ' 1 0.1 0.2 1.7 2.0\n 2 0.0 0.0 0.0 0.0\n----------------\ntot 0.1 0.2 1.7 2.0\n')
    write(tmp_path / 'POSCAR', Atoms('FeO', positions=[[0, 0, 0], [2, 0, 0]], cell=[5, 5, 5], pbc=True))
    assert outcar.get_total_magnetization(tmp_path / 'OUTCAR') == {1: 2.0, 2: 0.0}
    result = subprocess.run([sys.executable, str(ROOT / 'actions/analysis/get_mag.py')],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert '0,Fe,2.0' in result.stdout  # previously 4.0 (s+p+d+tot)


# --- INCAR -----------------------------------------------------------------

def test_incar_alter_matches_exact_keyword(tmp_path, monkeypatch):
    from brain import incar
    monkeypatch.chdir(tmp_path)
    Path('INCAR').write_text('EDIFF = 1E-5\nEDIFFG = -0.03\n# NCORE = 4 comment\n')
    incar.incar_alter('EDIFF', '1E-6')
    text = Path('INCAR').read_text()
    assert 'EDIFF = 1E-6' in text and 'EDIFFG = -0.03' in text
    incar.incar_delete('EDIFF')
    assert 'EDIFFG = -0.03' in Path('INCAR').read_text()
    assert '# NCORE = 4 comment' in Path('INCAR').read_text()


def test_freq_incar_omits_ncore_and_can_repeat(tmp_path, monkeypatch):
    from brain import incar
    monkeypatch.chdir(tmp_path)
    for _ in range(2):  # the old freq_update deleted a global and raised KeyError here
        incar.build_incar(['freq'])
        text = Path('INCAR').read_text()
        assert 'NCORE' not in text and 'IBRION = 5' in text
    incar.build_incar(['single'])
    assert 'NCORE = 8' in Path('INCAR').read_text()


def test_mlmd_writes_one_nsw(tmp_path, monkeypatch):
    from brain import incar
    monkeypatch.chdir(tmp_path)
    incar.build_incar(['mlmd'])
    nsw = [line for line in Path('INCAR').read_text().splitlines() if line.split('=')[0].strip() == 'NSW']
    assert nsw == ['NSW = 500000 ']
    assert "ML_ICRITERIA" in incar.tasks_incar['d_cal_mltrain']


def test_magmom_follows_poscar_blocks():
    from brain.incar import MAGMOM_SCALE, mag_value_database, magmom_string
    expected_fe = MAGMOM_SCALE * mag_value_database['Fe']
    parts = magmom_string(['Fe', 'Fe', 'O', 'Fe']).split()
    assert [p.split('*')[0] for p in parts] == ['2', '1', '1']
    assert float(parts[0].split('*')[1]) == pytest.approx(expected_fe)


# --- structures ------------------------------------------------------------

def test_xps_puts_excited_atom_in_own_block(tmp_path):
    atoms = Atoms('OCuCuO', positions=[[0, 0, 0], [2, 0, 0], [0, 2, 0], [2, 2, 2]], cell=[6, 6, 6], pbc=True)
    write(tmp_path / 'POSCAR', atoms)
    result = subprocess.run([sys.executable, str(ROOT / 'actions/inputs/xps.py'), '3'],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / 'POSCAR_xps').read_text().splitlines()
    assert lines[5].split() == ['O', 'O', 'Cu']
    assert lines[6].split() == ['1', '1', '2']
    out = read(tmp_path / 'POSCAR_xps')
    np.testing.assert_allclose(out.positions[0], atoms.positions[3])


def test_cssm_slab_is_valid_vasp5(tmp_path, monkeypatch):
    from actions.structure.cssm import main as cssm_main
    monkeypatch.chdir(tmp_path)
    assert cssm_main(['Cu']) == 0
    lines = (tmp_path / 'POSCAR_Cu_2').read_text().splitlines()
    assert lines[5].split() == ['Cu'] and lines[6].split() == ['16']  # no duplicated element line
    slab = read(tmp_path / 'POSCAR_Cu_2')
    assert slab.positions[:, 2].min() == pytest.approx(0.0)
    assert len(slab.constraints[0].index) == 8


def test_kpoints_import_has_no_poscar_side_effect(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    import importlib
    from brain import kpoints
    importlib.reload(kpoints)
    assert kpoints._lattice_lengths() is None
    Path('KPOINTS').write_text('k\n10\nLine\nrec\n0 0 0 G\n0.5 0 0 M\n\n0.5 0 0 M\n0.3 0.3 0 K\n')
    lines, pairs = kpoints.read_kpoints_band()
    assert pairs == 2 and isinstance(pairs, int)
    assert len(kpoints.get_k_add_lines(lines, pairs)) == 20


def test_mlab_from_vasprun_is_cartesian_and_grouped(tmp_path):
    from brain.ml_ab import parse_vasprun_to_mlab_configurations
    atominfo = ('<atominfo><array name="atoms"><set>'
                + ''.join(f'<rc><c>{s}</c></rc>' for s in ('Cu', 'O', 'Cu'))
                + '</set></array></atominfo>')
    step = '''<calculation><energy><i name="e_fr_energy">-1</i></energy><structure><crystal>
    <varray name="basis"><v>4 0 0</v><v>0 5 0</v><v>0 0 10</v></varray></crystal>
    <varray name="positions"><v>0.5 0 0</v><v>0 0.5 0</v><v>0 0 0.5</v></varray></structure>
    <varray name="forces"><v>1 0 0</v><v>2 0 0</v><v>3 0 0</v></varray>
    <varray name="stress"><v>1 0 0</v><v>0 1 0</v><v>0 0 1</v></varray></calculation>'''
    path = tmp_path / 'vasprun.xml'
    path.write_text('<modeling>' + atominfo + step + '</modeling>')
    config = parse_vasprun_to_mlab_configurations(path)[0]
    assert (config.atom_symbols, config.atom_counts) == (['Cu', 'O'], [2, 1])
    assert config.atom_positions == [[2.0, 0.0, 0.0], [0.0, 0.0, 5.0], [0.0, 2.5, 0.0]]
    assert [f[0] for f in config.atom_forces] == [1.0, 3.0, 2.0]


def test_journal_module_imports():
    from brain import journal
    assert journal.get_abb('Journal of Catalysis') == 'J. Catal.'


# --- shell helpers -----------------------------------------------------------

def run_save(cwd, *args):
    return subprocess.run(['bash', str(ROOT / 'actions/jobs/save_calculations.sh'), *args],
                          cwd=cwd, capture_output=True, text=True)


def test_save_calculations_refuses_overwrite(tmp_path):
    for name in ('POSCAR', 'CONTCAR', 'OUTCAR', 'OUTCAR-1'):
        (tmp_path / name).write_text(name)
    assert run_save(tmp_path, '1').returncode == 1
    assert (tmp_path / 'OUTCAR-1').read_text() == 'OUTCAR-1'
    assert (tmp_path / 'OUTCAR').exists()


def test_save_calculations_empty_contcar_restores_poscar(tmp_path):
    (tmp_path / 'POSCAR').write_text('original geometry\n')
    (tmp_path / 'CONTCAR').write_text('')
    (tmp_path / 'OUTCAR').write_text('partial\n')
    result = run_save(tmp_path)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / 'POSCAR').read_text() == 'original geometry\n'
    assert (tmp_path / 'OUTCAR-1').exists() and not (tmp_path / 'OUTCAR').exists()


def test_save_calculations_normal_restart(tmp_path):
    (tmp_path / 'POSCAR').write_text('start\n')
    (tmp_path / 'CONTCAR').write_text('relaxed\n')
    (tmp_path / 'OUTCAR').write_text('run\n')
    assert run_save(tmp_path).returncode == 0
    assert (tmp_path / 'POSCAR').read_text() == 'relaxed\n'
    assert (tmp_path / 'POSCAR-1').read_text() == 'start\n'


def test_get_ts_picks_highest_energy_numerically(tmp_path):
    energies = {'01': -100.5, '02': -99.2, '03': -101.0}
    for name, energy in energies.items():
        (tmp_path / name).mkdir()
        (tmp_path / name / 'OUTCAR').write_text(
            f'  energy  without entropy=  {energy}  energy(sigma->0) =  {energy}\n')
    env = dict(os.environ, PATH=f"{ROOT / 'actions/analysis'}:{os.environ['PATH']}")
    result = subprocess.run(['bash', str(ROOT / 'actions/analysis/get_ts.sh')], cwd=tmp_path,
                            capture_output=True, text=True, env=env)
    assert result.stdout.strip() == '02'


# --- follow-up fixes (second pass) -----------------------------------------

def test_make_molecule_whole_rejoins_split_gas(tmp_path):
    from ase.build import molecule
    from brain.lattice import make_molecule_whole
    nh3 = molecule('NH3')
    nh3.set_cell([12.0, 12.0, 12.0])
    nh3.center()
    reference = nh3.get_moments_of_inertia()
    nh3.pbc = True
    split = nh3.copy()
    split.translate([6.0 - split.positions[0, 0] + 0.1, 0, 0])  # N just past mid
    split.positions[:, 0] -= 6.0  # put the molecule across the x = 0 face
    split.wrap()
    assert np.ptp(split.positions[:, 0]) > 6.0  # really split
    whole = make_molecule_whole(split)
    assert not whole.pbc.any()
    assert np.allclose(whole.get_moments_of_inertia(), reference, atol=1e-6)


def test_switch_atoms_swaps_and_checks(tmp_path):
    atoms = Atoms('MoCuNi', positions=[[0, 0, 0], [2, 0, 0], [4, 0, 0]], cell=[8, 8, 8], pbc=True)
    write(tmp_path / 'POSCAR', atoms, format='vasp')
    script = [sys.executable, str(ROOT / 'actions/structure/switch_atoms.py')]
    run = lambda *a: subprocess.run(script + list(a), cwd=tmp_path, capture_output=True, text=True)
    assert run('0', 'Mo', '2', 'Ni').returncode == 0
    assert read(tmp_path / 'POSCAR_switched').get_chemical_symbols() == ['Ni', 'Cu', 'Mo']
    assert run('0', '2').returncode == 0
    assert read(tmp_path / 'POSCAR_switched').get_chemical_symbols() == ['Ni', 'Cu', 'Mo']
    bad = run('0', 'Ni', '2', 'Mo')
    assert bad.returncode != 0 and 'atom 0 is Mo' in bad.stderr
    assert run('--set', '1=Fe').returncode == 0
    assert read(tmp_path / 'POSCAR_switched').get_chemical_symbols() == ['Mo', 'Fe', 'Ni']


def test_xdatcar_module_has_no_import_side_effect(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    import importlib
    from brain import xdatcar
    importlib.reload(xdatcar)  # no XDATCAR here: must not print or fail
    lines = ['sys\n', '1.0\n', '5 0 0\n', '0 5 0\n', '0 0 5\n', 'H\n', '2\n']
    for step in (1, 2):
        lines += [f'Direct configuration=     {step}\n', f'0.{step} 0 0\n', f'0.{step} 0.5 0\n']
    (tmp_path / 'XDATCAR').write_text(''.join(lines))
    assert xdatcar.get_block_num() == 2
    assert xdatcar.load().num_block == 2
    assert xdatcar.get_atom_from_xdatcar(2, 1).startswith('0.2 0 0')


def test_job_report_env_override(tmp_path, monkeypatch):
    import importlib
    from brain import job
    monkeypatch.setenv('QROB_JOB_REPORT', str(tmp_path / 'r.txt'))
    importlib.reload(job)
    assert job.DEFAULT_REPORT == tmp_path / 'r.txt'
    monkeypatch.delenv('QROB_JOB_REPORT')
    importlib.reload(job)
    assert 'Q_robot' not in str(job.DEFAULT_REPORT) or job.LEGACY_REPORT.exists()


def test_gui_vdw_presets_have_no_lvdw():
    import json
    config = json.loads((ROOT / 'incar_gui/task_config.json').read_text())
    for name in ('D3-0', 'D3-BJ', 'D4'):
        assert 'LVDW' not in config['Correction'][name]['params']
        assert 'IVDW' in config['Correction'][name]['params']
