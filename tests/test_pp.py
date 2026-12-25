"""No real user settings, PAW data, ASE, GTK or network required."""
import os
from pathlib import Path
import subprocess
import sys
import tarfile

import pytest

ROOT = Path(__file__).resolve().parents[1]


def library(folder):
    for name in ('Cu', 'Cu_pv', 'O', 'O_h'):
        path = folder/name/'POTCAR'
        path.parent.mkdir(parents=True)
        path.write_text(f'Synthetic\n TITEL = PAW_TEST {name} 01Jan2000\n LEXCH = PE\n'
                        ' ZVAL = 6; ENMAX = 400;\n End of Dataset\n')
    return folder


@pytest.fixture
def run(tmp_path, monkeypatch):
    monkeypatch.setenv('HOME', str(tmp_path))
    monkeypatch.setenv('P4VASP_HOME', str(ROOT/'viewer'))
    monkeypatch.setenv('PYTHONPATH', str(ROOT/'viewer/lib'))
    for key in ('QROB_POTCAR_DIR', 'QROBOT_POTCAR_DIR', 'QROBOT_POTCAR_ARCHIVE'):
        monkeypatch.delenv(key, raising=False)

    def invoke(*args, status=0, direct=False, command=None):
        prefix = command or [sys.executable, '-S', ROOT/'bin/pp.py' if direct else ROOT/'bin/qr']
        if not command and not direct:
            prefix += ['pp']
        result = subprocess.run([*prefix, *args], cwd=tmp_path, text=True, capture_output=True)
        assert result.returncode == status, result.stdout + result.stderr
        return result.stdout
    return invoke


def test_preferences_and_order(run, tmp_path, monkeypatch):
    base = library(tmp_path/'library path')
    monkeypatch.setenv('QROB_POTCAR_DIR', str(tmp_path/'unavailable'))
    run('--library', base)
    assert '* Cu_pv (Wiki)' in run('--list', 'Cu', direct=True)
    run('--default', 'Cu', 'O_h')
    assert not (tmp_path/'POTCAR').exists()
    assert 'Cu  Cu  Cu_pv' in run('--defaults')
    assert '* Cu ' in run('--list', 'Cu')
    run('--default', 'Cu_pv', 'O_bad', status=1)
    assert 'Cu  Cu  Cu_pv' in run('--defaults')
    (tmp_path/'00').mkdir()
    (tmp_path/'00/POSCAR').write_text('test\n1\n1 0 0\n0 1 0\n0 0 1\nO Cu O\n1 2 1\n')
    run(direct=True)
    output = tmp_path/'POTCAR'
    assert output.read_bytes() == b''.join((base/n/'POTCAR').read_bytes() for n in ['O_h','Cu','O_h'])
    (tmp_path/'POSCAR').write_text('Cu O\n1\n1 0 0\n0 1 0\n0 0 1\n2 1\n')
    assert 'POTCAR: Cu O_h' in run()
    run('--default', 'Cu_pv')
    assert 'Cu' not in run('--defaults')
    assert '* Cu_pv (Wiki)' in run('--list', 'Cu')
    before = output.read_bytes()
    (base/'Cu_pv/POTCAR').unlink()
    run(status=1)
    assert output.read_bytes() == before
    run('../Cu', status=1)


def test_desktop_and_cli_share_choices(run, tmp_path):
    base = library(tmp_path/'lib')
    run('--library', base)
    run('--default', 'Cu')
    run('''from p4vasp.potcar import *
config = settings()
folder = choose_library(config)
assert preferred(config, folder, "Cu") == "Cu"
save_preferences(ResourceStore(), folder, {"O":"O_h"})
''', command=[sys.executable, '-S', '-c'])
    assert 'POTCAR: Cu O_h' in run('Cu', 'O')
    assert (tmp_path/'.q-robot/resources/potcar.json').exists()
    assert not (tmp_path/'.p4vasp/resources/potcar.json').exists()
    run('--library', library(tmp_path/'other'))
    assert 'POTCAR: Cu_pv O' in run('Cu', 'O')


def test_env_and_home(run, tmp_path, monkeypatch):
    base = library(tmp_path/'.qrob/potcars')
    assert 'POTCAR: Cu_pv' in run('Cu')
    monkeypatch.setenv('QROB_POTCAR_DIR', str(base))
    run('--default', 'Cu')
    assert 'POTCAR: Cu\n' in run('Cu')
    assert '* Cu ' in run('--read-only','pp','--list','Cu', command=[sys.executable,'-S',ROOT/'bin/qr'])


def test_cluster_install(run, tmp_path):
    folder = library(tmp_path/'source')
    archive = tmp_path/'test.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        tar.add(folder, arcname='potcars')
    install = ['bash', ROOT/'install/install_cluster.sh']
    run('--archive', archive, command=install)
    assert 'POTCAR: Cu_pv' in run('Cu', command=[tmp_path/'.local/bin/pp.py'])
    target = tmp_path/'.q-robot/potcars/Cu/POTCAR'
    target.write_text('original')
    run('--archive', archive, command=install)
    assert target.read_text() == 'original'


def test_bad_archive(run, tmp_path):
    folder = library(tmp_path/'source')
    archive = tmp_path/'test.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        tar.add(folder/'Cu/POTCAR', arcname='../Cu/POTCAR')
    run('--archive', archive, command=['bash', ROOT/'install/install_cluster.sh'], status=1)
    assert not (tmp_path/'.q-robot/potcars').exists()
