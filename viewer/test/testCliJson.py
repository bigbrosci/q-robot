"""--json for p4v dos, potcar and bulk through p4v.py, plus the shared envelope.

Synthetic data only (DOS fixture, fake PAW headers). DOS and bulk need the science
Python; run with .venv-science/bin/python (they are skipped otherwise).
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'test'))
from p4vasp import cli_json  # noqa: E402

try:
    import pymatgen  # noqa: F401
    import ase  # noqa: F401
    SCIENCE = True
except ImportError:
    SCIENCE = False


def p4v(*args, cwd, env=None):
    environment = dict(os.environ, P4VASP_HOME=str(ROOT), PYTHONPATH=str(ROOT/'lib'), DISPLAY='', WAYLAND_DISPLAY='',
                       P4VASP_SCIENCE_PYTHON=sys.executable, P4VASP_PYMATGEN_PYTHON=sys.executable,
                       P4VASP_ASE_PYTHON=sys.executable, **(env or {}))
    run = subprocess.run([sys.executable, str(ROOT/'p4v.py'), *args], cwd=cwd, env=environment,
                         capture_output=True, text=True, timeout=120)
    return run.returncode, run.stdout, run.stderr


class EnvelopeTest(unittest.TestCase):
    def test_envelope_shape_and_cleaning(self):
        data = json.loads(cli_json.envelope('x', dict(a=float('nan'), b=(1, 2.5), c=Path('/tmp/f')), files=['rel']))
        self.assertEqual(data['schema'], 'p4vasp-cli/1')
        self.assertEqual(data['result'], dict(a=None, b=[1, 2.5], c='/tmp/f'))
        self.assertTrue(Path(data['files'][0]).is_absolute())
        self.assertNotIn('error', data)
        failed = json.loads(cli_json.envelope('x', error=ValueError('bad')))
        self.assertEqual((failed['ok'], failed['error'], failed['result']), (False, 'bad', None))

    def test_tools_copy_matches_schema(self):
        text = (ROOT/'bin/vasp_tools.py').read_text()
        self.assertIn("SCHEMA = '%s'" % cli_json.SCHEMA, text)


class PotcarJsonTest(unittest.TestCase):
    def test_potcar_json_and_error(self):
        from testPotcar import fake
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp).resolve()
            library = tmp/'lib'/'PBE.64'
            for name in ('Cu', 'Cu_pv', 'O'): fake(library, name)
            (tmp/'work').mkdir()
            env = dict(HOME=str(tmp/'home'))
            code, out, err = p4v('pp', 'Cu', 'O', '--library', str(library), '--json', cwd=tmp/'work', env=env)
            self.assertEqual(code, 0, err)
            data = json.loads(out)
            self.assertTrue(data['ok'])
            self.assertEqual([p['name'] for p in data['result']['potentials']], ['Cu_pv', 'O'])  # recommended default
            self.assertEqual(data['result']['potentials'][0]['enmax_eV'], 400.0)
            self.assertEqual(data['files'], [str(tmp/'work'/'POTCAR')])
            code, out, err = p4v('pp', 'Cu', '--library', str(library), '--json', cwd=tmp/'work', env=env)
            data = json.loads(out)
            self.assertEqual((code, data['ok']), (1, False))


@unittest.skipUnless(SCIENCE, 'needs ASE and pymatgen: run with .venv-science/bin/python')
class ScienceJsonTest(unittest.TestCase):
    def test_dos_json_without_csv(self):
        from dos_projected_fixtures import projected_calculation
        with tempfile.TemporaryDirectory() as tmp:
            source = projected_calculation(Path(tmp)/'calc')
            code, out, err = p4v(str(source/'DOSCAR'), '1-2', 'd', 'both', '-6', '0', '-', '--json', cwd=tmp)
            self.assertEqual(code, 0, err)
            data = json.loads(out)
            self.assertEqual((data['command'], data['ok'], data['result']['csv'], data['files']), ('dos', True, None, []))
            names = [p['name'] for p in data['result']['properties']]
            self.assertIn('d-band center', names)
            self.assertNotIn('replay', data['result'])
            self.assertFalse((Path(tmp)/'-').exists())
            code, out, err = p4v(str(source/'DOSCAR'), '1-2', 'd', 'both', '-6', '0', 'r.csv', '--json', cwd=tmp)
            self.assertEqual(json.loads(out)['files'], [str((Path(tmp)/'r.csv').resolve())])
            code, out, err = p4v(str(source/'DOSCAR'), '1-2', 'd', 'both', '-6', '0', 'r.csv', '--json', cwd=tmp)
            self.assertEqual((code, json.loads(out)['ok']), (1, False))

    def test_bulk_and_tools_json_via_p4v(self):
        with tempfile.TemporaryDirectory() as tmp:
            code, out, err = p4v('bulk', 'Cu', 'fcc', 'cubic', '--a', '3.615', '-o', 'POSCAR', '--json', cwd=tmp)
            self.assertEqual(code, 0, err)
            data = json.loads(out)
            self.assertEqual((data['result']['formula'], data['result']['natoms']), ('Cu4', 4))
            self.assertAlmostEqual(data['result']['volume_A3'], 3.615**3)
            code, out, err = p4v('supercell', 'POSCAR', '2', '2', '2', '--json', cwd=tmp)
            self.assertEqual(code, 0, err)
            self.assertEqual(json.loads(out)['result']['natoms'], 32)


if __name__ == '__main__':
    unittest.main()
