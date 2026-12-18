"""p4v relax through p4v.py with the ASE EMT test potential (no PyTorch needed).

Synthetic structures only. Needs ASE: run with .venv-science/bin/python (skipped otherwise).
Real MACE/UMA models are not exercised here; see doc/mlip-relax-zh.md.
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))

try:
    import ase  # noqa: F401
    ASE = True
except ImportError:
    ASE = False


def p4v(*args, cwd, env=None):
    environment = {k: v for k, v in os.environ.items()
                   if k not in ('P4VASP_MACE_PYTHON', 'P4VASP_FAIRCHEM_PYTHON')}
    environment.update(P4VASP_HOME=str(ROOT), PYTHONPATH=str(ROOT/'lib'), DISPLAY='', WAYLAND_DISPLAY='',
                       P4VASP_SCIENCE_PYTHON=sys.executable, P4VASP_ASE_PYTHON=sys.executable, **(env or {}))
    run = subprocess.run([sys.executable, str(ROOT/'p4v.py'), 'relax', *args], cwd=cwd, env=environment,
                         capture_output=True, text=True, timeout=300)
    return run.returncode, run.stdout, run.stderr


def slab(path):
    """Cu(111) 2x2x3 with O on fcc hollow, bottom layer fixed, slightly displaced."""
    from ase.build import add_adsorbate, fcc111
    from ase.constraints import FixAtoms
    from ase.io import write
    atoms = fcc111('Cu', (2, 2, 3), vacuum=6.0)
    atoms.set_constraint(FixAtoms(indices=[a.index for a in atoms if a.tag == 3]))
    add_adsorbate(atoms, 'O', 1.6, 'fcc')
    atoms.positions[-1, 2] += 0.3
    write(str(path), atoms, format='vasp', direct=True, sort=False)
    return atoms


class LauncherTest(unittest.TestCase):
    def test_model_routing_and_missing_environment(self):
        from p4vasp import mlip_launcher as launcher
        self.assertEqual(launcher.model_of(['POSCAR']), 'mace-mp-medium')
        self.assertEqual(launcher.model_of(['POSCAR', '--model', 'uma-s-1p1']), 'uma-s-1p1')
        self.assertEqual(launcher.model_of(['--model=emt']), 'emt')
        self.assertEqual([launcher.backend_of(m) for m in ('emt', 'mace-mp-small', 'uma-m-1p1', 'x')],
                         ['emt', 'mace', 'fairchem', None])
        import p4vasp
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(p4vasp, 'p4vasp_home', tmp), \
                mock.patch.dict(os.environ, {}, clear=False):
            for name in ('P4VASP_MACE_PYTHON', 'P4VASP_FAIRCHEM_PYTHON'): os.environ.pop(name, None)
            self.assertIsNone(launcher.find_python('mace'))
            self.assertIsNone(launcher.find_python('fairchem'))
            os.environ['P4VASP_MACE_PYTHON'] = '/x/python'
            self.assertEqual(launcher.find_python('mace'), '/x/python')

    def test_tools_copy_matches_schema(self):
        from p4vasp import cli_json
        self.assertIn("SCHEMA = '%s'" % cli_json.SCHEMA, (ROOT/'bin/mlip_relax.py').read_text())


@unittest.skipUnless(ASE, 'needs ASE: run with .venv-science/bin/python')
class RelaxTest(unittest.TestCase):
    def test_relax_json_keeps_fixed_atoms_and_writes_three_files(self):
        from ase.io import read
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            start = slab(tmp/'POSCAR')
            code, out, err = p4v('POSCAR', '--model', 'emt', '--json', cwd=tmp)
            self.assertEqual(code, 0, err)
            data = json.loads(out)
            result = data['result']
            self.assertTrue(data['ok'])
            self.assertTrue(result['converged'])
            self.assertEqual((result['natoms'], result['fixed_atoms'], result['backend']), (13, 4, 'ase-emt'))
            self.assertLess(result['e_final_eV'], result['e_initial_eV'])
            self.assertLessEqual(result['fmax_final_eV_per_A'], 0.05)
            names = sorted(Path(f).name for f in data['files'])
            self.assertEqual(names, ['POSCAR_mlip', 'relax_mlip.json', 'relax_mlip.traj'])
            self.assertIn('not from VASP', data['warnings'][0])
            relaxed = read(str(tmp/'POSCAR_mlip'))
            fixed = [a.index for a in start if a.tag == 3]
            self.assertEqual(len(relaxed.constraints[0].index), 4)
            self.assertLess(abs(relaxed.positions[fixed]-start.positions[fixed]).max(), 1e-6)
            self.assertGreater(abs(relaxed.positions[-1]-start.positions[-1]).max(), 1e-3)
            self.assertEqual(json.loads((tmp/'relax_mlip.json').read_text())['result']['steps'], result['steps'])
            self.assertGreater(len(read(str(tmp/'relax_mlip.traj'), ':')), 1)
            code, out, err = p4v('POSCAR', '--model', 'emt', '--json', cwd=tmp)
            data = json.loads(out)
            self.assertEqual((code, data['ok']), (1, False))
            self.assertIn('--force', data['error'])
            code, out, err = p4v('POSCAR', '--model', 'emt', '--force', '-o', 'out/CONTCAR_emt', '--json', cwd=tmp)
            self.assertNotEqual(code, 0)  # missing folder is an error, not a crash
            self.assertFalse(json.loads(out)['ok'])

    def test_text_single_point_and_cell(self):
        from ase.build import bulk
        from ase.io import write
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            slab(tmp/'POSCAR')
            code, out, err = p4v('POSCAR', '--model', 'emt', '--single', cwd=tmp)
            self.assertEqual(code, 0, err)
            self.assertIn('fmax', out)
            self.assertFalse((tmp/'POSCAR_mlip').exists())
            code, out, err = p4v('POSCAR', '--model', 'emt', '--steps', '2', cwd=tmp)
            self.assertEqual(code, 0, err)
            self.assertIn('NOT converged', out)
            self.assertIn('Not converged', err)
            write(str(tmp/'bulk.vasp'), bulk('Cu', 'fcc', a=3.8, cubic=True), format='vasp')
            code, out, err = p4v('bulk.vasp', '--model', 'emt', '--cell', '-o', 'Cu_cell', '--json', cwd=tmp)
            self.assertEqual(code, 0, err)
            result = json.loads(out)['result']
            self.assertTrue(result['cell_relaxed'])
            self.assertLess(result['volume_A3'], 3.8**3)

    def test_option_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            slab(tmp/'POSCAR')
            here = dict(P4VASP_FAIRCHEM_PYTHON=sys.executable, P4VASP_MACE_PYTHON=sys.executable)
            cases = [(('--model', 'uma-s-1p1'), '--task'),
                     (('--model', 'emt', '--task', 'oc20'), 'only used'),
                     (('--model', 'mace-mp-medium'), 'install-mlip.sh mace'),
                     (('--model', 'uma-s-1p1', '--task', 'oc20'), 'install-mlip.sh fairchem'),
                     (('--model', 'gpt'), 'Unknown model'),
                     (('--model', 'emt', '--single', '--cell'), 'cannot be combined')]
            for args, text in cases:
                code, out, err = p4v('POSCAR', *args, '--json', cwd=tmp, env=here)
                data = json.loads(out)
                self.assertEqual((code, data['ok']), (1, False), args)
                self.assertIn(text, data['error'], args)
            code, out, err = p4v('missing', '--model', 'emt', '--json', cwd=tmp)
            self.assertIn('No such structure', json.loads(out)['error'])


if __name__ == '__main__':
    unittest.main()
