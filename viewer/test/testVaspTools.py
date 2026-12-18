"""bin/vasp_tools.py on a synthetic two-step vasprun.xml; needs the science Python.

Run with .venv-science/bin/python (or P4VASP_SCIENCE_PYTHON); skipped without ASE.
"""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('vasp_tools', ROOT/'bin'/'vasp_tools.py')
tools = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tools)

try:
    import ase  # noqa: F401
except ImportError:
    ase = None

POSITIONS = ['0.0 0.0 0.10', '0.5 0.5 0.10', '0.0 0.0 0.40']


def step(z, energy, forces):
    rows = POSITIONS[:2]+['0.0 0.0 %.2f' % z]
    return '''<calculation>
  <structure>
   <crystal><varray name="basis"><v>4.0 0.0 0.0</v><v>0.0 4.0 0.0</v><v>0.0 0.0 12.0</v></varray></crystal>
   <varray name="positions">%s</varray>
   <varray name="selective" type="logical"><v type="logical"> F F F </v><v type="logical"> F F F </v><v type="logical"> T T T </v></varray>
  </structure>
  <scstep><energy><i name="e_fr_energy">%.8f</i><i name="e_wo_entrp">%.8f</i><i name="e_0_energy">%.8f</i></energy></scstep>
  <varray name="forces">%s</varray>
  <energy><i name="e_fr_energy">%.8f</i><i name="e_wo_entrp">%.8f</i><i name="e_0_energy">%.8f</i></energy>
 </calculation>''' % (''.join('<v>%s</v>' % r for r in rows),
                     energy-0.02, energy-0.01, energy,
                     ''.join('<v>%s</v>' % f for f in forces), energy-0.02, energy-0.01, energy)


VASPRUN = '''<?xml version="1.0" encoding="ISO-8859-1"?>
<modeling>
 <generator><i name="program" type="string">vasp </i><i name="version" type="string">6.4.2 </i></generator>
 <incar><i type="string" name="SYSTEM">synthetic</i><i name="ENCUT">    450.00000000</i><i type="int" name="IBRION">     2</i><i type="logical" name="LWAVE"> F  </i></incar>
 <kpoints><generation param="Gamma"><v type="int" name="divisions">       3        3        1 </v><v name="usershift">      0.00000000      0.00000000      0.00000000 </v></generation>
  <varray name="kpointlist"><v>0 0 0</v></varray><varray name="weights"><v>1</v></varray></kpoints>
 <parameters></parameters>
 <atominfo><atoms>3</atoms><types>2</types>
  <array name="atoms"><dimension dim="1">ion</dimension><field type="string">element</field><field type="int">atomtype</field>
   <set><rc><c>Cu</c><c>1</c></rc><rc><c>Cu</c><c>1</c></rc><rc><c>O </c><c>2</c></rc></set></array>
  <array name="atomtypes"><dimension dim="1">type</dimension><field type="int">atomspertype</field><field type="string">element</field><field>mass</field><field>valence</field><field type="string">pseudopotential</field>
   <set><rc><c>2</c><c>Cu</c><c>63.546</c><c>11.0</c><c>PAW_PBE Cu 22Jun2005</c></rc><rc><c>1</c><c>O </c><c>16.0</c><c>6.0</c><c>PAW_PBE O 08Apr2002</c></rc></set></array>
 </atominfo>
 <structure name="initialpos">
  <crystal><varray name="basis"><v>4.0 0.0 0.0</v><v>0.0 4.0 0.0</v><v>0.0 0.0 12.0</v></varray></crystal>
  <varray name="positions"><v>0.0 0.0 0.10</v><v>0.5 0.5 0.10</v><v>0.0 0.0 0.40</v></varray>
  <varray name="selective" type="logical"><v type="logical"> F F F </v><v type="logical"> F F F </v><v type="logical"> T T T </v></varray>
 </structure>
 %s
 %s
</modeling>
''' % (step(0.40, -10.0, ['0.0 0.0 5.0', '0.0 0.0 5.0', '0.0 0.3 0.4']),
       step(0.38, -10.5, ['0.0 0.0 9.0', '0.0 0.0 9.0', '0.0 0.0 0.05']))


def run(*args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = tools.main(list(args))
    return code, out.getvalue()


def poscar(path):
    lines = Path(path).read_text().splitlines()
    names, counts = lines[5].split(), list(map(int, lines[6].split()))
    selective = lines[7].lower().startswith('s')
    rows = [line.split() for line in lines[(9 if selective else 8):][:sum(counts)]]
    return names, counts, [list(map(float, r[:3])) for r in rows], [r[3:6] for r in rows]


@unittest.skipIf(ase is None, 'ASE missing: run with .venv-science/bin/python')
class VaspToolsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.old = os.getcwd()
        os.chdir(self.tmp.name)
        self.addCleanup(os.chdir, self.old)
        Path('run').mkdir()
        Path('run/vasprun.xml').write_text(VASPRUN)

    def test_energy_table_and_csv(self):
        code, text = run('energy', '.', '--csv', 'e.csv')
        self.assertEqual(code, 0, text)
        row = next(line for line in text.splitlines() if line.startswith('run'))
        self.assertIn('-10.500000', row)
        self.assertIn('-10.520000', row)
        self.assertIn('0.0500', row)  # only the free O atom counts; Cu are fixed
        self.assertTrue(Path('e.csv').is_file())
        self.assertEqual(run('energy', '.', '--csv', 'e.csv')[0], 1)  # no silent overwrite

    def test_vtst_neb_force_replaces_stored_force(self):
        Path('run/OUTCAR').write_text(' CHAIN: Running the NEB\n   FORCES: max atom, RMS     0.200000    0.1\n'
                                      '   FORCES: max atom, RMS     0.012345    0.1\n')
        code, text = run('energy', 'run')
        self.assertIn('0.0123', text)
        self.assertIn('NEB force (VTST)', text)
        code, text = run('minforce', 'run')
        self.assertEqual(code, 0, text)
        self.assertIn('step 1 of 1', Path('POSCAR_minforce').read_text().splitlines()[0])

    def test_structure_final_initial_and_flags(self):
        self.assertEqual(run('structure', 'run')[0], 0)
        names, counts, positions, flags = poscar('POSCAR_final')
        self.assertEqual((names, counts), (['Cu', 'O'], [2, 1]))
        self.assertAlmostEqual(positions[2][2], 0.38)
        self.assertEqual(flags, [['F']*3, ['F']*3, ['T']*3])
        self.assertEqual(run('structure', 'run', '--step', 'initial', '--xyz')[0], 0)
        self.assertEqual(Path('initial.xyz').read_text().splitlines()[0], '3')
        self.assertEqual(run('structure', 'run', '--step', '5')[0], 1)

    def test_minforce_picks_lowest_free_atom_force(self):
        code, text = run('minforce', 'run/vasprun.xml')
        self.assertEqual(code, 0, text)
        self.assertIn('Step 1 of 1', text)

    def test_extract_keeps_recorded_values(self):
        code, text = run('extract', 'run', '-d', 'inputs')
        self.assertEqual(code, 0, text)
        incar = Path('inputs/INCAR').read_text()
        self.assertIn('ENCUT = 450.00000000', incar)
        self.assertIn('LWAVE = F', incar)
        self.assertEqual(Path('inputs/KPOINTS').read_text().splitlines()[2:4], ['Gamma', '3 3 1'])
        self.assertIn('IMAGES', text)  # warns that some tags are not recorded
        self.assertEqual(run('extract', 'run', '-d', 'inputs')[0], 1)

    def test_supercell_unselect_sortz(self):
        run('structure', 'run', '-o', 'base')
        self.assertEqual(run('supercell', 'base', '2', '1', '1', '-o', 'sc')[0], 0)
        names, counts, positions, flags = poscar('sc')
        self.assertEqual((names, counts), (['Cu', 'O'], [4, 2]))
        self.assertEqual(flags, [['F']*3]*4+[['T']*3]*2)
        self.assertEqual(run('unselect', 'base', '-o', 'un')[0], 0)
        self.assertEqual(poscar('un')[3], [[], [], []])
        Path('mixed').write_text('m\n1.0\n4 0 0\n0 4 0\n0 0 12\nCu O\n3 2\nSelective dynamics\nDirect\n'
                                 '0 0 0.3 T T T\n0 0 0.1 F F F\n0.5 0.5 0.2 T F T\n0 0 0.9 T T T\n0 0 0.5 F F F\n')
        self.assertEqual(run('sortz', 'mixed', '-o', 'sorted')[0], 0)
        names, counts, positions, flags = poscar('sorted')
        self.assertEqual([round(p[2], 9) for p in positions], [0.1, 0.2, 0.3, 0.5, 0.9])
        self.assertEqual(flags, [['F']*3, ['T', 'F', 'T'], ['T']*3, ['F']*3, ['T']*3])

    def envelope(self, *args, ok=True):
        code, text = run(*args, '--json')
        self.assertEqual(code, 0 if ok else 1, text)
        data = json.loads(text)  # stdout holds exactly one JSON object, nothing else
        self.assertEqual((data['schema'], data['command'], data['ok']), ('p4vasp-cli/1', args[0], ok))
        self.assertEqual(set(data) - {'error'}, {'schema', 'command', 'ok', 'result', 'files', 'warnings'})
        return data

    def test_json_energy_numbers_and_neb(self):
        row = self.envelope('energy', '.', '--csv', 'e.csv')['result']['rows'][0]
        self.assertEqual((row['folder'], row['steps'], row['source'], row['fmax_kind']), ('run', 2, 'vasprun.xml', 'stored'))
        self.assertAlmostEqual(row['e0_eV'], -10.5)
        self.assertAlmostEqual(row['toten_eV'], -10.52)
        self.assertAlmostEqual(row['fmax_eV_per_A'], 0.05)
        self.assertTrue(Path(row['path']).is_absolute())
        self.assertEqual(self.envelope('energy', '.', '--csv', 'e.csv', ok=False)['result'], None)
        Path('run/OUTCAR').write_text(' CHAIN: Running the NEB\n   FORCES: max atom, RMS     0.200000    0.1\n'
                                      '   FORCES: max atom, RMS     0.012345    0.1\n')
        row = self.envelope('energy', 'run')['result']['rows'][0]
        self.assertEqual(row['fmax_kind'], 'NEB (VTST)'); self.assertAlmostEqual(row['fmax_eV_per_A'], 0.012345)
        data = self.envelope('minforce', 'run')
        self.assertEqual((data['result']['step'], data['result']['force_kind']), (1, 'NEB (VTST)'))
        self.assertEqual(data['files'], [str(Path('POSCAR_minforce').resolve())])

    def test_json_structure_extract_and_errors(self):
        result = self.envelope('structure', 'run', '--step', 'initial')['result']
        self.assertEqual((result['step'], result['last_step'], result['natoms'], result['format']), (0, 1, 3, 'poscar'))
        self.assertAlmostEqual(result['e0_eV'], -10.0)
        data = self.envelope('extract', 'run', '-d', 'inputs')
        self.assertEqual(data['result']['incar']['ENCUT'], '450.00000000')
        self.assertEqual(len(data['files']), 3)
        self.assertTrue(any('IMAGES' in w for w in data['warnings']))
        error = self.envelope('structure', 'run', '--step', '5', ok=False)
        self.assertIn('outside', error['error'])
        self.assertIn('does not exist', self.envelope('supercell', 'missing', '1', '1', '1', ok=False)['error'])
        run('structure', 'run', '-o', 'base')
        result = self.envelope('supercell', 'base', '2', '1', '1', '-o', 'sc')['result']
        self.assertEqual((result['natoms'], result['repeat']), (6, [2, 1, 1]))
        for command in ('unselect', 'sortz'):
            self.assertEqual(self.envelope(command, 'base', '-o', command)['result']['natoms'], 3)

    def test_launcher_through_p4v(self):
        env = dict(os.environ, P4VASP_SCIENCE_PYTHON=sys.executable,
                   PYTHONPATH=str(ROOT/'lib'), P4VASP_HOME=str(ROOT))
        result = subprocess.run([sys.executable, str(ROOT/'p4v.py'), 'structure', 'run', '-o', 'viap4v'],
                                env=env, capture_output=True, text=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(Path('viap4v').is_file())


if __name__ == '__main__':
    unittest.main()
