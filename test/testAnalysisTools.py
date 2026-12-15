"""AI tools batch 3 (1.8.0): p4v analyze and its AI tools on synthetic runs (no network, no GTK).

Band gap, DOS (Fermi level, DOS at E_F), convergence, work function and the four PNG plots
need only this Python (cairo, numpy).  The band centre of a selection needs pymatgen and the
frequency tools need ASE, in the science Python (P4VASP_SCIENCE_PYTHON or .venv-science);
those parts are skipped without them.
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'test')]
os.environ.setdefault('P4VASP_HOME', str(ROOT))

import analysis_fixtures as fx  # noqa: E402
from p4vasp import vasprun_light  # noqa: E402
from p4vasp.ai.tools import ToolBox  # noqa: E402
from p4vasp.model_worker import scientific_python  # noqa: E402

YES = lambda tool, arguments: True  # noqa: E731


def science_has(module):
    python = scientific_python('ase')
    if python is None:
        return False
    return subprocess.run([python, '-c', 'import ' + module], capture_output=True).returncode == 0


class Reader(unittest.TestCase):
    def test_vasprun_light_and_band_edges(self):
        with tempfile.TemporaryDirectory() as tmp:
            data = vasprun_light.read(fx.write_vasprun(tmp))
        self.assertEqual(data['species'], ['Pt', 'O'])
        self.assertEqual(data['ispin'], 2)
        self.assertEqual(data['energies'], [-10.0, -10.4, -10.45])  # the <scstep> energy (99) is not read
        self.assertEqual(data['selective'], [(False, False, False), (True, True, True)])
        self.assertEqual(len(data['kpoints']), 6)
        self.assertEqual(len(data['dos']['partial']), 2)
        edges = vasprun_light.band_edges(data)
        self.assertAlmostEqual(edges['gap_eV'], 1.0)
        self.assertFalse(edges['direct'])
        self.assertEqual((edges['vbm_kpoint']['index'], edges['cbm_kpoint']['index']), (1, 3))
        self.assertTrue(edges['per_spin']['down']['direct'])
        self.assertAlmostEqual(edges['per_spin']['down']['gap_eV'], 1.5)

    def test_dos_plot_projection_counts_all_five_d(self):
        from p4vasp.analysis_cli import dos_panel
        with tempfile.TemporaryDirectory() as tmp:
            data = vasprun_light.read(fx.write_vasprun(tmp))
        panel = dos_panel(data, -5, 3, 'd')
        pt = next(sr for sr in panel['series'] if sr.get('label') == 'Pt d')
        self.assertAlmostEqual(pt['y'][0], 1.5)  # dxy, dyz, dz2, dxz and x2-y2, 0.3 each

    def test_metal(self):
        data = dict(eigenvalues=[[[(-1, 1), (0.6, 0.5), (1, 0)], [(-1, 1), (0.5, 0), (0.9, 0)]]], kpoints=[[0, 0, 0], [.5, 0, 0]])
        edges = vasprun_light.band_edges(data)
        self.assertTrue(edges['metal'])
        self.assertEqual(edges['gap_eV'], 0.0)


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        fx.write_vasprun(self.folder/'run')
        fx.write_locpot(self.folder/'slab')
        self.box = ToolBox(self.folder)

    def call(self, name, arguments, confirm=YES):
        text, error = self.box.call(name, arguments, confirm)
        self.assertFalse(error, text)
        data = json.loads(text)
        self.assertTrue(data['ok'], data)
        return data


class Tools(Base):
    def test_band_gap_dos_convergence_work_function(self):
        result = self.call('band_gap', {'source': 'run'})['result']
        self.assertAlmostEqual(result['gap_eV'], 1.0)
        self.assertEqual(result['efermi_eV'], fx.EFERMI)
        result = self.call('dos_summary', {'source': 'run/vasprun.xml'})['result']
        self.assertEqual(result['dos_at_fermi_states_per_eV'], {'up': 2.0, 'down': 3.0})
        self.assertEqual(result['species'], ['O', 'Pt'])
        result = self.call('convergence_summary', {'source': 'run', 'atoms': '2'})['result']
        self.assertEqual(result['steps'], 3)
        self.assertAlmostEqual(result['final_max_free_force_eV_per_A'], 0.03)  # atom 1 is fixed
        self.assertAlmostEqual(result['final_max_force_eV_per_A'], 0.4)
        self.assertTrue(result['converged'])
        self.assertAlmostEqual(result['selected_atoms']['final_max_eV_per_A'], 0.03)
        result = self.call('work_function', {'source': 'slab', 'axis': 'Z'})['result']
        self.assertAlmostEqual(result['vacuum_level_eV'], 5.0)
        self.assertAlmostEqual(result['work_function_eV'], 6.25)
        self.assertEqual(result['efermi_source'], 'OUTCAR')

    def test_convergence_not_met(self):
        fx.write_vasprun(self.folder/'tight', ediffg=-0.01)
        result = self.call('convergence_summary', {'source': 'tight'})['result']
        self.assertFalse(result['converged'])
        self.assertIn('0.01', result['criterion'])

    def test_plots_need_confirmation_and_never_replace(self):
        import cairo
        asked = []
        for plot, source in (('dos', 'run'), ('bands', 'run'), ('convergence', 'run'), ('workfunction', 'slab')):
            name = '%s.png' % plot
            data = self.call('export_plot_png', {'plot': plot, 'source': source, 'output': name},
                             lambda tool, arguments: asked.append(arguments['output']) or True)
            image = cairo.ImageSurface.create_from_png(str(self.folder/name))
            self.assertEqual((image.get_width(), image.get_height()), (1000, 700))
            self.assertEqual(data['files'], [str((self.folder/name).resolve())])
        self.assertEqual(asked, ['dos.png', 'bands.png', 'convergence.png', 'workfunction.png'])
        self.assertEqual(self.box.describe('export_plot_png', {'plot': 'dos', 'source': 'run', 'output': 'x.png',
                                                               'emin': -5, 'orbitals': 'd'}),
                         'p4v analyze plot dos run -o x.png --emin -5 --orbitals d')
        # An existing file is refused before the card, and nothing runs when the user declines.
        text, error = self.box.call('export_plot_png', {'plot': 'dos', 'source': 'run', 'output': 'dos.png'},
                                    lambda *a: self.fail('asked for an existing file'))
        self.assertTrue(error and 'already exists' in text, text)
        text, error = self.box.call('export_plot_png', {'plot': 'dos', 'source': 'run', 'output': 'no.png'}, lambda *a: False)
        self.assertFalse(error)
        self.assertFalse((self.folder/'no.png').exists())
        text, error = self.box.call('export_plot_png', {'plot': 'dos', 'source': '../x', 'output': 'o.png'}, YES)
        self.assertTrue(error and 'outside' in text, text)
        text, error = self.box.call('export_plot_png', {'plot': 'dos', 'source': 'run', 'output': 'o.txt'}, YES)
        self.assertTrue(error and '.png' in text, text)

    def test_errors_and_text_mode(self):
        text, error = self.box.call('band_gap', {'source': 'slab'}, YES)  # no vasprun.xml there
        self.assertTrue(error and 'not found' in text, text)
        out = subprocess.run([sys.executable, str(ROOT/'p4v.py'), 'analyze', 'bands', 'run'], capture_output=True,
                             text=True, cwd=self.folder, env=dict(os.environ, PYTHONPATH=str(ROOT/'lib')))
        self.assertEqual(out.returncode, 0, out.stderr)
        self.assertEqual(json.loads(out.stdout)['gap_eV'], 1.0)


@unittest.skipUnless(science_has('pymatgen'), 'science Python with pymatgen not available')
class BandCentre(Base):
    def test_d_band_centre_of_an_element(self):
        fx.write_doscar(self.folder/'pdos')
        result = self.call('dos_summary', {'source': 'pdos', 'elements': 'Pt', 'orbitals': 'd'})['result']
        self.assertEqual(result['source'], str((self.folder/'pdos'/'DOSCAR').resolve()))
        self.assertEqual(result['dos_at_fermi_states_per_eV'], {'up': 1.0, 'down': 1.0})
        rows = {p['name']: p['value'] for p in result['selection']['properties']}
        # Pt d DOS is flat on -5..3 eV relative to E_F: centre -1 eV, filling 5/8.
        self.assertAlmostEqual(rows['d-band center'], -1.0, places=6)
        self.assertAlmostEqual(rows['d-band filling (selected window)'], 0.625, places=6)
        result = self.call('dos_summary', {'source': 'pdos/DOSCAR', 'atoms': '1', 'emin': -2, 'emax': 2})['result']
        rows = {p['name']: p['value'] for p in result['selection']['properties']}
        self.assertAlmostEqual(rows['d-band center'], 0.0, places=6)


@unittest.skipUnless(science_has('ase'), 'science Python with ASE not available')
class Frequencies(unittest.TestCase):
    def test_vibrations_and_thermochemistry(self):
        import vibration_fixtures
        with tempfile.TemporaryDirectory() as tmp:
            vibration_fixtures.write_energy_calculation(Path(tmp)/'freq')
            box = ToolBox(tmp)
            text, error = box.call('vibration_summary', {'source': 'freq'}, YES)
            self.assertFalse(error, text)
            result = json.loads(text)['result']
            self.assertEqual(result['modes'], 6)
            self.assertEqual(result['imaginary_modes'], [{'index': 1, 'cm1': 100.0}])
            self.assertAlmostEqual(result['zero_point_energy_eV'], (200+300+400+500+600)*1.239841984e-4/2, places=6)
            self.assertEqual(result['frequencies_cm1'][0], -100.0)
            text, error = box.call('thermochemistry', {'source': 'freq', 'model': 'harmonic', 'temperature': 300}, YES)
            self.assertFalse(error, text)
            result = json.loads(text)['result']
            self.assertEqual(result['kind'], 'F')
            self.assertAlmostEqual(result['ZPE_eV'], (200+300+400+500+600)*1.239841984e-4/2, places=5)
            self.assertEqual(result['excluded_imaginary_modes'], [1])
            text, error = box.call('thermochemistry', {'source': 'freq', 'model': 'gas', 'temperature': 300,
                                                       'geometry': 'linear', 'use_outcar_energy': True}, YES)
            self.assertFalse(error, text)
            data = json.loads(text)
            self.assertEqual(data['result']['kind'], 'G')
            # CO has 3N-5 = 1 vibration; the shared rule (vibrations.gas_mode_count, as on the page) also
            # removes one slot per imaginary mode, so none is left and all five real modes are excluded.
            self.assertEqual(data['result']['selected_modes'], [])
            self.assertIsNotNone(data['result']['electronic_energy_eV'])
            self.assertTrue(any('Lowest 5 real modes' in w for w in data['warnings']), data['warnings'])


if __name__ == '__main__':
    unittest.main()
