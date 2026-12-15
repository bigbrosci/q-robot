"""AI tools that run p4vasp functions (ai/cli_tools.py, ai/interface.py); no network, no GTK.

The command-line tools really run p4v in a subprocess on a synthetic vasprun.xml, so they
need the science Python (P4VASP_SCIENCE_PYTHON or .venv-science); skipped without it.
Path rules, confirmation and the window tools run everywhere.
"""
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import threading
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
os.environ.setdefault('P4VASP_HOME', str(ROOT))

from p4vasp.ai import cli_tools, interface  # noqa: E402
from p4vasp.ai.tools import ToolBox  # noqa: E402
from p4vasp.model_worker import scientific_python  # noqa: E402

spec = importlib.util.spec_from_file_location('vasp_tools_test', ROOT/'test'/'testVaspTools.py')
fixtures = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixtures)
SCIENCE = scientific_python('ase')
YES = lambda tool, arguments: True  # noqa: E731
NO = lambda tool, arguments: False  # noqa: E731


class Folder(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        (self.folder/'run').mkdir()
        (self.folder/'run'/'vasprun.xml').write_text(fixtures.VASPRUN)
        self.box = ToolBox(self.folder)

    def call(self, name, arguments, confirm=YES):
        return self.box.call(name, arguments, confirm)


class PathRules(Folder):
    def test_paths_stay_inside_and_nothing_is_replaced(self):
        (self.folder/'POSCAR').write_text('x')
        text, error = self.call('make_supercell', {'input': '../x', 'nx': 1, 'ny': 1, 'nz': 1, 'output': 'S'})
        self.assertTrue(error and 'outside' in text, text)
        text, error = self.call('make_supercell', {'input': 'POSCAR', 'nx': 1, 'ny': 1, 'nz': 1, 'output': 'POSCAR'})
        self.assertTrue(error and 'already exists' in text, text)
        text, error = self.call('make_supercell', {'input': 'missing', 'nx': 1, 'ny': 1, 'nz': 1, 'output': 'S'})
        self.assertTrue(error and 'does not exist' in text, text)
        text, error = self.call('energy_table', {'folders': ['/']})
        self.assertTrue(error and 'outside' in text, text)

    def test_declined_change_runs_nothing(self):
        ran = []
        text, error = self.box.call('build_bulk', {'formula': 'Cu', 'prototype': 'fcc', 'cell': 'cubic', 'a': 3.6,
                                                   'output': 'POSCAR_Cu'}, lambda t, a: ran.append(t.name) or False)
        self.assertEqual(ran, ['build_bulk'])
        self.assertFalse(error)
        self.assertIn('declined', text)
        self.assertFalse((self.folder/'POSCAR_Cu').exists())

    def test_confirmation_card_shows_the_command(self):
        self.assertEqual(self.box.describe('make_supercell', {'input': 'POSCAR', 'nx': 2, 'ny': 2, 'nz': 1,
                                                              'output': 'POSCAR 221'}),
                         "p4v supercell POSCAR 2 2 1 -o 'POSCAR 221'")
        writes = {n for n, t in self.box.tools.items() if t.changes_files}
        self.assertEqual(writes, {'set_incar_tag', 'write_structure_step', 'write_lowest_force_structure',
                                  'extract_inputs', 'make_supercell', 'remove_selective_dynamics',
                                  'sort_atoms_by_z', 'build_bulk', 'write_potcar', 'render_structure_png',
                                  'pre_relax'})
        for tool in self.box.definitions():  # strict schemas: every required key is a property
            schema = tool.input_schema
            self.assertFalse(schema['additionalProperties'])
            self.assertTrue(set(schema['required']) <= set(schema['properties']), tool.name)


@unittest.skipIf(SCIENCE is None, 'science Python (ASE) missing: set P4VASP_SCIENCE_PYTHON')
class RealCommands(Folder):
    def ok(self, name, arguments):
        text, error = self.call(name, arguments)
        self.assertFalse(error, text)
        return json.loads(text)

    def test_energy_structure_supercell_bulk(self):
        result = self.ok('energy_table', {})
        self.assertTrue(result['ok'], result)
        self.assertIn('-10.5', json.dumps(result['result']))
        self.ok('write_structure_step', {'source': 'run/vasprun.xml', 'output': 'POSCAR', 'step': 0})
        self.assertTrue((self.folder/'POSCAR').is_file())
        self.ok('write_lowest_force_structure', {'source': 'run', 'output': 'POSCAR_min'})
        self.ok('make_supercell', {'input': 'POSCAR', 'nx': 2, 'ny': 2, 'nz': 1, 'output': 'POSCAR_221'})
        names, counts, _, _ = fixtures.poscar(self.folder/'POSCAR_221')
        self.assertEqual((names, counts), (['Cu', 'O'], [8, 4]))
        self.ok('remove_selective_dynamics', {'input': 'POSCAR_221', 'output': 'POSCAR_free'})
        self.ok('sort_atoms_by_z', {'input': 'POSCAR_221', 'output': 'POSCAR_z'})
        self.ok('extract_inputs', {'source': 'run/vasprun.xml', 'directory': 'again'})
        self.assertTrue((self.folder/'again'/'INCAR').is_file())
        self.ok('build_bulk', {'formula': 'Cu', 'prototype': 'fcc', 'cell': 'cubic', 'a': 3.61,
                               'repeat': [2, 1, 1], 'output': 'POSCAR_Cu'})
        self.assertEqual(fixtures.poscar(self.folder/'POSCAR_Cu')[1], [8])
        text, error = self.call('write_structure_step', {'source': 'run', 'output': 'X', 'step': 9})
        self.assertTrue(error and 'outside' in text, text)

    def test_force_field_with_emt(self):
        self.ok('build_bulk', {'formula': 'Cu', 'prototype': 'fcc', 'cell': 'cubic', 'a': 3.7, 'output': 'POSCAR'})
        single = self.ok('force_field_energy', {'input': 'POSCAR'})
        self.assertTrue(single['ok'], single)
        relaxed = self.ok('pre_relax', {'input': 'POSCAR', 'output': 'POSCAR_emt', 'relax_cell': True, 'fmax': 0.1})
        self.assertTrue(relaxed['ok'] and (self.folder/'POSCAR_emt').is_file(), relaxed)

    def test_png(self):
        self.ok('build_bulk', {'formula': 'Cu', 'prototype': 'fcc', 'cell': 'cubic', 'a': 3.6, 'output': 'POSCAR'})
        text, error = self.call('render_structure_png', {'structure': 'POSCAR', 'output': 'cu.png', 'view': 'top',
                                                         'size': '200x200', 'white_background': True})
        self.assertFalse(error, text)
        self.assertEqual((self.folder/'cu.png').read_bytes()[:4], b'\x89PNG')


class FakeWindow:
    def __init__(self):
        self.opened = []

    def commands(self):
        return [dict(id='m1', label='DOS + bands', group='Analysis', keywords='density of states'),
                dict(id='m2', label='Surface', group='Models', keywords='slab miller'),
                dict(id='m3', label='Export image', group='File', keywords='png picture')]

    def run(self, command_id):
        self.opened.append(command_id)
        return 'Opened %s.' % command_id

    def state(self):
        return {'file': 'POSCAR', 'atoms': 3, 'selected': [1]}


class WindowTools(unittest.TestCase):
    def test_find_open_state(self):
        window = FakeWindow()
        with tempfile.TemporaryDirectory() as folder:
            box = ToolBox(folder, window)
            text, error = box.call('find_interface_functions', {'query': 'density'}, NO)
            self.assertEqual(json.loads(text)['functions'], [{'id': 'm1', 'label': 'DOS + bands', 'group': 'Analysis'}])
            overview = json.loads(box.call('find_interface_functions', {'query': ''}, NO)[0])
            self.assertEqual(overview['groups'], {'Analysis': 1, 'Models': 1, 'File': 1})
            text, error = box.call('open_interface_function', {'id': 'm2'}, NO)  # no confirmation needed
            self.assertEqual((text, error, window.opened), ('Opened m2.', False, ['m2']))
            text, error = box.call('open_interface_function', {'id': 'zz'}, NO)
            self.assertTrue(error)
            self.assertEqual(json.loads(box.call('get_window_state', {}, NO)[0])['atoms'], 3)
        self.assertNotIn('open_interface_function', ToolBox('.').tools)  # only with a window

    def test_in_main_thread(self):
        queue = []
        worker = threading.Thread(target=lambda: queue.append(interface.in_main_thread(
            lambda f: threading.Timer(0.05, f).start(), lambda: threading.current_thread().name)))
        worker.start()
        worker.join(5)
        self.assertNotEqual(queue, [worker.name])
        self.assertEqual(len(queue), 1)
        with self.assertRaises(ValueError):
            interface.in_main_thread(lambda f: f(), lambda: int('x'))


if __name__ == '__main__':
    unittest.main()
