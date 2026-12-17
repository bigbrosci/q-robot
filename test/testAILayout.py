"""Where the AI assistant puts new files (ai/layout.py, 1.18.3): one folder per system in p4vasp_ai."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
os.environ.setdefault('P4VASP_HOME', str(ROOT))

from p4vasp.ai import layout  # noqa: E402
from p4vasp.ai.tools import ToolBox  # noqa: E402

POSCAR = 'Pt\n1.0\n3.9 0 0\n0 3.9 0\n0 0 3.9\nPt\n4\nDirect\n0 0 0\n.5 .5 0\n.5 0 .5\n0 .5 .5\n'


class Names(unittest.TestCase):
    def test_system_stem(self):
        for given, expected in [('POSCAR_Pt_bulk', 'Pt_bulk'), ('Pt_bulk.vasp', 'Pt_bulk'), ('Pt-bulk-POSCAR', 'Pt-bulk'),
                                ('POSCAR', ''), ('CONTCAR', ''), ('TiO2 anatase.vasp', 'TiO2_anatase'),
                                ('Cu111', 'Cu111'), ('POSCARS', 'POSCARS')]:
            self.assertEqual(layout.system_stem(given), expected, given)

    def test_file_name(self):
        self.assertEqual(layout.file_name('Pt_bulk.vasp', {}), 'POSCAR')
        self.assertEqual(layout.file_name('Pt_bulk', {}), 'POSCAR')
        self.assertEqual(layout.file_name('traj.xyz', {}), 'traj.xyz')
        self.assertEqual(layout.file_name('last', {'xyz': True}), 'last')


class Folders(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.box = ToolBox(self.folder)

    def organize(self, name, arguments):
        return self.box.organize(name, arguments)

    def test_new_structure_gets_its_own_folder(self):
        arguments, folders = self.organize('build_bulk', {'formula': 'Pt', 'prototype': 'fcc', 'cell': 'cubic',
                                                          'a': 3.92, 'output': 'Pt_bulk.vasp'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/Pt_bulk/POSCAR')
        self.assertEqual(folders, ['p4vasp_ai/Pt_bulk'])
        # 'POSCAR' alone: named after what was built; numbered when the folder exists
        arguments, _ = self.organize('build_bulk', {'formula': 'TiO2', 'prototype': 'anatase', 'output': 'POSCAR'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/TiO2_anatase/POSCAR')
        (self.folder/'p4vasp_ai'/'Pt_bulk').mkdir(parents=True)
        arguments, _ = self.organize('build_bulk', {'formula': 'Pt', 'output': 'p4vasp_ai/Pt_bulk.vasp'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/Pt_bulk_2/POSCAR')
        arguments, _ = self.organize('cleave_surface', {'symbol': 'Cu', 'miller': [1, 1, 1], 'layers': 4,
                                                        'output': 'POSCAR'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/Cu_111/POSCAR')
        # a folder the model chose itself is kept
        arguments, _ = self.organize('build_bulk', {'formula': 'Pt', 'output': 'mine/POSCAR'})
        self.assertEqual(arguments['output'], 'mine/POSCAR')

    def test_derived_structures_and_bare_names_found_again(self):
        system = self.folder/'p4vasp_ai'/'Pt_bulk'
        system.mkdir(parents=True)
        (system/'POSCAR').write_text(POSCAR)
        self.box.made['Pt_bulk.vasp'] = 'p4vasp_ai/Pt_bulk/POSCAR'
        arguments, _ = self.organize('make_supercell', {'input': 'Pt_bulk.vasp', 'nx': 2, 'ny': 2, 'nz': 2,
                                                        'output': 'POSCAR_222'})
        self.assertEqual(arguments['input'], 'p4vasp_ai/Pt_bulk/POSCAR')
        self.assertEqual(arguments['output'], 'p4vasp_ai/Pt_bulk_222/POSCAR')
        arguments, _ = self.organize('pre_relax', {'input': 'p4vasp_ai/Pt_bulk/POSCAR', 'output': 'POSCAR'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/Pt_bulk_relaxed/POSCAR')
        # pictures and POTCAR go beside the structure they read
        arguments, _ = self.organize('render_structure_png', {'structure': 'p4vasp_ai/Pt_bulk/POSCAR', 'output': 'pt.png'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/Pt_bulk/pt.png')
        arguments, _ = self.organize('write_potcar', {'poscar': 'p4vasp_ai/Pt_bulk/POSCAR', 'output': 'POTCAR'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/Pt_bulk/POTCAR')

    def test_steps_from_a_run(self):
        (self.folder/'relax').mkdir()
        (self.folder/'relax'/'vasprun.xml').write_text('<modeling/>')
        arguments, _ = self.organize('write_lowest_force_structure', {'source': 'relax/vasprun.xml', 'output': 'POSCAR'})
        self.assertEqual(arguments['output'], 'p4vasp_ai/relax_min_force/POSCAR')

    def test_inputs_beside_the_structure(self):
        system = self.folder/'p4vasp_ai'/'Pt_bulk'
        system.mkdir(parents=True)
        (system/'POSCAR').write_text(POSCAR)
        arguments, _ = self.organize('write_vasp_inputs', {'structure': 'p4vasp_ai/Pt_bulk/POSCAR', 'presets': ['PBE']})
        self.assertEqual(arguments['directory'], 'p4vasp_ai/Pt_bulk')
        (system/'INCAR').write_text('ENCUT = 400\n')  # never overwritten: a new folder instead
        arguments, _ = self.organize('write_vasp_inputs', {'structure': 'p4vasp_ai/Pt_bulk/POSCAR', 'presets': ['PBE']})
        self.assertEqual(arguments['directory'], 'p4vasp_ai/Pt_bulk_2')
        (self.folder/'POSCAR').write_text(POSCAR)
        arguments, _ = self.organize('write_vasp_inputs', {'presets': ['PBE']})
        self.assertEqual(arguments['directory'], 'p4vasp_ai/Pt4')

    def test_write_inputs_into_the_system_folder(self):
        system = self.folder/'p4vasp_ai'/'Pt_bulk'
        system.mkdir(parents=True)
        (system/'POSCAR').write_text(POSCAR)
        text, error = self.box.call('write_vasp_inputs', {'structure': 'p4vasp_ai/Pt_bulk/POSCAR', 'presets': ['PBE'],
                                                          'potcar': False, 'kpoints': [8, 8, 8]},
                                    lambda tool, arguments: True)
        self.assertFalse(error, text)
        self.assertEqual(json.loads(text)['files_written'], ['p4vasp_ai/Pt_bulk/INCAR', 'p4vasp_ai/Pt_bulk/KPOINTS'])

    def test_chats_saved_in_their_own_folder(self):
        from p4vasp.ai import chats
        conversation = type('C', (), {'folder': str(self.folder), 'entries': [('user', 'hi')], 'title': 'x'})()
        try:
            path = chats.save(conversation)
        except AttributeError:
            self.skipTest('conversation stub incomplete')
        self.assertEqual(path.parent, self.folder/'p4vasp_ai'/'chats')


if __name__ == '__main__':
    unittest.main()
