"""AI assistant 1.17.0: run check, file search, subfolder reading and the new system prompt.

Synthetic OUTCAR/OSZICAR/job logs only (standard library, no GTK, no network).
"""
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))

from p4vasp.ai import run_check  # noqa: E402
from p4vasp.ai.prompt import SYSTEM_PROMPT  # noqa: E402
from p4vasp.ai.providers import SYSTEM_PROMPT as PROVIDER_PROMPT  # noqa: E402
from p4vasp.ai.tools import MAX_CHARS, ToolBox  # noqa: E402

YES = lambda tool, arguments: True  # noqa: E731


def oszicar(steps, electronic):
    lines = []
    for i in range(steps):
        for j in range(electronic[i]):
            lines.append('DAV:  %d    -0.1E+02   -0.1E+01   -0.1E+00  100   0.1E+00' % (j+1))
        lines.append('   %d F= -.10%d0000E+02 E0= -.10%d0000E+02  d E =-.1E-02  mag=     1.5000' % (i+1, i, i))
    return '\n'.join(lines)+'\n'


def outcar(forces, finished=True, accuracy=True, extra=''):
    text = [' vasp.6.4.2', extra]
    for f in forces:
        text += [' POSITION                                       TOTAL-FORCE (eV/Angst)',
                 ' -----------------------------------------------------------------------------------',
                 '      0.00000      0.00000      0.00000         0.000000      0.000000     %f' % f,
                 '      1.00000      1.00000      1.00000         0.010000      0.000000     0.000000',
                 ' -----------------------------------------------------------------------------------',
                 '    total drift:                                0.000000      0.000000      0.000000']
    if accuracy:
        text.append(' reached required accuracy - stopping structural energy minimisation')
    if finished:
        text += [' General timing and accounting informations for this job:']
    return '\n'.join(text)+'\n'


class Folder(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.folder = Path(self.tmp.name)
        (self.folder/'INCAR').write_text('IBRION = 2\nNSW = 3\nEDIFFG = -0.03\nNELM = 5 ! short\nISIF = 2\n')

    def tearDown(self):
        self.tmp.cleanup()


class RunCheckTests(Folder):
    def test_converged_relaxation(self):
        (self.folder/'OSZICAR').write_text(oszicar(2, [4, 3]))
        (self.folder/'OUTCAR').write_text(outcar([0.5, 0.02]))
        result = run_check.check(self.folder)
        self.assertEqual(result['status'], 'finished, ionic relaxation converged')
        self.assertEqual(result['ionic_steps'], 2)
        self.assertAlmostEqual(result['last_max_force_eV_per_A'], 0.02, places=4)
        self.assertTrue(result['force_below_EDIFFG'])
        self.assertAlmostEqual(result['last_energy_change_eV'], -0.1, places=6)
        self.assertEqual(result['incar']['NELM'], '5')
        self.assertNotIn('ionic_steps_that_hit_NELM', result)

    def test_nsw_nelm_and_errors(self):
        (self.folder/'OSZICAR').write_text(oszicar(3, [5, 2, 5]))
        (self.folder/'OUTCAR').write_text(outcar([0.9, 0.5, 0.3], accuracy=False))
        (self.folder/'slurm-123.out').write_text('running\n ZBRENT: fatal error in bracketing\n')
        (self.folder/'POTCAR').write_text('ZBRENT: fatal error  (never read)\n')
        result = run_check.check(self.folder)
        self.assertIn('stopped at NSW', result['status'])
        self.assertIn('hit NELM', result['status'])
        self.assertEqual(result['ionic_steps_that_hit_NELM'], [1, 3])
        self.assertFalse(result['force_below_EDIFFG'])
        errors = {e['message']: e for e in result['errors_found']}
        self.assertEqual(errors['ZBRENT']['times'], 1)  # the log only, never POTCAR
        self.assertIn('IBRION = 1', errors['ZBRENT']['hint'])
        self.assertEqual(result['logs_with_errors'], ['slurm-123.out'])

    def test_unfinished_and_empty(self):
        self.assertTrue(run_check.check(self.folder)['status'].startswith('not started'))
        (self.folder/'OSZICAR').write_text(oszicar(1, [2]) + 'DAV:  1  -0.1E+02\n')
        (self.folder/'OUTCAR').write_text(outcar([0.4], finished=False, accuracy=False))
        result = run_check.check(self.folder)
        self.assertTrue(result['status'].startswith('stopped or still running'))
        self.assertEqual(result['unfinished_step_electronic_steps'], 1)

    def test_neb_images(self):
        (self.folder/'INCAR').write_text('IMAGES = 1\nIBRION = 3\nNSW = 50\n')
        for name, done in (('00', False), ('01', True), ('02', False)):
            (self.folder/name).mkdir()
            (self.folder/name/'POSCAR').write_text('x\n')
        (self.folder/'01'/'OSZICAR').write_text(oszicar(1, [3]))
        (self.folder/'01'/'OUTCAR').write_text(outcar([0.04]))
        result = run_check.check(self.folder)
        images = {row['image']: row for row in result['neb_images']}
        self.assertEqual(sorted(images), ['00', '01', '02'])
        self.assertEqual(images['01']['ionic_steps'], 1)
        self.assertTrue(images['00']['status'].startswith('not started'))

    def test_outside_folder_refused(self):
        with self.assertRaises(ValueError):
            run_check.check(self.folder, '..')


class FileToolTests(Folder):
    def test_list_read_search(self):
        (self.folder/'01').mkdir()
        (self.folder/'01'/'OUTCAR').write_text(outcar([0.2, 0.1]))
        (self.folder/'POTCAR').write_text('licensed')
        (self.folder/'01'/'POTCAR').write_text('licensed')
        (self.folder/'WAVECAR').write_bytes(b'\0\1\2' * 10)
        (self.folder/'vasp.out').write_text('line\n' * 10)
        box = ToolBox(self.folder)
        listing = json.loads(box.call('list_calculation_files', {}, YES)[0])
        names = [f['name'] for f in listing['files']]
        self.assertIn('vasp.out', names); self.assertNotIn('POTCAR', names)
        self.assertEqual(listing['subfolders'], [{'name': '01', 'vasp_run': True}])
        self.assertIn('POTCAR', listing)
        text, error = box.call('read_vasp_file', {'name': '01/OUTCAR'}, YES)
        self.assertFalse(error); self.assertIn('TOTAL-FORCE', text)
        for name in ('01/POTCAR', 'POTCAR', '../INCAR', 'WAVECAR', 'missing'):
            self.assertTrue(box.call('read_vasp_file', {'name': name}, YES)[1], name)
        found, error = box.call('search_vasp_file', {'name': '01/OUTCAR', 'text': 'total-force',
                                                     'after': 3, 'last': True}, YES)
        self.assertFalse(error)
        self.assertTrue(found.startswith('2 matching lines'))
        self.assertIn('0.100000', found); self.assertIn('11: ', found)
        self.assertTrue(box.call('search_vasp_file', {'name': 'POTCAR', 'text': 'x'}, YES)[1])
        result = json.loads(box.call('check_calculation', {'directory': '01'}, YES)[0])
        self.assertEqual(result['directory'], '01')
        self.assertTrue(box.call('check_calculation', {'directory': '..'}, YES)[1])

    def test_long_file_head_and_tail(self):
        (self.folder/'OUTCAR').write_text('START\n' + 'x' * (MAX_CHARS * 2) + '\nEND\n')
        box = ToolBox(self.folder)
        tail = box.call('read_vasp_file', {'name': 'OUTCAR'}, YES)[0]
        head = box.call('read_vasp_file', {'name': 'OUTCAR', 'part': 'head'}, YES)[0]
        self.assertIn('END', tail); self.assertNotIn('START', tail)
        self.assertIn('START', head); self.assertNotIn('END', head)

    def test_search_limits(self):
        (self.folder/'OUTCAR').write_text(''.join('E-fermi %d\n' % i for i in range(100)))
        box = ToolBox(self.folder)
        first = box.call('search_vasp_file', {'name': 'OUTCAR', 'text': 'E-FERMI'}, YES)[0]
        self.assertIn('100 matching lines', first); self.assertIn('E-fermi 0', first)
        self.assertNotIn('E-fermi 99', first)
        last = box.call('search_vasp_file', {'name': 'OUTCAR', 'text': 'e-fermi', 'last': True}, YES)[0]
        self.assertIn('E-fermi 99', last); self.assertNotIn('E-fermi 0\n', last)


class GuardTests(Folder):
    """1.18.0: no wandering through the p4vasp checkout, no repeated calls."""
    def test_program_folder_hides_program_files(self):
        import p4vasp
        from unittest.mock import patch
        (self.folder/'AGENTS.md').write_text('rules')
        (self.folder/'lib').mkdir()
        (self.folder/'p4vasp_ai').mkdir()
        (self.folder/'p4vasp_ai'/'TiO2.vasp').write_text('POSCAR')
        with patch.object(p4vasp, 'p4vasp_home', str(self.folder)):
            box = ToolBox(self.folder)
        listing = json.loads(box.call('list_calculation_files', {}, YES)[0])
        self.assertEqual(listing['files'], [])
        self.assertEqual(listing['subfolders'], [{'name': 'p4vasp_ai', 'vasp_run': False}])
        self.assertIn('program folder', listing['note'])
        self.assertIn('Building and writing still work', listing['note'])
        text, error = box.call('read_vasp_file', {'name': 'AGENTS.md'}, YES)
        self.assertTrue(error); self.assertIn('program folder', text)
        self.assertEqual(box.call('read_vasp_file', {'name': 'p4vasp_ai/TiO2.vasp'}, YES), ('POSCAR', False))
        self.assertFalse(ToolBox(self.folder).program)  # p4vasp_home is elsewhere

    def test_repeated_call_answered_from_memory(self):
        box = ToolBox(self.folder)
        first, _ = box.call('read_vasp_file', {'name': 'INCAR'}, YES)
        (self.folder/'INCAR').write_text('changed')
        again, error = box.call('read_vasp_file', {'name': 'INCAR'}, YES)
        self.assertFalse(error)
        self.assertTrue(again.startswith('Same call'))
        self.assertTrue(again.endswith(first))
        box.recent.clear()  # a new question
        self.assertEqual(box.call('read_vasp_file', {'name': 'INCAR'}, YES)[0], 'changed')


class ChatFolderTests(unittest.TestCase):
    """1.18.1: opening the assistant's own output keeps the conversation."""
    def test_chat_folder(self):
        import os
        from p4vasp.ai.chats import chat_folder
        with tempfile.TemporaryDirectory() as root:
            calc = os.path.join(root, 'calc')
            for sub in ('p4vasp_ai/x', '01/deep'):
                os.makedirs(os.path.join(calc, sub))
            os.makedirs(os.path.join(root, 'other'))
            for folder, expected in [(os.path.join(calc, 'p4vasp_ai'), calc), (os.path.join(calc, 'p4vasp_ai', 'x'), calc),
                                     (os.path.join(calc, '01'), calc), (os.path.join(calc, '01', 'deep'), None),
                                     (os.path.join(root, 'other'), None), (root, None), (calc, calc)]:
                self.assertEqual(chat_folder(folder, calc), expected or folder, folder)
            self.assertEqual(chat_folder(calc, None), calc)
            self.assertIsNone(chat_folder(None, calc))


class PromptTests(unittest.TestCase):
    def test_prompt_shared_and_mentions_tools(self):
        self.assertIs(PROVIDER_PROMPT, SYSTEM_PROMPT)
        for word in ('check_calculation', 'search_vasp_file', 'get_window_state', 'set_incar_tag',
                     'ISMEAR', 'EDIFFG', 'LDIPOL', "user's language", 'Never open a page',
                     'Do not repeat a call', 'never substitute',
                     'never refuse a build'):
            self.assertIn(word, SYSTEM_PROMPT)
        box = ToolBox(tempfile.gettempdir())
        names = {tool.name for tool in box.definitions()}
        self.assertTrue({'check_calculation', 'search_vasp_file'} <= names)


if __name__ == '__main__':
    unittest.main()
