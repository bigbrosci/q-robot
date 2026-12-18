"""NEB interpolation worker: validation, minimum image, flags, contacts, folders.

Run with .venv-science/bin/python (or P4VASP_ASE_PYTHON); skipped without ASE.
"""
from pathlib import Path
import tempfile
import threading
import unittest

from p4vasp.ase_neb import (FALLBACK_NEB_TAGS, NebTask, build_neb, folder_contents, merge_incar, neb_incar,
                            neb_tags, parameters, write_folders)

try:
    import ase  # noqa: F401
except ImportError:
    ase = None

INITIAL = """slab
1.0
6 0 0
0 6 0
0 0 10
Cu O H
2 1 1
Selective dynamics
Direct
0 0 0 F F F
.5 .5 0 F F F
.1 .5 .3 T T T
.95 .5 .45 T T F
"""
FINAL = INITIAL.replace('.1 .5 .3 T T T', '.4 .5 .3 T T T').replace('.95 .5 .45 T T F', '.05 .5 .45 T T F')


def rows(text):
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip().lower().startswith('direct')) + 1
    return [line.split() for line in lines[start:] if line.strip()]


class ParametersTest(unittest.TestCase):
    def test_validation_without_ase(self):
        good = dict(initial=INITIAL, final=FINAL, images='3', method='idpp')
        self.assertEqual(parameters(good)['images'], 3)
        for bad, message in ((dict(good, images='0'), 'between'), (dict(good, images='x'), 'whole'),
                             (dict(good, images=17), 'between'), (dict(good, method='spline'), 'idpp'),
                             (dict(good, final=' '), 'final')):
            with self.assertRaisesRegex(ValueError, message): parameters(bad)


class IncarTest(unittest.TestCase):
    CONFIG = {'categories': {'Tasks': {'NEB': {'params': {'IBRION': '3', 'POTIM': '0', 'spring': '-5'}}}}}

    def test_tags_from_presets_and_fallback(self):
        self.assertEqual(neb_tags(4, self.CONFIG), {'IBRION': '3', 'POTIM': '0', 'SPRING': '-5', 'IMAGES': '4'})
        self.assertEqual(neb_tags(2, {'categories': {}}), dict(FALLBACK_NEB_TAGS, IMAGES='2'))
        # Shipped NEB task: VTST climbing image with FIRE (IOPT = 3).
        self.assertEqual(neb_tags(4), {'ICHAIN': '0', 'LCLIMB': '.TRUE.', 'SPRING': '-5', 'IBRION': '3',
                                       'POTIM': '0', 'IOPT': '3', 'EDIFFG': '-0.01', 'NSW': '200', 'IMAGES': '4'})
        self.assertEqual(dict(FALLBACK_NEB_TAGS, IMAGES='4'), neb_tags(4))

    def test_merge_keeps_end_state_settings(self):
        base = ('SYSTEM = CO on Pt\nENCUT = 450   # cutoff\nIBRION = 2; NSW = 300 ; ISIF = 2\n\n'
                'POTIM=0.5 ! old\nimages = 9\nISPIN = 2\n')
        text = merge_incar(base, neb_tags(4, self.CONFIG), 'IS/INCAR')
        lines = text.splitlines()
        self.assertIn('ENCUT = 450   # cutoff', lines)          # untouched lines verbatim
        self.assertIn('NSW = 300; ISIF = 2', lines)             # only NEB tags removed
        self.assertIn('! old', lines)
        self.assertIn('ISPIN = 2', lines)
        tags = [line.split('=')[0].strip().upper() for line in lines if '=' in line and not line.startswith('#')]
        for tag in ('IBRION', 'POTIM', 'SPRING', 'IMAGES'): self.assertEqual(tags.count(tag), 1, tag)
        self.assertEqual(lines[-7:], ['# NEB parameters', 'SPRING = -5', 'IMAGES = 4', '',
                                      '# Optimizer parameters', 'IBRION = 3', 'POTIM = 0'])
        self.assertIn('IS/INCAR', text)

    def test_presets_without_end_state_incar(self):
        text, source = neb_incar(4, None, None, 'HCu2O')
        self.assertIn('presets', source)
        self.assertIn('SYSTEM = HCu2O NEB', text)
        self.assertIn('IMAGES = 4', text)
        self.assertIn('ENCUT', text)
        self.assertIn('VTST', text)
        tags = [line.split('=')[0].strip() for line in text.splitlines() if '=' in line and not line.startswith('#')]
        self.assertEqual(tags.count('EDIFFG'), 1)  # the standard ionic EDIFFG is replaced
        self.assertIn('EDIFFG = -0.01', text)
        text, source = neb_incar(3, 'ENCUT = 520\n', '/x/IS/INCAR')
        self.assertTrue(text.startswith('ENCUT = 520\n') and 'IMAGES = 3' in text and '/x/IS/INCAR' in source)

    def test_incar_in_folder_contents(self):
        result = dict(folders=['00', '01', '02'], images=['img'])
        self.assertEqual(list(folder_contents(result, 'a', 'b', incar='INCAR text')),
                         ['INCAR', '00/POSCAR', '01/POSCAR', '02/POSCAR'])
        self.assertNotIn('INCAR', folder_contents(result, 'a', 'b'))


@unittest.skipIf(ase is None, 'ASE missing: run with .venv-science/bin/python')
class NebTest(unittest.TestCase):
    def test_linear_minimum_image_and_flags(self):
        result = build_neb(dict(initial=INITIAL, final=FINAL, images=3, method='linear'))
        self.assertEqual(result['folders'], ['00', '01', '02', '03', '04'])
        self.assertEqual(len(result['images']), 3)
        middle = rows(result['images'][1])
        self.assertAlmostEqual(float(middle[2][0]), .25, places=10)
        # 0.95 -> 0.05 crosses the boundary: the midpoint is 0 (≡ 1), not 0.5.
        self.assertAlmostEqual(float(middle[3][0]) % 1., 0., places=10)
        self.assertEqual([row[3:] for row in middle],
                         [['F'] * 3, ['F'] * 3, ['T'] * 3, ['T', 'T', 'F']])
        text = result['images'][0].splitlines()
        self.assertTrue(text[0].startswith('NEB image 01 of 04 (linear)'))
        self.assertEqual(text[5].split(), ['Cu', 'O', 'H'])
        self.assertEqual(result['moved_fixed'], [])
        self.assertEqual(result['moving_atoms'], 2)
        self.assertAlmostEqual(result['max_displacement'], 1.8, places=6)

    def test_idpp_keeps_fixed_atoms_and_reports_moved_fixed_coordinate(self):
        result = build_neb(dict(initial=INITIAL, final=FINAL, images=2, method='idpp'))
        for image in result['images']:
            fixed = rows(image)[:2]
            self.assertEqual([[float(v) for v in row[:3]] for row in fixed], [[0, 0, 0], [.5, .5, 0]])
        moved = FINAL.replace('.05 .5 .45 T T F', '.05 .5 .5 T T F')
        self.assertEqual(build_neb(dict(initial=INITIAL, final=moved, images=1, method='linear'))['moved_fixed'], [3])

    def test_idpp_convergence_report_matches_ase(self):
        from unittest import mock
        import numpy as np
        from io import StringIO
        from ase.io import read
        from ase.mep import NEB
        from ase.mep.neb import idpp_interpolate
        from p4vasp import ase_neb
        # H swings 180° around O: the straight line passes through O, so IDPP must work.
        start = INITIAL.replace('.95 .5 .45 T T F', '.27 .5 .3 T T T')
        end = INITIAL.replace('.95 .5 .45 T T F', '-.07 .5 .3 T T T')
        result = build_neb(dict(initial=start, final=end, images=4, method='idpp'))
        idpp = result['idpp']
        self.assertTrue(idpp['converged'])
        self.assertGreater(idpp['steps'], 0)
        self.assertLess(idpp['residual'], idpp['fmax'])
        self.assertEqual((idpp['max_steps'], idpp['fmax']), (100, .1))
        # Same images as ASE's own idpp_interpolate with the same settings.
        a, b = read(StringIO(start), format='vasp'), read(StringIO(end), format='vasp')
        images = [a] + [a.copy() for _ in range(4)] + [b]
        reference = NEB(images, method='improvedtangent')
        reference.interpolate(mic=True, apply_constraint=False)
        idpp_interpolate(reference, traj=None, log=None, mic=True)
        for text, image in zip(result['images'], images[1:-1]):
            mine = read(StringIO(text), format='vasp')
            self.assertTrue(np.allclose(mine.positions, image.positions, atol=1e-6))
        with mock.patch.object(ase_neb, 'IDPP_STEPS', 1):
            limited = build_neb(dict(initial=start, final=end, images=4, method='idpp'))['idpp']
        self.assertFalse(limited['converged'])
        self.assertEqual((limited['steps'], limited['max_steps']), (1, 1))
        self.assertGreater(limited['residual'], limited['fmax'])
        self.assertIsNone(build_neb(dict(initial=start, final=end, images=2, method='linear'))['idpp'])

    def test_end_state_mismatches(self):
        cases = ((FINAL.replace('2 1 1', '2 1 2') + '.5 .5 .5 T T T\n', 'atoms; they must match'),
                 (FINAL.replace('Cu O H', 'Cu H O'), 'atom order'),
                 (FINAL.replace('0 0 10', '0 0 10.1'), 'cell'))
        for final, message in cases:
            with self.assertRaisesRegex(ValueError, message):
                build_neb(dict(initial=INITIAL, final=final, images=1, method='linear'))
        with self.assertRaisesRegex(ValueError, 'final state'):
            build_neb(dict(initial=INITIAL, final='not a poscar', images=1, method='linear'))

    def test_short_contacts(self):
        close = INITIAL.replace('.95 .5 .45 T T F', '.12 .5 .35 T T T')  # H 0.4 Å from O
        result = build_neb(dict(initial=close, final=close, images=1, method='linear'))
        self.assertTrue(all(result['contacts']))
        contact = result['contacts'][0][0]
        self.assertEqual(contact['symbols'], ['O', 'H'])
        self.assertLess(contact['distance'], contact['limit'])

    def test_folders_verbatim_ends_and_no_overwrite(self):
        result = build_neb(dict(initial=INITIAL, final=FINAL, images=2, method='linear'))
        contents = folder_contents(result, INITIAL, FINAL)
        self.assertEqual(list(contents), ['00/POSCAR', '01/POSCAR', '02/POSCAR', '03/POSCAR'])
        with tempfile.TemporaryDirectory() as tmp:
            target = write_folders(contents, tmp, 'neb')
            self.assertEqual((target/'00/POSCAR').read_text(), INITIAL)
            self.assertEqual((target/'03/POSCAR').read_text(), FINAL)
            with self.assertRaises(FileExistsError): write_folders(contents, tmp, 'neb')
            self.assertEqual((target/'00/POSCAR').read_text(), INITIAL)
            broken = dict(contents); broken['02/POSCAR'] = None  # write fails part-way
            with self.assertRaises(TypeError): write_folders(broken, tmp, 'partial')
            self.assertFalse((Path(tmp)/'partial').exists())

    def test_worker_process(self):
        done = threading.Event(); output = {}
        task = NebTask(dict(initial=INITIAL, final=FINAL, images=3, method='idpp'),
                       lambda result, error: (output.update(result=result, error=error), done.set()))
        task.start()
        self.assertTrue(done.wait(120))
        self.assertIsNone(output['error'], output['error'])
        self.assertEqual(len(output['result']['images']), 3)


if __name__ == '__main__':
    unittest.main()
