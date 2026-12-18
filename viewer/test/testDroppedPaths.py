"""Dropped file/folder resolution and file URI parsing; no GTK or display."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from p4vasp import dropped_paths
from p4vasp.dropped_paths import resolve, same_path, uri_to_path, uris_to_paths

POSCAR = "S\n1\n7 0 0\n0 7 0\n0 0 7\nO\n1\nDirect\n.5 .5 .5\n"


class DroppedPathsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name).resolve()

    def tearDown(self):
        self.tmp.cleanup()

    def make(self, relative, text=POSCAR):
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def test_file_uri_parsing(self):
        if sys.platform.startswith('win'):
            self.assertEqual(uri_to_path('file:///C:/a%20b/POSCAR'), 'C:\\a b\\POSCAR')
            self.assertEqual(uri_to_path('file://server/share/x'), '\\\\server\\share\\x')
        else:
            self.assertEqual(uri_to_path('file:///tmp/a%20b/POSCAR'), '/tmp/a b/POSCAR')
            self.assertEqual(uri_to_path('file://localhost/tmp/%E7%BB%93'), '/tmp/\u7ed3')
            self.assertIsNone(uri_to_path('file://server/share/x'))
        self.assertIsNone(uri_to_path('https://example.org/POSCAR'))
        self.assertIsNone(uri_to_path('# comment line of a uri-list'))
        self.assertEqual(uris_to_paths(['file:///a', 'file:///a', '', 'b\r\n']), [os.path.normpath('/a') if sys.platform.startswith('win') else '/a', 'b'])

    def test_file_opens_as_is(self):
        path = self.make('x/anything.cif', 'data')
        self.assertEqual(resolve(path), ([str(path)], None))

    def test_folder_preference(self):
        calc = self.root / 'calc'
        self.make('calc/XDATCAR')
        self.assertEqual(resolve(calc)[0], [str(calc / 'XDATCAR')])
        self.make('calc/CONTCAR')
        self.assertEqual(resolve(calc)[0], [str(calc / 'CONTCAR')])
        self.make('calc/POSCAR')
        self.assertEqual(resolve(calc)[0], [str(calc)])
        self.make('calc/DOSCAR')
        self.assertEqual(resolve(calc)[0], [str(calc / 'DOSCAR')])
        self.make('calc/vasprun.xml', '<modeling/>')
        self.assertEqual(resolve(calc)[0], [str(calc / 'vasprun.xml')])

    def test_folder_of_calculations_and_loose_files(self):
        for i in range(3):
            self.make('neb/%02d/POSCAR' % i)
        (self.root / 'neb/empty').mkdir()
        self.make('neb/.hidden/POSCAR')
        self.make('neb/slab.vasp')
        self.make('neb/notes.txt', 'x')
        found, problem = resolve(self.root / 'neb')
        self.assertIsNone(problem)
        self.assertEqual(found, [str(self.root / 'neb' / n) for n in ('00', '01', '02', 'slab.vasp')])

    def test_problems(self):
        (self.root / 'empty').mkdir()
        self.assertEqual(resolve(self.root / 'empty')[0], [])
        self.assertIn('No VASP', resolve(self.root / 'empty')[1])
        self.assertIn('Not found', resolve(self.root / 'missing')[1])
        with mock.patch.object(dropped_paths, 'MAX_SUBFOLDERS', 2):
            for i in range(3):
                (self.root / 'many' / str(i)).mkdir(parents=True)
            self.assertIn('Too many', resolve(self.root / 'many')[1])

    def test_same_path(self):
        calc = self.root / 'calc'
        calc.mkdir()
        self.assertTrue(same_path(str(calc) + os.sep, calc))
        self.assertFalse(same_path(calc, self.root))


if __name__ == '__main__':
    unittest.main()
