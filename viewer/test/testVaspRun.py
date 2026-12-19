# Adapted from p4vasp/p4vasp 000602cb (GPL-2.0).
"""Local launch checks without a licensed VASP installation."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from p4vasp import vasp_run as run
from p4vasp.resource_data import validate


class RunTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        for name in run.INPUTS:
            (self.folder/name).write_text('synthetic')
        self.settings = {}
        for key, name in [('mpi_executable', 'mpi launcher.exe'), ('vasp_executable', 'VASP.exe')]:
            path = self.folder/name
            path.touch()
            path.chmod(0o700)
            self.settings[key] = str(path)

    def test_default_mpi_and_single_process(self):
        app = self.settings['vasp_executable']
        mpi = self.settings['mpi_executable']
        self.assertEqual(run.command(self.settings, run.DEFAULT_CORES), [mpi, '-n', '4', app])
        Path(mpi).unlink()
        self.assertEqual(run.command(self.settings, 1), [app])
        with self.assertRaises(ValueError):
            run.command(self.settings, 4)
        for platform, installer in [('win32', 'msmpisetup.exe'), ('darwin', 'brew install'), ('linux', 'openmpi-bin')]:
            text, url = run.mpi_help(platform)
            self.assertIn(installer, text)
            self.assertTrue(url.startswith('https://'))

    def test_inputs_and_limits(self):
        (self.folder/'KPOINTS').unlink()
        (self.folder/'INCAR').write_text('! KSPACING = 0.2')
        self.assertEqual(run.missing_inputs(self.folder), ['KPOINTS'])
        (self.folder/'INCAR').write_text('ENCUT = 400; KSPACING = 0.2')
        self.assertEqual(run.missing_inputs(self.folder), [])
        path = self.folder/'POTCAR'
        path.write_text('TITEL = Cu\nZVAL = 11; ENMAX = 300\nprivate\nTITEL = Zn\n')
        self.assertEqual(run.preview(path), 'TITEL = Cu\nZVAL = 11\nENMAX = 300\n\nTITEL = Zn')
        path.write_text('')
        with self.assertRaisesRegex(ValueError, 'POTCAR'):
            run.RunSession().start(self.folder, self.settings, 1)
        for count in (True, 0, -1, 4.5, '4', run.MAX_CORES+1):
            with self.assertRaises(ValueError):
                validate('general', json.dumps(dict(version=1, sphere_size=2., vasp_cores=count)))

    def test_job_guard_and_error_cleanup(self):
        session = run.RunSession()
        with patch.object(run.subprocess, 'Popen', side_effect=OSError('broken')):
            with self.assertRaises(OSError):
                session.start(self.folder, self.settings, 4)
        self.assertEqual(list(self.folder.glob('*.log')), [])
        with patch.object(run.subprocess, 'Popen') as popen:
            popen.return_value.poll.return_value = None
            session.start(self.folder, self.settings, 4)
            with self.assertRaisesRegex(ValueError, 'already running'):
                session.start(self.folder, self.settings, 4)
            self.assertEqual(popen.call_count, 1)
            self.assertEqual(popen.call_args.kwargs['cwd'], self.folder)
            self.assertEqual(popen.call_args.kwargs['env']['OMP_NUM_THREADS'], '1')


if __name__ == '__main__':
    unittest.main()
