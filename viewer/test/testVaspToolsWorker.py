"""p4v energy/structure/... through the bundled model worker (Windows exe path).

The exe has no source checkout or .venv-science; vasp_tools_launcher hands the
command to model-worker/p4vasp-model-worker.exe --vasp-tools.  Here the worker
script runs unfrozen with the science Python, and a stand-in executable plays
the bundled worker for the launcher.  Run with any Python 3; skipped when
.venv-science (or P4VASP_SCIENCE_PYTHON) has no ASE.
"""
import json
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'test')]
os.environ.setdefault('P4VASP_HOME', str(ROOT))
from testVaspTools import VASPRUN  # noqa: E402  (two-step synthetic vasprun.xml)

SCIENCE = os.environ.get('P4VASP_SCIENCE_PYTHON') or str(ROOT/'.venv-science'/'bin'/'python')


def science_ok():
    try:
        return subprocess.run([SCIENCE, '-c', 'import ase'], capture_output=True).returncode == 0
    except OSError:
        return False


@unittest.skipUnless(science_ok(), 'science Python with ASE not available')
class WorkerTools(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.folder = Path(self.tmp.name)/'calc'
        self.folder.mkdir(); (self.folder/'vasprun.xml').write_text(VASPRUN)
        # Stand-in for model-worker/p4vasp-model-worker.exe: the worker script
        # with the science Python (the launcher strips PYTHONPATH and PATH).
        self.worker = Path(self.tmp.name)/'p4vasp-model-worker'
        self.worker.write_text('#!/bin/sh\nPYTHONPATH=%s exec %s %s "$@"\n' % (
            os.pathsep.join([str(ROOT/'lib'), str(ROOT/'bin')]), SCIENCE, ROOT/'install'/'windows'/'model_worker.py'))
        self.worker.chmod(self.worker.stat().st_mode | stat.S_IXUSR)

    def tearDown(self):
        self.tmp.cleanup()

    def test_worker_runs_tools(self):
        out = subprocess.run([str(self.worker), '--vasp-tools', 'energy', str(self.folder), '--json'],
                             capture_output=True, text=True, timeout=120)
        self.assertEqual(out.returncode, 0, out.stderr)
        result = json.loads(out.stdout)
        self.assertTrue(result['ok'], result); self.assertEqual(result['command'], 'energy')
        out = subprocess.run([str(self.worker), '--vasp-tools', 'structure', str(self.folder)],
                             capture_output=True, text=True, timeout=120, cwd=self.folder)
        self.assertEqual(out.returncode, 0, out.stderr)
        self.assertTrue((self.folder/'POSCAR_final').is_file(), out.stdout)

    def test_frozen_launcher_uses_worker(self):
        """As in the exe: bundled_worker() exists, no checkout Python is needed."""
        code = ('import sys, p4vasp.model_worker as m, p4vasp.vasp_tools_launcher as t\n'
                'from pathlib import Path\n'
                'm.bundled_worker = lambda: Path(%r)\n'
                'm.scientific_python = lambda feature: None\n'
                'sys.exit(t.main(sys.argv[1:]))\n' % str(self.worker))
        env = dict(os.environ, PYTHONPATH=str(ROOT/'lib'), P4VASP_HOME=str(ROOT))
        out = subprocess.run([sys.executable, '-c', code, 'minforce', str(self.folder), '--json'],
                             capture_output=True, text=True, timeout=120, env=env, cwd=self.folder)
        self.assertEqual(out.returncode, 0, out.stderr)
        result = json.loads(out.stdout)
        self.assertTrue(result['ok'], result); self.assertEqual(result['command'], 'minforce')
        out = subprocess.run([sys.executable, '-c', code, 'tools'],
                             capture_output=True, text=True, timeout=120, env=env)
        self.assertEqual(out.returncode, 0, out.stderr)
        from p4vasp.vasp_tools_launcher import COMMANDS
        for command in COMMANDS:
            self.assertIn(command, out.stdout)


if __name__ == '__main__':
    unittest.main()
