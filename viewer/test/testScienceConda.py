"""install/install-science-conda.sh and install-science.sh with a fake conda (1.16.3, 1.16.4).

- The fake `conda run` prints nothing, as a user's Anaconda did (2026-12-16): the script must still
  find the new environment's Python through `conda env list --json`.
- Intel Mac Python (user report 2026-12-16: `No matching distribution found for rdkit==2026.9.2`):
  PyPI has no RDKit/pymatgen-core wheels for macOS x86_64, so RDKit and pymatgen come from
  conda-forge and only ASE from pip; install-science.sh hands over to the conda script.
"""
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DETECT = ('if [[ "$1" == -c && "$2" == *platform.machine* ]]; then '
          '[[ "${FAKE_INTEL_MAC:-0}" == 1 ]] && exit 0; exit 1; fi\n')


def fake_python(log):
    """Intercepts the Intel-Mac check and pip; everything else runs the real Python."""
    return ('#!/bin/bash\n' + DETECT +
            'if [[ "$1" == -m && "$2" == pip ]]; then echo "pip ${*:3}" >> %s; exit 0; fi\n'
            'exec %s "$@"\n' % (shlex.quote(str(log)), shlex.quote(sys.executable)))


class ScienceCondaTest(unittest.TestCase):
    def make(self, folder, conda=True):
        install = folder/'root/install'; install.mkdir(parents=True)
        for name in ('install-science-conda.sh', 'install-science.sh', 'science-requirements.txt'):
            shutil.copy(ROOT/'install'/name, install)
        (install/'check-science.py').write_text('print("science ok")\n')
        self.log = folder/'conda.log'; self.log.write_text('')
        self.base = folder/'conda'; (self.base/'bin').mkdir(parents=True)
        self.prefix = self.base/'envs/p4vasp'
        python = fake_python(self.log)
        (folder/'python3').write_text(python); (folder/'python3').chmod(0o755)
        if not conda:
            return
        prefix = shlex.quote(str(self.prefix))
        script = '\n'.join([
            '#!/bin/bash',
            'echo "$*" >> %s' % shlex.quote(str(self.log)),
            'case "$1" in',
            '  run) exit 0 ;;',   # prints nothing
            '  env) envs=(%s); [[ -d %s ]] && envs+=(%s)' % (
                shlex.quote(json.dumps(str(self.base))), prefix, shlex.quote(json.dumps(str(self.prefix)))),
            '       printf \'{"envs": [%s]}\\n\' "$(IFS=,; echo "${envs[*]}")" ;;',
            '  create) mkdir -p %s/bin; printf %%s %s > %s/bin/python; chmod +x %s/bin/python ;;' % (
                prefix, shlex.quote(python), prefix, prefix),
            'esac', ''])
        (self.base/'bin/conda').write_text(script); (self.base/'bin/conda').chmod(0o755)

    def run_script(self, folder, script='install-science-conda.sh', *args, intel=False):
        env = dict(os.environ, CONDA_EXE=str(self.base/'bin/conda'), P4VASP_CONDA_ENV='p4vasp',
                   PYTHON=str(folder/'python3'), FAKE_INTEL_MAC='1' if intel else '0',
                   HOME=str(folder), PATH='/usr/bin:/bin')
        return subprocess.run(['bash', str(folder/'root/install'/script), *args],
                              env=env, text=True, capture_output=True)

    def test_new_environment_found_without_conda_run(self):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name); self.make(folder)
            found = self.run_script(folder, 'install-science-conda.sh', '--find')
            self.assertEqual(found.returncode, 0, found.stderr)
            self.assertEqual(found.stdout.strip(), str(self.base/'bin/conda'))
            result = self.run_script(folder)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            self.assertNotIn('command not found', result.stderr)
            self.assertIn('science ok', result.stdout)
            self.assertEqual((folder/'root/.science-python').read_text().strip(), str(self.prefix/'bin/python'))
            log = self.log.read_text()
            self.assertIn('create -y -n p4vasp --override-channels -c conda-forge python=3.12 pip', log)
            self.assertIn('pip install -r ', log)
            self.assertNotIn('install -y -n p4vasp', log)   # no conda-forge packages off Intel Mac
            # Second run: the environment exists, nothing is created again.
            self.log.write_text('')
            again = self.run_script(folder)
            self.assertEqual(again.returncode, 0, again.stderr)
            self.assertIn("Using the existing conda environment 'p4vasp'", again.stdout)
            self.assertNotIn('create', self.log.read_text())

    def test_intel_mac_uses_conda_forge(self):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name); self.make(folder)
            # install-science.sh (venv) hands over to the conda script on an Intel Mac.
            result = self.run_script(folder, 'install-science.sh', intel=True)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            self.assertIn('using a conda environment instead', result.stdout)
            self.assertFalse((folder/'root/.venv-science').exists())
            log = self.log.read_text()
            self.assertIn('install -y -n p4vasp --override-channels -c conda-forge rdkit pymatgen=2026.10.24', log)
            self.assertIn('pip install ase==3.29.0', log)
            self.assertNotIn('pip install -r', log)
            self.assertEqual((folder/'root/.science-python').read_text().strip(), str(self.prefix/'bin/python'))

    def test_intel_mac_without_conda_explains(self):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name); self.make(folder, conda=False)
            result = self.run_script(folder, 'install-science.sh', intel=True)
            self.assertEqual(result.returncode, 5)
            self.assertIn('Install Miniforge', result.stderr)
            self.assertFalse((folder/'root/.venv-science').exists())

    def test_missing_python_after_create_is_a_clear_error(self):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name); self.make(folder, conda=False)
            (self.base/'bin/conda').write_text('#!/bin/bash\n[[ "$1" == env ]] && echo \'{"envs": []}\'\nexit 0\n')
            (self.base/'bin/conda').chmod(0o755)
            result = self.run_script(folder)
            self.assertEqual(result.returncode, 4)
            self.assertIn('its Python was not found', result.stderr)
            self.assertNotIn('command not found', result.stderr)


if __name__ == '__main__':
    unittest.main()
