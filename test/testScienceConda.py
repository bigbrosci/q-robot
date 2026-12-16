"""install/install-science-conda.sh with a fake conda (1.16.3).

The fake `conda run` prints nothing, as a user's Anaconda did (2026-12-16): the script must
still find the new environment's Python through `conda env list --json`.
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


class ScienceCondaTest(unittest.TestCase):
    def run_script(self, folder, *args):
        env = dict(os.environ, CONDA_EXE=str(folder/'conda/bin/conda'), P4VASP_CONDA_ENV='p4vasp')
        return subprocess.run(['bash', str(folder/'root/install/install-science-conda.sh'), *args],
                              env=env, text=True, capture_output=True)

    def test_new_environment_found_without_conda_run(self):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            install = folder/'root/install'; install.mkdir(parents=True)
            shutil.copy(ROOT/'install/install-science-conda.sh', install)
            (install/'science-requirements.txt').write_text('# none\n')
            (install/'check-science.py').write_text('print("science ok")\n')
            base = folder/'conda'; (base/'bin').mkdir(parents=True)
            log = folder/'conda.log'
            prefix = base/'envs/p4vasp'
            # Fake python: pip calls succeed without installing, the rest runs the real Python.
            python = ('#!/bin/bash\nif [[ "$1" == -m && "$2" == pip ]]; then echo "pip $*" >> %s; exit 0; fi\nexec %s "$@"\n'
                      % (shlex.quote(str(log)), shlex.quote(sys.executable)))
            conda = '\n'.join([
                '#!/bin/bash',
                'echo "$*" >> %s' % shlex.quote(str(log)),
                'case "$1" in',
                '  run) exit 0 ;;',   # prints nothing
                '  env) envs=(%s); [[ -d %s ]] && envs+=(%s)' % (
                    shlex.quote(json.dumps(str(base))), shlex.quote(str(prefix)), shlex.quote(json.dumps(str(prefix)))),
                '       printf \'{"envs": [%s]}\\n\' "$(IFS=,; echo "${envs[*]}")" ;;',
                '  create) mkdir -p %s/bin; printf %%s %s > %s/bin/python; chmod +x %s/bin/python ;;' % (
                    shlex.quote(str(prefix)), shlex.quote(python), shlex.quote(str(prefix)), shlex.quote(str(prefix))),
                'esac', ''])
            (base/'bin/conda').write_text(conda); (base/'bin/conda').chmod(0o755)

            found = self.run_script(folder, '--find')
            self.assertEqual(found.returncode, 0, found.stderr)
            self.assertEqual(found.stdout.strip(), str(base/'bin/conda'))
            result = self.run_script(folder)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            self.assertNotIn('command not found', result.stderr)
            self.assertIn('science ok', result.stdout)
            self.assertEqual((folder/'root/.science-python').read_text().strip(), str(prefix/'bin/python'))
            self.assertIn('create -y -n p4vasp --override-channels -c conda-forge python=3.12 pip', log.read_text())
            # Second run: the environment exists, nothing is created again.
            log.write_text('')
            again = self.run_script(folder)
            self.assertEqual(again.returncode, 0, again.stderr)
            self.assertIn("Using the existing conda environment 'p4vasp'", again.stdout)
            self.assertNotIn('create', log.read_text())

    def test_missing_python_after_create_is_a_clear_error(self):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            install = folder/'root/install'; install.mkdir(parents=True)
            shutil.copy(ROOT/'install/install-science-conda.sh', install)
            (folder/'conda/bin').mkdir(parents=True)
            (folder/'conda/bin/conda').write_text('#!/bin/bash\n[[ "$1" == env ]] && echo \'{"envs": []}\'\nexit 0\n')
            (folder/'conda/bin/conda').chmod(0o755)
            result = self.run_script(folder)
            self.assertEqual(result.returncode, 4)
            self.assertIn('its Python was not found', result.stderr)
            self.assertNotIn('command not found', result.stderr)


if __name__ == '__main__':
    unittest.main()
