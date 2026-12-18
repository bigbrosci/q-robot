"""Run bin/vasp_tools.py with the science Python: p4v energy, p4v structure, ...

In the Windows exe the bundled model worker runs them (--vasp-tools), so
`p4v.exe energy` works without a separate Python.
"""
from pathlib import Path
import subprocess
import sys

COMMANDS = ('energy', 'structure', 'minforce', 'extract', 'supercell', 'unselect', 'sortz')


def is_tools_command(args):
    return bool(args) and (args[0] in COMMANDS or args[0] == 'tools')


def main(args):
    import p4vasp
    from p4vasp.model_worker import scientific_python, bundled_worker, launch_options
    if args[0] == 'tools':
        args = args[1:] or ['--help']
    worker = bundled_worker()
    if worker is not None:
        # Windows exe: the bundled science worker carries ASE and vasp_tools
        # (p4v.exe energy ...).  Keep the console so output shows.
        command = [str(worker), '--vasp-tools', *args]
        options = launch_options(command)
        options.pop('creationflags', None)
        return subprocess.call(command, **options)
    python = scientific_python('ase')
    if python is None:
        message = 'p4v %s needs the science environment. Run: bash install/install-science.sh' % args[0]
        if '--json' in args:
            from p4vasp.cli_json import emit
            emit(args[0], error=message)
        else:
            print(message, file=sys.stderr)
        return 1
    script = Path(p4vasp.p4vasp_home)/'bin'/'vasp_tools.py'
    code = subprocess.call([python, '-I', str(script), *args])
    if code and subprocess.call([python, '-I', '-c', 'import ase'], stdout=subprocess.DEVNULL,
                                stderr=subprocess.DEVNULL):
        # 1.18.0: say which Python lacks ASE, not only a bare ModuleNotFoundError
        message = ('p4v %s: the science Python %s has no ASE. Run bash install/install-science.sh '
                   '(or install/install-science-conda.sh) again.' % (args[0], python))
        if '--json' in args:
            from p4vasp.cli_json import emit
            emit(args[0], error=message)
        else:
            print(message, file=sys.stderr)
    return code
