"""p4v relax: run bin/mlip_relax.py with the Python of the model's environment.

MACE and FAIR Chemistry pin different e3nn/torch versions, so each back end has its own
virtual environment (install/install-mlip.sh mace|fairchem). The test potential `emt`
only needs ASE and also runs with the science environment.

In the Windows package there are no such environments: EMT (and --help) run in the bundled
model worker (p4vasp-model-worker.exe --relax), which carries ASE; MACE and UMA need
PyTorch, which the package does not include, unless P4VASP_MACE_PYTHON /
P4VASP_FAIRCHEM_PYTHON point to a Python that has them.
"""
import os
from pathlib import Path
import subprocess
import sys

DEFAULT_MODEL = 'mace-mp-medium'
FAIRCHEM_PREFIXES = ('uma-', 'esen-', 'eqv2-')
ENVIRONMENTS = {  # back end: (override variable, venv folder)
    'mace': ('P4VASP_MACE_PYTHON', '.venv-mace'),
    'fairchem': ('P4VASP_FAIRCHEM_PYTHON', '.venv-fairchem'),
}


def model_of(args):
    for i, arg in enumerate(args):
        if arg == '--model' and i+1 < len(args): return args[i+1]
        if arg.startswith('--model='): return arg.split('=', 1)[1]
    return DEFAULT_MODEL


def backend_of(model):
    if model in ('emt', 'uff'): return model
    if model.startswith('mace-'): return 'mace'
    if model.startswith(FAIRCHEM_PREFIXES): return 'fairchem'
    return None  # mlip_relax.py reports the unknown model


def venv_python(folder):
    import p4vasp
    root = Path(p4vasp.p4vasp_home)
    for executable in ('bin/python', 'Scripts/python.exe'):
        path = root/folder/executable
        if path.is_file(): return str(path)
    return None


def find_python(backend):
    """Python for a back end; None when its environment is not installed."""
    from p4vasp.model_worker import scientific_python
    if backend == 'uff':
        return scientific_python('smiles') or scientific_python('ase')
    if backend in ENVIRONMENTS:
        variable, folder = ENVIRONMENTS[backend]
        return os.environ.get(variable) or venv_python(folder)
    candidates = [os.environ.get(v) for v, _ in ENVIRONMENTS.values()]
    candidates += [venv_python(f) for _, f in ENVIRONMENTS.values()] + [scientific_python('ase')]
    return next((c for c in candidates if c), None)


NO_TORCH = ('MACE and UMA need PyTorch, which the Windows package does not include; use EMT here, '
            'or run p4vasp from source.')


def relax_command(backend):
    """Command that runs bin/mlip_relax.py for a back end (arguments follow), or None."""
    from p4vasp.mlip_task import relax_script
    python = find_python(backend)
    if python is not None:
        return [python, '-I', str(relax_script())]
    from p4vasp.model_worker import bundled_worker
    worker = bundled_worker()
    if worker is not None and backend in (None, 'emt'):
        return [str(worker), '--relax']
    return None


def frames_command(command):
    """Command that turns a relax trajectory into POSCAR texts (path follows), with the same Python."""
    if command[1:2] == ['--relax']:
        return [command[0], '--relax-frames']
    from p4vasp.mlip_task import FRAMES_SCRIPT
    return [command[0], '-I', str(FRAMES_SCRIPT)]


def missing_message(backend):
    from p4vasp.model_worker import bundled_worker
    if backend == 'uff':
        return 'UFF requires ASE and RDKit. Set QROBOT_SCIENCE_PYTHON to the Python with both packages.'
    name = backend or 'mace'
    if bundled_worker() is not None:
        return NO_TORCH
    return f'p4v relax with this model needs the {name} environment. Run: bash install/install-mlip.sh {name}'


def main(args):
    from p4vasp.model_worker import launch_options
    wants_help = any(a in ('-h', '--help') for a in args)
    backend = backend_of(model_of(args))
    command = relax_command(None if wants_help or backend is None else backend)
    if command is None:
        message = missing_message(backend)
        if '--json' in args:
            from p4vasp.cli_json import emit
            emit('relax', error=message)
        else:
            print(message, file=sys.stderr)
        return 1
    options = launch_options(command)
    options.pop('creationflags', None)  # p4v relax prints its progress in this console
    try:
        return subprocess.call([*command, *args], **options)
    except KeyboardInterrupt:
        return 130
