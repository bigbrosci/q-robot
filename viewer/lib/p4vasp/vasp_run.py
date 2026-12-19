# Adapted from p4vasp/p4vasp 000602cb (GPL-2.0).
"""Local VASP input inspection and process management, independent of GTK."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

INPUTS = ('INCAR', 'POSCAR', 'KPOINTS', 'POTCAR')
RESULTS = ('OUTCAR', 'vasprun.xml', 'CONTCAR', 'OSZICAR', 'WAVECAR', 'CHGCAR', 'DOSCAR')
DEFAULT_CORES = 4
MAX_CORES = 4096
PREVIEW_LIMIT = 512 * 1024


def preview(path):
    """Bound previews and show only header fields for potential datasets."""
    if path.name.upper().startswith('POTCAR'):
        headers = []
        with path.open('rb') as stream:
            for line in iter(lambda: stream.readline(8192), b''):
                for key, value in re.findall(rb'\b(TITEL|ZVAL|ENMAX)\s*=\s*([^;\r\n]+)', line):
                    if key == b'TITEL' and headers:
                        headers.append('')
                    headers.append((key + b' = ' + value.strip()).decode('utf-8', 'replace'))
                if len(headers) >= 500:
                    headers.append('…')
                    break
        return '\n'.join(headers) or 'No TITEL, ZVAL or ENMAX fields found.'
    with path.open('rb') as stream:
        data = stream.read(PREVIEW_LIMIT + 1)
    if b'\0' in data:
        raise ValueError('Binary file. Text preview unavailable.')
    return data[:PREVIEW_LIMIT].decode('utf-8', 'replace') + (
        '\n… Preview limited to 512 KiB' if len(data) > PREVIEW_LIMIT else '')


def missing_inputs(folder):
    missing = []
    for name in INPUTS:
        path = folder / name
        if not (path.is_file() and path.stat().st_size and os.access(path, os.R_OK)):
            missing.append(name)
    if 'KPOINTS' in missing and not (folder/'KPOINTS').exists() and 'INCAR' not in missing:
        text = re.sub(r'[!#].*', '', preview(folder/'INCAR'))
        if re.search(r'(?:^|;)\s*KSPACING\s*=\s*\S+', text, re.I | re.M):
            missing.remove('KPOINTS')
    return missing


def executable(value, name):
    # Never look for an executable in the selected calculation directory.
    if value:
        try:
            path = Path(value).expanduser()
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        if not path.is_absolute():
            raise ValueError('Choose an absolute path for '+name)
    else:
        search = os.pathsep.join(d for d in os.get_exec_path() if os.path.isabs(d))
        found = shutil.which(name, path=search) if search else None
        if not found:
            raise ValueError(name+' not found. Choose it in Settings → General.')
        path = Path(found)
    if not path.is_absolute() or not path.is_file() or not os.access(path, os.X_OK):
        raise ValueError('Cannot run '+str(path))
    if os.name == 'nt' and path.suffix.lower() != '.exe':
        raise ValueError('Cannot run '+str(path))
    return str(path)


def command(settings, cores):
    if type(cores) is not int or not 1 <= cores <= MAX_CORES:
        raise ValueError('Invalid core count.')
    program = executable(settings.get('vasp_executable'), 'VASP.exe' if os.name == 'nt' else 'vasp_std')
    if cores == 1:
        return [program]
    launcher = executable(settings.get('mpi_executable'), 'mpiexec')
    return [launcher, '-n', str(cores), program]


class RunSession:
    """One active job per application, retained when changing panels."""
    def __init__(self):
        self.folder = self.process = self.log = None

    def running(self):
        return self.process is not None and self.process.poll() is None

    def start(self, folder, settings, cores):
        if self.running():
            raise ValueError('A simulation is already running.')
        missing = missing_inputs(folder)
        if missing:
            raise ValueError('Missing, empty or unreadable: '+', '.join(missing))
        argv = command(settings, cores)
        options = {'creationflags': subprocess.CREATE_NO_WINDOW} if os.name == 'nt' else {}
        with tempfile.NamedTemporaryFile(dir=folder, prefix='q-robot-', suffix='.log', delete=False) as log:
            try:
                process = subprocess.Popen(argv, cwd=folder, stdin=subprocess.DEVNULL,
                                           stdout=log, stderr=subprocess.STDOUT,
                                           env=dict(os.environ, OMP_NUM_THREADS='1'), **options)
            except OSError:
                log.close()
                Path(log.name).unlink(missing_ok=True)
                raise
        self.cores = cores
        self.folder, self.process, self.log = folder, process, Path(log.name)


def mpi_help(platform):
    if platform == 'win32':
        return ('For MS-MPI builds, download and run msmpisetup.exe, then restart Q-Robot.',
                'https://www.microsoft.com/en-us/download/details.aspx?id=105289')
    if platform == 'darwin':
        return ('For Open MPI builds, run brew install open-mpi in Terminal, then restart Q-Robot.',
                'https://formulae.brew.sh/formula/open-mpi')
    return ('For Open MPI builds on Debian/Ubuntu, run sudo apt install openmpi-bin, then restart Q-Robot.',
            'https://www.open-mpi.org/')
