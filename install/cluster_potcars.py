"""Import a user-supplied PAW archive once, into a new private folder."""
import os
from pathlib import Path, PurePosixPath
import shutil
import sys
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'viewer/lib'))
os.environ['P4VASP_HOME'] = str(ROOT/'viewer')
from p4vasp import potcar


def install(archive):
    if not archive:
        return
    target = Path.home()/'.q-robot/potcars'
    if os.path.lexists(target):
        print('Keeping existing', target)
        return
    config = potcar.settings()
    if (config['library'] or os.getenv('QROBOT_POTCAR_DIR') or os.getenv('QROB_POTCAR_DIR')
            or potcar.potentials(Path.home()/'.qrob/potcars') or potcar.libraries()):
        print('Keeping configured or existing library.')
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        stage = Path(temp)/'potcars'
        stage.mkdir(mode=0o700)
        with tarfile.open(Path(archive).expanduser(), 'r:*') as source:
            for item in source:
                path = PurePosixPath(item.name)
                if path.name != 'POTCAR':
                    continue
                if not item.isfile() or path.is_absolute() or '..' in path.parts:
                    raise ValueError('Expected ordinary relative POTCAR files.')
                name = path.parent.name
                potcar.check_name(name)
                folder = stage/name
                folder.mkdir()
                with source.extractfile(item) as src, (folder/'POTCAR').open('xb') as out:
                    shutil.copyfileobj(src, out)
                potcar.read_potential(folder/'POTCAR', name)
        if not potcar.potentials(stage):
            raise ValueError('Archive has no NAME/POTCAR files.')
        if os.path.lexists(target):
            raise FileExistsError(target)
        stage.rename(target)
    print('Installed local library in', target)


if __name__ == '__main__':
    try:
        install(sys.argv[1])
    except (OSError, ValueError, tarfile.TarError) as error:
        sys.exit(f'POTCAR installation failed: {error}')
