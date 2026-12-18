"""Turn files/folders dropped on the main window into paths getSystem() can open.

Pure Python (no GTK), so URI parsing and folder rules are testable on any OS.
"""
import os
import sys
from urllib.parse import unquote, urlparse
from urllib.request import url2pathname

# Folders holding more calculations than this are not expanded (avoid slow scans).
MAX_SUBFOLDERS = 64
STRUCTURE_SUFFIXES = ('.vasp', '.poscar', '.contcar')


def uri_to_path(uri):
    """Local path for a file:// URI or a plain path; None for other schemes."""
    uri = uri.strip().strip('\x00')
    if not uri or uri.startswith('#'):
        return None
    if '://' not in uri and not uri.lower().startswith('file:'):
        return uri
    parsed = urlparse(uri)
    if parsed.scheme.lower() != 'file':
        return None
    host = parsed.netloc
    if host and host.lower() != 'localhost':
        if sys.platform.startswith('win'):
            return url2pathname('//' + host + parsed.path)
        return None
    return url2pathname(parsed.path) if sys.platform.startswith('win') else unquote(parsed.path)


def uris_to_paths(uris):
    paths = []
    for uri in uris:
        path = uri_to_path(uri)
        if path and path not in paths:
            paths.append(path)
    return paths


def _ase_suffixes():
    from p4vasp.ase_import import FORMATS
    return tuple(FORMATS)


def folder_target(folder):
    """The single path to open for a calculation folder, or None.

    Same as running p4v without arguments in that folder: vasprun.xml, else
    DOSCAR (structure from POSCAR/CONTCAR, DOS from DOSCAR when DOS is opened).
    Folders without either still open their structure: POSCAR folder (with
    INCAR/CONTCAR) > CONTCAR > XDATCAR.
    """
    names = {name.upper(): name for name in os.listdir(folder)}
    for name in ('VASPRUN.XML', 'DOSCAR'):
        if name in names and os.path.isfile(os.path.join(folder, names[name])):
            return os.path.join(folder, names[name])
    if 'POSCAR' in names and os.path.isfile(os.path.join(folder, names['POSCAR'])):
        return folder
    for name in ('CONTCAR', 'XDATCAR'):
        if name in names and os.path.isfile(os.path.join(folder, names[name])):
            return os.path.join(folder, names[name])
    return None


def resolve(path):
    """Paths to open for one dropped item, and a message if nothing applies.

    A file is opened as it is. A calculation folder opens its best file. A
    folder of calculations (e.g. NEB 00..07) opens each direct subfolder that
    is a calculation, then any loose structure files, in name order.
    """
    path = os.path.abspath(path)
    if os.path.isfile(path):
        return [path], None
    if not os.path.isdir(path):
        return [], 'Not found: %s' % path
    try:
        target = folder_target(path)
        if target is not None:
            return [target], None
        entries = sorted(os.listdir(path))
    except OSError as error:
        return [], 'Cannot read %s: %s' % (path, error)
    suffixes = _ase_suffixes() + STRUCTURE_SUFFIXES
    found = []
    folders = [os.path.join(path, name) for name in entries
               if not name.startswith('.') and os.path.isdir(os.path.join(path, name))]
    if len(folders) > MAX_SUBFOLDERS:
        return [], 'Too many subfolders (%d) in %s; drop the calculation folders themselves.' % (len(folders), path)
    for folder in folders:
        try:
            target = folder_target(folder)
        except OSError:
            continue
        if target is not None:
            found.append(target)
    for name in entries:
        full = os.path.join(path, name)
        if os.path.isfile(full) and name.lower().endswith(suffixes):
            found.append(full)
    if not found:
        return [], 'No VASP calculation or structure file found in %s' % path
    return found, None


def same_path(a, b):
    def norm(p):
        return os.path.normcase(os.path.realpath(os.fspath(p).rstrip('/\\') or os.sep))
    try:
        return norm(a) == norm(b)
    except (TypeError, ValueError):
        return False
