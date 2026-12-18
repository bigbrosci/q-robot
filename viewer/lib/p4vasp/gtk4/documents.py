"""Opening calculation files for V2 (no GTK): structure, display data and recent files.

The same readers as 1.x (`p4vasp.SystemPM.getSystem`); like the 1.x startup
preview, the initial structure of each file is shown.
"""
import json
from p4vasp.i18n import tr
import os
from pathlib import Path

from p4vasp.dropped_paths import resolve, same_path  # noqa: F401  (used by the window)

RECENT_LIMIT = 8
XDATCAR_PREFIXES = ('XDATCAR_', 'XDATCAR-', 'XDATCAR.')  # trajectories saved by 导出轨迹


class OpenError(Exception):
    """A file that cannot be shown as a structure."""


def load(path):
    """Read path; returns dict(path, title, system, structure, data). Runs in a worker thread."""
    from p4vasp.SystemPM import ASESystemPM, getSystem
    from p4vasp.mode_render import structure_data

    path = os.path.abspath(os.fspath(path))
    system = getSystem(path)
    if os.path.basename(path).upper().startswith(XDATCAR_PREFIXES):
        from p4vasp.SystemPM import XdatcarSystemPM
        system = XdatcarSystemPM(path)  # XDATCAR_p4vasp etc. (1.x knows only the exact name)
    structure = system.INITIAL_STRUCTURE
    if structure is None or not len(structure):
        raise OpenError(tr('Not a readable structure file: %s') % path)
    data = structure_data(structure)
    return dict(path=path, title=title_for(path), system=system, structure=structure,
                boxed=isinstance(system, ASESystemPM) and system.ASE_IMPORT_INFO['boxed'],
                data=data, frames=frames(system), cache={('initial', 0): data})


def new_document(structure, title, folder=None):
    """A structure built in V2 (建模) that has no file yet: unsaved (●) until 另存为.

    path is None; folder is where 另存为 starts. Only the initial frame exists.
    """
    from p4vasp.mode_render import structure_data
    data = structure_data(structure)
    return dict(path=None, title=title, folder=folder, system=None, structure=structure, data=data,
                frames=[('initial', tr('Initial structure'), 1)], cache={('initial', 0): data}, modified=True)


class MemorySystem:
    """Structures built in V2 that play like a trajectory (NEB images): no file behind them."""

    def __init__(self, structures):
        self.STRUCTURE_SEQUENCE_L = list(structures)
        self.INITIAL_STRUCTURE = self.STRUCTURE_SEQUENCE_L[0]
        self.FINAL_STRUCTURE = self.STRUCTURE_SEQUENCE_L[-1]


def new_trajectory(structures, title, label, folder=None, end_labels=(tr('Initial structure'), tr('Last structure'))):
    """Unsaved document whose frames are initial, final and the whole sequence (label, n frames)."""
    system = MemorySystem(structures)
    document = new_document(system.INITIAL_STRUCTURE, title, folder)
    document['system'] = system
    document['frames'] = [('initial', end_labels[0], 1), ('final', end_labels[1], 1),
                          ('sequence', label, len(system.STRUCTURE_SEQUENCE_L))]
    return document


def frames(system):
    """Structures the file offers, as (key, label, count): initial, final, trajectory.

    Same choices as the 1.x Control panel (initial / final positions, XDATCAR or
    relaxation sequence). A POSCAR folder has a final structure only when CONTCAR exists.
    """
    from p4vasp.SystemPM import OldSystemPM, PoscarSystemPM, XdatcarSystemPM, XMLSystemPM
    found = [('initial', tr('Initial structure'), 1)]
    final = False
    if isinstance(system, (PoscarSystemPM, OldSystemPM)):
        final = os.path.isfile(os.path.join(system.PATH, 'CONTCAR'))
    elif isinstance(system, (XdatcarSystemPM, XMLSystemPM)):
        try:
            final = system.FINAL_STRUCTURE is not None
        except Exception:
            final = False
    if final:
        found.append(('final', tr('Last structure'), 1))
    if isinstance(system, (XdatcarSystemPM, XMLSystemPM)):
        try:
            sequence = system.STRUCTURE_SEQUENCE_L
            count = len(sequence) if sequence is not None else 0
        except Exception:
            count = 0
        if count > 1:
            label = tr('XDATCAR trajectory') if isinstance(system, XdatcarSystemPM) else tr('Ionic steps')
            found.append(('sequence', label, count))
    return found


def frame_data(document, key, step=0):
    """Display data of one frame (cached per document)."""
    from p4vasp.mode_render import structure_data
    cache = document.setdefault('cache', {})
    index = (key, step if key == 'sequence' else 0)
    if index not in cache:
        system = document['system']
        structure = {'initial': lambda: system.INITIAL_STRUCTURE, 'final': lambda: system.FINAL_STRUCTURE,
                     'sequence': lambda: system.STRUCTURE_SEQUENCE_L[step]}[key]()
        if len(cache) > 400:
            cache.clear()
        cache[index] = structure_data(structure)
    return cache[index]


def title_for(path):
    """Tab title: folder/file, as in the mockup (Cu111_CO/POSCAR); a calculation folder is 'name/'."""
    path = Path(path)
    if path.is_dir():
        return path.name+'/'
    return '%s/%s' % (path.parent.name, path.name) if path.parent.name else path.name


def summary(structure, data):
    """Rows (label, value) for the structure information panel."""
    symbols = data['symbols']
    counts = {}
    for symbol in symbols:
        counts[symbol] = counts.get(symbol, 0)+1
    cell = data['cell']
    lengths = [sum(x*x for x in vector)**.5 for vector in cell]
    a, b, c = cell
    volume = abs(a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]))
    rows = [(tr('Number of atoms'), str(len(symbols))),
            (tr('Elements'), ' '.join('%s%d' % item for item in counts.items())),
            (tr('Lattice a, b, c (Å)'), ', '.join('%.3f' % x for x in lengths)),
            (tr('Volume (Å³)'), '%.2f' % volume)]
    if data.get('constrained'):
        rows.append((tr('Fixed atoms'), str(len(data['constrained']))))
    return rows


def recent_file():
    return Path.home()/'.p4vasp'/'v2_recent.json'


def recent():
    """Recently opened paths, newest first, that still exist."""
    try:
        paths = json.loads(recent_file().read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return []
    return [p for p in paths if isinstance(p, str) and os.path.exists(p)][:RECENT_LIMIT]


def remember(path):
    paths = [os.path.abspath(path)]+[p for p in recent() if not same_path(p, path)]
    target = recent_file()
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(paths[:RECENT_LIMIT], ensure_ascii=False, indent=1), encoding='utf-8')
    except OSError:
        pass  # the list is a convenience; opening the file already succeeded
    return paths[:RECENT_LIMIT]
