"""NEB image interpolation (linear or IDPP) in a short-lived ASE worker, never in GTK.

The end states are kept byte for byte as 00/POSCAR and NN/POSCAR. Intermediate
images take species order, cell and selective-dynamics flags from the initial
state. Atoms that cross a periodic boundary follow the minimum image.
"""
from io import StringIO
import json
from pathlib import Path
import sys
if __name__ == '__main__': sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from p4vasp.ase_bulk import BulkTask, MAX_ATOMS, worker_command as bulk_command

MAX_IMAGES = 16
CELL_TOLERANCE = 1e-3  # Å, per cell-vector component
# Visual sanity check for generated images only (p4vasp choice): a pair is
# flagged when shorter than this fraction of the sum of covalent radii.
SHORT_WITH_H = .85
SHORT_OTHER = .75
METHODS = ('idpp', 'linear')
# ASE idpp_interpolate defaults: MDMin to 0.1 eV/Å on the IDPP surface, at most 100 steps.
IDPP_FMAX = .1
IDPP_STEPS = 100


def parameters(request):
    """Validate GUI/CLI values without ASE; raises ValueError with a readable message."""
    try: images = int(str(request.get('images', '')).strip())
    except ValueError: raise ValueError('Images must be a whole number.') from None
    if not 1 <= images <= MAX_IMAGES:
        raise ValueError('Images must be between 1 and %d.' % MAX_IMAGES)
    method = request.get('method', 'idpp')
    if method not in METHODS: raise ValueError('Method must be idpp or linear.')
    for key in ('initial', 'final'):
        if not str(request.get(key) or '').strip():
            raise ValueError('Choose the %s state (POSCAR or CONTCAR).' % key)
    return dict(initial=request['initial'], final=request['final'], images=images, method=method)


def _read(text, label):
    from ase.io import read
    try: return read(StringIO(text), format='vasp')
    except Exception as error: raise ValueError('Cannot read the %s state as POSCAR: %s' % (label, error)) from None


def short_contacts(atoms):
    """Pairs closer than the flag fraction of their covalent-radius sum (minimum image)."""
    import numpy as np
    from ase.data import covalent_radii
    numbers = atoms.get_atomic_numbers()
    if len(atoms) < 2: return []
    distances = atoms.get_all_distances(mic=True)
    found = []
    for i in range(len(atoms)):
        for j in range(i+1, len(atoms)):
            limit = (SHORT_WITH_H if 1 in (numbers[i], numbers[j]) else SHORT_OTHER) * (
                covalent_radii[numbers[i]] + covalent_radii[numbers[j]])
            if distances[i, j] < limit:
                found.append(dict(atoms=[i, j], symbols=[atoms[i].symbol, atoms[j].symbol],
                                  distance=float(distances[i, j]), limit=float(limit)))
    found.sort(key=lambda item: item['distance'] / item['limit'])
    return found


def build_neb(request):
    import numpy as np
    import ase
    from ase.io import write
    from ase.mep import NEB
    request = parameters(request)
    initial, final = _read(request['initial'], 'initial'), _read(request['final'], 'final')
    if len(initial) != len(final):
        raise ValueError('End states have %d and %d atoms; they must match.' % (len(initial), len(final)))
    if len(initial) > MAX_ATOMS: raise ValueError('At most %d atoms are supported.' % MAX_ATOMS)
    if initial.get_chemical_symbols() != final.get_chemical_symbols():
        first = next(i for i, (a, b) in enumerate(zip(initial.get_chemical_symbols(),
                                                      final.get_chemical_symbols())) if a != b)
        raise ValueError('Atom %d is %s in the initial state but %s in the final state; '
                         'atom order must match.' % (first, initial[first].symbol, final[first].symbol))
    difference = float(np.abs(initial.cell.array - final.cell.array).max())
    if difference > CELL_TOLERANCE:
        raise ValueError('End-state cells differ by up to %.4g Å; NEB needs the same cell.' % difference)
    # Fixed (F) coordinates should agree between the end states; report any that do not.
    fixed = _fixed_axes(initial)
    moved_frozen = [i for i in range(len(initial)) if any(
        fixed[i][axis] and abs(_mic_delta(initial, final, i)[axis]) > 1e-4 for axis in range(3))]
    images = [initial] + [initial.copy() for _ in range(request['images'])] + [final]
    neb = NEB(images, method='improvedtangent')  # interpolation only; no forces
    neb.interpolate(mic=True, apply_constraint=False)
    if request['method'] == 'idpp':
        idpp = run_idpp(neb)
    else:
        idpp = None
    count = len(images)
    width = max(2, len(str(count-1)))
    outputs, contacts = [], []
    for index, image in enumerate(images):
        if 0 < index < count-1:
            stream = StringIO()
            write(stream, image, format='vasp', direct=True, sort=False)
            lines = stream.getvalue().split('\n')
            lines[0] = 'NEB image %0*d of %s (%s)' % (width, index, folder_name(count-1, width), request['method'])
            outputs.append('\n'.join(lines))
        contacts.append(short_contacts(image))
    displacement = np.linalg.norm(initial.cell.cartesian_positions(
        np.array([_mic_delta(initial, final, i) for i in range(len(initial))])), axis=1)
    return dict(images=outputs, folders=['%0*d' % (width, i) for i in range(count)],
                method=request['method'], idpp=idpp, atoms=len(initial), formula=initial.get_chemical_formula(),
                contacts=contacts, moved_fixed=moved_frozen, ase_version=ase.__version__,
                max_displacement=float(displacement.max()) if len(displacement) else 0.,
                moving_atoms=int((displacement > .05).sum()))


def run_idpp(neb):
    """IDPP as in ASE's idpp_interpolate, also reporting convergence and steps."""
    import numpy as np
    from ase.mep.neb import IDPP
    from ase.optimize import MDMin
    first = neb.images[0].get_all_distances(mic=True)
    last = neb.images[-1].get_all_distances(mic=True)
    step = (last - first) / (neb.nimages - 1)
    for index, image in enumerate(neb.images):
        image.calc = IDPP(first + index * step, mic=True)
    with MDMin(neb, logfile=None, trajectory=None) as optimizer:
        converged = bool(optimizer.run(fmax=IDPP_FMAX, steps=IDPP_STEPS))
        steps = int(optimizer.get_number_of_steps())
    forces = neb.get_forces()
    residual = float(np.sqrt((forces**2).sum(axis=1).max())) if len(forces) else 0.
    for image in neb.images: image.calc = None
    return dict(converged=converged, steps=steps, max_steps=IDPP_STEPS, fmax=IDPP_FMAX, residual=residual)


def folder_name(index, width):
    return '%0*d' % (width, index)


def _mic_delta(initial, final, index):
    import numpy as np
    delta = final.get_scaled_positions(wrap=False)[index] - initial.get_scaled_positions(wrap=False)[index]
    return delta - np.round(delta) * np.array(initial.pbc, dtype=float)


def _fixed_axes(atoms):
    """Per atom, which scaled axes are fixed (selective dynamics F)."""
    import numpy as np
    axes = np.zeros((len(atoms), 3), dtype=bool)
    for constraint in atoms.constraints:
        indices = np.atleast_1d(getattr(constraint, 'index', []))
        if indices.dtype == bool: indices = np.flatnonzero(indices)
        mask = getattr(constraint, 'mask', None)
        mask = np.ones(3, dtype=bool) if mask is None else np.asarray(mask, dtype=bool).reshape(-1, 3)
        for row, index in enumerate(indices):
            axes[int(index)] |= mask[row if len(mask) > 1 else 0]
    return axes.tolist()


# VTST climbing-image NEB with the FIRE optimizer (IOPT = 3); needs VASP built with VTST.
FALLBACK_NEB_TAGS = {'ICHAIN': '0', 'LCLIMB': '.TRUE.', 'SPRING': '-5', 'IBRION': '3', 'POTIM': '0',
                     'IOPT': '3', 'EDIFFG': '-0.01', 'NSW': '200'}
NEB_GROUP = ('ICHAIN', 'LCLIMB', 'SPRING', 'IMAGES')


def neb_tags(images, config=None):
    """IMAGES plus the NEB task of the user's INCAR presets (Settings › resources)."""
    try:
        if config is None:
            from p4vasp.incar_generator import load_presets
            config = load_presets()
        tags = dict(config['categories']['Tasks']['NEB']['params'])
    except Exception:
        tags = dict(FALLBACK_NEB_TAGS)
    tags = {key.strip().upper(): str(value).strip() for key, value in tags.items()}
    tags['IMAGES'] = str(int(images))
    return tags


def merge_incar(base, tags, source):
    """Keep the end-state INCAR, dropping only the tags that NEB sets, then append them."""
    import re
    lines = []
    for line in base.splitlines():
        match = re.search(r'[#!]', line)
        body, comment = (line[:match.start()], line[match.start():]) if match else (line, '')
        parts = body.split(';')
        kept = [part for part in parts
                if '=' not in part or part.partition('=')[0].strip().upper() not in tags]
        if len(kept) == len(parts):
            lines.append(line.rstrip()); continue  # untouched: keep verbatim
        text = '; '.join(part.strip() for part in kept if part.strip())
        if text or comment.strip():
            lines.append((text + (' ' if text and comment else '') + comment).rstrip())
    while lines and not lines[-1].strip(): lines.pop()
    lines += ['', '# NEB and optimizer tags from the p4vasp INCAR presets; other settings from %s' % source]
    if any(key in tags for key in ('ICHAIN', 'LCLIMB', 'IOPT')):
        lines.append('# ICHAIN, LCLIMB and IOPT need VASP built with the VTST tools.')
    neb = [key for key in NEB_GROUP if key in tags]
    optimizer = [key for key in tags if key not in NEB_GROUP]
    for title, keys in (('NEB parameters', neb), ('Optimizer parameters', optimizer)):
        if keys:
            lines += ['', '# ' + title] + ['%s = %s' % (key, tags[key]) for key in keys]
    return '\n'.join(lines) + '\n'


def neb_incar(images, base=None, source=None, formula='', config=None):
    """(INCAR text, description). base: the end-state calculation's INCAR, if any."""
    tags = neb_tags(images, config)
    if base and base.strip():
        return merge_incar(base, tags, source or 'the end-state INCAR'), 'end-state INCAR %s + NEB tags' % (source or '')
    from p4vasp.incar_generator import generate_incar, load_presets
    config = config or load_presets()
    standard = generate_incar(config, [], list(config['standard']), '', system_name=(formula + ' NEB').strip())
    return (merge_incar(standard, tags, 'the standard presets'),
            'p4vasp INCAR presets (standard + NEB task); no INCAR beside the end states')


def folder_contents(result, initial_text, final_text, incar=None, potcar=None):
    """{'INCAR': text, 'POTCAR': bytes, '00/POSCAR': text, ...}: end states verbatim."""
    folders = result['folders']
    texts = [initial_text] + list(result['images']) + [final_text]
    if len(texts) != len(folders): raise ValueError('NEB result is incomplete.')
    contents = {'INCAR': incar} if incar is not None else {}
    if potcar is not None: contents['POTCAR'] = potcar
    contents.update({folder+'/POSCAR': text for folder, text in zip(folders, texts)})
    return contents


def write_folders(contents, parent, name):
    """Create a new folder holding NN/POSCAR; never overwrite, remove partial output."""
    from p4vasp.single_atom_inputs import destination
    target = destination(parent, name)
    target.mkdir()
    created = []
    try:
        for relative, text in contents.items():
            path = target/relative
            if not path.parent.exists():
                path.parent.mkdir(); created.append(path.parent)
            # Bytes (POTCAR) are written exactly; text with Unix newlines.
            mode = dict(mode='xb') if isinstance(text, bytes) else dict(mode='x', encoding='utf-8', newline='\n')
            with path.open(**mode) as stream:
                created.append(path)
                stream.write(text)
    except Exception:
        for path in reversed(created):
            try: path.unlink() if path.is_file() else path.rmdir()
            except OSError: pass
        try: target.rmdir()
        except OSError: pass
        raise
    return target


def worker_command():
    command = bulk_command()
    if len(command) == 2 and command[1] == '--bulk': return [command[0], '--neb']
    return [command[0], str(Path(__file__).resolve()), '--worker']


class NebTask(BulkTask):
    def __init__(self, request, callback, timeout=120, command_factory=None):
        super().__init__(request, callback, timeout, command_factory or worker_command, 'NEB interpolation')


if __name__ == '__main__':
    try: print(json.dumps({'ok': True, 'result': build_neb(json.load(sys.stdin))}))
    except Exception as error:
        print(json.dumps({'ok': False, 'error': str(error)})); sys.exit(1)
