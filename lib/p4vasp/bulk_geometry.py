"""Shared ASE construction for Bulk workers and standalone replay."""
from io import StringIO
import math

# Fields are explicit: no inferred lattice constants or crystal structures.
CRYSTALS = {
    'sc': ('a',), 'fcc': ('a',), 'bcc': ('a',), 'diamond': ('a',),
    'hcp': ('a', 'c'), 'bct': ('a', 'c'),
    'rocksalt': ('a',), 'zincblende': ('a',), 'cesiumchloride': ('a',),
    'fluorite': ('a',), 'wurtzite': ('a', 'c', 'u'),
    'orthorhombic': ('a', 'b', 'c'),
    'rhombohedral': ('a', 'alpha'),
    # 1.18.0: MX2 oxides that ase.build.bulk has no prototype for (TiO2, SnO2, ...).
    'rutile': ('a', 'c', 'u'), 'anatase': ('a', 'c', 'u'),
}
TYPICAL_U = {'wurtzite': 0.375, 'rutile': 0.305, 'anatase': 0.208}  # GUI defaults; TiO2 for the oxides
MAX_ATOMS = 10000


def parameters(request):
    name = str(request.get('name', '')).strip()
    crystal = request.get('crystal')
    mode = request.get('mode', 'primitive')
    if not name or len(name) > 40:
        raise ValueError('Enter an element or formula, e.g. Cu or NaCl.')
    if crystal not in CRYSTALS or mode not in ('primitive', 'orthorhombic', 'cubic'):
        raise ValueError('Choose a supported crystal and cell type.')
    values = {}
    for key in CRYSTALS[crystal]:
        try: value = float(request.get(key, ''))
        except (ValueError, TypeError): raise ValueError('Enter a numeric '+key+'.')
        if not math.isfinite(value) or value <= 0:
            raise ValueError(key+' must be positive and finite.')
        if key == 'alpha' and value >= 120:
            raise ValueError('Rhombohedral alpha must be between 0 and 120 degrees.')
        if key == 'u' and value >= 1:
            raise ValueError('u must be between 0 and 1.')
        values[key] = value
    repeat = request.get('repeat', (1, 1, 1))
    if not isinstance(repeat, (list, tuple)) or len(repeat) != 3:
        raise ValueError('Enter three positive integer supercell repetitions.')
    counts = []
    for value in repeat:
        if isinstance(value, bool) or str(value).strip() not in tuple(str(i) for i in range(1, 101)):
            raise ValueError('Each repetition must be an integer from 1 to 100.')
        counts.append(int(value))
    if math.prod(counts) > MAX_ATOMS:
        raise ValueError('Supercell exceeds the 10000 atom limit.')
    return name, crystal, mode, values, tuple(counts)


def oxide_sites(crystal, a, c, u, primitive=True):
    """Cell (Å), species index (0 = metal, 1 = anion) and fractional positions of rutile or anatase.

    Rutile: P4_2/mnm, M 2a (0,0,0), X 4f (u,u,0), 6 atoms.  Anatase: I4_1/amd (origin choice 1),
    M 4a (0,0,0), X 8e (0,0,u); the conventional cell has 12 atoms, the primitive body-centred one 6.
    """
    if crystal == 'rutile':
        sites = [(0, (0, 0, 0)), (0, (.5, .5, .5)), (1, (u, u, 0)), (1, (-u, -u, 0)),
                 (1, (.5+u, .5-u, .5)), (1, (.5-u, .5+u, .5))]
        return [[a, 0, 0], [0, a, 0], [0, 0, c]], [(k, tuple(x % 1 for x in f)) for k, f in sites]
    if crystal != 'anatase':
        raise ValueError('Not an oxide prototype: %s' % crystal)
    half = []
    for k, (x, y, z) in [(0, (0, 0, 0)), (0, (0, .5, .25)), (1, (0, 0, u)), (1, (0, 0, -u)),
                         (1, (0, .5, .25+u)), (1, (0, .5, .25-u))]:
        half += [(k, (x, y, z)), (k, (x+.5, y+.5, z+.5))]  # I centring
    if not primitive:
        return [[a, 0, 0], [0, a, 0], [0, 0, c]], [(k, tuple(x % 1 for x in f)) for k, f in half]
    # Body-centred primitive vectors a1=(-a,a,c)/2, a2=(a,-a,c)/2, a3=(a,a,-c)/2; conventional
    # fractions (x,y,z) are (y+z, x+z, x+y) in that basis.  Each atom appears twice: keep one.
    cell = [[-a/2, a/2, c/2], [a/2, -a/2, c/2], [a/2, a/2, -c/2]]
    sites = []
    for k, (x, y, z) in half:
        f = tuple(round((v) % 1, 6) % 1 for v in (y+z, x+z, x+y))
        if (k, f) not in sites:
            sites.append((k, f))
    return cell, sites


def build_bulk(request):
    name, crystal, mode, values, repeat = parameters(request)
    try:
        import ase
        from ase.build import bulk
        from ase.io import write
        from ase.formula import Formula
        from ase.data import atomic_numbers
    except ImportError as error:
        import sys
        raise RuntimeError('ASE is unavailable in %s. Run bash install/install-science.sh in the p4vasp '
                           'checkout.' % sys.executable) from error
    composition = Formula(name).count()
    if not composition or any(symbol not in atomic_numbers or symbol == 'X' for symbol in composition):
        raise ValueError('Use valid element symbols in the chemical formula.')
    if sum(composition.values()) > 3:
        raise ValueError('Enter one prototype formula unit (e.g. Cu, NaCl or CaF2), not a supercell formula.')
    try:
        if crystal in ('rutile', 'anatase'):
            symbols = sorted(composition, key=lambda symbol: composition[symbol])
            if len(composition) != 2 or sorted(composition.values()) != [1, 2]:
                raise ValueError('%s needs an MX2 formula such as TiO2 or SnO2.' % crystal.capitalize())
            if mode == 'cubic':
                raise ValueError('%s is tetragonal: choose primitive or orthorhombic (conventional) cell.'
                                 % crystal.capitalize())
            from ase import Atoms
            cell, sites = oxide_sites(crystal, values['a'], values['c'], values['u'], primitive=mode == 'primitive')
            atoms = Atoms([symbols[k] for k, _ in sites], scaled_positions=[f for _, f in sites],
                          cell=cell, pbc=True)
        else:
            atoms = bulk(name, crystalstructure=crystal, orthorhombic=mode == 'orthorhombic',
                         cubic=mode == 'cubic', **values)
    except KeyError as error:
        raise ValueError('ASE has no basis for this formula and crystal. Choose another supported prototype.') from error
    if len(atoms)*math.prod(repeat) > MAX_ATOMS:
        raise ValueError('Supercell exceeds the 10000 atom limit.')
    atoms = atoms.repeat(repeat)
    if atoms.cell.rank != 3 or not math.isfinite(atoms.get_volume()) or atoms.get_volume() <= 1e-10:
        raise ValueError('The requested cell is degenerate.')
    stream = StringIO()
    write(stream, atoms, format='vasp', direct=True, sort=True, vasp5=True)
    return {'poscar': stream.getvalue(), 'atoms': len(atoms), 'formula': atoms.get_chemical_formula(),
            'cell': atoms.cell.array.tolist(), 'volume': atoms.get_volume(), 'ase_version': ase.__version__,
            'request': request}


def write_bulk_poscar(path, poscar):
    """Create the requested POSCAR exclusively and clean up on write failure."""
    stream = path.open('x', encoding='utf-8', newline='\n')
    try:
        with stream:
            stream.write(poscar)
    except BaseException:
        path.unlink(missing_ok=True)
        raise
