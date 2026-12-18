"""Structure edits behind the V2 编辑 page (no GTK).

The edits are the 1.x Build, Lattice, Multiply cell and Save/Export operations,
kept as plain functions so they can be tested without a display:

* atom table: rows, coordinates, element of a species, selective flags;
* adding atoms by element (an existing species or a new one) and removing atoms;
* lattice parameters a, b, c, α, β, γ ↔ basis, with crystal-system constraints;
* multiplying the cell (N1×N2×N3, or an integer 3×3 matrix);
* writing POSCAR and an XDATCAR trajectory.
"""
import math

from p4vasp.matrix import Vector
from p4vasp.Structure import Structure
from p4vasp.i18n import tr

LATTICE_FIELDS = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')
# (key, label, free fields); the other fields follow from the free ones.
CRYSTAL_SYSTEMS = (
    ('triclinic', tr('Triclinic'), LATTICE_FIELDS),
    ('monoclinic', tr('Monoclinic (α = γ = 90°)'), ('a', 'b', 'c', 'beta')),
    ('orthorhombic', tr('Ortho'), ('a', 'b', 'c')),
    ('tetragonal', tr('Tetragonal (a = b)'), ('a', 'c')),
    ('rhombohedral', tr('Trigonal R (a = b = c, α = β = γ)'), ('a', 'alpha')),
    ('hexagonal', tr('Hexagonal (a = b, γ = 120°)'), ('a', 'c')),
    ('cubic', tr('Cubic'), ('a',)),
)


def _number(value, what):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(tr('%s must be a finite number') % what)
    return value


# ---- atom table ----------------------------------------------------------------------------
def atom_rows(structure):
    """(index, element, (x, y, z), flags or None) per atom, coordinates as stored."""
    rows = []
    for i in range(len(structure)):
        record = structure.info.getRecordForAtom(i)
        element = (record.element or '').strip() if record is not None else ''
        flags = tuple(bool(f) for f in structure.selective[i]) if structure.isSelective() else None
        rows.append((i, element, tuple(float(x) for x in structure[i]), flags))
    return rows


def set_coordinate(structure, index, axis, value):
    structure[index][axis] = _number(value, tr('Coordinates'))


def set_element(structure, index, element):
    """Rename the species of atom index (all atoms of that species, as in 1.x Build)."""
    element = element.strip()
    if not element.isalpha() or len(element) > 2:
        raise ValueError(tr('An element symbol is one or two letters, such as Cu or O'))
    structure.info.getRecordForAtom(index).element = element[0].upper()+element[1:].lower()


def set_flags(structure, indices, flags):
    """Selective-dynamics flags (T/F per axis) for the given atoms; turns selective on."""
    structure.setSelective(1)
    for i in indices:
        structure.selective[i] = [int(bool(f)) for f in flags]


def set_flag(structure, index, axis, value):
    structure.setSelective(1)
    flags = [int(bool(f)) for f in structure.selective[index]]
    flags[axis] = int(bool(value))
    structure.selective[index] = flags


def set_coordinates_mode(structure, cartesian):
    if cartesian:
        structure.setCartesian()
    else:
        structure.setDirect()


def add_atom(structure, element, position=(0., 0., 0.)):
    """Append an atom of element (an existing species, else a new one); returns its index."""
    element = element.strip()
    if not element.isalpha() or len(element) > 2:
        raise ValueError(tr('An element symbol is one or two letters, such as Cu or O'))
    element = element[0].upper()+element[1:].lower()
    for species, record in enumerate(structure.info):
        if (record.element or '').strip().lower() == element.lower():
            return structure.appendAtom(species, position)
    index = structure.appendAtomOfNewSpecie(position)
    structure.info[len(structure.info)-1].element = element
    return index


# ---- lattice --------------------------------------------------------------------------------
def _angle(u, v):
    cosine = sum(a*b for a, b in zip(u, v))/(math.sqrt(sum(a*a for a in u))*math.sqrt(sum(b*b for b in v)))
    return math.degrees(math.acos(max(-1., min(1., cosine))))


def lattice_parameters(basis, scaling=1.):
    """a, b, c (Å) and α, β, γ (degrees) of three basis vectors."""
    b1, b2, b3 = ([scaling*float(x) for x in vector] for vector in basis)
    lengths = [math.sqrt(sum(x*x for x in v)) for v in (b1, b2, b3)]
    return dict(a=lengths[0], b=lengths[1], c=lengths[2],
                alpha=_angle(b2, b3), beta=_angle(b3, b1), gamma=_angle(b1, b2))


def lattice_basis(a, b, c, alpha, beta, gamma):
    """Basis of a, b, c, α, β, γ in the 1.x Lattice orientation (b1 along x, b2 in the xy plane)."""
    values = [_number(v, name) for v, name in zip((a, b, c, alpha, beta, gamma), LATTICE_FIELDS)]
    a, b, c = values[:3]
    if min(a, b, c) <= 0:
        raise ValueError(tr('Lattice lengths must be greater than 0'))
    alpha, beta, gamma = (math.radians(v) for v in values[3:])
    if math.sin(gamma) < 1e-8:
        raise ValueError(tr('γ cannot be 0° or 180°'))
    x = math.cos(beta)
    y = (math.cos(alpha)-math.cos(beta)*math.cos(gamma))/math.sin(gamma)
    z2 = 1.-x*x-y*y
    if z2 <= 1e-10:
        raise ValueError(tr('These angles do not form a cell'))
    basis = ((a, 0., 0.), (b*math.cos(gamma), b*math.sin(gamma), 0.), (c*x, c*y, c*math.sqrt(z2)))
    return tuple(tuple(0. if abs(v) < 1e-12 else v for v in vector) for vector in basis)


def constrain(system, values):
    """Apply the crystal-system relations to a dict of lattice parameters."""
    values = dict(values)
    if system == 'monoclinic':
        values.update(alpha=90., gamma=90.)
    elif system == 'orthorhombic':
        values.update(alpha=90., beta=90., gamma=90.)
    elif system == 'tetragonal':
        values.update(b=values['a'], alpha=90., beta=90., gamma=90.)
    elif system == 'rhombohedral':
        values.update(b=values['a'], c=values['a'], beta=values['alpha'], gamma=values['alpha'])
    elif system == 'hexagonal':
        values.update(b=values['a'], alpha=90., beta=90., gamma=120.)
    elif system == 'cubic':
        values.update(b=values['a'], c=values['a'], alpha=90., beta=90., gamma=90.)
    return values


def guess_system(values, tolerance=1e-4):
    """The most symmetric crystal system the parameters already satisfy."""
    for key, _, _ in reversed(CRYSTAL_SYSTEMS):
        constrained = constrain(key, values)
        if all(abs(constrained[k]-values[k]) <= tolerance*max(1., abs(values[k])) for k in LATTICE_FIELDS):
            return key
    return 'triclinic'


def set_basis(structure, basis):
    """Replace the lattice vectors (Å) as 1.x Lattice › Apply; the scaling becomes 1.

    Direct coordinates follow the new cell; Cartesian coordinates stay where they are.
    """
    structure.correctScaling()
    for i, vector in enumerate(basis):
        structure.basis[i] = Vector(*[_number(x, tr('lattice vector')) for x in vector])


# ---- multiply cell --------------------------------------------------------------------------
def multiply(structure, n1, n2, n3):
    """Replicate the cell n1×n2×n3 in place (1.x Multiply cell, simple mode)."""
    counts = [int(n) for n in (n1, n2, n3)]
    if min(counts) < 1:
        raise ValueError(tr('Multiples must be positive integers'))
    direct = structure.isDirect()
    structure.setCartesian()
    structure.replicateCell(*counts)
    if direct:
        structure.setDirect()


def multiply_matrix(structure, matrix):
    """New lattice a_i' = Σ_j n_ij a_j (integers), in place; atoms outside and duplicates are removed."""
    numbers = [int(n) for row in matrix for n in row]
    if len(numbers) != 9:
        raise ValueError(tr('Needs 3×3 integers'))
    result = structure.createMultiplied(*numbers)
    if result is None or not len(result):
        raise ValueError(tr('The new cell has volume 0'))
    result.toUnitCell()
    structure.setStructure(result)


# ---- writing ----------------------------------------------------------------------------------
def poscar_text(structure):
    return structure.toString()


def parse_poscar(text):
    parsed = Structure()
    parsed.parse(text)
    if not len(parsed):
        raise ValueError(tr('The text has no atomic coordinates'))
    return parsed


def save_poscar(structure, path):
    """Write POSCAR (VASP 5, with the element line)."""
    with open(path, 'w') as handle:
        structure.write(handle, newformat=1)


def write_xdatcar(structures, path, comment=None):
    """Write a trajectory as XDATCAR (VASP 5): one header, then 'Direct configuration= N' blocks.

    When the cell changes between frames the header is repeated, as VASP does for
    variable-cell runs. Readable by p4vasp, ASE, OVITO and VESTA.
    """
    structures = list(structures)
    if not structures:
        raise ValueError(tr('No frames to export'))

    def header(handle, structure):
        copy = Structure(structure)
        copy.correctScaling()
        handle.write((comment or copy.comment or 'p4vasp').strip().splitlines()[0]+'\n')
        handle.write('%19.14f\n' % 1.)
        for vector in copy.basis:
            handle.write(' %12.6f%12.6f%12.6f\n' % tuple(vector))
        handle.write(' '+' '.join('%4s' % (r.element or 'X').strip() for r in copy.info)+'\n')
        handle.write(' '+' '.join('%4d' % r.atomspertype for r in copy.info)+'\n')
        return [tuple(round(float(x), 8) for x in v) for v in copy.basis]

    with open(path, 'w') as handle:
        cell = None
        for number, structure in enumerate(structures, 1):
            copy = Structure(structure)
            copy.correctScaling()
            copy.setDirect()
            this_cell = [tuple(round(float(x), 8) for x in v) for v in copy.basis]
            if cell is None or this_cell != cell:
                cell = header(handle, structure)
            handle.write('Direct configuration=%6d\n' % number)
            for position in copy:
                handle.write('  %11.8f %11.8f %11.8f\n' % tuple(float(x) for x in position))
    return len(structures)
