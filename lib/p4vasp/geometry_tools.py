"""Measure, rotate and move atoms for the V2 测量 / 旋转 / 移动 pages (no GTK).

Points are Cartesian ångström, as drawn by the structure view: the position of
an atom plus the offset of the periodic copy the user picked. Edits apply the
change to the picked copy and keep the stored coordinate mode (Direct or
Cartesian) and scaling, like the arrow-key edits in `p4vasp.atom_movement`.

Conventions (2026-12-13, V2):
* dihedral angles are the usual signed IUPAC angle, -180°..180° (trans = 180°);
  1.x Measure printed 180° minus the unsigned angle;
* rotations follow the right-hand rule: thumb along the axis, a positive angle
  turns counter-clockwise; 1.x Rotate atoms turned the other way.
"""
import math

from p4vasp.atom_movement import _physical_basis, _stored_delta

REFERENCE_KINDS = (('first', '第一个'), ('last', '最后一个'), ('average', '平均'), ('mass', '质心'))


def _sub(a, b):
    return [x-y for x, y in zip(a, b)]


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def _cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]


def _norm(a):
    return math.sqrt(_dot(a, a))


def image_points(positions, images):
    """Cartesian points of (atom, offset) pairs."""
    return [[p+o for p, o in zip(positions[i], offset)] for i, offset in images]


# ---- measuring ------------------------------------------------------------------------------
def distance(a, b):
    return _norm(_sub(a, b))


def angle(a, b, c):
    """Angle a-b-c at b in degrees; None when two points coincide."""
    u, v = _sub(a, b), _sub(c, b)
    lengths = _norm(u)*_norm(v)
    if lengths < 1e-12:
        return None
    return math.degrees(math.acos(max(-1., min(1., _dot(u, v)/lengths))))


def dihedral(a, b, c, d):
    """Signed dihedral a-b-c-d in degrees (IUPAC); None when undefined."""
    b0, b1, b2 = _sub(a, b), _sub(c, b), _sub(d, c)
    n1, n2 = _cross(b0, b1), _cross(b1, b2)  # normals of the planes abc and bcd
    if _norm(n1) < 1e-12 or _norm(n2) < 1e-12 or _norm(b1) < 1e-12:
        return None
    # angle between the projections of b->a and c->d onto the plane normal to b->c
    unit = [x/_norm(b1) for x in b1]
    v = _sub(b0, [_dot(b0, unit)*x for x in unit])
    w = _sub(b2, [_dot(b2, unit)*x for x in unit])
    return math.degrees(math.atan2(_dot(_cross(v, w), unit), _dot(v, w)))


def zmatrix(points):
    """1.x Measure Z-matrix: per point the distance to the previous one, the angle with the
    previous two (at the previous point) and the dihedral with the previous three."""
    rows = []
    for k, p in enumerate(points):
        rows.append((distance(points[k-1], p) if k >= 1 else None,
                     angle(points[k-2], points[k-1], p) if k >= 2 else None,
                     dihedral(points[k-3], points[k-2], points[k-1], p) if k >= 3 else None))
    return rows


def distance_table(points):
    return [[distance(p, q) for q in points] for p in points]


def summary(symbols, images, points):
    """One line for the last measurement: distance (2 atoms), angle (3) or dihedral (4+)."""
    names = ['%s%d' % (symbols[i], i) for i, _ in images]
    if len(points) == 2:
        return '距离 %s–%s = %.4f Å' % (names[0], names[1], distance(*points))
    if len(points) == 3:
        value = angle(*points)
        return '角 %s–%s–%s = %s' % (*names, '无定义' if value is None else '%.2f°' % value)
    if len(points) >= 4:
        value = dihedral(*points[-4:])
        return '二面角 %s = %s' % ('–'.join(names[-4:]), '无定义' if value is None else '%.2f°' % value)
    return ''


def table_text(symbols, images, points, kind):
    """Tab-separated text of the Z-matrix or distance table (for the clipboard)."""
    labels = ['%d %s' % (i, symbols[i]) for i, _ in images]
    if kind == 'distances':
        lines = ['\t'.join(['原子']+labels)]
        for label, row in zip(labels, distance_table(points)):
            lines.append('\t'.join([label]+['%.6f' % x for x in row]))
    else:
        lines = ['原子\t距离 (Å)\t角 (°)\t二面角 (°)']
        for label, row in zip(labels, zmatrix(points)):
            lines.append('\t'.join([label]+['' if x is None else '%.6f' % x for x in row]))
    return '\n'.join(lines)+'\n'


# ---- reference points -------------------------------------------------------------------------
def reference_point(points, masses, kind):
    """First, last, average or mass-weighted centre of points (Å)."""
    if not points:
        raise ValueError('没有原子')
    if kind == 'first':
        return list(points[0])
    if kind == 'last':
        return list(points[-1])
    if kind == 'mass':
        if any(m is None or not m > 0 for m in masses):
            raise ValueError('有原子缺少质量，无法求质心')
        total = sum(masses)
        return [sum(m*p[j] for m, p in zip(masses, points))/total for j in range(3)]
    return [sum(p[j] for p in points)/len(points) for j in range(3)]


def lattice_axis(structure, axis):
    """Lattice vector a, b or c in Å (scaling applied)."""
    return [float(x) for x in _physical_basis(structure)['abc'.index(axis)]]


# ---- editing ------------------------------------------------------------------------------------
def _check_vector(vector, what):
    vector = [float(x) for x in vector]
    if len(vector) != 3 or not all(math.isfinite(x) for x in vector):
        raise ValueError('%s无效' % what)
    return vector


def _check_atoms(structure, atoms):
    atoms = sorted(set(int(i) for i in atoms))
    if not atoms:
        raise ValueError('没有要处理的原子')
    if any(i < 0 or i >= len(structure) for i in atoms):
        raise ValueError('原子序号超出结构（结构已变，请重新取组）')
    return atoms


def move_atoms(structure, atoms, vector):
    """Translate atoms by a Cartesian vector (Å) (1.x Move atoms › Move)."""
    atoms = _check_atoms(structure, atoms)
    delta = _stored_delta(structure, _physical_basis(structure), _vector(_check_vector(vector, '位移')))
    for i in atoms:
        structure[i] = structure[i]+delta


def copy_atoms(structure, atoms, vector):
    """Add copies of atoms shifted by a Cartesian vector (1.x Move atoms › Copy).

    Copies join their atom's species (at its end); with selective dynamics they are T T T.
    Returns the indices of the copies in the new structure.
    """
    atoms = _check_atoms(structure, atoms)
    delta = _stored_delta(structure, _physical_basis(structure), _vector(_check_vector(vector, '位移')))
    new = [(structure.speciesIndex(i), structure[i]+delta) for i in atoms]
    for species, position in new:
        index = structure.appendAtom(species, position)
        if structure.isSelective():
            structure.selective[index] = [1, 1, 1]
    copies = []
    for species in sorted({s for s, _ in new}):
        count = sum(1 for s, _ in new if s == species)
        end = structure.info.lastAtomIndexForSpecie(species)
        copies.extend(range(end-count, end))
    return copies


def rotate_atoms(structure, images, center, axis, degrees):
    """Rotate the picked copies of atoms about the line through center along axis (Å, degrees)."""
    atoms = _check_atoms(structure, [i for i, _ in images])
    center = _check_vector(center, '旋转中心')
    axis = _check_vector(axis, '旋转轴')
    length = _norm(axis)
    if length < 1e-12:
        raise ValueError('旋转轴长度为 0')
    degrees = float(degrees)
    if not math.isfinite(degrees):
        raise ValueError('角度无效')
    unit = [x/length for x in axis]
    cosine, sine = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    basis = _physical_basis(structure)
    from p4vasp.Structure import physical_geometry
    positions = physical_geometry(structure)[0]
    offsets = dict((int(i), offset) for i, offset in images)
    changes = []
    for i in atoms:
        point = [p+o for p, o in zip(positions[i], offsets[i])]
        r = _sub(point, center)
        cross = _cross(unit, r)
        along = _dot(unit, r)*(1-cosine)
        rotated = [center[j]+cosine*r[j]+sine*cross[j]+along*unit[j] for j in range(3)]
        changes.append((i, _stored_delta(structure, basis, _vector(_sub(rotated, point)))))
    for i, delta in changes:
        structure[i] = structure[i]+delta


def _vector(values):
    from p4vasp.matrix import Vector
    return Vector(*values)
