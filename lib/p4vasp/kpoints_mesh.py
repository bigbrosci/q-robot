"""KPOINTS automatic meshes, always Gamma-centred (user decision 2026-12-13: no Monkhorst-Pack), without GTK.

Added in V2 (1.x writes only Gamma 1x1x1 for isolated atoms and molecules).
From a k-point spacing the mesh follows VASP's KSPACING rule:
N_i = max(1, ceil(|b_i| / spacing)), with |b_i| the reciprocal-vector length
including 2*pi (1/Å). A slab keeps one k-point along the third vector.
"""
import math
from p4vasp.i18n import tr

MAX_DIVISIONS = 100


def reciprocal_lengths(cell):
    """|b_1|, |b_2|, |b_3| in 1/Å (with 2*pi) for Cartesian cell vectors in Å."""
    a, b, c = [[float(x) for x in vector] for vector in cell]

    def cross(u, v):
        return [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]
    volume = sum(x*y for x, y in zip(a, cross(b, c)))
    if abs(volume) < 1e-8:
        raise ValueError(tr('The cell volume is 0, so the reciprocal lattice cannot be computed.'))
    return [2*math.pi*math.sqrt(sum(x*x for x in cross(u, v)))/abs(volume) for u, v in ((b, c), (c, a), (a, b))]


def mesh_from_spacing(cell, spacing, slab=False):
    try:
        spacing = float(spacing)
    except (TypeError, ValueError):
        raise ValueError(tr('The k-point spacing must be a number (1/Å).')) from None
    if not spacing > 0:
        raise ValueError(tr('The k-point spacing must be greater than 0.'))
    mesh = [max(1, math.ceil(length/spacing - 1e-9)) for length in reciprocal_lengths(cell)]
    if slab:
        mesh[2] = 1
    if max(mesh) > MAX_DIVISIONS:
        raise ValueError(tr('The mesh exceeds %d: the k-point spacing is too small.') % MAX_DIVISIONS)
    return mesh


def parse_mesh(values, slab=False):
    mesh = []
    for value in values:
        try:
            number = int(str(value).strip())
        except ValueError:
            raise ValueError(tr('N1 N2 N3 must be positive integers.')) from None
        if not 1 <= number <= MAX_DIVISIONS:
            raise ValueError(tr('N1 N2 N3 must be between 1 and %d.') % MAX_DIVISIONS)
        mesh.append(number)
    if len(mesh) != 3:
        raise ValueError(tr('Three numbers N1 N2 N3 are needed.'))
    if slab:
        mesh[2] = 1
    return mesh


def spacings(cell, mesh):
    """Actual spacing |b_i| / N_i along each reciprocal vector (1/Å)."""
    return [length/n for length, n in zip(reciprocal_lengths(cell), mesh)]


def kpoints_text(mesh, comment=''):
    """Gamma-centred automatic mesh, no shift."""
    title = (comment or 'Automatic mesh').replace('\n', ' ').strip()
    return '%s\n0\nGamma\n  %d %d %d\n  0 0 0\n' % (title, *mesh)
