"""KPOINTS automatic meshes (Gamma-centred or Monkhorst-Pack), without GTK.

Added in V2 (1.x writes only Gamma 1x1x1 for isolated atoms and molecules).
From a k-point spacing the mesh follows VASP's KSPACING rule:
N_i = max(1, ceil(|b_i| / spacing)), with |b_i| the reciprocal-vector length
including 2*pi (1/Å). A slab keeps one k-point along the third vector.
"""
import math

MODES = ('Gamma', 'Monkhorst-Pack')
MAX_DIVISIONS = 100


def reciprocal_lengths(cell):
    """|b_1|, |b_2|, |b_3| in 1/Å (with 2*pi) for Cartesian cell vectors in Å."""
    a, b, c = [[float(x) for x in vector] for vector in cell]

    def cross(u, v):
        return [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]
    volume = sum(x*y for x, y in zip(a, cross(b, c)))
    if abs(volume) < 1e-8:
        raise ValueError('晶胞体积为 0，算不了倒格子。')
    return [2*math.pi*math.sqrt(sum(x*x for x in cross(u, v)))/abs(volume) for u, v in ((b, c), (c, a), (a, b))]


def mesh_from_spacing(cell, spacing, slab=False):
    try:
        spacing = float(spacing)
    except (TypeError, ValueError):
        raise ValueError('k 点间距要是数字（1/Å）。') from None
    if not spacing > 0:
        raise ValueError('k 点间距要大于 0。')
    mesh = [max(1, math.ceil(length/spacing - 1e-9)) for length in reciprocal_lengths(cell)]
    if slab:
        mesh[2] = 1
    if max(mesh) > MAX_DIVISIONS:
        raise ValueError('网格超过 %d：k 点间距太小。' % MAX_DIVISIONS)
    return mesh


def parse_mesh(values, slab=False):
    mesh = []
    for value in values:
        try:
            number = int(str(value).strip())
        except ValueError:
            raise ValueError('N1 N2 N3 要是正整数。') from None
        if not 1 <= number <= MAX_DIVISIONS:
            raise ValueError('N1 N2 N3 要在 1 到 %d 之间。' % MAX_DIVISIONS)
        mesh.append(number)
    if len(mesh) != 3:
        raise ValueError('要三个数 N1 N2 N3。')
    if slab:
        mesh[2] = 1
    return mesh


def spacings(cell, mesh):
    """Actual spacing |b_i| / N_i along each reciprocal vector (1/Å)."""
    return [length/n for length, n in zip(reciprocal_lengths(cell), mesh)]


def kpoints_text(mode, mesh, comment=''):
    if mode not in MODES:
        raise ValueError('网格类型要是 Gamma 或 Monkhorst-Pack。')
    title = (comment or 'Automatic mesh').replace('\n', ' ').strip()
    return '%s\n0\n%s\n  %d %d %d\n  0 0 0\n' % (title, mode, *mesh)
