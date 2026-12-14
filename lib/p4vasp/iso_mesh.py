"""Isosurface meshes of VASP volumetric files for the V2 structure view (numpy, no GTK, no cp4vasp).

The 1.x module p4vasp.isosurface is a per-tetrahedron Python port that needs
cp4vasp (used by the 1.x exporter); this one is vectorised and reads with numpy.

Same method as the 1.x OpenGL window (src/VisIsosurfaceDrawer.cpp): the grid is
periodic, every grid cell is cut into the same six tetrahedra, each tetrahedron
contributes 0, 1 or 2 triangles, and vertex normals are the interpolated density
gradient. The positive surface is at +level, the negative one at -level.

Differences from 1.x: downsampling averages the merged grid points (1.x summed
them, so the level depended on the factor); the factor is reduced to a divisor
of the grid size as in 1.x.

Grid values are as written in the file (see p4vasp.volumetric_data).
"""
import numpy as np

FILES = ('CHG', 'CHGCAR', 'ELFCAR', 'LOCPOT', 'PARCHG')  # 1.x Control › Isosurface menu

# The six tetrahedra of a grid cell (corner offsets), as VisIsosurfaceDrawer::paint_isosurface.
TETRAHEDRA = (((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 0, 1)),
              ((0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 0, 1)),
              ((0, 0, 1), (0, 1, 1), (0, 1, 0), (1, 0, 1)),
              ((1, 0, 0), (1, 1, 0), (0, 1, 0), (1, 0, 1)),
              ((1, 1, 0), (1, 1, 1), (0, 1, 0), (1, 0, 1)),
              ((0, 1, 1), (1, 1, 1), (0, 1, 0), (1, 0, 1)))


def _edges(code):
    """Triangles of one sign pattern (bit k: corner k above the level) as edge pairs."""
    above = [k for k in range(4) if code >> k & 1]
    below = [k for k in range(4) if not code >> k & 1]
    if len(above) in (1, 3):
        lone = above[0] if len(above) == 1 else below[0]
        others = [k for k in range(4) if k != lone]
        return [[(lone, others[0]), (lone, others[1]), (lone, others[2])]]
    if len(above) == 2:
        (a, b), (c, d) = above, below
        return [[(a, c), (a, d), (b, d)], [(a, c), (b, d), (b, c)]]
    return []


EDGES = [_edges(code) for code in range(16)]


def downsample(values, factors):
    """Average blocks of factors grid points; each factor is lowered to a divisor of the size (1.x rule)."""
    used = []
    for size, factor in zip(values.shape, factors):
        factor = max(1, min(int(factor), size))
        while size % factor:
            factor -= 1
        used.append(factor)
    fx, fy, fz = used
    if used == [1, 1, 1]:
        return values, tuple(used)
    nx, ny, nz = values.shape
    blocks = values.reshape(nx//fx, fx, ny//fy, fy, nz//fz, fz)
    return blocks.mean(axis=(1, 3, 5)), tuple(used)


def gradient(values, lattice):
    """Cartesian density gradient on the periodic grid (central differences), shape (nx, ny, nz, 3)."""
    lattice = np.asarray(lattice, dtype=float)
    reciprocal = np.linalg.inv(lattice).T  # rows: reciprocal vectors b_i with a_i · b_j = δ_ij
    result = np.zeros(values.shape+(3,), dtype=np.float32)
    for axis, size in enumerate(values.shape):
        derivative = (np.roll(values, -1, axis)-np.roll(values, 1, axis))*(size/2.)  # d/d(fraction)
        result += derivative[..., None].astype(np.float32)*reciprocal[axis].astype(np.float32)
    return result


def triangles(values, lattice, level, grad=None):
    """(positions, normals): float32 arrays (3·M, 3) in Cartesian Å for the M triangles at level.

    Positions are inside the cell [0, 1)³ (the surface of one cell); add lattice
    translations to repeat it.
    """
    values = np.asarray(values, dtype=np.float32)
    lattice = np.asarray(lattice, dtype=float)
    shape = np.array(values.shape)
    if grad is None:
        grad = gradient(values, lattice)
    origin = np.indices(values.shape).reshape(3, -1).T  # grid cell origins
    shifted = values.ravel()-np.float32(level)
    flat_grad = grad.reshape(-1, 3)
    corner_cache = {}

    def corner(offset):
        if offset not in corner_cache:
            index = np.ravel_multi_index(((origin+offset) % shape).T, values.shape)
            corner_cache[offset] = index
        return corner_cache[offset]

    points, normals = [], []
    for tetra in TETRAHEDRA:
        index = [corner(offset) for offset in tetra]
        value = np.stack([shifted[i] for i in index], axis=1)  # (N, 4)
        code = ((value > 0)*np.array([1, 2, 4, 8])).sum(axis=1)
        for pattern in range(1, 15):
            rows = np.nonzero(code == pattern)[0]
            if not len(rows):
                continue
            v = value[rows]
            grid_corner = [origin[rows]+np.array(offset) for offset in tetra]  # unwrapped: one cell
            corner_grad = [flat_grad[index[k][rows]] for k in range(4)]
            for triangle in EDGES[pattern]:
                for p, q in triangle:
                    t = (v[:, p]/(v[:, p]-v[:, q]))[:, None]
                    points.append(grid_corner[p]+t*(grid_corner[q]-grid_corner[p]))
                    normals.append(corner_grad[p]+t*(corner_grad[q]-corner_grad[p]))
    if not points:
        return np.zeros((0, 3), np.float32), np.zeros((0, 3), np.float32)
    # points were appended vertex by vertex per triangle: regroup to (triangle, vertex)
    count = sum(len(p) for p in points)
    grid_points = np.empty((count, 3), dtype=float)
    vertex_normals = np.empty((count, 3), dtype=np.float32)
    _interleave(points, grid_points)
    _interleave(normals, vertex_normals)
    cartesian = (grid_points/shape) @ lattice
    length = np.linalg.norm(vertex_normals, axis=1, keepdims=True)
    vertex_normals /= np.where(length > 0, length, 1)
    return cartesian.astype(np.float32), vertex_normals


def _interleave(chunks, out):
    """chunks come as [v0 of triangles, v1 of triangles, v2 of triangles] per (tetra, pattern, triangle):
    write them as v0, v1, v2 of triangle 0, then triangle 1, ..."""
    position = 0
    for start in range(0, len(chunks), 3):
        a, b, c = chunks[start:start+3]
        n = len(a)
        block = out[position:position+3*n]
        block[0::3], block[1::3], block[2::3] = a, b, c
        position += 3*n


def load(path, subtract=None, factors=(2, 2, 2)):
    """Read a volumetric file (minus another one), downsample; returns dict for mesh()."""
    from p4vasp import volumetric_data
    volume = volumetric_data.read(path)
    values = np.asarray(volume['data'], dtype=np.float32)
    if subtract:
        other = volumetric_data.read(subtract)
        if tuple(other['data'].shape) != values.shape:
            raise ValueError('grid %s ≠ %s' % ('×'.join(map(str, other['data'].shape)), '×'.join(map(str, values.shape))))
        values = values-np.asarray(other['data'], dtype=np.float32)
    values, used = downsample(values, factors)
    return dict(values=values, lattice=np.asarray(volume['lattice'], dtype=float), factors=used,
                minimum=float(values.min()), average=float(values.mean()), maximum=float(values.max()),
                grid=tuple(int(n) for n in values.shape))


def mesh(volume, level, negative=True):
    """Triangles of a loaded volume: dict(positive=(positions, normals), negative=... or None)."""
    grad = gradient(volume['values'], volume['lattice'])
    result = dict(level=float(level), positive=triangles(volume['values'], volume['lattice'], level, grad), negative=None)
    if negative and level != 0:
        result['negative'] = triangles(volume['values'], volume['lattice'], -level, grad)
    return result
