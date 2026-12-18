"""VASP volumetric files (CHGCAR format: LOCPOT, PARCHG, CHGCAR, ELFCAR) read with numpy, without GTK.

V2 reads these without the native extension cp4vasp. Only the first data block
is used (spin-polarised files repeat the grid after it, as 1.x also reads the
first block); values are as written (1.x does not divide by the volume either).
"""
import warnings
from p4vasp.i18n import tr


def _numbers(line, kind=float):
    return [kind(v) for v in line.split()]


def read(path):
    """dict(comment, lattice (3×3 Å, rows a b c), species, counts, positions (fractional),
    grid [nx, ny, nz], data (numpy array indexed [x, y, z]))."""
    import numpy as np
    with open(path, 'r', errors='replace') as stream:
        lines = iter(stream)
        comment = next(lines).strip()
        scale = float(next(lines).split()[0])
        lattice = np.array([_numbers(next(lines))[:3] for _ in range(3)])
        counts_line = next(lines)
        species = []
        if not counts_line.split()[0].lstrip('+-').isdigit():  # VASP 5: species names first
            species = counts_line.split()
            counts_line = next(lines)
        counts = _numbers(counts_line, int)
        if len(species) != len(counts):
            species = (comment.split()+['X']*len(counts))[:len(counts)]  # VASP 4: names in the comment, if any
        mode = next(lines)
        if mode.strip()[:1] in 'sS':
            mode = next(lines)
        cartesian = mode.strip()[:1] in 'cCkK'
        positions = [[float(v) for v in next(lines).split()[:3]] for _ in range(sum(counts))]  # skip T/F flags
        grid_line = next(lines)
        while not grid_line.strip():
            grid_line = next(lines)
        grid = _numbers(grid_line, int)
        if len(grid) != 3 or min(grid) < 1:
            raise ValueError(tr('Bad grid line: %s') % grid_line.strip())
        count = grid[0]*grid[1]*grid[2]
        # only the first block counts (spin-polarised files repeat the grid after it);
        # (numpy pads a short read with garbage when given count, so parse and cut instead)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')  # text after the numbers (augmentation lines)
            flat = np.fromstring(stream.read(), dtype=float, sep=' ')[:count]
    if flat.size < count:
        raise ValueError(tr('Incomplete file: %d grid values expected, only %d found.') % (count, flat.size))
    if scale < 0:  # negative scale is the cell volume
        scale = (-scale/abs(np.linalg.det(lattice)))**(1./3)
    lattice = lattice*scale
    positions = np.array(positions, dtype=float).reshape(-1, 3)
    if cartesian:
        positions = np.linalg.solve(lattice.T, (positions*scale).T).T
    data = flat.reshape(grid[2], grid[1], grid[0]).transpose(2, 1, 0)  # x runs fastest in the file
    return dict(comment=comment, lattice=lattice, species=species, counts=counts, positions=positions,
                grid=grid, data=data)


def symbols(volume):
    """Element symbol of every atom."""
    return [name for name, count in zip(volume['species'], volume['counts']) for _ in range(count)]
