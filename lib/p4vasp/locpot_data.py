"""Local potential plane statistics for V2 分析 · 局域势, without GTK.

Same definition as the 1.x Local potential applet (cp4vasp
calculatePlaneStatistics through SystemPM LOCPOT_X/_Y/_Z): for every grid plane
normal to lattice vector a, b or c, the minimum, maximum and plain average of the
values in that plane, at x = i·|a_i|/n_i (Å). V2 reads LOCPOT with numpy instead
of the native extension and adds (new) the Fermi level from vasprun.xml or
OUTCAR beside it, the vacuum-level estimate (maximum of the plane average) and
the work function difference between them.
"""
import os
import re
import warnings

AXES = ('X', 'Y', 'Z')


def _numbers(line, kind=float):
    return [kind(v) for v in line.split()]


def read(path):
    """dict(lengths, grid, planes={axis: (minimum, average, maximum)}, comment) of a LOCPOT."""
    import numpy as np
    with open(path, 'r', errors='replace') as stream:
        lines = iter(stream)
        comment = next(lines).strip()
        scale = float(next(lines).split()[0])
        lattice = np.array([_numbers(next(lines))[:3] for _ in range(3)])
        counts_line = next(lines)
        if not counts_line.split()[0].lstrip('+-').isdigit():  # VASP 5: species names first
            counts_line = next(lines)
        atoms = sum(_numbers(counts_line, int))
        mode = next(lines)
        if mode.strip()[:1] in 'sS':
            mode = next(lines)
        for _ in range(atoms):
            next(lines)
        grid_line = next(lines)
        while not grid_line.strip():
            grid_line = next(lines)
        grid = _numbers(grid_line, int)
        if len(grid) != 3 or min(grid) < 1:
            raise ValueError('LOCPOT 的网格行不对：%s' % grid_line.strip())
        count = grid[0]*grid[1]*grid[2]
        # only the first block counts (spin-polarised LOCPOTs repeat the grid after it);
        # (numpy pads a short read with garbage when given count, so parse and cut instead)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')  # text after the numbers (augmentation lines)
            flat = np.fromstring(stream.read(), dtype=float, sep=' ')[:count]
    if flat.size < count:
        raise ValueError('LOCPOT 不完整：应有 %d 个格点值，只有 %d 个。' % (count, flat.size))
    if scale < 0:  # negative scale is the cell volume
        scale = (-scale/abs(np.linalg.det(lattice)))**(1./3)
    lattice = lattice*scale
    data = flat.reshape(grid[2], grid[1], grid[0]).transpose(2, 1, 0)  # x runs fastest in the file
    planes = {}
    for axis in range(3):
        other = tuple(i for i in range(3) if i != axis)
        planes[AXES[axis]] = (data.min(axis=other).tolist(), data.mean(axis=other).tolist(),
                              data.max(axis=other).tolist())
    lengths = [float(np.linalg.norm(v)) for v in lattice]
    return dict(comment=comment, lengths=lengths, grid=grid, planes=planes)


def positions(data, axis):
    """x = i·|a|/n (Å) for the planes along axis, as in 1.x."""
    index = AXES.index(axis)
    n, length = data['grid'][index], data['lengths'][index]
    return [i*length/n for i in range(n)]


def fermi_level(folder):
    """E_F (eV) from vasprun.xml (last efermi) or OUTCAR (last E-fermi) in folder; None if neither has it."""
    pattern = re.compile(r'<i name="efermi">\s*([-+0-9.eE]+)')
    found = None
    path = os.path.join(folder, 'vasprun.xml')
    if os.path.isfile(path):
        with open(path, errors='replace') as stream:
            for line in stream:
                if 'efermi' in line:
                    match = pattern.search(line)
                    if match:
                        found = float(match.group(1))
        if found is not None:
            return found, 'vasprun.xml'
    path = os.path.join(folder, 'OUTCAR')
    if os.path.isfile(path):
        with open(path, errors='replace') as stream:
            for line in stream:
                if 'E-fermi' in line:
                    match = re.search(r'E-fermi\s*:\s*([-+0-9.eE]+)', line)
                    if match:
                        found = float(match.group(1))
        if found is not None:
            return found, 'OUTCAR'
    return None, None


def vacuum(data, axis):
    """(maximum of the plane average, its position in Å) along axis."""
    average = data['planes'][axis][1]
    index = max(range(len(average)), key=average.__getitem__)
    return average[index], positions(data, axis)[index]
