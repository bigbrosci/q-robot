"""Local potential plane statistics for V2 分析 · 局域势, without GTK.

Same definition as the 1.x Local potential applet (cp4vasp
calculatePlaneStatistics through SystemPM LOCPOT_X/_Y/_Z): for every grid plane
normal to lattice vector a, b or c, the minimum, maximum and plain average of the
values in that plane, at x = i·|a_i|/n_i (Å). V2 reads LOCPOT with numpy instead
of the native extension and adds (new) the Fermi level from vasprun.xml or
OUTCAR beside it, the vacuum-level estimate (maximum of the plane average) and
the work function difference between them.

1.x (since 1.2.0) uses fermi_level beside its own plane statistics in
Analysis › Local potential to give the same vacuum level and work function.
"""
import os
import re

from p4vasp import volumetric_data

AXES = ('X', 'Y', 'Z')


def read(path):
    """dict(lengths, grid, planes={axis: (minimum, average, maximum)}, comment) of a LOCPOT."""
    import numpy as np
    try:
        volume = volumetric_data.read(path)
    except ValueError as error:
        raise ValueError('LOCPOT %s' % error)
    data = volume['data']
    planes = {}
    for axis in range(3):
        other = tuple(i for i in range(3) if i != axis)
        planes[AXES[axis]] = (data.min(axis=other).tolist(), data.mean(axis=other).tolist(),
                              data.max(axis=other).tolist())
    lengths = [float(np.linalg.norm(v)) for v in volume['lattice']]
    return dict(comment=volume['comment'], lengths=lengths, grid=volume['grid'], planes=planes)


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
