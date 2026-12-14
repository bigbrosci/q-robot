"""Ionic convergence data for V2 分析 · 收敛, without GTK.

Same sources and definitions as the 1.x applets (vasprun.xml through SystemPM):
- 能量: FREE_ENERGY_SEQUENCE per ionic step (Energy convergence);
- 力（全部原子）: average and maximum of the per-atom force norm |F| (Forces convergence);
- 可动自由度: average and maximum of |F component| over the coordinates that
  selective dynamics leaves free; all coordinates without selective dynamics
  (1.x "Selected forces convergence", which does not use the atom selection);
- 选中原子 (new in V2): average and maximum of |F| over the chosen atoms.
"""
import math
from p4vasp.i18n import punct, tr


def read(system):
    """Plain lists from a SystemPM (runs in a worker thread): energies, forces, selective flags."""
    if system is None:
        raise ValueError(tr('No calculation data.'))
    try:
        energies = system.FREE_ENERGY_SEQUENCE
    except Exception:
        energies = None
    try:
        sequence = system.FORCES_SEQUENCE_L
        forces = []
        if sequence is not None:
            for index in range(len(sequence)):
                step = sequence[index]
                forces.append(None if step is None else
                              [tuple(float(v) for v in atom) for atom in step if len(atom) == 3])
    except Exception:
        forces = []
    energies = [float(e) for e in energies] if energies is not None else []
    if not energies and not any(forces):
        raise ValueError(tr('This file has no ionic-step energies and forces (only vasprun.xml has them).'))
    selective = None
    try:
        structure = system.INITIAL_STRUCTURE
        if structure is not None and structure.isSelective():
            selective = [tuple(bool(flag) for flag in flags) for flags in structure.selective]
    except Exception:
        selective = None
    return dict(energies=energies, forces=forces, selective=selective)


def _stats(steps, values_of):
    """[(step number, average, maximum)] for steps whose value list is not empty."""
    rows = []
    for number, step in enumerate(steps, 1):
        if step is None:
            continue
        values = values_of(step)
        if values:
            rows.append((number, sum(values)/len(values), max(values)))
    return rows


def atom_forces(data, atoms=None):
    """Average and maximum per-atom |F|; atoms: indices (None = all)."""
    def norms(step):
        chosen = range(len(step)) if atoms is None else [i for i in atoms if 0 <= i < len(step)]
        return [math.sqrt(sum(c*c for c in step[i])) for i in chosen]
    return _stats(data['forces'], norms)


def free_components(data):
    """Average and maximum |F component| over the free coordinates (1.x Selected forces)."""
    selective = data['selective']

    def components(step):
        values = []
        for i, force in enumerate(step):
            for k in range(3):
                if selective is None or (i < len(selective) and selective[i][k]):
                    values.append(abs(force[k]))
        return values
    return _stats(data['forces'], components)


def energy_rows(data):
    return [(number, energy) for number, energy in enumerate(data['energies'], 1)]


def summary(data):
    """Short Chinese text: steps, last energy and change, last maximum force."""
    parts = []
    energies = data['energies']
    if energies:
        parts.append(tr('%d ionic steps, final energy %.6f eV') % (len(energies), energies[-1]))
        if len(energies) > 1:
            parts.append(tr('last-step change %.2e eV') % (energies[-1]-energies[-2]))
    forces = atom_forces(data)
    if forces:
        parts.append(tr('final maximum force %.4f eV/Å') % forces[-1][2])
    if data['selective'] is not None:
        fixed = sum(1 for flags in data['selective'] if not any(flags))
        parts.append(tr('%d atoms fully fixed') % fixed)
    return punct('; ').join(parts)
