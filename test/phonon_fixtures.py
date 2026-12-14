"""Synthetic phonon calculations: vasprun.xml with a primitive cell and force constants.

Central springs (constant k, eV/Å²) between all atom pairs closer than a cutoff
in a cubic crystal; the supercell repeats the primitive cell n×n×n. The file
stores the force constants with the sign 1.x expects (1.x negates them), so the
dispersion is that of the spring model. Masses in amu.
"""
from pathlib import Path

import numpy as np


def spring_constants(lattice, positions, cutoff, k):
    """Φ[i][l] (eV/Å², 3×3) of the periodic spring model for the atoms of one cell."""
    n = len(positions)
    phi = np.zeros((n, n, 3, 3))
    images = [np.array([x, y, z]) @ lattice for x in (-2, -1, 0, 1, 2) for y in (-2, -1, 0, 1, 2) for z in (-2, -1, 0, 1, 2)]
    for i in range(n):
        for l in range(n):
            for shift in images:
                d = positions[l]+shift-positions[i]
                r = np.linalg.norm(d)
                if 1e-6 < r < cutoff:
                    e = d/r
                    phi[i, l] -= k*np.outer(e, e)
    for i in range(n):
        phi[i, i] -= phi[i].sum(axis=0)  # acoustic sum rule
    return phi


def phonon_calculation(folder, a=3.0, basis=((0, 0, 0),), symbols=('Al',), masses=(26.98,), repeat=3,
                       cutoff=3.01, k=1.0, dyna=None):
    """Write folder/vasprun.xml (+ POSCAR, optional DYNA); returns (folder, Φ of the supercell)."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    primitive = np.eye(3)*a
    basis = np.array(basis, dtype=float)
    super_lattice = primitive*repeat
    fractional = []
    for atom in range(len(basis)):  # grouped by species as VASP writes them
        for x in range(repeat):
            for y in range(repeat):
                for z in range(repeat):
                    fractional.append((basis[atom]+(x, y, z))/repeat)
    fractional = np.array(fractional)
    cartesian = fractional @ super_lattice
    phi = spring_constants(super_lattice, cartesian, cutoff, k)
    own = [atom*repeat**3 for atom in range(len(basis))]  # supercell index of each primitive atom
    stored = -phi[own]  # 1.x negates what it reads
    sets = ''.join('<set>%s</set>' % ''.join('<set>%s</set>' % ''.join('<r>%.10f %.10f %.10f</r>' % tuple(row)
                                                                         for row in stored[mu, l])
                                              for l in range(len(cartesian)))
                   for mu in range(len(basis)))
    count = repeat**3
    types = ''.join('<rc><c>%d</c><c>%s</c><c>%g</c><c>3</c><c>PAW %s</c></rc>' % (count, s, m, s)
                    for s, m in zip(symbols, masses))
    atoms = ''.join('<rc><c>%s</c><c>%d</c></rc>' % (s, t+1) for t, s in enumerate(symbols) for _ in range(count))
    atominfo = ('<atominfo><atoms>%d</atoms><types>%d</types><array name="atoms"><set>%s</set></array>'
                '<array name="atomtypes"><dimension dim="1">type</dimension><field type="int">atomspertype</field>'
                '<field type="string">element</field><field>mass</field><field>valence</field>'
                '<field type="string">pseudopotential</field><set>%s</set></array></atominfo>'
                % (len(cartesian), len(symbols), atoms, types))

    def structure(name, lattice, positions):
        return ('<structure name="%s"><crystal><varray name="basis">%s</varray></crystal>'
                '<varray name="positions">%s</varray></structure>'
                % (name, ''.join('<v>%g %g %g</v>' % tuple(v) for v in lattice),
                   ''.join('<v>%.10f %.10f %.10f</v>' % tuple(p) for p in positions)))
    dynmat = ('<dynmat><varray name="primitive_index">%s</varray>'
              '<array name="force_constants"><dimension dim="1">cartesian</dimension>'
              '<dimension dim="2">supercell atom</dimension><dimension dim="3">primitive atom</dimension>'
              '<field>x</field><field>y</field><field>z</field><set>%s</set></array></dynmat>'
              % (''.join('<v>%d</v>' % (i+1) for i in own), sets))
    xml = ('<modeling><generator><i name="version" type="string">6.4</i></generator>'
           '<incar><i name="SYSTEM" type="string">Synthetic phonons</i><i name="IBRION">6</i></incar>'
           + atominfo + structure('initialpos', super_lattice, fractional)
           + structure('primitive_cell', primitive, basis)
           + '<calculation>%s</calculation>' % dynmat
           + structure('finalpos', super_lattice, fractional)+'</modeling>')
    (folder/'vasprun.xml').write_text(xml)
    lines = ['phonons', '1.0'] + [' %g %g %g' % tuple(v) for v in super_lattice]
    lines += [' '.join(symbols), ' '.join(str(count) for _ in symbols), 'Direct']
    lines += [' %.10f %.10f %.10f' % tuple(p) for p in fractional]
    (folder/'POSCAR').write_text('\n'.join(lines)+'\n')
    if dyna is not None:
        (folder/'DYNA').write_text(dyna)
    return folder, phi
