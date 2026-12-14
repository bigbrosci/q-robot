"""DOS and band data for V2 分析 · DOS 与能带, without GTK.

Same sources and sums as the 1.x Electronic applet (vasprun.xml through SystemPM):
- total DOS: TOTAL_DOS, energies relative to E_F; with two spin channels spin
  down is drawn negative;
- a DOS curve: sum of |partial DOS| over the chosen atoms, orbital columns and
  spin channels (1.x Line.updateDosGen), times a scale factor;
- bands: EIGENVALUES_L against the k-path length (cartesian, 1/Å without 2π;
  no length is added between line-mode segments, as in 1.x);
- fat bands: sum of |projection| over the chosen atoms and orbital columns
  (PROJECTED_EIGENVALUES_L, 1.x Line.updateEigenvaluesGen).
Runs in a worker thread (the partial DOS is read lazily, as in 1.x).
"""
import math
from p4vasp.i18n import tr

ORBITALS = (('all', tr('All orbitals')), ('s', 's'), ('p', 'p'), ('d', 'd'), ('f', 'f'),
            ('px', 'px'), ('py', 'py'), ('pz', 'pz'),
            ('dxy', 'dxy'), ('dyz', 'dyz'), ('dxz', 'dxz'), ('dz2', 'dz²'), ('dx2', 'dx²−y²'))
SPINS = (('sum', tr('Up + down (sum)')), ('split', tr('Up and down separately (down negative)')), ('up', tr('Spin up only')), ('down', tr('Spin down only')))
GAMMA = {'G', 'GAMMA', 'Γ', r'\GAMMA', 'GM'}


def fields_for(fields, orbital):
    """Column indices (into fields, without the energy column) of an orbital choice."""
    if orbital == 'all':
        names = list(fields)
    elif orbital in ('p', 'd', 'f'):
        names = [name for name in fields if name == orbital or name.startswith(orbital)]
    elif orbital == 'dx2':
        names = [name for name in fields if name in ('dx2', 'dx2-y2', 'x2-y2', 'dx2y2')]
    else:
        names = [name for name in fields if name == orbital]
    return [fields.index(name) for name in names]


def channels(spins, spin):
    """Spin channel indices for a curve; noncollinear (4) and unpolarised (1) use channel 0."""
    if spins != 2:
        return {'sum': [0]}
    return {'sum': [0, 1], 'up': [0], 'down': [1], 'split': [0, 1]}[spin]


def load_dos(system):
    import numpy as np
    efermi = system.E_FERMI
    notes = []
    if efermi is None:
        efermi = 0.
        notes.append(tr('No Fermi energy; plotted with 0 eV'))
    total = system.TOTAL_DOS
    if total is None or not len(total):
        raise ValueError(tr('This calculation has no DOS (no <dos> in vasprun.xml).'))
    rows = [np.asarray(list(total[s]), dtype=float) for s in range(len(total))]
    energies = rows[0][:, 0]-efermi
    partial, fields = None, []
    try:
        partial = system.PARTIAL_DOS_L
        if partial is not None:
            fields = list(partial.field[1:])
    except Exception:
        partial = None
    if partial is None:
        notes.append(tr('No projected DOS (needs LORBIT ≥ 10); only the total DOS can be drawn'))
    spins = len(partial[0]) if partial is not None else len(rows)
    return dict(efermi=float(efermi), energies=energies.tolist(), total=[r[:, 1].tolist() for r in rows],
                partial=partial, fields=fields, nions=len(partial) if partial is not None else 0,
                spins=spins, notes=notes)


def dos_curve(dos, atoms, orbital, spin, scale=1.):
    """(values, values_down or None): summed |partial DOS| for atoms (0-based; None = all)."""
    import numpy as np
    if dos['partial'] is None:
        raise ValueError(tr('This calculation has no projected DOS (needs LORBIT ≥ 10).'))
    columns = fields_for(dos['fields'], orbital)
    if not columns:
        raise ValueError(tr('The projected DOS has no %s orbital (available: %s).') % (orbital, ' '.join(dos['fields'])))
    atoms = range(dos['nions']) if atoms is None else atoms
    bad = [i+1 for i in atoms if not 0 <= i < dos['nions']]
    if bad:
        raise ValueError(tr('Atom %s is not in this calculation (%d atoms in total).') % (' '.join(map(str, bad)), dos['nions']))
    if not atoms:
        raise ValueError(tr('No atoms.'))
    index = [c+1 for c in columns]
    used = channels(dos['spins'], spin)
    sums = []
    for channel in used:
        total = np.zeros(len(dos['energies']))
        for atom in atoms:
            block = np.asarray(list(dos['partial'][atom][channel]), dtype=float)
            total += np.abs(block[:, index]).sum(axis=1)
        sums.append(total*scale)
    if spin == 'split' and len(sums) == 2:
        return sums[0].tolist(), (-sums[1]).tolist()
    return sum(sums).tolist(), None


def kpoint_labels(text):
    """Labels of the segments of a line-mode KPOINTS: [(start, end), ...], or None."""
    lines = [line for line in text.splitlines()]
    if len(lines) < 5 or not lines[2].strip()[:1].lower() == 'l':
        return None
    points = []
    for line in lines[4:]:
        if not line.strip():
            continue
        label = ''
        if '!' in line:
            label = line.split('!', 1)[1].strip()
        else:
            parts = line.split()
            if len(parts) > 3:
                label = parts[3]
        points.append('Γ' if label.upper() in GAMMA else label)
    return [(points[i], points[i+1]) for i in range(0, len(points)-1, 2)]


def tick_labels(positions, segments):
    """(position, label) at the path start and every segment end."""
    if not segments:
        return []
    ticks = [(positions[0], segments[0][0])]
    for i, position in enumerate(positions[1:]):
        end = segments[i][1] if i < len(segments) else ''
        start = segments[i+1][0] if i+1 < len(segments) else end
        ticks.append((position, end if start == end else '%s|%s' % (end, start)))
    return ticks


def load_bands(system, kpoints_text=None):
    import numpy as np
    efermi = system.E_FERMI
    notes = []
    if efermi is None:
        efermi = 0.
        notes.append(tr('No Fermi energy; plotted with 0 eV'))
    eigenvalues = system.EIGENVALUES_L
    kpoints = system.KPOINT_LIST
    if eigenvalues is None or kpoints is None or not len(kpoints):
        raise ValueError(tr('This calculation has no eigenvalues or k-points (no <eigenvalues> in vasprun.xml).'))
    try:
        division = system.KPOINT_DIVISIONS
        division = int(division) if division else None
    except Exception:
        division = None
    structure = system.INITIAL_STRUCTURE
    structure.updateRecipBasis()
    basis = np.asarray([[float(v) for v in structure.rbasis[i]] for i in range(3)])
    points = np.asarray([[float(v) for v in k] for k in kpoints]) @ basis
    distance, ends, track = [0.], [], 0.
    for k in range(1, len(points)):
        if division is None or k % division:
            track += float(np.linalg.norm(points[k]-points[k-1]))
        if division is not None and k % division == 0:
            ends.append(track)
        distance.append(track)
    if division is not None:
        ends.append(track)
    else:
        notes.append(tr('KPOINTS is not in line mode: the x axis joins the k-points in order, not a band path'))
    bands = np.asarray([[[row[0] for row in eigenvalues[s][k]] for k in range(len(eigenvalues[s]))]
                        for s in range(len(eigenvalues))], dtype=float)-efermi
    segments = kpoint_labels(kpoints_text) if kpoints_text and division else None
    positions = [0.]+ends
    if segments is not None and len(segments) != len(ends):
        notes.append(tr('The number of KPOINTS segments does not match the calculation; high-symmetry points are not labelled'))
        segments = None
    ticks = tick_labels(positions, segments) if segments else [(p, '') for p in positions] if division else []
    projected = None
    try:
        projected = system.PROJECTED_EIGENVALUES_L
    except Exception:
        projected = None
    return dict(efermi=float(efermi), distance=distance, bands=bands.tolist(), ticks=ticks,
                projected=projected, fields=list(projected.field) if projected is not None else [],
                nions=len(projected[0][0][0]) if projected is not None else 0, notes=notes)


def band_weights(bands, atoms, orbital, spin):
    """[k][band] summed |projection| for atoms (0-based; None = all) in spin channel `spin`."""
    import numpy as np
    projected = bands['projected']
    if projected is None:
        raise ValueError(tr('This calculation has no projected eigenvalues (needs LORBIT ≥ 10), so fat bands cannot be drawn.'))
    columns = fields_for(bands['fields'], orbital)
    if not columns:
        raise ValueError(tr('The projected eigenvalues have no %s orbital.') % orbital)
    atoms = list(range(bands['nions'])) if atoms is None else [i for i in atoms if 0 <= i < bands['nions']]
    channel = min(spin, len(projected)-1)
    weights = []
    for k in range(len(projected[channel])):
        block = np.asarray([[list(projected[channel][k][b][i]) for i in range(bands['nions'])]
                            for b in range(len(projected[channel][k]))], dtype=float)
        weights.append(np.abs(block[:, atoms][:, :, columns]).sum(axis=(1, 2)).tolist())
    return weights


def curve_name(atoms, symbols, orbital, spin, spins):
    """Short curve name: atoms or elements, orbital, spin."""
    if atoms is None:
        who = tr('All atoms')
    else:
        elements = sorted({symbols[i] for i in atoms if i < len(symbols)})
        every = [i for i, s in enumerate(symbols) if s in elements]
        who = ' '.join(elements) if sorted(atoms) == every else tr('Atoms ') + compact(atoms)
    label = dict(ORBITALS)[orbital]
    text = who if orbital == 'all' else '%s %s' % (who, label)
    if spins == 2 and spin in ('up', 'down'):
        text += tr(' (up)') if spin == 'up' else tr(' (down)')
    return text


def compact(atoms):
    """1-based ranges: [0,1,2,5] → '1-3 6'."""
    atoms = sorted(set(atoms))
    parts, start = [], None
    for i, atom in enumerate(atoms):
        if start is None:
            start = atom
        if i+1 == len(atoms) or atoms[i+1] != atom+1:
            parts.append(str(start+1) if start == atom else '%d-%d' % (start+1, atom+1))
            start = None
    return ' '.join(parts)

