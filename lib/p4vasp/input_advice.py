"""Read a POSCAR and suggest VASP inputs (no GTK, no ASE, no native code).

Used by the AI assistant's input tools (p4vasp.ai.input_tools) and usable by any panel:
- read_poscar(text) -> dict(lattice, species, positions (fractional), selective)
- analyze(poscar) -> what kind of model it is (bulk, slab, wire, molecule), the vacuum
  axes, composition, magnetic and DFT+U candidate elements, a k-point grid and INCAR presets
- kpoints_text(grid) -> a Gamma-centred KPOINTS file

The suggestions are starting points for the user's own check, not converged settings.
"""
import math

VACUUM = 5.0          # Å of empty space along an axis that counts as vacuum
KSPACING = 0.25       # Å⁻¹ (VASP convention, 2π included): n_i = ceil(|b_i| / KSPACING)
ANIONS = {'O', 'F', 'S', 'Se', 'N', 'Cl'}


class PoscarError(ValueError):
    pass


def _floats(line, count, what):
    try:
        values = [float(x) for x in line.split()[:count]]
    except ValueError:
        raise PoscarError('%s: expected %d numbers.' % (what, count)) from None
    if len(values) != count:
        raise PoscarError('%s: expected %d numbers.' % (what, count))
    return values


def _det(m):
    return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
            + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))


def _cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]


def _norm(v):
    return math.sqrt(sum(x*x for x in v))


def _inverse(m):
    d = _det(m)
    if abs(d) < 1e-12:
        raise PoscarError('The cell vectors are not independent.')
    c = [_cross(m[1], m[2]), _cross(m[2], m[0]), _cross(m[0], m[1])]  # rows: reciprocal * det
    return [[c[j][i]/d for j in range(3)] for i in range(3)]


def read_poscar(text):
    lines = [line.rstrip() for line in text.splitlines()]
    if len(lines) < 8:
        raise PoscarError('Too short for a POSCAR.')
    comment = lines[0].strip()
    scale = _floats(lines[1], 1, 'Line 2 (scale)')[0]
    lattice = [_floats(lines[i], 3, 'Line %d (cell vector)' % (i+1)) for i in (2, 3, 4)]
    if scale < 0:  # negative scale is the cell volume
        scale = (-scale/abs(_det(lattice))) ** (1/3)
    lattice = [[x*scale for x in row] for row in lattice]
    row = 5
    names = lines[row].split()
    if names and all(n.isdigit() for n in names):
        raise PoscarError('This POSCAR has no element names (VASP 4 format); add a line with the element symbols '
                          'above the atom counts.')
    names = [n.split('/')[0].split('_')[0] for n in names]
    row += 1
    try:
        counts = [int(x) for x in lines[row].split()]
    except ValueError:
        raise PoscarError('Line %d: expected the atom counts.' % (row+1)) from None
    if len(counts) != len(names) or not counts or min(counts) < 0:
        raise PoscarError('Element names and atom counts do not match.')
    row += 1
    selective = lines[row].strip()[:1].lower() == 's'
    if selective:
        row += 1
    cartesian = lines[row].strip()[:1].lower() in ('c', 'k')
    row += 1
    total = sum(counts)
    if len(lines) < row+total:
        raise PoscarError('Fewer coordinate lines than atoms.')
    inverse = _inverse(lattice)
    positions, fixed = [], 0
    for line in lines[row:row+total]:
        xyz = _floats(line, 3, 'Coordinates')
        if cartesian:
            xyz = [sum(x*scale*inverse[k][j] for k, x in enumerate(xyz)) for j in range(3)]
        positions.append(xyz)
        flags = line.split()[3:6]
        if selective and len(flags) == 3 and all(f.upper().startswith('F') for f in flags):
            fixed += 1
    species = list(zip(names, counts))
    return dict(comment=comment, lattice=lattice, species=species, positions=positions,
                selective=selective, fixed_atoms=fixed)


def _gaps(poscar):
    """Largest empty layer along each axis in Å (perpendicular to the other two vectors)."""
    a = poscar['lattice']
    volume = abs(_det(a))
    result = []
    for axis in range(3):
        height = volume/_norm(_cross(a[(axis+1) % 3], a[(axis+2) % 3]))
        values = sorted(p[axis] % 1.0 for p in poscar['positions'])
        if not values:
            result.append(height)
            continue
        gap = max([values[i+1]-values[i] for i in range(len(values)-1)] + [values[0]+1-values[-1]])
        result.append(gap*height)
    return result


def kpoint_grid(poscar, vacuum_axes=(), kspacing=KSPACING):
    a = poscar['lattice']
    volume = _det(a)
    grid = []
    for axis in range(3):
        b = [2*math.pi*x/volume for x in _cross(a[(axis+1) % 3], a[(axis+2) % 3])]
        grid.append(1 if axis in vacuum_axes else max(1, math.ceil(_norm(b)/kspacing - 1e-9)))
    return grid


def analyze(poscar, element_data=None):
    if element_data is None:
        from p4vasp.incar_generator import load_presets
        element_data = load_presets()['elements']
    gaps = _gaps(poscar)
    vacuum = [axis for axis in range(3) if gaps[axis] >= VACUUM]
    kind = {0: 'bulk', 1: 'slab', 2: 'wire', 3: 'molecule'}[len(vacuum)]
    symbols = [s for s, n in poscar['species'] if n]
    magnetic = [s for s in dict.fromkeys(symbols) if float(element_data['mag_value'].get(s, 0) or 0) > 0]
    u_candidates = ([s for s in dict.fromkeys(symbols) if s in element_data['u_value']]
                    if ANIONS & set(symbols) else [])
    a = poscar['lattice']
    lengths = [_norm(v) for v in a]
    angles = [math.degrees(math.acos(max(-1, min(1, sum(x*y for x, y in zip(a[i], a[j]))/(lengths[i]*lengths[j])))))
              for i, j in ((1, 2), (0, 2), (0, 1))]
    presets = ['PBE', {'bulk': 'Bulk', 'slab': 'Slab'}.get(kind, 'Gas'), 'Opt', 'WRITE']
    if magnetic:
        presets += ['ISPIN', 'MAGMOM']
    if u_candidates:
        presets.append('DFT+U')
    notes = ['k-points: Gamma-centred, spacing %.2f/Å, 1 along vacuum; check convergence for your system.' % KSPACING]
    if kind == 'slab':
        notes.append('Slab: vacuum along %s; dipole correction (IDIPOL=3) assumes the vacuum is along c.'
                     % 'abc'[vacuum[0]])
    if kind in ('molecule', 'wire'):
        notes.append('Isolated system: Gamma-only k-points; ISMEAR=0 with small SIGMA.')
    if magnetic:
        notes.append('Magnetic candidates %s: spin-polarized with MAGMOM defaults; check the magnetic order.'
                     % ', '.join(magnetic))
    if u_candidates:
        notes.append('DFT+U candidates %s (transition metal with %s); U values are presets to check.'
                     % (', '.join(u_candidates), '/'.join(sorted(ANIONS & set(symbols)))))
    if poscar['fixed_atoms']:
        notes.append('%d atoms are fixed by selective dynamics.' % poscar['fixed_atoms'])
    return dict(
        atoms=sum(n for _, n in poscar['species']), species=poscar['species'],
        formula=''.join('%s%s' % (s, n if n > 1 else '') for s, n in poscar['species'] if n),
        cell_lengths_A=[round(x, 4) for x in lengths], cell_angles_deg=[round(x, 3) for x in angles],
        volume_A3=round(abs(_det(a)), 3), largest_gap_A=[round(g, 2) for g in gaps],
        kind=kind, vacuum_axes=['abc'[i] for i in vacuum], selective_dynamics=poscar['selective'],
        fixed_atoms=poscar['fixed_atoms'], magnetic_candidates=magnetic, dft_u_candidates=u_candidates,
        suggested_kpoints=kpoint_grid(poscar, vacuum), suggested_presets=presets, notes=notes)


def kpoints_text(grid, comment='Gamma-centred grid (p4vasp)'):
    if len(grid) != 3 or any(int(n) != n or n < 1 for n in grid):
        raise ValueError('The k-point grid needs three positive integers.')
    return '%s\n0\nGamma\n%d %d %d\n0 0 0\n' % (comment, *map(int, grid))
