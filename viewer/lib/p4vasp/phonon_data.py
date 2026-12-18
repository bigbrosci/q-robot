"""Phonon dispersion for V2 分析 · 声子色散, without GTK.

Same data and physics as the 1.x Phonon dispersion applet (PhononsCalculation):
the primitive cell (structure "primitive_cell"), the supercell (initial
structure) and the force constants (array "force_constants", [primitive atom]
[supercell atom][3][3]) of vasprun.xml; supercell atoms grouped by the primitive
atom they repeat, the primitive atom's own supercell index taken where its
force constants are largest, shortest periodic vectors (equal ones averaged),
D[μa, κb] = Σ_l −Φ[μ][l][b][a]·⟨exp(i k·d)⟩ / √(m_μ m_l), eigenvalues of D,
bands followed from one k-point to the next as 1.x does, and ω = sign(λ)·√|λ|.
This module builds D with numpy instead of Python loops.

Path (1.x Phonon k-points path): the DYNA file beside the calculation —
comment, header, coordinates (reciprocal or Cartesian), points per segment,
then per segment a quoted label line and two k-points, and a final label line.
V2 edits it as a table and writes it back in the 1.x format.

Units (new in V2: 1.x plots √λ without a unit): with force constants in eV/Å²
and masses in amu, √λ is in units of √(eV/Å²/amu) = 9.8227·10¹³ rad/s, i.e.
15.6333 THz in ordinary frequency.
"""
import math
from p4vasp.i18n import tr

THZ = 15.633302  # THz per √(eV/Å²/amu) (ν = ω/2π)
UNITS = (('THz', 'THz', THZ), ('cm-1', 'cm⁻¹', THZ*33.35641), ('meV', 'meV', THZ*4.135667696),
         ('raw', tr('√(eV/Å²/amu) (1.x raw values)'), 1.))


# ---- reading ------------------------------------------------------------------
def _nested(value):
    """Plain nested lists from a p4vasp Array (any depth)."""
    try:
        return [_nested(item) for item in value]
    except TypeError:
        return float(value)


def read(system):
    """dict(primitive, supercell (lattice rows Å, Cartesian positions Å), force_constants
    numpy [nprim, nsuper, 3, 3], masses (amu, primitive atoms), symbols) from a SystemPM."""
    import numpy as np
    structures = system.DOM.getElementsByTagName('structure')
    has_primitive = any(e.getAttribute('name') == 'primitive_cell' for e in structures)
    primitive = system.PRIMITIVE_STRUCTURE if has_primitive else None  # 1.x fails noisily without one
    if primitive is None or not len(primitive):
        raise ValueError(tr('vasprun.xml has no primitive cell (primitive_cell): use the result of a VASP phonon calculation (with force constants).'))
    supercell = system.INITIAL_STRUCTURE
    constants = system.FORCE_CONSTANTS
    if constants is None:
        raise ValueError(tr('vasprun.xml has no force constants (force_constants).'))
    fc = np.array(_nested(constants), dtype=float)
    if fc.ndim != 4 or fc.shape[0] != len(primitive) or fc.shape[1] != len(supercell) or fc.shape[2:] != (3, 3):
        raise ValueError(tr('The force-constant shape %s does not match %d atoms in the primitive cell and %d in the supercell.')
                         % (fc.shape, len(primitive), len(supercell)))
    masses, symbols = [], []
    for i in range(len(primitive)):
        record = primitive.getRecordForAtom(i)
        masses.append(float(record['mass']))
        symbols.append(str(record['element']).strip())

    def cell(structure):
        structure.correctScaling()  # lattice and positions in Å
        structure.setCarthesian()
        lattice = np.array([[float(v) for v in vector] for vector in structure.basis])
        positions = np.array([[float(v) for v in atom] for atom in structure])
        return lattice, positions
    p_lattice, p_positions = cell(primitive)
    s_lattice, s_positions = cell(supercell)
    return dict(primitive=(p_lattice, p_positions), supercell=(s_lattice, s_positions),
                force_constants=fc, masses=masses, symbols=symbols)


# ---- the 1.x model ------------------------------------------------------------
class Model:
    """PhononsCalculation with numpy: setup once, then frequencies along a path."""

    def __init__(self, data, tiny=1e-5):
        import numpy as np
        p_lattice, p_positions = data['primitive']
        s_lattice, s_positions = data['supercell']
        fc = -np.asarray(data['force_constants'], dtype=float)  # 1.x negates the file's values
        nprim, nsuper = fc.shape[:2]
        self.reciprocal = np.linalg.inv(p_lattice).T  # rows b_i with a_i·b_j = δ_ij (no 2π)
        s_fractional = np.linalg.solve(s_lattice.T, s_positions.T).T % 1.  # 1.x toUnitCell
        s_positions = s_fractional @ s_lattice
        p_fractional_of = np.linalg.solve(p_lattice.T, s_positions.T).T
        p_fractional = np.linalg.solve(p_lattice.T, p_positions.T).T
        species = np.zeros(nsuper, dtype=int)-1
        for mu in range(nprim):
            difference = p_fractional_of-p_fractional[mu]
            same = np.all(np.abs(difference-np.round(difference)) < tiny, axis=1)
            species[same & (species < 0)] = mu
        if (species < 0).any():
            raise ValueError(tr('%d supercell atoms do not match any primitive-cell atom.') % int((species < 0).sum()))
        own = np.abs(fc).sum(axis=(2, 3)).argmax(axis=1)  # 1.x: largest force constants = the atom itself
        masses_super = np.array(data['masses'])[species]
        shifts = np.array([[x, y, z] for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)]) @ s_lattice
        self.vectors = []  # per (μ, l): shortest vectors R_μ − R_l − shift, equal ones averaged
        for mu in range(nprim):
            origin = s_positions[own[mu]]
            row_vectors = []
            for l in range(nsuper):
                if l == own[mu]:
                    row_vectors.append(np.zeros((1, 3)))
                    continue
                candidates = origin-s_positions[l]-shifts
                lengths = np.linalg.norm(candidates, axis=1)
                row_vectors.append(candidates[np.abs(lengths-lengths.min()) < tiny])
            self.vectors.append(row_vectors)
        self.fc, self.species, self.own = fc, species, own
        self.nprim, self.nsuper = nprim, nsuper
        self.scale = 1./np.sqrt(masses_super[own][:, None]*masses_super[None, :])

    def dynamical_matrix(self, k_fractional):
        """D(k) as 1.x (k in reciprocal-lattice coordinates; 2π included here)."""
        import numpy as np
        k = 2*math.pi*np.asarray(k_fractional, dtype=float) @ self.reciprocal
        matrix = np.zeros((3*self.nprim, 3*self.nprim), dtype=complex)
        for mu in range(self.nprim):
            for l in range(self.nsuper):
                kappa = self.species[l]
                phase = np.exp(1j*(self.vectors[mu][l] @ k)).mean()
                matrix[3*mu:3*mu+3, 3*kappa:3*kappa+3] += self.fc[mu, l].T*phase*self.scale[mu, l]
        return matrix

    def frequencies(self, path):
        """ω (√(eV/Å²/amu), signed) for every k-point of path, bands ordered as 1.x."""
        import numpy as np
        result, last, delta = [], None, None
        for k in path:
            values = np.linalg.eigvals(self.dynamical_matrix(k))
            if np.abs(values.imag).max() > 1e-5*max(1., np.abs(values.real).max()):
                raise ValueError(tr('The dynamical matrix is not Hermitian (the force constants are faulty).'))
            values = list(values.real)
            if last is None:
                delta = [0.]*len(values)
            else:  # 1.x: follow each band by its value and its last change
                for j in range(len(values)):
                    best, index = float('inf'), j
                    for l in range(j, len(values)):
                        change = values[l]-last[j]
                        score = abs(change)+abs(change-delta[j])*100
                        if score < best:
                            best, index = score, l
                    values[index], values[j] = values[j], values[index]
                    delta[j] = values[j]-last[j]
            last = values
            result.append([math.copysign(math.sqrt(abs(v)), v) for v in values])
        return result


# ---- the path (DYNA) ----------------------------------------------------------
def default_path():
    return dict(comment='p4vasp phonon path', head='', coordinates='Reciprocal', size=51,
                segments=[['Γ', (0., 0., 0.), 'X', (0.5, 0., 0.)]])


def read_dyna(path, lattice=None):
    """Segments [label1, k1, label2, k2] (reciprocal coordinates) of a 1.x DYNA file.
    Cartesian files need the primitive lattice (rows) to convert, as 1.x does."""
    import numpy as np
    with open(path, errors='replace') as stream:
        lines = stream.read().splitlines()
    if len(lines) < 4:
        raise ValueError(tr('DYNA is too short.'))
    coordinates = lines[2].strip()
    size = int(lines[3].split()[0])
    segments, final = [], ''
    parts = [lines[i:i+3] for i in range(4, len(lines), 3)]
    for part in parts:
        if not part or not part[0].strip():
            continue
        label = part[0].split()[0].strip("'\"")
        if len(part) == 3 and part[1].strip() and part[2].strip():
            k1 = tuple(float(v) for v in part[1].split()[:3])
            k2 = tuple(float(v) for v in part[2].split()[:3])
            segments.append([label, k1, '', k2])
        else:
            final = label
    if not segments:
        raise ValueError(tr('DYNA has no path segments.'))
    for index in range(len(segments)-1):  # 1.x reads only the last end label; the next start names the end
        segments[index][2] = segments[index+1][0]
    segments[-1][2] = final
    if coordinates[:1].lower() in 'ck':
        if lattice is None:
            raise ValueError(tr('A DYNA in Cartesian coordinates needs the primitive cell.'))
        to_fractional = np.asarray(lattice, dtype=float)  # k_frac = A·k_cart (1.x convertToReciprocal)
        segments = [[a, tuple(to_fractional @ np.array(k1)), b, tuple(to_fractional @ np.array(k2))]
                    for a, k1, b, k2 in segments]
        coordinates = 'Reciprocal'
    return dict(comment=lines[0].strip(), head=lines[1].strip(), coordinates=coordinates, size=size,
                segments=segments)


def write_dyna(path, dyna):
    """The 1.x DYNA format (reciprocal coordinates)."""
    lines = [dyna.get('comment', ''), dyna.get('head', ''), 'Reciprocal', str(int(dyna['size']))]
    for label1, k1, label2, k2 in dyna['segments']:
        lines.append("'%s'  0.0" % label1)
        lines.append('%10.8f %10.8f %10.8f' % tuple(k1))
        lines.append('%10.8f %10.8f %10.8f' % tuple(k2))
    lines.append("'%s'  0.0" % dyna['segments'][-1][2])
    with open(path, 'w') as stream:
        stream.write('\n'.join(lines)+'\n')


def path_points(dyna, lattice):
    """(k-points, distance (1/Å, Cartesian, no 2π), ticks [(distance, label)]) along the path.
    size points per segment as 1.x; a jump between segments adds no distance (V2) and joins labels."""
    import numpy as np
    reciprocal = np.linalg.inv(np.asarray(lattice, dtype=float)).T
    n = max(2, int(dyna['size']))
    points, distance, ticks = [], [], []
    total, previous_end, previous_label = 0., None, None
    for label1, k1, label2, k2 in dyna['segments']:
        k1, k2 = np.array(k1, dtype=float), np.array(k2, dtype=float)
        length = float(np.linalg.norm((k2-k1) @ reciprocal))
        if not ticks:
            ticks.append((total, label1))
        elif not (np.allclose(previous_end, k1) and label1 == previous_label):  # a jump: X|U at one place
            ticks[-1] = (total, '%s|%s' % (ticks[-1][1], label1))
        for i in range(n):
            a = i/(n-1)
            points.append(tuple((1-a)*k1+a*k2))
            distance.append(total+a*length)
        total += length
        ticks.append((total, label2))
        previous_end, previous_label = k2, label2
    return points, distance, [(x, nice_label(label)) for x, label in ticks]


def nice_label(label):
    return '|'.join('Γ' if part.strip().upper() in ('G', 'GAMMA', 'Γ') else part for part in label.split('|'))
