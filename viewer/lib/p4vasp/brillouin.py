"""Brillouin zone and k-points for the V2 reciprocal-space view (numpy, no GTK).

1.x Analysis › View k-points opened a separate GLUT window (KpointsViewerApplet):
the first Brillouin zone (Wigner-Seitz cell of the reciprocal lattice, red), the
k-points of the calculation (green, only in its "supercell" mode), the reciprocal
lattice points around Γ (blue) and the phonon path of DYNA (orange). In V2
(user decision 2026-12-14) this is a display of the GL structure view, opened as a
tab from 分析; this module gives what it draws.

Units: reciprocal vectors b_i = 2π (A^-1)^T in 1/Å (2π included, as VASP
KSPACING and p4vasp.kpoints_mesh). k-points are reciprocal (fractional)
coordinates of the cell the calculation used; `cartesian` turns them into 1/Å.

Sources of k-points, first found wins: vasprun.xml (the list VASP used), IBZKPT,
KPOINTS (explicit list, line mode, or an automatic Γ / Monkhorst-Pack mesh, which
gives the full mesh before symmetry). Path: the line-mode KPOINTS (band path) or
DYNA (phonon path, reciprocal coordinates of the primitive cell).

1.x (since 1.2.0) uses parse_kpoints to draw the line-mode band path in its
Analysis › View k-points window.
"""
import itertools
import math
import os

import numpy as np

from p4vasp.i18n import tr

GAMMA = {'G', 'GAMMA', 'Γ', r'\GAMMA', 'GM'}
EPS = 1e-6


def reciprocal(cell):
    """Rows b_1, b_2, b_3 (1/Å, with 2π) of the lattice whose rows are a_1, a_2, a_3 (Å)."""
    cell = np.asarray(cell, dtype=float).reshape(3, 3)
    return 2*math.pi*np.linalg.inv(cell).T


def reduce_basis(basis):
    """A shorter basis of the same lattice (pairwise Gauss reduction, enough for the zone)."""
    b = np.array(basis, dtype=float)
    for _ in range(100):
        changed = False
        for i, j in itertools.permutations(range(3), 2):
            n = round(float(b[i] @ b[j])/float(b[j] @ b[j]))
            if n:
                b[i] -= n*b[j]
                changed = True
        if not changed:
            break
    return b


def _neighbours(basis, reach=2):
    combos = np.array([c for c in itertools.product(range(-reach, reach+1), repeat=3) if any(c)], dtype=float)
    return combos @ basis


def zone(basis):
    """First Brillouin zone of the lattice with rows `basis`.

    Returns dict(vertices (V,3), edges [(i, j)], faces [[vertex indices in order]],
    normals (F,3) = the reciprocal lattice vectors whose bisecting planes are faces).
    """
    reduced = reduce_basis(basis)
    vectors = _neighbours(reduced)
    scale = float(np.abs(reduced).max())
    tol = 1e-9*scale*scale
    halves = vectors/2
    # g is a face normal when g/2 is closer to Γ than to every other lattice point.
    faces = []
    for k, g in enumerate(vectors):
        others = np.delete(vectors, k, axis=0)
        if np.all(((halves[k]-others)**2).sum(axis=1) > (halves[k]**2).sum()+tol):
            faces.append(g)
    normals = np.asarray(faces)
    limits = (normals**2).sum(axis=1)/2
    points = []
    for a, b, c in itertools.combinations(range(len(normals)), 3):
        matrix = normals[[a, b, c]]
        if abs(np.linalg.det(matrix)) < 1e-9*scale**3:
            continue
        x = np.linalg.solve(matrix, limits[[a, b, c]])
        if np.all(normals @ x <= limits+1e-7*scale*scale):
            points.append(x)
    vertices = []
    for x in points:
        if not any(np.linalg.norm(x-v) < 1e-6*scale for v in vertices):
            vertices.append(x)
    vertices = np.asarray(vertices)
    on = np.abs(vertices @ normals.T-limits) < 1e-6*scale*scale  # (V, F): vertex lies on face
    edges = [(i, j) for i, j in itertools.combinations(range(len(vertices)), 2)
             if np.count_nonzero(on[i] & on[j]) >= 2]
    polygons = []
    for f, normal in enumerate(normals):
        members = np.nonzero(on[:, f])[0]
        centre = vertices[members].mean(axis=0)
        u = vertices[members[0]]-centre
        u /= np.linalg.norm(u)
        v = np.cross(normal/np.linalg.norm(normal), u)
        angles = [math.atan2(float((vertices[m]-centre) @ v), float((vertices[m]-centre) @ u)) for m in members]
        polygons.append([int(members[i]) for i in np.argsort(angles)])
    return dict(vertices=vertices, edges=edges, faces=polygons, normals=normals)


def fold(points, basis):
    """Cartesian points moved by reciprocal lattice vectors into the first zone (nearest to Γ)."""
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    reduced = reduce_basis(basis)
    candidates = np.vstack([np.zeros((1, 3)), _neighbours(reduced)])
    out = points.copy()
    for _ in range(4):  # far points (fractional coordinates beyond ±1) need a few steps
        distance = ((out[:, None, :]-candidates[None, :, :])**2).sum(axis=2)
        best = distance.argmin(axis=1)
        if not best.any():
            break
        out -= candidates[best]
    return out


def cartesian(fractional, basis):
    return np.asarray(fractional, dtype=float).reshape(-1, 3) @ np.asarray(basis, dtype=float)


def lattice_points(basis, reach=1):
    """Reciprocal lattice points around Γ, Γ excluded (1.x supercell mode, blue)."""
    return _neighbours(np.asarray(basis, dtype=float), reach)


# ---- reading k-points --------------------------------------------------------------------
def _label(text):
    text = text.strip().lstrip('!').strip()
    return 'Γ' if text.upper() in GAMMA else text


def parse_kpoints(text):
    """A KPOINTS file: dict(kind, points (fractional), weights, path, note).

    kind: 'explicit', 'line', 'mesh' or 'unsupported'. path: [(k1, k2, label1, label2)].
    """
    lines = text.splitlines()
    if len(lines) < 3:
        raise ValueError(tr('KPOINTS is too short.'))
    try:
        count = int(lines[1].split()[0])
    except (ValueError, IndexError):
        raise ValueError(tr('Line 2 of KPOINTS is not a number of k-points.'))
    mode = lines[2].strip()[:1].lower()
    if mode == 'l':
        if lines[3].strip()[:1].lower() in 'ck':
            return dict(kind='unsupported', points=np.zeros((0, 3)), weights=None, path=[],
                        note=tr('Line-mode KPOINTS in Cartesian coordinates is not shown; use reciprocal coordinates.'))
        ends = []
        for line in lines[4:]:
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                k = [float(v) for v in parts[:3]]
            except ValueError:
                continue
            label = line.split('!', 1)[1] if '!' in line else (parts[3] if len(parts) > 3 else '')
            ends.append((k, _label(label)))
        path = [(ends[i][0], ends[i+1][0], ends[i][1], ends[i+1][1]) for i in range(0, len(ends)-1, 2)]
        steps = max(count, 2)
        points = [np.asarray(a)+(np.asarray(b)-np.asarray(a))*t for a, b, _, _ in path for t in np.linspace(0, 1, steps)]
        return dict(kind='line', points=np.asarray(points).reshape(-1, 3), weights=None, path=path, note='')
    if count == 0:
        if mode in 'gm':
            try:
                mesh = [int(v) for v in lines[3].split()[:3]]
                shift = [float(v) for v in lines[4].split()[:3]] if len(lines) > 4 and lines[4].split() else [0., 0., 0.]
            except (ValueError, IndexError):
                raise ValueError(tr('KPOINTS has no readable N1 N2 N3 mesh.'))
            if len(mesh) < 3 or min(mesh) < 1 or np.prod(mesh) > 100000:
                raise ValueError(tr('KPOINTS has no readable N1 N2 N3 mesh.'))
            axes = []
            for n, s in zip(mesh, shift):
                offset = s+(.5 if mode == 'm' and n % 2 == 0 else 0.)
                values = (np.arange(n)+offset)/n
                axes.append(values-np.round(values))  # into [-0.5, 0.5]
            points = np.array(list(itertools.product(*axes)))
            return dict(kind='mesh', points=points, weights=None, path=[],
                        note=tr('%s mesh %d × %d × %d (all points, before symmetry)') % (
                            'Γ' if mode == 'g' else 'Monkhorst-Pack', *mesh))
        return dict(kind='unsupported', points=np.zeros((0, 3)), weights=None, path=[],
                    note=tr('Fully automatic KPOINTS (length) is not shown; open IBZKPT or vasprun.xml.'))
    if mode in 'ck':
        return dict(kind='unsupported', points=np.zeros((0, 3)), weights=None, path=[],
                    note=tr('KPOINTS in Cartesian coordinates is not shown; use IBZKPT or vasprun.xml.'))
    points, weights = [], []
    for line in lines[3:3+count]:
        parts = line.split()
        try:
            points.append([float(v) for v in parts[:3]])
            weights.append(float(parts[3]) if len(parts) > 3 else 1.)
        except (ValueError, IndexError):
            break
    if not points:
        raise ValueError(tr('KPOINTS lists no k-points.'))
    return dict(kind='explicit', points=np.asarray(points), weights=np.asarray(weights), path=[], note='')


def _read_text(path):
    with open(path, encoding='utf-8', errors='replace') as handle:
        return handle.read()


def read(document):
    """Everything the reciprocal view needs for a document. Worker thread.

    dict(cell, primitive (or None), points (fractional, of cell), weights, source,
    note, band_path, phonon_path) — paths are [(k1, k2, label1, label2)] in the
    reciprocal coordinates of cell (band) or of primitive (phonon).
    """
    cell = np.asarray(document['data']['cell'], dtype=float)
    folder = os.path.dirname(document['path']) if document.get('path') else document.get('folder')
    names = set(os.listdir(folder)) if folder and os.path.isdir(folder) else set()
    out = dict(cell=cell, primitive=None, points=np.zeros((0, 3)), weights=None, source=None, note='',
               band_path=[], phonon_path=[])
    system = None
    from p4vasp.SystemPM import XMLSystemPM
    if isinstance(document.get('system'), XMLSystemPM):
        system = document['system']
    elif 'vasprun.xml' in names:
        try:
            system = XMLSystemPM(os.path.join(folder, 'vasprun.xml'))
        except Exception:
            system = None
    if system is not None:
        try:
            listed = system.KPOINT_LIST
            if listed is not None and len(listed):
                out['points'] = np.asarray([[float(v) for v in k] for k in listed])
                weights = system.KPOINT_WEIGHTS
                out['weights'] = np.asarray([float(w) for w in weights]) if weights is not None else None
                out['source'] = 'vasprun.xml'
        except Exception:
            pass
        try:
            primitive = system.PRIMITIVE_STRUCTURE
            if primitive is not None and len(primitive):
                from p4vasp.mode_render import structure_data
                out['primitive'] = np.asarray(structure_data(primitive)['cell'], dtype=float)
        except Exception:
            pass
    kpoints = None
    if 'KPOINTS' in names:
        try:
            kpoints = parse_kpoints(_read_text(os.path.join(folder, 'KPOINTS')))
            out['band_path'] = kpoints['path']
        except ValueError as error:
            out['note'] = str(error)
    if out['source'] is None and 'IBZKPT' in names:
        try:
            ibz = parse_kpoints(_read_text(os.path.join(folder, 'IBZKPT')))
            if len(ibz['points']):
                out.update(points=ibz['points'], weights=ibz['weights'], source='IBZKPT', note=ibz['note'] or out['note'])
        except ValueError:
            pass
    if out['source'] is None and kpoints is not None:
        out.update(points=kpoints['points'], weights=kpoints['weights'], source='KPOINTS', note=kpoints['note'] or out['note'])
    elif kpoints is not None and kpoints['note'] and not out['note'] and kpoints['kind'] == 'unsupported':
        out['note'] = kpoints['note']
    if 'DYNA' in names and out['primitive'] is not None:
        try:
            from p4vasp.phonon_data import read_dyna
            dyna = read_dyna(os.path.join(folder, 'DYNA'), out['primitive'])
            out['phonon_path'] = [(np.asarray(k1, dtype=float), np.asarray(k2, dtype=float), _label(l1), _label(l2))
                                  for l1, k1, l2, k2 in dyna['segments']]
        except Exception:
            pass
    return out


def summary(data, basis, shape):
    """Text for the page: source, counts, |b_i|, zone faces and volume."""
    lengths = np.linalg.norm(basis, axis=1)
    lines = [tr('Reciprocal vectors |b1| %.4g, |b2| %.4g, |b3| %.4g 1/Å (with 2π); zone volume %.4g 1/Å³, %d faces, %d vertices') % (
        *lengths, abs(np.linalg.det(basis)), len(shape['faces']), len(shape['vertices']))]
    if data['source']:
        lines.append(tr('%d k-points from %s') % (len(data['points']), data['source']))
    else:
        lines.append(tr('No k-points found (vasprun.xml, IBZKPT or KPOINTS next to the structure)'))
    if data['note']:
        lines.append(data['note'])
    return '\n'.join(lines)


# ---- what the view draws ------------------------------------------------------------------
COLORS = dict(kpoint=(.18, .62, .32), gamma=(.25, .25, .3), special=(.95, .55, .1), lattice=(.25, .4, .85))
RADII = dict(kpoint=.15, gamma=.24, special=.24, lattice=.2)  # display units (zone radius 5)
ZONE_RADIUS = 5.


def scene(data, cell='structure', kpoints=True, folded=True, path='band', axes=True, lattice=False):
    """Display geometry for the reciprocal view (positions in display units: the zone radius is 5).

    Returns dict(basis, zone, scale, kinds, names, positions, colors, radii, edges,
    bonds (index pairs), labels [(index, text)], axes [(end, text)], info [text per point]).
    """
    lattice_cell = data['primitive'] if cell == 'primitive' and data.get('primitive') is not None else data['cell']
    basis = reciprocal(lattice_cell)
    shape = zone(basis)
    scale = ZONE_RADIUS/float(np.linalg.norm(shape['vertices'], axis=1).max())
    calc_basis = reciprocal(data['cell'])
    kinds, positions, info = [], [], []

    def add(kind, point, text):
        kinds.append(kind)
        positions.append([float(v)*scale for v in point])
        info.append(text)
        return len(kinds)-1

    add('gamma', (0., 0., 0.), 'Γ (0, 0, 0)')
    if lattice:
        for g in lattice_points(basis):
            add('lattice', g, tr('reciprocal lattice point %s') % fmt(np.linalg.solve(basis.T, g)))
    if kpoints and len(data['points']):
        cart = cartesian(data['points'], calc_basis)
        shown = fold(cart, basis) if folded else cart
        weights = data.get('weights')
        for n, (k, point) in enumerate(zip(data['points'], shown)):
            text = tr('k-point %d: %s') % (n+1, fmt(k))
            if weights is not None and n < len(weights):
                text += tr(', weight %.4g') % weights[n]
            add('kpoint', point, text)
    bonds, labels = [], []
    segments = data['band_path'] if path == 'band' else data['phonon_path'] if path == 'phonon' else []
    path_basis = calc_basis if path == 'band' else reciprocal(data['primitive']) if data.get('primitive') is not None else None
    if path_basis is not None:
        ends = {}
        for k1, k2, l1, l2 in segments:
            pair = []
            for k, label in ((k1, l1), (k2, l2)):
                point = cartesian(k, path_basis)[0]
                key = tuple(np.round(point, 6))
                if key not in ends:
                    ends[key] = add('special', point, '%s %s' % (label or '?', fmt(k)))
                    if label:
                        labels.append((ends[key], label))
                pair.append(ends[key])
            if pair[0] != pair[1]:
                bonds.append(tuple(pair))
    vertices = shape['vertices']*scale
    edges = [(vertices[i].tolist(), vertices[j].tolist()) for i, j in shape['edges']]
    arrows = [((basis[i]*scale).tolist(), 'b%s' % '₁₂₃'[i]) for i in range(3)] if axes else []
    return dict(basis=basis, zone=shape, scale=scale, kinds=kinds, positions=positions,
                colors=[COLORS[k] for k in kinds], radii=[RADII[k] for k in kinds], edges=edges,
                bonds=bonds, labels=labels, axes=arrows, info=info)


def fmt(k):
    return '(%s)' % ', '.join(('%.4f' % (float(v)+0.)).rstrip('0').rstrip('.') or '0' for v in k)
