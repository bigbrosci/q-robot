"""Per-atom arrows for the V2 structure view (1.x Control › Arrows), no GTK.

Kinds, as in the 1.x Structure window:
  'forces'       forces of the shown ionic step (vasprun.xml only), eV/Å
  'from_initial' Step − Initial: shown frame minus the initial structure, Å
  'to_final'     Final − Step: final structure minus the shown frame, Å
Displacements use the nearest periodic image (an atom that crossed the cell
boundary gives its short real step; 1.x subtracted wrapped positions). Forces of
the final structure are those of the last ionic step (1.x showed the first).
"""
import math

KINDS = ('forces', 'from_initial', 'to_final')


def _forces(document):
    system = document.get('system')
    if system is None or type(system).__name__ != 'XMLSystemPM':
        return None
    try:
        forces = system.FORCES_SEQUENCE_L
        return forces if forces is not None and len(forces) else None
    except Exception:
        return None


def available(document):
    """Arrow kinds this document can show, in KINDS order."""
    keys = {key for key, _, _ in document.get('frames', ())}
    kinds = []
    if _forces(document) is not None:
        kinds.append('forces')
    if keys - {'initial'}:
        kinds.append('from_initial')
    if 'final' in keys:
        kinds.append('to_final')
    return kinds


def _minimum_image(delta, cell):
    """Shortest periodic equivalent of each Cartesian difference (cell rows are lattice vectors)."""
    import numpy
    delta = numpy.asarray(delta, dtype=float).reshape(-1, 3)
    cell = numpy.asarray(cell, dtype=float)
    try:
        fractional = delta @ numpy.linalg.inv(cell)
    except numpy.linalg.LinAlgError:
        return delta
    fractional -= numpy.round(fractional)
    return fractional @ cell


def vectors(document, key, step, kind, frame_data):
    """[(x, y, z)] per atom for the frame (key, step), or None when not available.

    frame_data(document, key, step) returns the display data of a frame
    (gtk4.documents.frame_data: Cartesian 'positions' and 'cell').
    """
    if kind not in KINDS or kind not in available(document):
        return None
    if kind == 'forces':
        forces = _forces(document)
        index = {'initial': 0, 'final': len(forces)-1}.get(key, step)
        if not 0 <= index < len(forces):
            return None
        return [tuple(float(row[k]) for k in range(3)) for row in forces[index]]
    shown = frame_data(document, key, step)
    other = frame_data(document, 'initial' if kind == 'from_initial' else 'final', 0)
    count = min(len(shown['positions']), len(other['positions']))
    a, b = (shown, other) if kind == 'to_final' else (other, shown)  # result is b − a
    delta = [[q-p for p, q in zip(a['positions'][i], b['positions'][i])] for i in range(count)]
    return [tuple(float(v) for v in row) for row in _minimum_image(delta, shown['cell'])] if count else []


def largest(arrows, hidden=()):
    """(length, atom) of the longest arrow of a shown atom, or None."""
    best = None
    for i, vector in enumerate(arrows or ()):
        if i in hidden:
            continue
        length = math.sqrt(sum(v*v for v in vector))
        if best is None or length > best[0]:
            best = (length, i)
    return best
