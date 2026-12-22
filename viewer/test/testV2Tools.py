"""V2 (GTK4) phase 2, structure group batch 3: measure, rotate, move.

测量 (1.x Measure): Z-matrix and distance table of the selected atoms in pick
order, periodic copies as circled, signed dihedral, any frame, copy as text.
旋转 (1.x Rotate atoms): group from the selection, centre / axis points from
first / last / average / mass centre, axis presets, right-hand rotation.
移动 (1.x Move atoms): start / end points, move and copy, undo, only the
initial structure editable.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import math
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 measure, rotate, move')
from p4vasp.gtk4 import Gdk  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp import geometry_tools as tools  # noqa: E402
from p4vasp.Structure import physical_geometry  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
# H2O2-like chain across the cell boundary: H1-O3 near x = 9.5, bonded to the copy of O2-H0 at x + 10.
CELL = """chain
1.0
10 0 0
0 10 0
0 0 10
H O
2 2
Cartesian
"""
ATOMS = [(1.0, 1.0, 5.0), (9.0, 0.0, 6.0), (0.5, 0.0, 5.0), (9.5, 0.0, 5.0)]  # H H O O
COPY = (10., 0., 0.)
work = Path(tempfile.mkdtemp(prefix='p4v-v2-tools-'))
poscar = work/'chain'/'POSCAR'
poscar.parent.mkdir()
poscar.write_text(CELL+''.join('%g %g %g\n' % p for p in ATOMS))
xdatcar = work/'md'/'XDATCAR'
xdatcar.parent.mkdir()
xdatcar.write_text("""CO
1.0
10 0 0
0 10 0
0 0 10
C O
1 1
"""+''.join('Direct configuration=%6d\n0.5 0.5 0.5\n0.5 0.5 %g\n' % (n+1, .5+d) for n, d in enumerate((.113, .12, .13))))


def wait_loaded(window):
    for _ in range(200):
        pump(.05)
        if window.loading == 0:
            break
    pump(.3)


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def close(a, b, tol=1e-6):
    return all(abs(x-y) <= tol for x, y in zip(a, b))


def physical(structure, i):
    return physical_geometry(structure)[0][i]


# ---- GTK-free ---------------------------------------------------------------------------------
a, b, c = [0, 1, 0], [0, 0, 0], [1, 0, 0]
assert tools.dihedral(a, b, c, [1, -1, 0]) == 180. and tools.dihedral(a, b, c, [1, 1, 0]) == 0.
assert abs(tools.dihedral(a, b, c, [1, 0, 1])-90.) < 1e-9 and abs(tools.dihedral(a, b, c, [1, 0, -1])+90.) < 1e-9
assert tools.angle(a, b, b) is None and tools.dihedral(a, b, c, [2, 0, 0]) is None
assert tools.reference_point([[0, 0, 0], [2, 0, 0]], [1., 3.], 'mass') == [1.5, 0., 0.]
try:
    tools.reference_point([[0, 0, 0]], [None], 'mass')
except ValueError:
    pass
else:
    raise AssertionError('mass centre without masses')
print('PASS distances, angles, signed dihedrals, reference points')

app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 860)
pump(.4)
measure, rotate, move = window.measure_page, window.rotate_page, window.move_page
window.show_struct_page('measure'); pump(.2)
assert measure.result.get_text() == '未打开结构' and not measure.copy_button.get_sensitive()

window.open_paths([str(poscar)]); wait_loaded(window)
view = window.current_view()
document = window.current_document()
structure = document['structure']

# Pick order and periodic copies: with two cells along a, O2 and H0 are circled at their copies (x + 10).
window.repeat_spins[0].set_value(2); pump(.1)
assert view.repeats == (2, 1, 1)


def pick(order, marks):
    view.set_selection(order)
    view.marked_images = {i: view.offset_key(COPY) for i in marks}
    view.set_selection(order); pump(.1)


view.set_selection([(0, 0, 0, 0), (2, 0, 0, 0)]); pump(.1)
assert measure.result.get_text() == '距离 H0–O2 = %.4f Å' % math.dist(ATOMS[0], ATOMS[2]), measure.result.get_text()
pick([(3, 0, 0, 0), (2, 0, 0, 0)], [2])
images = view.selected_images()
assert images[1][0] == 2 and close(tools.image_points(view.data['positions'], images)[1], [10.5, 0, 5])
assert measure.result.get_text() == '距离 O3–O2 = 1.0000 Å', measure.result.get_text()
measure.slab.set_active(True)
assert '1.000 Å' in measure.surface.get_text() and '100.000 Å²' in measure.surface.get_text(), measure.surface.get_text()
measure.slab.set_active(False)
# H1-O3-O2'-H0' chain in pick order: Z-matrix rows and the dihedral.
pick([(1, 0, 0, 0), (3, 0, 0, 0), (2, 0, 0, 0), (0, 0, 0, 0)], [2, 0])
points = tools.image_points(view.data['positions'], view.selected_images())
assert close(points[2], [10.5, 0, 5]) and close(points[3], [11, 1, 5]), points
rows = tools.zmatrix(points)
assert abs(rows[1][0]-math.sqrt(1.25)) < 1e-9 and abs(rows[2][0]-1.) < 1e-9 and rows[0] == (None, None, None)
assert abs(rows[2][1]-tools.angle(*points[:3])) < 1e-12 and rows[3][2] is not None
expected = tools.dihedral(*points)
assert abs(abs(expected)-90.) < 1e-9, expected  # H1 along +z, H0' along +y around the O-O axis
assert measure.result.get_text() == '二面角 H1–O3–O2–H0 = %.2f°' % expected
assert measure.text.splitlines()[0] == '原子\t距离 (Å)\t角 (°)\t二面角 (°)' and len(measure.text.splitlines()) == 5
measure.kind.set_selected(1); pump(.1)
assert measure.text.splitlines()[0].split('\t') == ['原子', '1 H', '3 O', '2 O', '0 H']
measure.copy(); pump(.1)
clipboard = Gdk.Display.get_default().get_clipboard()
got = []
clipboard.read_text_async(None, lambda c, r: got.append(c.read_text_finish(r)))
for _ in range(20):
    pump(.05)
    if got:
        break
assert got and got[0] == measure.text, got
shot(window, 'v2-measure.png')
measure.kind.set_selected(0)
print('PASS measure: pick order, picked copies, Z-matrix, distance table, copy')

# Rotate the OH group (O2, H0) 90° about the O2-O3' axis (x) around O2.
window.show_struct_page('rotate'); pump(.1)
assert rotate.rotate() is False, 'no group yet'
view.set_selection([])  # forget the picked copies
view.set_selection([(2, 0, 0, 0), (0, 0, 0, 0)])
assert rotate.group.take() and '2 个' in rotate.group.label.get_text()
assert rotate.center.take('first')
assert close(rotate.center.get(''), [.5, 0, 5])
view.set_selection([(3, 0, 0, 0)])
assert rotate.target.take('first')
assert close([float(e.get_text()) for e in rotate.axis], [9., 0., 0.]), [e.get_text() for e in rotate.axis]
rotate.set_axis('x')
assert [float(e.get_text()) for e in rotate.axis] == [1., 0., 0.]
rotate.set_axis('c')
assert [float(e.get_text()) for e in rotate.axis] == [0., 0., 10.]
rotate.set_axis('x')
rotate.angle.set_value(90.)
before_o = physical(structure, 2)
assert rotate.rotate()
h = physical(structure, 0)
# H0 relative to O2 was (0.5, 1, 0); +90° about +x turns y into z.
assert close(h, [1., 0., 6.]), h
assert close(physical(structure, 2), before_o), 'the centre atom stays'
assert window.tabs.get_selected_page().get_title().startswith('● ')
window.undo(); pump(.1)
assert close(physical(structure, 0), [1., 1., 5.])
# The same rotation done on the picked copies (x + 10) moves the stored atoms the same way.
pick([(2, 0, 0, 0), (0, 0, 0, 0)], [2, 0])
rotate.group.take()
rotate.center.take('first')
assert close(rotate.center.get(''), [10.5, 0, 5])
assert close([float(e.get_text()) for e in rotate.axis], [-1., 0., 0.]), 'axis follows the centre'
rotate.set_axis('x')
assert rotate.rotate() and close(physical(structure, 0), [1., 0., 6.])
window.undo(); pump(.1)
view.set_selection([])
rotate.center.take('mass')
center = rotate.center.get('')
masses = view.data['masses']
assert close(center, [(masses[2]*10.5+masses[0]*11.)/(masses[0]+masses[2]), masses[0]/(masses[0]+masses[2]), 5.])
print('PASS rotate: group, centre and axis points, axis presets, right-hand rule, undo')

# Move: start = O2 (first of group), end = O3's circled copy; then copy.
window.show_struct_page('move'); pump(.1)
view.set_selection([(2, 0, 0, 0), (0, 0, 0, 0)])
move.group.take()
move.start.take('first')
pick([(3, 0, 0, 0)], [])
move.end.take('first')
assert close([float(e.get_text()) for e in move.vector], [9., 0., 0.])
move.vector[0].set_text('-1')
move.vector[2].set_text('2')
assert move.move()
assert close(physical(structure, 2), [-.5, 0., 7.]) and close(physical(structure, 0), [0., 1., 7.])
assert move.move(copy=True)
assert len(structure) == 6 and view.selected_atoms() == [2, 5], view.selected_atoms()
assert close(physical(structure, 2), [-1., 1., 9.]) and close(physical(structure, 5), [-1.5, 0., 9.])
assert move.group.images == [] and move.move() is False
window.undo(); pump(.1)
assert len(structure) == 4
shot(window, 'v2-move.png')
print('PASS move: start / end points, move, copy (copies selected), undo')

# Trajectory: measure any frame, rotate / move only the initial structure.
window.open_paths([str(xdatcar)]); wait_loaded(window)
md = window.current_view()
md.set_selection([(0, 0, 0, 0), (1, 0, 0, 0)])
window.show_struct_page('measure')
assert measure.result.get_text() == '距离 C0–O1 = 1.1300 Å', measure.result.get_text()
window.show_frame('sequence', 2); pump(.1)
assert measure.result.get_text() == '距离 C0–O1 = 1.3000 Å', measure.result.get_text()
window.show_struct_page('move'); pump(.1)
assert move.banner.get_revealed() and not move.move_button.get_sensitive()
assert not rotate.rotate_button.get_sensitive() and rotate.banner.get_revealed()
assert move.group.label.get_text() == '（未取）', 'group belongs to the other tab'
shot(window, 'v2-move-step.png')
window.show_frame('initial', 0); pump(.1)
assert not move.banner.get_revealed() and move.move_button.get_sensitive()
print('PASS trajectory: measure follows the frame; rotate / move only on the initial structure')

print('V2 measure, rotate, move: OK')
