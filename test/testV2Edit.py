"""V2 (GTK4) phase 2, structure group batch 2: editing and saving.

The 编辑 page (1.x Build, Lattice, Multiply cell, Save system as, Export):
atom table edits, POSCAR text, selective flags, add / delete atoms, tidy-up
buttons, lattice parameters with crystal-system constraints, multiplying the
cell, view keys (Delete, arrows, Shift+arrows, Ctrl+drag), five-step undo /
redo, the changed-tab marker and close question, only the initial structure
editable, save as POSCAR, export trajectory as XDATCAR.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import math
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 editing and saving')
from p4vasp.gtk4 import Adw, Gdk  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp import structure_ops as ops  # noqa: E402
from p4vasp.Structure import Structure  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
CELL = """Cu CO
1.0
3.615 0 0
0 3.615 0
0 0 10.845
Cu C O
4 1 1
"""
FRAMES = [[(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0), (x, 0, .40+x/5), (x, 0, .44+x/5)] for x in (0., .05, .1)]
work = Path(tempfile.mkdtemp(prefix='p4v-v2-edit-'))
poscar = work/'relax'/'POSCAR'
poscar.parent.mkdir()
poscar.write_text(CELL+'Direct\n'+''.join('%g %g %g\n' % p for p in FRAMES[0]))
xdatcar = work/'md'/'XDATCAR'
xdatcar.parent.mkdir()
xdatcar.write_text(CELL+''.join('Direct configuration=%6d\n' % (n+1)+''.join('%g %g %g\n' % p for p in frame)
                                for n, frame in enumerate(FRAMES)))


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


def coords(structure, i):
    return [float(x) for x in structure[i]]


def close(a, b, tol=1e-6):
    return all(abs(x-y) <= tol for x, y in zip(a, b))


# ---- GTK-free operations ------------------------------------------------------------------
values = ops.lattice_parameters([(3, 0, 0), (-1.5, 3*math.sqrt(3)/2, 0), (0, 0, 5)])
assert ops.guess_system(values) == 'hexagonal', values
assert ops.constrain('rhombohedral', dict(a=2, b=9, c=9, alpha=60, beta=1, gamma=1)) == \
    dict(a=2, b=2, c=2, alpha=60, beta=60, gamma=60)
basis = ops.lattice_basis(3, 4, 5, 80, 85, 95)
back = ops.lattice_parameters(basis)
assert all(abs(back[k]-v) < 1e-9 for k, v in zip(ops.LATTICE_FIELDS, (3, 4, 5, 80, 85, 95))), back
for bad in ((0, 1, 1, 90, 90, 90), (1, 1, 1, 10, 10, 170), (1, 1, 1, 90, 90, 180)):
    try:
        ops.lattice_basis(*bad)
    except ValueError:
        pass
    else:
        raise AssertionError('accepted %r' % (bad,))
print('PASS lattice parameters, constraints and invalid cells')

app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 860)
pump(.4)
panel = window.edit_panel
window.show_struct_page('edit'); pump(.2)
assert not panel.undo_button.get_sensitive() and not panel.save_button.get_sensitive()
assert not panel.banner.get_revealed(), 'no tab: no banner'

window.open_paths([str(poscar)]); wait_loaded(window)
view = window.current_view()
document = window.current_document()
structure = document['structure']
page = window.tabs.get_selected_page()
assert view.editable and panel.element_entry.get_sensitive() and not panel.banner.get_revealed()
assert panel.store.get_n_items() == 6 and panel.rows[4][1] == 'C'
assert [c.get_title() for c in panel.table.get_columns()][2:5] == ['a', 'b', 'c'], 'direct coordinates'
assert not panel.columns[('flag', 0)].get_visible()
assert panel.crystal.get_selected() == 3, 'a = b, 90° angles: tetragonal'
assert not panel.export_button.get_visible(), 'POSCAR has no trajectory'
print('PASS edit page reads the opened structure (table, coordinates, lattice)')

# Table: coordinates, element, selection both ways.
assert window.edit('改坐标', lambda s: ops.set_coordinate(s, 5, 2, .5))
assert abs(coords(structure, 5)[2]-.5) < 1e-12 and page.get_title().startswith('● ')
assert abs(document['data']['positions'][5][2]-.5*10.845) < 1e-6, 'view data follows the structure'
assert panel.rows[5][2][2] == .5
panel.table_selection.select_item(1, True); pump(.1)
assert view.selected_atoms() == [1], 'table row selects the atom in the view'
view.set_selection([(2, 0, 0, 0), (3, 0, 0, 0)]); pump(.1)
bits = panel.table_selection.get_selection()
assert [bits.get_nth(i) for i in range(bits.get_size())] == [2, 3], 'view selection selects table rows'
assert not window.edit('改坐标', lambda s: ops.set_coordinate(s, 0, 0, float('nan')))
assert coords(structure, 0) == [0., 0., 0.], 'a failed edit leaves the structure as it was'
print('PASS table edits, failed edit rollback, table <-> view selection')

# Selective flags: F F F for the selected atoms, then one flag in the table.
panel.set_flags((0, 0, 0)); pump(.1)
assert structure.isSelective() and panel.selective.get_active()
assert [tuple(structure.selective[i]) for i in (2, 3, 4)] == [(0, 0, 0), (0, 0, 0), (1, 1, 1)]
assert panel.columns[('flag', 2)].get_visible() and document['data']['constrained'] == {2, 3}
panel.selective.set_active(False); pump(.1)
assert not structure.isSelective()
window.undo(); pump(.1)
assert structure.isSelective() and panel.selective.get_active(), 'undo brings the flags back'
print('PASS selective dynamics flags, switch and undo')

# Coordinates mode, add, delete.
panel.coordinates.set_selected(1); pump(.1)
assert structure.isCartesian() and abs(coords(structure, 1)[1]-3.615/2) < 1e-9
assert [c.get_title() for c in panel.table.get_columns()][2:5] == ['x', 'y', 'z']
panel.element_entry.set_text('h')
panel.add_atom(); pump(.1)
assert len(structure) == 7 and panel.rows[6][1] == 'H' and view.selected_atoms() == [6]
assert 'H' in document['data']['symbols']
panel.element_entry.set_text('O')
panel.add_atom(); pump(.1)
assert len(structure) == 8 and panel.rows[6][1] == 'O', 'existing species: appended to O'
panel.element_entry.set_text('Xyz1')
panel.add_atom(); pump(.1)
assert len(structure) == 8, 'bad element symbol is refused'
view.set_selection([(6, 0, 0, 0), (7, 0, 0, 0)])
panel.delete_selected(); pump(.1)
assert len(structure) == 6 and view.selected_atoms() == []
print('PASS cartesian switch, add atom (existing / new species / bad symbol), delete selected')

# View keys: arrows move along screen axes, Shift+arrows rotate, Delete deletes.
view.set_view('top'); pump(.1)
view.grab_focus()
view.set_selection([(4, 0, 0, 0)])
before = coords(structure, 4)
assert view.edit_key('Right', False)
pump(.1)
assert close(coords(structure, 4), [before[0]+.1, before[1], before[2]]), coords(structure, 4)
panel.step_spin.set_value(.5)
view.edit_key('Up', False); pump(.1)
assert close(coords(structure, 4), [before[0]+.1, before[1]+.5, before[2]])
panel.step_spin.set_value(.1)
view.set_selection([(4, 0, 0, 0), (5, 0, 0, 0)])
pair = [coords(structure, 4), coords(structure, 5)]
distance = math.dist(*pair)
view.edit_key('Left', True); pump(.1)
moved = [coords(structure, 4), coords(structure, 5)]
assert moved != pair and abs(math.dist(*moved)-distance) < 1e-9, 'rotation keeps the C-O distance'
# Ctrl+drag translates the selection along the screen.
view.set_selection([(5, 0, 0, 0)])
start = coords(structure, 5)
assert view.start_atom_drag(10, 10, 1, Gdk.ModifierType.CONTROL_MASK)
view.atom_drag_update(40, 0)
assert view.display_positions()[5] != document['data']['positions'][5], 'drag previews the move'
scale = view.atom_drag[1]
view.finish_atom_drag(40, 0); pump(.1)
assert close(coords(structure, 5), [start[0]+40/scale, start[1], start[2]], 1e-6), (coords(structure, 5), start)
assert not view.start_atom_drag(10, 10, 1, Gdk.ModifierType.CONTROL_MASK | Gdk.ModifierType.SHIFT_MASK)
view.set_selection([(0, 0, 0, 0)])
assert view._key(None, Gdk.KEY_Delete, 0, Gdk.ModifierType(0)), 'the key controller handles Delete'
pump(.1)
assert len(structure) == 5
print('PASS view keys: arrows, step size, Shift+arrows rotate, Ctrl+drag, Delete')

assert app.get_accels_for_action('win.undo') == ['<Control>z']
assert app.get_accels_for_action('win.redo') == ['<Shift><Control>z']
assert app.get_accels_for_action('win.save-as') == ['<Control>s']

# Undo / redo: five steps kept.
history = document['history']
assert len(history.undo) == 5
count = len(structure)
window.undo(); pump(.1)
assert len(structure) == count+1 and panel.redo_button.get_sensitive()
window.undo(True); pump(.1)
assert len(structure) == count
for _ in range(6):
    window.undo()
assert not history.undo and panel.undo_button.get_sensitive() is False
print('PASS undo / redo (five steps)')

# POSCAR text mode.
panel.atom_stack.set_visible_child_name('text'); pump(.1)
buffer = panel.textview.get_buffer()
text = buffer.get_text(*buffer.get_bounds(), True)
assert 'Cartesian' in text or 'Direct' in text
buffer.set_text(CELL+'Direct\n'+''.join('%g %g %g\n' % p for p in FRAMES[1]))
panel.atom_stack.set_visible_child_name('table'); pump(.1)
assert len(structure) == 6 and not structure.isSelective(), 'switching to the table applies the text'
assert close(coords(structure, 4), [.05, 0, .41]) and structure.isDirect()
panel.atom_stack.set_visible_child_name('text'); pump(.1)
buffer.set_text('not a POSCAR')
assert not panel.apply_text() and len(structure) == 6
panel.fill_text()
panel.atom_stack.set_visible_child_name('table'); pump(.1)
print('PASS POSCAR text apply and bad text refused')

# Tidy-up, lattice and multiply.
window.edit('移回晶胞内', lambda s: s.toUnitCell())
panel.crystal.set_selected([k for k, _, _ in ops.CRYSTAL_SYSTEMS].index('cubic')); pump(.1)
assert panel.lattice_spins['c'].get_value() == panel.lattice_spins['a'].get_value()
assert not panel.lattice_spins['c'].get_sensitive() and panel.lattice_spins['a'].get_sensitive()
panel.lattice_spins['a'].set_value(4.0); pump(.1)
panel.apply_lattice(); pump(.1)
cell = ops.lattice_parameters(structure.basis)
assert all(abs(cell[k]-4.) < 1e-9 for k in 'abc'), cell
panel.multiply_spins[0].set_value(2)
panel.multiply_spins[1].set_value(2)
panel.multiply(); pump(.1)
assert len(structure) == 24 and abs(ops.lattice_parameters(structure.basis)['a']-8.) < 1e-9
for row, values in zip(panel.matrix_spins, ((1, 1, 0), (-1, 1, 0), (0, 0, 1))):
    for spin, value in zip(row, values):
        spin.set_value(value)
panel.multiply_matrix(); pump(.1)
assert len(structure) == 48, len(structure)
print('PASS to unit cell, cubic lattice apply, multiply 2x2x1 and by matrix')
shot(window, 'v2-edit.png')
scroller = panel.get_last_child()
adjustment = scroller.get_vadjustment()
adjustment.set_value(adjustment.get_upper())
shot(window, 'v2-edit-lattice.png')
adjustment.set_value(0)

# Saving: POSCAR clears the marker; the saved file reads back.
target = work/'saved'/'POSCAR'
target.parent.mkdir()
assert window.save_to(str(target))
assert not page.get_title().startswith('● ') and not document['modified']
saved = Structure()
saved.read(str(target))
assert len(saved) == 48 and [r.element for r in saved.info][:2] == ['Cu', 'C']
dialog = window._save_dialog('另存为 POSCAR', 'POSCAR', lambda path: None)
assert dialog.get_initial_name() == 'POSCAR'
print('PASS save as POSCAR (marker cleared, file reads back)')

# Close question for a changed tab: cancel keeps it, discard closes it.
window.edit('删除', lambda s: s.remove([0]))
window.activate_action('win.close-tab', None); pump(.2)
assert isinstance(window.close_dialog, Adw.AlertDialog) and window.tabs.get_n_pages() == 2
window.close_dialog.emit('response', 'cancel')
window.close_dialog.force_close(); pump(.2)
assert window.tabs.get_n_pages() == 2 and window.unsaved() == [document['title']]

# Trajectory: only the initial frame is editable; save a step; export XDATCAR.
window.open_paths([str(xdatcar)]); wait_loaded(window)
md = window.current_view()
assert panel.export_button.get_visible()
window.show_frame('sequence', 2); pump(.1)
assert not md.editable and panel.banner.get_revealed() and not panel.element_entry.get_sensitive()
shot(window, 'v2-edit-step.png')
md.set_selection([(4, 0, 0, 0)])
assert not md.edit_key('Delete', False), 'no edits on a trajectory step'
assert not window.edit('删除', lambda s: s.remove([0]))
step = work/'md'/'POSCAR_step3'
assert window.save_to(str(step))
saved = Structure()
saved.read(str(step))
assert close(coords(saved, 4), [.1, 0., .42], 1e-6)
assert not window.export_to(str(xdatcar)), 'the source XDATCAR is not overwritten'
exported = work/'md'/'XDATCAR_p4vasp'
assert window.export_to(str(exported))
text = exported.read_text()
assert text.count('Direct configuration=') == 3 and text.splitlines()[5].split() == ['Cu', 'C', 'O']
reread = documents.load(str(exported))
assert dict((k, c) for k, _, c in reread['frames'])['sequence'] == 3, 'p4vasp reads the export back'
window.show_frame('initial', 0); pump(.1)
assert md.editable and not panel.banner.get_revealed()
shot(window, 'v2-edit-trajectory.png')
print('PASS trajectory: only initial editable, save a step, export XDATCAR and read it back')

# Quitting with a changed tab asks first.
dialog = app.close_all(); pump(.2)
assert isinstance(dialog, Adw.AlertDialog) and app.window is not None
dialog.emit('response', 'cancel')
dialog.force_close(); pump(.2)
assert window.get_visible()
dialog = app.close_all(); pump(.2)
dialog.emit('response', 'discard'); pump(.3)
assert app.window is None
print('PASS unsaved edits: close-tab and quit ask first')
print('V2 editing and saving: OK')
