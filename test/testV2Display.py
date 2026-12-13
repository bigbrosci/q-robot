"""V2 (GTK4) phase 2, structure group batch 1: display and selection.

Selection as in 1.x (Space on an atom, Shift+drag box toggles, Esc clears, text
expressions all / 0-9 / Cu, zero-based), per-tab state, show/hide selected atoms,
sphere size, perspective, cell repeats, and frames (initial / final / XDATCAR
trajectory with stepping and playback) keeping the camera.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 display and selection')
from p4vasp.gtk4 import Gdk, Gtk  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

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
FRAMES = [[(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0), (x, 0, .40+x/5), (x, 0, .44+x/5)] for x in (0., .05, .1, .15)]
work = Path(tempfile.mkdtemp(prefix='p4v-v2-display-'))
xdatcar = work/'md'/'XDATCAR'
xdatcar.parent.mkdir()
xdatcar.write_text(CELL+''.join('Direct configuration=%6d\n' % (n+1)+''.join('%g %g %g\n' % p for p in frame)
                                for n, frame in enumerate(FRAMES)))
poscar = work/'relax'/'POSCAR'
poscar.parent.mkdir()
poscar.write_text(CELL+'Direct\n'+''.join('%g %g %g\n' % p for p in FRAMES[0]))


def wait_loaded(window):
    for _ in range(200):
        pump(.05)
        if window.loading == 0:
            break
    pump(.3)
    view, size = window.current_view(), None  # Broadway may still resize the new tab: wait until it settles
    for _ in range(100):
        if view is None or (view.get_width(), view.get_height()) == size and size[0] > 0:
            break
        size = (view.get_width(), view.get_height())
        pump(.1)


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def center_of(view, atom):
    for i, point in zip(view.indices, view.display_positions()):
        if i == atom:
            x, y, _ = view.project(point)
            return x, y


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 820)
pump(.4)

# Without a structure the controls are off and the frame box is hidden.
assert not window.selection_entry.get_sensitive() and not window.frame_box.get_visible()

window.open_paths([str(poscar)]); wait_loaded(window)
view = window.current_view()
assert view.radius_factor*2 == window.sphere_scale.get_value()
assert not window.frame_box.get_visible(), 'POSCAR without CONTCAR has only the initial structure'

# Space on an atom toggles it; the panel and status show 'Cu: 1'.
view.set_view('top'); pump(.2)
x, y = center_of(view, 1)
view.pointer = (x, y)
assert view._key(None, Gdk.KEY_space, 0, 0) is True
assert view.selected_atoms() == [1]
assert window.selection_label.get_text() == '已选 1 个：Cu: 1', window.selection_label.get_text()
assert window.selection_entry.get_text() == '1'
view._key(None, Gdk.KEY_space, 0, 0)
assert view.selected_atoms() == []

# Shift+drag box toggles the atoms inside (as 1.x), Esc clears; Esc during a box only cancels it.
w, h = view.get_width(), view.get_height()
assert view.start_box(0, 0, 1, Gdk.ModifierType.SHIFT_MASK)
view.box[2:4] = [w, h]; view.finish_box()
assert view.selected_atoms() == [0, 1, 2, 3, 4, 5]
assert not view.start_box(0, 0, 1, 0), 'plain left drag is rotation, not a box'
view._key(None, Gdk.KEY_Escape, 0, 0)
assert view.selected_atoms() == []
view.start_box(0, 0, 1, Gdk.ModifierType.SHIFT_MASK)
view._key(None, Gdk.KEY_Escape, 0, 0)
assert view.box is None and view.selected_atoms() == []

# Text expressions (zero-based), applied with Enter; bad text gives a message.
window.selection_entry.set_text('Cu'); window.selection_entry.emit('activate'); pump()
assert view.selected_atoms() == [0, 1, 2, 3]
window.selection_entry.set_text('4-5'); window.selection_entry.emit('activate'); pump()
assert view.selected_atoms() == [4, 5] and window.selection_label.get_text() == '已选 2 个：C: 4 | O: 5'
shot(window, 'v2-selection.png')

# Show / hide selected atoms.
window.show_hide('hide'); assert view.hidden == {4, 5}
assert view.atom_at(*center_of(view, 4)) is None or view.atom_at(*center_of(view, 4))[0] != 4
window.show_hide('show'); assert view.hidden == set()
window.show_hide('show-only'); assert view.hidden == {0, 1, 2, 3}
window.show_hide('hide-only'); assert view.hidden == {4, 5}
window.show_hide('all'); assert view.hidden == set()

# Display options act on the current tab.
window.sphere_scale.set_value(3.); assert view.radius_factor == 1.5
window.perspective_switch.set_active(True); assert view.perspective
for spin, n in zip(window.repeat_spins, (2, 2, 1)):
    spin.set_value(n)
pump()
assert view.repeats == (2, 2, 1) and len(view.indices) > 6
window.clear_selection(); assert view.selected_atoms() == []

# A second tab has its own state; switching back restores the panel from the first tab.
window.open_paths([str(xdatcar)]); wait_loaded(window)
md = window.current_view()
assert md is not view and md.repeats == (1, 1, 1) and not md.perspective
assert window.repeat_spins[0].get_value() == 1 and not window.perspective_switch.get_active()

# Frames: initial / final / XDATCAR trajectory; stepping keeps the camera.
assert window.frame_box.get_visible()
assert [k for k, _ in window.frame_keys] == ['initial', 'final', 'sequence']
md.set_view('side'); md.zoom = 1.7
window.frame_choice.set_selected(2); pump()
assert md.frame == ('sequence', 0) and window.step_box.get_visible()
window.step_scale.set_value(2); pump()
assert md.frame == ('sequence', 2) and abs(md.positions[4][0]-.1*3.615) < 1e-9
assert md.zoom == 1.7 and window.step_label.get_text() == '3 / 4'
md.set_selection([(5, 0, 0, 0)]); window.step_scale.set_value(1); pump()
assert md.selected_atoms() == [5], 'selection survives a frame change'
window.frame_choice.set_selected(1); pump()
assert md.frame == ('final', 0) and abs(md.positions[4][0]-.15*3.615) < 1e-9 and not window.step_box.get_visible()
shot(window, 'v2-frames.png')

# Playback runs to the last step and stops; switching tabs stops it too.
window.toggle_play(); pump(.1)
assert md.frame[0] == 'sequence' and window.play_source is not None
pump(1.2)
assert md.frame == ('sequence', 3) and window.play_source is None
window.toggle_play(); pump(.1)
window.tabs.set_selected_page(window.tabs.get_nth_page(1)); pump(.3)
assert window.play_source is None and window.current_view() is view
assert window.repeat_spins[0].get_value() == 2 and window.perspective_switch.get_active()

# Ctrl+K reaches the new commands.
assert [c.label for c in window.search.search('只显示')] == ['只显示选中']
assert window.search.search('轨迹')[0].label == '播放轨迹'

assert not gtk4.gtk3_loaded(), 'GTK3 loaded in V2'
app.activate_action('quit', None); pump()
print('V2 display and selection: OK', flush=True)
