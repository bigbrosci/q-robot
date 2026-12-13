"""V2 Cairo structure view: the 1.x renderer (p4vasp.mode_render) in a GTK4 DrawingArea.

Mouse and keys as in 1.x Show: left drag rotates, Ctrl+left spins about the view
axis, middle drag pans, right drag (or the wheel) zooms; Space toggles the atom
under the pointer, Shift+left drag toggles the atoms in a box, Esc cancels the
box or clears the selection. Each tab keeps its own selection (zero-based).
This is the Cairo fallback; the GLArea view comes in phase 3.
"""
import math

from p4vasp.gtk4 import Gdk, Gtk
from p4vasp.mode_render import ModeRenderer, _multiply, _show_rotation
from p4vasp.Selection import Selection
from p4vasp.selection_render import SelectionRenderer

IDENTITY = ((1., 0., 0.), (0., 1., 0.), (0., 0., 1.))
# Rows are the screen x, screen y and depth axes in Cartesian coordinates.
VIEWS = {
    'top': IDENTITY,                                       # 俯视: look down -z, see the xy plane
    'front': ((1., 0., 0.), (0., 0., 1.), (0., -1., 0.)),  # 正视: look along +y, see xz
    'side': ((0., 1., 0.), (0., 0., 1.), (1., 0., 0.)),    # 侧视: look along -x, see yz
    'default': _multiply(_show_rotation(.3, 0), _show_rotation(0, -.4)),
}


class StructureView(SelectionRenderer, ModeRenderer, Gtk.DrawingArea):
    def __init__(self):
        super().__init__()
        self.init_view_state()
        from p4vasp.viewer_style import structure_radius_factor
        self.radius_factor = structure_radius_factor()  # Settings › default sphere size, as in 1.x
        self.default_zoom = 2.
        self.selected = Selection(index_base=0)
        self.marked_images = {}
        self.box = None
        self.pointer = None
        self.on_selection = None  # callable(view) after the selection changes
        self.set_hexpand(True)
        self.set_vexpand(True)
        self.set_focusable(True)
        self.set_size_request(250, 230)
        self.set_draw_func(lambda area, cr, width, height: self.on_draw(area, cr))
        drag = Gtk.GestureDrag(button=0)
        drag.connect('drag-begin', self._begin)
        drag.connect('drag-update', self._update)
        drag.connect('drag-end', self._end)
        drag.connect('cancel', lambda *_: self.cancel_drag())
        self.add_controller(drag)
        scroll = Gtk.EventControllerScroll(flags=Gtk.EventControllerScrollFlags.VERTICAL)
        scroll.connect('scroll', self._scroll)
        self.add_controller(scroll)
        motion = Gtk.EventControllerMotion()
        motion.connect('enter', lambda c, x, y: self._pointer(x, y))
        motion.connect('motion', lambda c, x, y: self._pointer(x, y))
        motion.connect('leave', lambda c: self._pointer(None, None))
        self.add_controller(motion)
        keys = Gtk.EventControllerKey()
        keys.connect('key-pressed', self._key)
        self.add_controller(keys)

    def _pointer(self, x, y):
        self.pointer = None if x is None else (x, y)

    # The shared renderer asks for the allocation like GTK3 did.
    def get_allocated_width(self):
        return self.get_width()

    def get_allocated_height(self):
        return self.get_height()

    def start_drag(self, x, y, button, state):
        """Begin a camera drag; False when the gesture is not a camera move."""
        if not self.data or button not in (1, 2, 3):
            return False
        if button == 1 and state & Gdk.ModifierType.SHIFT_MASK:
            return False  # selection in 1.x Show, never rotation
        spin = button == 1 and state & Gdk.ModifierType.CONTROL_MASK
        mode = 'spin' if spin else {1: 'rotate', 2: 'pan', 3: 'zoom'}[button]
        self.drag = (x, y, button, mode, self.rotation, self.pan, self.zoom)
        return True

    def _begin(self, gesture, x, y):
        self.grab_focus()
        self.pointer = (x, y)
        button, state = gesture.get_current_button(), gesture.get_current_event_state()
        if self.start_box(x, y, button, state):
            gesture.set_state(Gtk.EventSequenceState.CLAIMED)
        elif self.start_drag(x, y, button, state):
            gesture.set_state(Gtk.EventSequenceState.CLAIMED)
            self.grab_focus()
        else:
            gesture.set_state(Gtk.EventSequenceState.DENIED)

    def _update(self, gesture, dx, dy):
        if self.box is not None:
            self.box[2:4] = [self.box[0]+dx, self.box[1]+dy]
            self.queue_draw()
        elif self.drag is not None:
            self.drag_update(self.drag[0]+dx, self.drag[1]+dy)

    def _end(self, gesture, dx, dy):
        if self.box is not None:
            self.box[2:4] = [self.box[0]+dx, self.box[1]+dy]
            self.finish_box()
        elif self.drag is not None:
            self.drag_update(self.drag[0]+dx, self.drag[1]+dy)
            self.drag = None
            self.queue_draw()

    def cancel_drag(self):
        self.drag = None
        self.box = None
        self.queue_draw()

    # ---- selection (1.x rules: Space, Shift+drag box, Esc) ---------------------------
    def start_box(self, x, y, button, state):
        if not self.data or button != 1 or not state & Gdk.ModifierType.SHIFT_MASK:
            return False
        self.box = [x, y, x, y, self.get_width(), self.get_height()]
        self.queue_draw()
        return True

    def finish_box(self):
        x0, y0, x1, y1, w, h = self.box
        self.box = None
        if self.data and (w, h) == (self.get_width(), self.get_height()) and abs(x1-x0) >= 3 and abs(y1-y0) >= 3:
            picked, images = self.atoms_in_box(x0, y0, x1, y1, w, h)
            self.toggle(picked, images)
        self.queue_draw()

    def toggle_at(self, x, y):
        hit = self.atom_at(x, y)
        if hit:
            atom, key = hit
            self.toggle([atom], {atom: key})
        return hit

    def _key(self, controller, keyval, keycode, state):
        if state & (Gdk.ModifierType.CONTROL_MASK | Gdk.ModifierType.ALT_MASK | Gdk.ModifierType.META_MASK):
            return False
        name = Gdk.keyval_name(keyval)
        if name == 'Escape':
            if self.box is not None:
                self.cancel_drag()
            else:
                self.set_selection([])
            return True
        if name == 'space' and self.data and self.pointer is not None and self.box is None:
            self.toggle_at(*self.pointer)
            return True
        return False

    def set_selection(self, atoms):
        kept = {atom[0] if isinstance(atom, (tuple, list)) else atom for atom in atoms}
        self.marked_images = {i: key for i, key in self.marked_images.items() if i in kept}
        self.selected.setSelection(atoms)
        self.queue_draw()
        if self.on_selection is not None:
            self.on_selection(self)

    def selected_atoms(self):
        return sorted(set(self.selected.getAtoms()))

    def select_text(self, text, structure):
        """Apply a 1.x selection expression (all, 0-9, Cu, …; zero-based)."""
        selection = Selection(index_base=0)
        selection.decode(text, structure)
        self.marked_images = {}
        self.set_selection([(i, 0, 0, 0) for i in dict.fromkeys(selection.getAtoms()) if 0 <= i < len(self.positions)])

    def selection_text(self, structure):
        atoms = self.selected_atoms()
        return Selection([(i, 0, 0, 0) for i in atoms], index_base=0).encode(structure).strip() if atoms else ''

    # ---- show / hide (1.x Show/hide atoms) --------------------------------------------
    def show_hide(self, mode):
        """show / hide / show-only / hide-only the selected atoms, or show all."""
        chosen = set(self.selected_atoms())
        everything = set(range(len(self.positions)))
        self.hidden = {'show': self.hidden-chosen, 'hide': self.hidden | chosen,
                       'show-only': everything-chosen, 'hide-only': set(chosen),
                       'all': set()}[mode]
        self.queue_draw()

    # ---- frames ---------------------------------------------------------------------------
    def show_frame(self, data):
        """Replace the displayed frame but keep the camera, repeats, hidden atoms and selection."""
        camera = (self.rotation, self.pan, self.zoom, getattr(self, 'center', None), getattr(self, 'extent', None))
        repeats, hidden, selected, marked = self.repeats, set(self.hidden), list(self.selected), dict(self.marked_images)
        self.set_data(data)
        if repeats != (1, 1, 1):
            self.set_repeats(repeats)
        self.rotation, self.pan, self.zoom, center, extent = camera
        if center is not None:
            self.center, self.extent = center, extent
        count = len(self.positions)
        self.hidden = {i for i in hidden if i < count}
        self.selected.setSelection([a for a in selected if a[0] < count])
        self.marked_images = {i: k for i, k in marked.items() if i < count}
        self.queue_draw()

    def set_repeat_counts(self, repeats):
        if self.data and tuple(repeats) != self.repeats:
            self.set_repeats(tuple(repeats))
            self.zoom = self.default_zoom
            self.queue_draw()

    def set_sphere_size(self, size):
        """Sphere size multiplier as in 1.x (1×–3×; radius factor = size/2)."""
        self.radius_factor = size/2.
        self.queue_draw()

    def set_perspective(self, value):
        self.perspective = bool(value)
        self.queue_draw()

    def on_draw(self, widget, cr):
        super().on_draw(widget, cr)
        if self.data:
            self.draw_selection(cr)
        return False

    def zoom_by(self, amount):
        self.zoom = math.exp(max(math.log(.1), min(math.log(10.), math.log(self.zoom)-amount*math.log(1.12))))
        self.settle_soon()
        self.queue_draw()

    def _scroll(self, controller, dx, dy):
        if not self.data or not dy or self.box is not None:
            return False
        self.zoom_by(dy)
        return True

    def show_structure(self, data):
        self.set_data(data)
        self.queue_draw()

    def set_view(self, name):
        """俯视 / 正视 / 侧视 / default orientation; keeps zoom, recentres."""
        self.rotation = VIEWS[name]
        self.pan = (0., 0., 0.)
        self.queue_draw()

    def fit_view(self):
        """Home: recentre and fit, as 1.x Control › Home."""
        if self.data:
            self.fit()
            self.zoom = self.default_zoom
            self.queue_draw()
