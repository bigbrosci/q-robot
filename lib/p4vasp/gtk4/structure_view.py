"""V2 Cairo structure view: the 1.x renderer (p4vasp.mode_render) in a GTK4 DrawingArea.

Mouse as in 1.x Show: left drag rotates, Ctrl+left spins about the view axis,
middle drag pans, right drag (or the wheel) zooms. This is the Cairo fallback;
the GLArea view comes in phase 3.
"""
import math

from p4vasp.gtk4 import Gdk, Gtk
from p4vasp.mode_render import ModeRenderer, _multiply, _show_rotation

IDENTITY = ((1., 0., 0.), (0., 1., 0.), (0., 0., 1.))
# Rows are the screen x, screen y and depth axes in Cartesian coordinates.
VIEWS = {
    'top': IDENTITY,                                       # 俯视: look down -z, see the xy plane
    'front': ((1., 0., 0.), (0., 0., 1.), (0., -1., 0.)),  # 正视: look along +y, see xz
    'side': ((0., 1., 0.), (0., 0., 1.), (1., 0., 0.)),    # 侧视: look along -x, see yz
    'default': _multiply(_show_rotation(.3, 0), _show_rotation(0, -.4)),
}


class StructureView(ModeRenderer, Gtk.DrawingArea):
    def __init__(self):
        super().__init__()
        self.init_view_state()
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
        if self.start_drag(x, y, gesture.get_current_button(), gesture.get_current_event_state()):
            gesture.set_state(Gtk.EventSequenceState.CLAIMED)
            self.grab_focus()
        else:
            gesture.set_state(Gtk.EventSequenceState.DENIED)

    def _update(self, gesture, dx, dy):
        if self.drag is not None:
            self.drag_update(self.drag[0]+dx, self.drag[1]+dy)

    def _end(self, gesture, dx, dy):
        if self.drag is not None:
            self.drag_update(self.drag[0]+dx, self.drag[1]+dy)
            self.drag = None
            self.queue_draw()

    def cancel_drag(self):
        self.drag = None

    def zoom_by(self, amount):
        self.zoom = math.exp(max(math.log(.1), min(math.log(10.), math.log(self.zoom)-amount*math.log(1.12))))
        self.settle_soon()
        self.queue_draw()

    def _scroll(self, controller, dx, dy):
        if not self.data or not dy:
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
        if self.data:
            self.fit()
            self.queue_draw()
