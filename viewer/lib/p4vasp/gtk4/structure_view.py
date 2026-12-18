"""V2 structure view: OpenGL (Gtk.GLArea, gtk4/gl_view.py) or the 1.x Cairo renderer (p4vasp.mode_render).

Mouse and keys as in 1.x Show: left drag rotates, Ctrl+left spins about the view
axis, middle drag pans, right drag (or the wheel) zooms; Space toggles the atom
under the pointer, Shift+left drag toggles the atoms in a box, Esc cancels the
box or clears the selection. Each tab keeps its own selection (zero-based).
Editing as in 1.x Show (only while `editable` is true, i.e. the initial structure):
Delete removes the selected atoms, arrows move them along the screen axes,
Shift+arrows rotate them, Ctrl+left drag on a selection translates it. The
edit itself is done by `on_edit(operation, argument)` (the window).

The view is a Gtk.Overlay: its main child is the GL area, or the Cairo canvas.
Camera, selection and picking live here and are shared, so both renderers show
the same projection. In GL mode the canvas lies on top and draws only the
selection rings, the Shift box, the legend and the info line. When OpenGL
cannot be used (no PyOpenGL, no context, a shader or driver error) the view
switches to Cairo by itself and calls `on_renderer_failed(reason)`.
"""
import math
import os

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


def renderer_preference():
    """'gl' or 'cairo': P4VASP_V2_RENDERER, else Settings (structure_renderer), else 'gl'."""
    value = os.environ.get('P4VASP_V2_RENDERER', '').strip().lower()
    if value not in ('gl', 'cairo'):
        try:
            from p4vasp import general_settings
            value = general_settings.load().get('structure_renderer', 'gl')
        except Exception:
            value = 'gl'
    return value if value in ('gl', 'cairo') else 'gl'


def gl_failure():
    """Why OpenGL is not used in this process, or None."""
    from p4vasp.gtk4 import gl_view
    return gl_view.FAILURE


class StructureView(SelectionRenderer, ModeRenderer, Gtk.Overlay):
    on_renderer_failed = None  # class-wide callable(reason): the window shows a notice

    def __init__(self, renderer=None):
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
        self.editable = False      # the window sets this while the initial structure is shown
        self.on_edit = None        # callable(operation, argument) for Delete / arrows / Ctrl+drag
        self.atom_drag = None      # (atoms, scale, rotation, displacement) during Ctrl+drag
        self.arrows = None         # per-atom Cartesian vectors (p4vasp.arrow_data), drawn × arrow_scale
        self.arrow_kind = None     # 'forces' / 'from_initial' / 'to_final' (the window fills arrows)
        self.arrow_scale = 1.
        self.iso = None            # isosurface settings of this tab (gtk4/iso_panel.py)
        self.iso_volume = None     # loaded grid (p4vasp.iso_mesh.load)
        self.iso_mesh = None       # dict(key, positive, negative, colors, points) drawn by GL or Cairo
        self.set_hexpand(True)
        self.set_vexpand(True)
        self.set_focusable(True)
        self.set_size_request(250, 230)
        self.canvas = Gtk.DrawingArea(hexpand=True, vexpand=True, can_target=False)
        self.canvas.set_draw_func(lambda area, cr, width, height: self.on_draw(area, cr))
        self.gl_area = None
        self.renderer = 'cairo'
        self.set_child(self.canvas)
        self.use_renderer(renderer or renderer_preference())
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

    # ---- renderer ---------------------------------------------------------------------
    def use_renderer(self, name):
        """Draw with 'gl' or 'cairo'; returns the renderer in use (Cairo if GL failed before)."""
        from p4vasp.gtk4 import gl_view
        if name == 'gl' and gl_view.FAILURE is None:
            problem = gl_view.gl_missing()
            if problem:
                gl_view.FAILURE = problem
        if name == 'gl' and gl_view.FAILURE is not None:
            name = 'cairo'
        if name == self.renderer:
            return name
        if name == 'gl':
            self.set_child(None)
            self.gl_area = gl_view.GLStructureArea(self, self._gl_failed)
            self.set_child(self.gl_area)
            self.add_overlay(self.canvas)
        else:
            self.remove_overlay(self.canvas)
            self.set_child(self.canvas)  # drops the GL area (unrealize frees its GL objects)
            self.gl_area = None
        self.renderer = name
        self.queue_draw()
        return name

    def _gl_failed(self, reason):
        """GL area could not draw: remember why, then fall back to Cairo (not inside its signal)."""
        from p4vasp.gtk4 import GLib, gl_view
        if gl_view.FAILURE is None:
            gl_view.FAILURE = reason
        def fall_back():
            if self.renderer == 'gl':
                self.use_renderer('cairo')
                if StructureView.on_renderer_failed is not None:
                    StructureView.on_renderer_failed(reason)
            return False
        GLib.idle_add(fall_back)

    def queue_draw(self):
        self.canvas.queue_draw()
        if self.gl_area is not None:
            self.gl_area.queue_render()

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

    def start_atom_drag(self, x, y, button, state):
        """Ctrl+left drag on a selection translates the selected atoms (1.x Show)."""
        if not (self.data and self.editable and self.on_edit and button == 1
                and state & Gdk.ModifierType.CONTROL_MASK and not state & Gdk.ModifierType.SHIFT_MASK):
            return False
        atoms = frozenset(self.selected.getAtoms()).intersection(range(len(self.positions)))
        if not atoms:
            return False
        candidates = [self.project(point) for i, point in zip(self.indices, self.display_positions())
                      if i in atoms and i not in self.hidden]
        anchor = min(candidates, key=lambda p: (p[0]-x)**2+(p[1]-y)**2, default=None)
        scale = self.projection_scale()*(self.depth_scale(anchor[2]) if anchor else 1.)
        self.atom_drag = [atoms, scale, self.rotation, (0., 0., 0.), self.data]
        self.drag = None
        return True

    def atom_drag_update(self, dx, dy):
        atoms, scale, rotation, _, data = self.atom_drag
        right, up = rotation[0], rotation[1]
        self.atom_drag[3] = tuple(dx/scale*r-dy/scale*u for r, u in zip(right, up))
        self.queue_draw()

    def finish_atom_drag(self, dx, dy):
        self.atom_drag_update(dx, dy)
        atoms, _, _, displacement, data = self.atom_drag
        self.atom_drag = None
        if data is self.data and atoms == set(self.selected.getAtoms()) and any(displacement):
            self.on_edit('translate', displacement)
        self.queue_draw()

    def display_positions(self):
        points = super().display_positions()
        drag = self.atom_drag
        if drag is not None and drag[4] is self.data:
            for index, point in zip(self.indices, points):
                if index in drag[0]:
                    for axis, delta in enumerate(drag[3]):
                        point[axis] += delta
        return points

    def _begin(self, gesture, x, y):
        self.grab_focus()
        self.pointer = (x, y)
        button, state = gesture.get_current_button(), gesture.get_current_event_state()
        if self.start_atom_drag(x, y, button, state):
            gesture.set_state(Gtk.EventSequenceState.CLAIMED)
        elif self.start_box(x, y, button, state):
            gesture.set_state(Gtk.EventSequenceState.CLAIMED)
        elif self.start_drag(x, y, button, state):
            gesture.set_state(Gtk.EventSequenceState.CLAIMED)
            self.grab_focus()
        else:
            gesture.set_state(Gtk.EventSequenceState.DENIED)

    def _update(self, gesture, dx, dy):
        if self.atom_drag is not None:
            self.atom_drag_update(dx, dy)
        elif self.box is not None:
            self.box[2:4] = [self.box[0]+dx, self.box[1]+dy]
            self.queue_draw()
        elif self.drag is not None:
            self.drag_update(self.drag[0]+dx, self.drag[1]+dy)

    def _end(self, gesture, dx, dy):
        if self.atom_drag is not None:
            self.finish_atom_drag(dx, dy)
        elif self.box is not None:
            self.box[2:4] = [self.box[0]+dx, self.box[1]+dy]
            self.finish_box()
        elif self.drag is not None:
            self.drag_update(self.drag[0]+dx, self.drag[1]+dy)
            self.drag = None
            self.queue_draw()

    def cancel_drag(self):
        self.drag = None
        self.atom_drag = None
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
        name = Gdk.keyval_name(keyval)
        if self.atom_drag is not None:
            if name == 'Escape':
                self.cancel_drag()
            return True
        if state & (Gdk.ModifierType.CONTROL_MASK | Gdk.ModifierType.ALT_MASK | Gdk.ModifierType.META_MASK):
            return False
        if name == 'Escape':
            if self.box is not None:
                self.cancel_drag()
            else:
                self.set_selection([])
            return True
        if name == 'space' and self.data and self.pointer is not None and self.box is None:
            self.toggle_at(*self.pointer)
            return True
        return self.edit_key(name, bool(state & Gdk.ModifierType.SHIFT_MASK))

    def edit_key(self, name, shift):
        """Delete / arrows / Shift+arrows as in 1.x Show; directions follow the screen axes."""
        if not (self.data and self.editable and self.on_edit) or self.box is not None:
            return False
        if name in ('Delete', 'KP_Delete') and not shift:
            self.on_edit('delete', None)
            return True
        if name in ('Left', 'Right', 'Up', 'Down'):
            horizontal = name in ('Left', 'Right')
            row = (1 if horizontal else 0) if shift else (0 if horizontal else 1)
            sign = -1 if name == 'Left' or name == ('Up' if shift else 'Down') else 1
            self.on_edit('rotate' if shift else 'move', [sign*v for v in self.rotation[row]])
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

    def selected_images(self):
        """[(atom, offset)] in selection order: the circled copy of each selected atom.

        The copy's Cartesian position is data['positions'][atom] + offset (Å).
        """
        order = list(dict.fromkeys(atom[0] for atom in self.selected if atom[0] < len(self.positions)))
        wanted = self.circled_images(set(order)) if self.indices else set()
        offsets = {self.indices[n]: tuple(self.offsets[n]) for n in wanted}
        return [(i, offsets.get(i, (0., 0., 0.))) for i in order]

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

    def refresh_elements(self):
        """Element colors / radii changed in 设置: reread them, keep camera, repeats, hidden atoms and selection."""
        if self.data is not None:
            self.show_frame(self.data)

    def set_sphere_size(self, size):
        """Sphere size multiplier as in 1.x (1×–3×; radius factor = size/2)."""
        self.radius_factor = size/2.
        self.queue_draw()

    def set_perspective(self, value):
        self.perspective = bool(value)
        self.queue_draw()

    # ---- arrows (1.x Control › Arrows) ----------------------------------------------------
    def set_arrows(self, vectors, scale=None):
        self.arrows = list(vectors) if vectors else None
        if scale is not None:
            self.arrow_scale = float(scale)
        self.queue_draw()

    def arrow_colors(self):
        """(arrow, halo): dark green with a light halo on light scenes, the 1.x light green on dark ones."""
        r, g, b = self.background_rgb()[:3]
        if .2126*r+.7152*g+.0722*b > .5:
            return (0., .55, .2), (1., 1., 1., .85)
        return (.5, 1., .5), (0., 0., 0., .6)

    def draw_arrows(self, cr):
        """Arrow from each shown atom (every periodic copy) to atom + arrow_scale × vector, on top of the scene."""
        if not self.data or not self.arrows:
            return
        positions = self.display_positions()
        ends = [[p[j]+self.arrow_scale*self.arrows[i][j] for j in range(3)] if i < len(self.arrows) else p
                for i, p in zip(self.indices, positions)]
        starts, tips = self.project_all(positions), self.project_all(ends)
        color, halo = self.arrow_colors()
        shapes = []
        for i, (x, y, _), (a, b, _) in zip(self.indices, starts, tips):
            length = math.hypot(a-x, b-y)
            if i in self.hidden or length < 1.:
                continue
            ux, uy = (a-x)/length, (b-y)/length
            head = min(11., .45*length)
            bx, by = a-ux*head, b-uy*head
            half = head*.45
            shapes.append(((x, y), (bx, by), [(a, b), (bx-uy*half, by+ux*half), (bx+uy*half, by-ux*half)]))
        for width, source in ((4.5, halo), (2., color)):
            cr.set_source_rgba(*source) if len(source) == 4 else cr.set_source_rgb(*source)
            cr.set_line_width(width)
            cr.set_line_join(1)  # round
            for start, base, triangle in shapes:
                cr.move_to(*start)
                cr.line_to(*base)
                cr.stroke()
                cr.move_to(*triangle[0])
                for point in triangle[1:]:
                    cr.line_to(*point)
                cr.close_path()
                if width > 3:
                    cr.stroke()
                else:
                    cr.fill()
        cr.set_line_join(0)

    # ---- isosurfaces --------------------------------------------------------------------
    ISO_COLORS = {'positive': (99/255., 195/255., 1.), 'negative': (198/255., 29/255., 72/255.)}  # 1.x colors

    def set_isosurface(self, mesh, points=False):
        """Show iso_mesh.mesh() output (None: no isosurface); points draws only the vertices."""
        if mesh is None:
            self.iso_mesh = None
        else:
            StructureView._mesh_key = getattr(StructureView, '_mesh_key', 0)+1
            self.iso_mesh = dict(mesh, key=StructureView._mesh_key, points=bool(points), colors=self.ISO_COLORS)
        self.queue_draw()

    def image_shifts(self):
        """Lattice translations of the displayed cells (as the atoms' repeats)."""
        import itertools
        cell = self.data['cell']
        shifts = []
        for image in itertools.product(*(range(n) for n in self.repeats)):
            if self.centered_images:
                image = tuple(image[j]-self.repeats[j]//2 for j in range(3))
            shifts.append([sum(image[k]*cell[k][j] for k in range(3)) for j in range(3)])
        return shifts

    def extra_objects(self):
        """Cairo: isosurface triangles (or points) for the painter's sort; skipped while dragging."""
        mesh = self.iso_mesh
        if not mesh or not self.data or self.interactive():
            return ()
        import numpy
        rotation = numpy.asarray(self.rotation, dtype=float)
        light = numpy.array([-.4, .45, .8])/numpy.linalg.norm([-.4, .45, .8])
        objects = []
        for sign in ('positive', 'negative'):
            surface = mesh.get(sign)
            if surface is None or not len(surface[0]):
                continue
            positions, normals = surface
            base = numpy.asarray(mesh['colors'][sign])
            for shift in self.image_shifts():
                points = self.project_all(positions+numpy.asarray(shift, dtype=numpy.float32))
                if mesh['points']:
                    color = tuple(base)
                    objects.extend((z, 'point', ((x, y), color)) for x, y, z in points)
                    continue
                xyz = numpy.asarray(points).reshape(-1, 3, 3)
                normal = (numpy.asarray(normals).reshape(-1, 3, 3).mean(axis=1)) @ rotation.T
                length = numpy.linalg.norm(normal, axis=1)
                shade = .35+.65*numpy.abs(normal @ light)/numpy.where(length > 0, length, 1)
                colors = numpy.clip(shade[:, None]*base, 0, 1)
                depth = xyz[:, :, 2].mean(axis=1)
                for triangle, color, z in zip(xyz.tolist(), colors.tolist(), depth.tolist()):
                    objects.append((z, 'surface', (triangle, tuple(color))))
        return objects

    def draw_annotations(self, cr):
        self.draw_arrows(cr)  # under the legend and info line, over the scene (GL or Cairo)
        super().draw_annotations(cr)

    def on_draw(self, widget, cr):
        if self.renderer == 'gl':  # the GL area drew the scene; add the 2D marks on top
            if self.data:
                self.draw_annotations(cr)
                self.draw_selection(cr)
            return False
        super().on_draw(widget, cr)
        if self.data:
            self.draw_selection(cr)
        return False

    def zoom_by(self, amount):
        self.zoom = math.exp(max(math.log(.1), min(math.log(10.), math.log(self.zoom)-amount*math.log(1.12))))
        self.settle_soon()
        self.queue_draw()

    def _scroll(self, controller, dx, dy):
        if not self.data or not dy or self.box is not None or self.atom_drag is not None:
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
