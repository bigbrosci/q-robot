"""结构 · 测量 / 旋转 / 移动: the 1.x Measure, Rotate atoms and Move atoms panels.

测量 reads the frame shown in the current tab (any frame): the selected atoms in
the order they were picked, each at the periodic copy that is circled. 旋转 and 移动
edit the initial structure through `MainWindow.edit` (undo, ● marker), like 1.x.
Coordinates are Cartesian ångström; the logic is in `p4vasp.geometry_tools`.
"""
from p4vasp import geometry_tools as tools
from p4vasp.i18n import tr
from p4vasp.gtk4 import Adw, Gdk, Gtk


def caption(text):
    label = Gtk.Label(label=text, xalign=0, wrap=True)
    label.add_css_class('dim-label')
    label.add_css_class('caption')
    return label


class ToolPage(Gtk.Box):
    """Title, optional 'only the initial structure' banner, scrolled content."""
    title = ''
    edits_structure = False

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.banner = Adw.Banner(title=tr('Only the initial structure can be edited'), button_label=tr('Back to the initial structure'), revealed=False)
        self.banner.connect('button-clicked', lambda *_: self.window.show_frame('initial', 0))
        self.append(self.banner)
        self.box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin_top=12, margin_bottom=12,
                           margin_start=12, margin_end=12)
        label = Gtk.Label(label=self.title, xalign=0)
        label.add_css_class('title-4')
        self.box.append(label)
        scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, vexpand=True)
        scroller.set_child(self.box)
        self.append(scroller)
        self.edits = []

    def heading(self, text):
        label = Gtk.Label(label=text, xalign=0, margin_top=4)
        label.add_css_class('heading')
        self.box.append(label)
        return label

    def view(self):
        return self.window.current_view()

    def editable(self):
        view = self.view()
        return bool(view is not None and view.editable)

    def refresh(self):
        view = self.view()
        if self.edits_structure:
            self.banner.set_revealed(view is not None and not view.editable)
            for widget in self.edits:
                widget.set_sensitive(self.editable())

    def selection_points(self):
        """(images, points, masses) of the current selection, or None with a hint."""
        view = self.view()
        images = view.selected_images() if view is not None else []
        if not images:
            self.window.toast(tr('Select atoms first: Space in the view selects the atom under the cursor, or Shift+drag a box'))
            return None
        return images, tools.image_points(view.data['positions'], images), [view.data['masses'][i] for i, _ in images]


class PointRow:
    """x y z entries (Å) with 第一个 / 最后一个 / 平均 / 质心 buttons."""

    def __init__(self, page, label, source, changed=None):
        self.page, self.source, self.changed = page, source, changed
        page.heading(label)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.entries = []
        for axis in 'xyz':
            entry = Gtk.Entry(placeholder_text=axis, width_chars=7, xalign=1)
            entry.connect('activate', lambda *_: changed and changed())
            line.append(entry)
            self.entries.append(entry)
        page.box.append(line)
        buttons = Gtk.Box(spacing=6, homogeneous=True)
        self.buttons = {}
        for kind, text in tools.REFERENCE_KINDS:
            button = Gtk.Button(label=text)
            button.connect('clicked', lambda b, k=kind: self.take(k))
            buttons.append(button)
            self.buttons[kind] = button
        page.box.append(buttons)
        page.edits += self.entries+list(self.buttons.values())

    def take(self, kind):
        found = self.source()
        if found is None:
            return False
        images, points, masses = found
        try:
            self.set(tools.reference_point(points, masses, kind))
        except ValueError as error:
            self.page.window.toast(str(error))
            return False
        if self.changed:
            self.changed()
        return True

    def set(self, vector):
        for entry, value in zip(self.entries, vector or ('', '', '')):
            entry.set_text('' if value == '' else '%.6f' % value)

    def get(self, what):
        try:
            return [float(e.get_text()) for e in self.entries]
        except ValueError:
            raise ValueError(tr('%s needs three numbers (Å)') % what)


class GroupRow:
    """The atoms to rotate / move, taken from the current selection (with their picked copies)."""

    def __init__(self, page, label):
        self.page = page
        self.images = []
        page.heading(label)
        line = Gtk.Box(spacing=6)
        self.label = Gtk.Label(label=tr('(not taken)'), xalign=0, hexpand=True, wrap=True, selectable=True)
        self.button = Gtk.Button(label=tr('Use current selection'), tooltip_text=tr('Use the atoms selected in the view as this group'))
        self.button.connect('clicked', lambda *_: self.take())
        line.append(self.label)
        line.append(self.button)
        page.box.append(line)
        page.edits.append(self.button)

    def take(self):
        view = self.page.view()
        images = view.selected_images() if view is not None else []
        if not images:
            self.page.window.toast(tr('Select atoms first: Space in the view selects the atom under the cursor, or Shift+drag a box'))
            return False
        self.images = images
        self.document = view.document
        self.show()
        return True

    def show(self):
        from p4vasp.selection_render import selection_summary
        view = self.page.view()
        if self.images and view is not None and getattr(self, 'document', None) is view.document:
            atoms = [i for i, _ in self.images if i < len(view.data['symbols'])]
            self.label.set_text(tr('%d: %s') % (len(atoms), selection_summary(view.data['symbols'], atoms)))
        else:
            self.images = []
            self.label.set_text(tr('(not taken)'))

    def points(self):
        if not self.images:
            self.page.window.toast(tr('First click “Use current selection” to take the atoms to work on'))
            return None
        view = self.page.view()
        count = len(view.data['positions'])
        if any(i >= count for i, _ in self.images):
            self.page.window.toast(tr('The structure changed; take the group again'))
            return None
        return self.images, tools.image_points(view.data['positions'], self.images), \
            [view.data['masses'][i] for i, _ in self.images]


# ---- 测量 ---------------------------------------------------------------------------------------
class MeasurePage(ToolPage):
    title = tr('Structure · Measure')

    def __init__(self, window):
        super().__init__(window)
        self.result = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.result.add_css_class('title-4')
        self.box.append(self.result)
        self.slab = Gtk.CheckButton(label=tr('Slab geometry (periodic along a and b)'))
        self.slab.connect('toggled', lambda *_: self.refresh())
        self.box.append(self.slab)
        self.surface = Gtk.Label(xalign=0, wrap=True, selectable=True, visible=False)
        self.box.append(self.surface)
        self.box.append(caption(tr('Measures in selection order: 2 atoms give a distance, 3 an angle, 4 a dihedral (signed per IUPAC, trans = 180°). Periodic copies count as the one circled in the view. Any structure frame can be measured.')))
        self.kind = Gtk.DropDown.new_from_strings([tr('Z-matrix (distances, angles, dihedrals)'), tr('Distance table')])
        self.kind.connect('notify::selected', lambda *_: self.refresh())
        self.box.append(self.kind)
        self.grid_frame = Gtk.Frame()
        scroller = Gtk.ScrolledWindow(min_content_height=220, max_content_height=360, propagate_natural_height=True)
        self.grid_frame.set_child(scroller)
        self.scroller = scroller
        self.box.append(self.grid_frame)
        self.copy_button = Gtk.Button(label=tr('Copy table'), tooltip_text=tr('Copies tab-separated text you can paste into Excel'))
        self.copy_button.connect('clicked', lambda *_: self.copy())
        self.box.append(self.copy_button)
        self.text = ''

    def kind_name(self):
        return 'distances' if self.kind.get_selected() == 1 else 'zmatrix'

    def refresh(self):
        super().refresh()
        view = self.view()
        images = view.selected_images() if view is not None and view.data else []
        show_slab = bool(self.slab.get_active() and view is not None and view.data)
        self.surface.set_visible(show_slab)
        if show_slab:
            try:
                from brain.surface import surface_report
                pair = [i for i, _ in images] if len(images) == 2 else None
                info = surface_report(view.data['cell'], view.data['positions'], pair)
                message = tr('Surface area %.3f Å² · Largest normal gap %.3f Å') % (
                    info['area_A2'], info['largest_gap_A'])
                if pair:
                    values = info['pair']
                    message += '\n' + tr('Nearest a,b image · Distance %.3f Å · Height Δ %.3f Å · Lateral %.3f Å') % (
                        values['distance_A'], values['signed_height_A'], values['lateral_A'])
                else:
                    message += '\n' + tr('Select a reference atom and then an adsorbate atom.')
            except (ValueError, TypeError, ImportError, ArithmeticError) as error:
                message = str(error)
            self.surface.set_text(message)
        grid = Gtk.Grid(column_spacing=14, row_spacing=4, margin_top=6, margin_bottom=6, margin_start=8, margin_end=8)
        self.text = ''
        if not images:
            self.result.set_text(tr('No atoms selected') if view is not None else tr('No structure open'))
            grid.attach(caption(tr('In the view, Space selects the atom under the cursor, Shift+drag selects several, Esc clears.')), 0, 0, 1, 1)
        else:
            symbols = view.data['symbols']
            points = tools.image_points(view.data['positions'], images)
            self.result.set_text(tools.summary(symbols, images, points) or tr('1 atom selected: %s%d') % (symbols[images[0][0]], images[0][0]))
            labels = ['%d %s' % (i, symbols[i]) for i, _ in images]
            if self.kind_name() == 'distances':
                header = [tr('Atom')]+labels
                rows = [[label]+[(x, x <= 3. and x > 0) for x in row]
                        for label, row in zip(labels, tools.distance_table(points))]
            else:
                header = [tr('Atom'), tr('Distance (Å)'), tr('Angle (°)'), tr('Dihedral (°)')]
                rows = [[label]+[(x, False) for x in row] for label, row in zip(labels, tools.zmatrix(points))]
            for column, text in enumerate(header):
                cell = Gtk.Label(label=text, xalign=1 if column else 0)
                cell.add_css_class('heading')
                grid.attach(cell, column, 0, 1, 1)
            for r, row in enumerate(rows, 1):
                grid.attach(Gtk.Label(label=row[0], xalign=0), 0, r, 1, 1)
                for column, (value, near) in enumerate(row[1:], 1):
                    cell = Gtk.Label(label='' if value is None else ('%.4f' % value if column == 1 or self.kind_name()
                                                                      == 'distances' else '%.2f' % value), xalign=1)
                    cell.add_css_class('monospace')
                    if near:
                        cell.add_css_class('accent')  # ≤ 3 Å, highlighted as in 1.x
                    grid.attach(cell, column, r, 1, 1)
            self.text = tools.table_text(symbols, images, points, self.kind_name())
        self.grid = grid
        self.scroller.set_child(grid)
        self.copy_button.set_sensitive(bool(self.text))

    def copy(self):
        if self.text:
            Gdk.Display.get_default().get_clipboard().set(self.text)
            self.window.toast(tr('Measurement table copied'))


# ---- 旋转 ---------------------------------------------------------------------------------------
class RotatePage(ToolPage):
    title = tr('Structure · Rotate')
    edits_structure = True

    def __init__(self, window):
        super().__init__(window)
        self.group = GroupRow(self, tr('Atoms to rotate'))
        self.center = PointRow(self, tr('Rotation center (from this group, Å)'), self.group.points, self.update_axis)
        self.target = PointRow(self, tr('Another point on the axis (from the current selection, Å)'), self.selection_points, self.update_axis)
        self.box.append(caption(tr('With a center and another point taken, axis = other point − center; you can also type the axis or click a direction below.')))
        self.heading(tr('Rotation axis'))
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.axis = []
        for name in 'xyz':
            entry = Gtk.Entry(placeholder_text=name, width_chars=7, xalign=1)
            line.append(entry)
            self.axis.append(entry)
        self.box.append(line)
        buttons = Gtk.Box(spacing=6, homogeneous=True)
        for name in ('x', 'y', 'z', 'a', 'b', 'c'):
            button = Gtk.Button(label=name, tooltip_text=tr('Along %s (%s)') % (name, tr('axis') if name in 'xyz' else tr('lattice vector')))
            button.connect('clicked', lambda b, n=name: self.set_axis(n))
            buttons.append(button)
            self.edits.append(button)
        self.box.append(buttons)
        self.edits += self.axis
        line = Gtk.Box(spacing=6)
        line.append(Gtk.Label(label=tr('Angle (°)'), xalign=0))
        self.angle = Gtk.SpinButton.new_with_range(-360., 360., 1.)
        self.angle.set_digits(2)
        self.angle.set_value(90.)
        self.angle.set_hexpand(True)
        self.angle.connect('activate', lambda *_: self.rotate())
        self.rotate_button = Gtk.Button(label=tr('Rotate'))
        self.rotate_button.add_css_class('suggested-action')
        self.rotate_button.connect('clicked', lambda *_: self.rotate())
        line.append(self.angle)
        line.append(self.rotate_button)
        self.box.append(line)
        self.edits += [self.angle, self.rotate_button]
        self.box.append(caption(tr('Right-hand rule: with the thumb along the axis, positive angles turn counterclockwise. The periodic copy circled in the view is the one rotated.')))

    def update_axis(self):
        try:
            start, end = self.center.get(tr('Center')), self.target.get(tr('Other point'))
        except ValueError:
            return
        self.set_axis([e-s for s, e in zip(start, end)])

    def set_axis(self, value):
        if isinstance(value, str):
            if value in 'xyz':
                value = [1. if value == n else 0. for n in 'xyz']
            else:
                value = tools.lattice_axis(self.view().document['structure'], value)
        for entry, x in zip(self.axis, value):
            entry.set_text('%.6f' % x)

    def rotate(self):
        try:
            center = self.center.get(tr('Rotation center'))
            axis = [float(e.get_text()) for e in self.axis]
        except ValueError as error:
            self.window.toast(str(error) if tr('Center') in str(error) else tr('The rotation axis needs three numbers'))
            return False
        if self.group.points() is None:
            return False
        images, degrees = list(self.group.images), self.angle.get_value()
        return self.window.edit(tr('Rotate %.2f°') % degrees, lambda s: tools.rotate_atoms(s, images, center, axis, degrees))

    def refresh(self):
        super().refresh()
        self.group.show()


# ---- 移动 ---------------------------------------------------------------------------------------
class MovePage(ToolPage):
    title = tr('Structure · Move')
    edits_structure = True

    def __init__(self, window):
        super().__init__(window)
        self.group = GroupRow(self, tr('Atoms to move'))
        self.start = PointRow(self, tr('Start point (from this group, Å)'), self.group.points, self.update_vector)
        self.end = PointRow(self, tr('End point (from the current selection, Å)'), self.selection_points, self.update_vector)
        self.heading(tr('Displacement = end − start (Å; can be typed)'))
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.vector = []
        for name in 'xyz':
            entry = Gtk.Entry(placeholder_text=name, width_chars=7, xalign=1)
            entry.connect('activate', lambda *_: self.move())
            line.append(entry)
            self.vector.append(entry)
        self.box.append(line)
        buttons = Gtk.Box(spacing=6, homogeneous=True)
        self.move_button = Gtk.Button(label=tr('Move'))
        self.move_button.add_css_class('suggested-action')
        self.move_button.connect('clicked', lambda *_: self.move())
        self.copy_button = Gtk.Button(label=tr('Copy to the new position'), tooltip_text=tr('Keeps the atoms and adds a copy at the new position (selective dynamics T T T)'))
        self.copy_button.connect('clicked', lambda *_: self.move(copy=True))
        buttons.append(self.move_button)
        buttons.append(self.copy_button)
        self.box.append(buttons)
        self.edits += self.vector+[self.move_button, self.copy_button]
        self.box.append(caption(tr("Example: put a molecule above an adsorption site — take the molecule as the group, click “First” for the start (the molecule's atom touching the surface), select the site atom in the view, click “First” for the end, and change z to the height difference you want.")))

    def update_vector(self):
        try:
            start, end = self.start.get(tr('Start point')), self.end.get(tr('End point'))
        except ValueError:
            return
        for entry, s, e in zip(self.vector, start, end):
            entry.set_text('%.6f' % (e-s))

    def move(self, copy=False):
        try:
            vector = [float(e.get_text()) for e in self.vector]
        except ValueError:
            self.window.toast(tr('The displacement needs three numbers (Å)'))
            return False
        if self.group.points() is None:
            return False
        atoms = [i for i, _ in self.group.images]
        if not copy:
            return self.window.edit(tr('Move %d atoms') % len(atoms), lambda s: tools.move_atoms(s, atoms, vector))
        copies = []
        done = self.window.edit(tr('Copy %d atoms') % len(atoms),
                                lambda s: copies.extend(tools.copy_atoms(s, atoms, vector)), clear_selection=True)
        if done and copies:
            self.view().set_selection([(i, 0, 0, 0) for i in copies])
            self.group.images = []
            self.group.show()
        return done

    def refresh(self):
        super().refresh()
        self.group.show()
