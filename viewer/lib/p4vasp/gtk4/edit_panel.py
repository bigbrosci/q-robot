"""结构 · 编辑: the 1.x Build, Lattice and Multiply cell panels, plus save / export.

Everything acts on the initial structure of the current tab through
`MainWindow.edit(label, change)`, which records undo history, refreshes the view
and marks the tab as changed. While the tab shows the final structure or a
trajectory step the edit controls are off and a banner offers to go back.
"""
from gi.repository import GObject
from p4vasp.i18n import tr

from p4vasp import structure_ops as ops
from p4vasp.gtk4 import Adw, Gio, Gtk

LATTICE_LABELS = (('a', 'a (Å)'), ('b', 'b (Å)'), ('c', 'c (Å)'), ('alpha', 'α (°)'), ('beta', 'β (°)'), ('gamma', 'γ (°)'))


class AtomItem(GObject.Object):
    """One row of the atom table (the values live in the panel's row list)."""

    def __init__(self, index):
        super().__init__()
        self.index = index


def _caption(text):
    label = Gtk.Label(label=text, xalign=0, wrap=True)
    label.add_css_class('dim-label')
    label.add_css_class('caption')
    return label


class EditPanel(Gtk.Box):
    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.rows = []
        self.syncing = False
        self.text_dirty = False
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=12, margin_top=12, margin_bottom=12,
                      margin_start=12, margin_end=12)
        self.box = box
        title = Gtk.Label(label=tr('Structure · Edit'), xalign=0)
        title.add_css_class('title-4')
        box.append(title)

        # Only the initial structure is editable (as in 1.x).
        self.banner = Adw.Banner(title=tr('Only the initial structure can be edited'), button_label=tr('Back to the initial structure'), revealed=False)
        self.banner.connect('button-clicked', lambda *_: self.window.show_frame('initial', 0))
        self.append(self.banner)

        # Undo / redo / save
        line = Gtk.Box(spacing=6)
        self.undo_button = Gtk.Button(icon_name='edit-undo-symbolic', action_name='win.undo', tooltip_text=tr('Undo (Ctrl+Z)'))
        self.redo_button = Gtk.Button(icon_name='edit-redo-symbolic', action_name='win.redo', tooltip_text=tr('Redo (Ctrl+Shift+Z)'))
        self.save_button = Gtk.Button(label=tr('Save as POSCAR…'), action_name='win.save-as', hexpand=True,
                                      tooltip_text=tr('Write the structure on screen as a POSCAR (Ctrl+S)'))
        for widget in (self.undo_button, self.redo_button, self.save_button):
            line.append(widget)
        box.append(line)
        self.export_button = Gtk.Button(label=tr('Export trajectory as XDATCAR…'), action_name='win.export-trajectory',
                                        tooltip_text=tr('Write the ionic-step / XDATCAR trajectory into one XDATCAR file'))
        box.append(self.export_button)
        self.edits = []  # widgets that need an editable structure

        # Atoms: table or POSCAR text (1.x Build)
        self.heading(tr('Atom'))
        self.atom_stack = Gtk.Stack()
        switcher = Gtk.StackSwitcher(stack=self.atom_stack)
        box.append(switcher)
        self.atom_stack.add_titled(self._table(), 'table', tr('table'))
        self.atom_stack.add_titled(self._text(), 'text', tr('POSCAR text'))
        self.atom_stack.connect('notify::visible-child-name', lambda *_: self._stack_switched())
        box.append(self.atom_stack)

        options = self.boxed()
        self.coordinates = Gtk.DropDown.new_from_strings([tr('Fractional (Direct)'), tr('Cartesian (Å)')])
        self.coordinates.set_valign(Gtk.Align.CENTER)
        self.coordinates.connect('notify::selected', lambda *_: self._coordinates_changed())
        self.row(options, tr('Coordinates'), self.coordinates)
        self.selective = Gtk.Switch(valign=Gtk.Align.CENTER)
        self.selective.connect('notify::active', lambda *_: self._selective_changed())
        self.row(options, tr('Selective dynamics'), self.selective, tr('When on, the table gains SX SY SZ (T movable, F fixed)'))

        self.heading(tr('Selected atoms'))
        flow = self.flow()
        for label, tip, callback in (
                (tr('Delete'), tr('Delete selected atoms (or Delete in the view)'), self.delete_selected),
                (tr('Fix F F F'), tr('Selected atoms stay fixed (selective dynamics)'), lambda: self.set_flags((0, 0, 0))),
                (tr('Free T T T'), tr('Selected atoms can move (selective dynamics)'), lambda: self.set_flags((1, 1, 1)))):
            button = Gtk.Button(label=label, tooltip_text=tip)
            button.connect('clicked', lambda b, c=callback: c())
            flow.append(button)
            self.edits.append(button)
        add = Gtk.Box(spacing=6)
        self.element_entry = Gtk.Entry(placeholder_text=tr('Element, e.g. O'), width_chars=6, hexpand=True)
        self.element_entry.connect('activate', lambda *_: self.add_atom())
        add_button = Gtk.Button(label=tr('Add atoms'), tooltip_text=tr('Adds an atom at the origin and selects it; move it with the arrow keys or the table'))
        add_button.connect('clicked', lambda *_: self.add_atom())
        add.append(self.element_entry)
        add.append(add_button)
        box.append(add)
        self.edits += [self.element_entry, add_button]
        step = Gtk.Box(spacing=6)
        step.append(Gtk.Label(label=tr('Arrow-key step (Å)'), xalign=0, hexpand=True))
        self.step_spin = Gtk.SpinButton.new_with_range(0.01, 5., 0.01)
        self.step_spin.set_digits(2)
        from p4vasp import atom_movement
        self.step_spin.set_value(atom_movement.ARROW_STEP)
        self.step_spin.connect('value-changed', lambda s: atom_movement.set_arrow_step(s.get_value()))
        step.append(self.step_spin)
        box.append(step)
        box.append(_caption(tr('In the view: Delete removes, arrow keys move along the screen, Shift+arrow rotates 5° about the centroid, Ctrl+left-drag translates the selected atoms. Ctrl+Z undoes, up to 5 steps.')))

        self.heading(tr('Tidy up'))
        flow = self.flow()
        for label, tip, change in (
                (tr('Wrap into the cell'), tr('Maps coordinates to [0, 1)'), lambda s: s.toUnitCell()),
                (tr('Center on the origin'), tr('Maps coordinates to [-0.5, 0.5)'), lambda s: s.toCenteredUnitCell()),
                (tr('Remove overlapping atoms'), tr('Removes atoms closer than 0.001 Å to another atom'), lambda s: s.removeDuplicate()),
                (tr('Set scale factor to 1'), tr('Multiplies the scale factor into the lattice vectors (1.x Rescale)'), lambda s: s.correctScaling())):
            button = Gtk.Button(label=label, tooltip_text=tip)
            button.connect('clicked', lambda b, l=label, c=change: self.window.edit(l, c))
            flow.append(button)
            self.edits.append(button)

        self._lattice()
        self._multiply()

        scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, vexpand=True)
        scroller.set_child(box)
        self.append(scroller)

    # ---- layout helpers ------------------------------------------------------------------
    def heading(self, text):
        label = Gtk.Label(label=text, xalign=0, margin_top=4)
        label.add_css_class('heading')
        self.box.append(label)
        return label

    def boxed(self):
        group = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
        group.add_css_class('boxed-list')
        self.box.append(group)
        return group

    def row(self, group, label, widget, subtitle=None):
        item = Adw.ActionRow(title=label, subtitle=subtitle or '')
        item.add_suffix(widget)
        if isinstance(widget, Gtk.Switch):
            item.set_activatable_widget(widget)
        group.append(item)
        self.edits.append(widget)
        return item

    def flow(self):
        flow = Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, max_children_per_line=3, column_spacing=6,
                           row_spacing=6, homogeneous=True)
        self.box.append(flow)
        return flow

    # ---- atom table ------------------------------------------------------------------------
    def _table(self):
        self.store = Gio.ListStore(item_type=AtomItem)
        self.table_selection = Gtk.MultiSelection(model=self.store)
        self.table_selection.connect('selection-changed', lambda *_: self._table_selected())
        self.table = Gtk.ColumnView(model=self.table_selection, show_column_separators=True)
        self.table.add_css_class('data-table')
        self.columns = {}
        self._column('#', 'index', fixed=42)
        self._column(tr('Elements'), 'element', fixed=56)
        for axis in range(3):
            self._column('xyz'[axis], ('coordinate', axis), fixed=96)
        for axis in range(3):
            self._column('S'+'XYZ'[axis], ('flag', axis), fixed=40)
        scroller = Gtk.ScrolledWindow(min_content_height=240, max_content_height=240, propagate_natural_height=True)
        scroller.set_child(self.table)
        frame = Gtk.Frame(child=scroller)
        return frame

    def _column(self, title, kind, fixed):
        factory = Gtk.SignalListItemFactory()
        factory.connect('setup', lambda f, item: self._setup_cell(item, kind))
        factory.connect('bind', lambda f, item: self._bind_cell(item, kind))
        column = Gtk.ColumnViewColumn(title=title, factory=factory, fixed_width=fixed)
        self.table.append_column(column)
        self.columns[kind] = column

    def _setup_cell(self, item, kind):
        if kind == 'index':
            widget = Gtk.Label(xalign=1)
            widget.add_css_class('dim-label')
        elif isinstance(kind, tuple) and kind[0] == 'flag':
            widget = Gtk.CheckButton(halign=Gtk.Align.CENTER)
            widget.connect('toggled', lambda w: self._flag_toggled(w, kind[1]))
        else:
            widget = Gtk.EditableLabel(xalign=1 if kind != 'element' else 0)
            widget.connect('notify::editing', lambda w, _: self._cell_edited(w, kind))
        widget.atom = None
        item.set_child(widget)

    def _bind_cell(self, item, kind):
        widget = item.get_child()
        index = item.get_item().index
        widget.atom = None  # no edits while filling
        if index >= len(self.rows):
            return
        _, element, position, flags = self.rows[index]
        if kind == 'index':
            widget.set_text(str(index))
        elif kind == 'element':
            widget.set_text(element)
        elif kind[0] == 'coordinate':
            widget.set_text('%.6f' % position[kind[1]])
        else:
            widget.set_active(bool(flags and flags[kind[1]]))
        widget.set_sensitive(self.window_editable())
        widget.atom = index

    def _cell_edited(self, widget, kind):
        if widget.get_editing() or widget.atom is None or self.syncing:
            return
        index, text = widget.atom, widget.get_text().strip()
        _, element, position, _ = self.rows[index]
        old = element if kind == 'element' else '%.6f' % position[kind[1]]
        if text == old:
            return
        if kind == 'element':
            ok = self.window.edit(tr('Change element'), lambda s: ops.set_element(s, index, text))
        else:
            try:
                value = float(text)
            except ValueError:
                value = None
            ok = value is not None and self.window.edit(
                tr('Change coordinates'), lambda s: ops.set_coordinate(s, index, kind[1], value))
            if value is None:
                self.window.toast(tr('Coordinates must be numbers: %s') % text)
        if not ok:
            widget.atom = None
            widget.set_text(old)
            widget.atom = index

    def _flag_toggled(self, widget, axis):
        if widget.atom is None or self.syncing:
            return
        index, value = widget.atom, widget.get_active()
        if not self.window.edit(tr('Change selective flags'), lambda s: ops.set_flag(s, index, axis, value)):
            widget.atom = None
            widget.set_active(not value)
            widget.atom = index

    def _table_selected(self):
        """Rows picked in the table select the same atoms in the view."""
        if self.syncing:
            return
        view = self.window.current_view()
        if view is None:
            return
        bits = self.table_selection.get_selection()
        picked = [bits.get_nth(i) for i in range(bits.get_size())]
        self.syncing = True
        try:
            view.set_selection([(i, 0, 0, 0) for i in picked])
        finally:
            self.syncing = False

    def sync_table_selection(self, view):
        if self.syncing or view is None:
            return
        atoms = [i for i in view.selected_atoms() if i < len(self.rows)]
        self.syncing = True
        try:
            self.table_selection.unselect_all()
            for i in atoms:
                self.table_selection.select_item(i, False)
            if atoms:
                self.table.scroll_to(atoms[0], None, Gtk.ListScrollFlags.NONE, None)
        finally:
            self.syncing = False

    # ---- POSCAR text -----------------------------------------------------------------------
    def _text(self):
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        self.textview = Gtk.TextView(monospace=True, wrap_mode=Gtk.WrapMode.NONE, left_margin=6, top_margin=6)
        self.textview.get_buffer().connect('changed', lambda *_: self._text_changed())
        self.textview.get_buffer().set_enable_undo(True)
        scroller = Gtk.ScrolledWindow(min_content_height=240, max_content_height=240, propagate_natural_height=True)
        scroller.set_child(self.textview)
        box.append(Gtk.Frame(child=scroller))
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.text_apply = Gtk.Button(label=tr('Apply text'), tooltip_text=tr('Reads the text as a POSCAR and replaces the current structure'))
        self.text_apply.connect('clicked', lambda *_: self.apply_text())
        self.text_revert = Gtk.Button(label=tr('Revert'), tooltip_text=tr('Discard text changes'))
        self.text_revert.connect('clicked', lambda *_: self.fill_text())
        line.append(self.text_apply)
        line.append(self.text_revert)
        box.append(line)
        self.edits += [self.textview, self.text_apply]
        return box

    def _text_changed(self):
        if not self.syncing:
            self.text_dirty = True

    def fill_text(self):
        document = self.window.current_document()
        self.syncing = True
        try:
            self.textview.get_buffer().set_text(ops.poscar_text(document['structure']) if document else '')
        finally:
            self.syncing = False
        self.text_dirty = False

    def apply_text(self):
        if not self.text_dirty:
            return True
        buffer = self.textview.get_buffer()
        text = buffer.get_text(*buffer.get_bounds(), True)
        try:
            parsed = ops.parse_poscar(text)
        except Exception as error:
            self.window.toast(tr('Error in the POSCAR text: %s') % (str(error).strip().splitlines() or [tr('Wrong format')])[0])
            return False
        if self.window.edit(tr('Apply text'), lambda s: s.setStructure(parsed), clear_selection=True):
            self.text_dirty = False
            return True
        return False

    def _stack_switched(self):
        name = self.atom_stack.get_visible_child_name()
        if name == 'table' and self.text_dirty and self.window_editable():
            if not self.apply_text():
                self.atom_stack.set_visible_child_name('text')
                return
        if name == 'text' and not self.text_dirty:
            self.fill_text()

    # ---- options and buttons ---------------------------------------------------------------
    def _coordinates_changed(self):
        if not self.syncing:
            cartesian = self.coordinates.get_selected() == 1
            self.window.edit(tr('Coordinates'), lambda s: ops.set_coordinates_mode(s, cartesian))

    def _selective_changed(self):
        if not self.syncing:
            value = self.selective.get_active()
            self.window.edit(tr('Selective dynamics'), lambda s: s.setSelective(1 if value else 0))

    def selected(self):
        view = self.window.current_view()
        atoms = view.selected_atoms() if view else []
        if not atoms:
            self.window.toast(tr('Select atoms first (Space or Shift+drag in the view, or click in the table)'))
        return atoms

    def delete_selected(self):
        atoms = self.selected()
        if atoms:
            from p4vasp.atom_movement import delete_selected
            self.window.edit(tr('Delete %d atoms') % len(atoms), lambda s: delete_selected(s, atoms, len(s)),
                             clear_selection=True)

    def set_flags(self, flags):
        atoms = self.selected()
        if atoms:
            label = ' '.join('T' if f else 'F' for f in flags)
            self.window.edit(tr('Set selected atoms to %s') % label, lambda s: ops.set_flags(s, atoms, flags))

    def add_atom(self):
        element = self.element_entry.get_text()
        added = []
        if self.window.edit(tr('Add atoms'), lambda s: added.append(ops.add_atom(s, element))):
            view = self.window.current_view()
            view.set_selection([(added[0], 0, 0, 0)])

    # ---- lattice (1.x Lattice) ---------------------------------------------------------------
    def _lattice(self):
        self.heading(tr('Lattice'))
        self.crystal = Gtk.DropDown.new_from_strings([label for _, label, _ in ops.CRYSTAL_SYSTEMS])
        self.crystal.connect('notify::selected', lambda *_: self._lattice_changed())
        self.box.append(self.crystal)
        self.edits.append(self.crystal)
        grid = Gtk.Grid(column_spacing=6, row_spacing=6, column_homogeneous=True)
        self.lattice_spins = {}
        for n, (key, label) in enumerate(LATTICE_LABELS):
            caption = Gtk.Label(label=label, xalign=0)
            caption.add_css_class('caption')
            spin = Gtk.SpinButton.new_with_range(0.01 if n < 3 else 1., 1000. if n < 3 else 179., 0.01)
            spin.set_digits(4)
            spin.connect('value-changed', lambda *_: self._lattice_changed())
            grid.attach(caption, n % 3, (n//3)*2, 1, 1)
            grid.attach(spin, n % 3, (n//3)*2+1, 1, 1)
            self.lattice_spins[key] = spin
        self.box.append(grid)
        self.basis_label = Gtk.Label(xalign=0, selectable=True)
        self.basis_label.add_css_class('monospace')
        self.basis_label.add_css_class('caption')
        self.box.append(self.basis_label)
        self.lattice_apply = Gtk.Button(label=tr('Apply lattice'))
        self.lattice_apply.connect('clicked', lambda *_: self.apply_lattice())
        self.box.append(self.lattice_apply)
        self.edits.append(self.lattice_apply)
        self.box.append(_caption(tr('The new lattice is placed with a along x and b in the xy plane. Atoms in fractional coordinates follow the cell; atoms in Cartesian coordinates stay put (as 1.x Lattice).')))
        self.new_basis = None

    def lattice_values(self):
        return {key: spin.get_value() for key, spin in self.lattice_spins.items()}

    def _lattice_changed(self):
        if self.syncing:
            return
        key, _, free = ops.CRYSTAL_SYSTEMS[self.crystal.get_selected()]
        values = ops.constrain(key, self.lattice_values())
        self.syncing = True
        try:
            for name, spin in self.lattice_spins.items():
                spin.set_value(values[name])
                spin.set_sensitive(name in free and self.window_editable())
        finally:
            self.syncing = False
        try:
            self.new_basis = ops.lattice_basis(**values)
            self.basis_label.set_text('\n'.join('%10.5f %10.5f %10.5f' % v for v in self.new_basis))
            self.lattice_apply.set_sensitive(self.window_editable())
        except ValueError as error:
            self.new_basis = None
            self.basis_label.set_text(str(error))
            self.lattice_apply.set_sensitive(False)

    def fill_lattice(self, structure):
        values = ops.lattice_parameters(structure.basis, structure.scaling[0] if len(structure.scaling) == 1 and
                                        structure.scaling[0] > 0 else 1.)
        system = ops.guess_system(values)
        self.syncing = True
        try:
            self.crystal.set_selected([k for k, _, _ in ops.CRYSTAL_SYSTEMS].index(system))
            for name, spin in self.lattice_spins.items():
                spin.set_value(values[name])
        finally:
            self.syncing = False
        self._lattice_changed()

    def apply_lattice(self):
        basis = self.new_basis
        if basis is not None:
            self.window.edit(tr('Apply lattice'), lambda s: ops.set_basis(s, basis))

    # ---- multiply cell (1.x Multiply cell) --------------------------------------------------
    def _multiply(self):
        self.heading(tr('Make supercell'))
        line = Gtk.Box(spacing=6)
        self.multiply_spins = []
        for axis in 'abc':
            spin = Gtk.SpinButton.new_with_range(1, 20, 1)
            spin.set_tooltip_text(tr('Multiple along %s') % axis)
            line.append(spin)
            self.multiply_spins.append(spin)
        button = Gtk.Button(label=tr('Make supercell'), hexpand=True)
        button.connect('clicked', lambda *_: self.multiply())
        line.append(button)
        self.box.append(line)
        self.edits += self.multiply_spins+[button]
        expander = Gtk.Expander(label=tr('By an integer matrix (supercell / cell change)'))
        inner = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin_top=6)
        grid = Gtk.Grid(column_spacing=6, row_spacing=6, column_homogeneous=True)
        self.matrix_spins = []
        for i in range(3):
            row = []
            for j in range(3):
                spin = Gtk.SpinButton.new_with_range(-20, 20, 1)
                spin.set_value(1 if i == j else 0)
                grid.attach(spin, j, i, 1, 1)
                row.append(spin)
                self.edits.append(spin)
            self.matrix_spins.append(row)
        inner.append(grid)
        inner.append(_caption(tr("New lattice a'ᵢ = Σⱼ nᵢⱼ aⱼ; atoms outside the cell or overlapping are removed.")))
        button = Gtk.Button(label=tr('Apply matrix'))
        button.connect('clicked', lambda *_: self.multiply_matrix())
        inner.append(button)
        self.edits.append(button)
        expander.set_child(inner)
        self.box.append(expander)

    def multiply(self):
        counts = [int(s.get_value()) for s in self.multiply_spins]
        if counts != [1, 1, 1]:
            self.window.edit(tr('Supercell %d×%d×%d') % tuple(counts), lambda s: ops.multiply(s, *counts),
                             clear_selection=True)

    def multiply_matrix(self):
        matrix = [[int(s.get_value()) for s in row] for row in self.matrix_spins]
        self.window.edit(tr('Apply matrix'), lambda s: ops.multiply_matrix(s, matrix), clear_selection=True)

    # ---- refresh -------------------------------------------------------------------------------
    def window_editable(self):
        view = self.window.current_view()
        return bool(view is not None and view.editable)

    def refresh(self):
        """Read the current tab's initial structure into the page."""
        view = self.window.current_view()
        document = self.window.current_document()
        editable = self.window_editable()
        self.banner.set_revealed(view is not None and not editable)
        for widget in self.edits:
            widget.set_sensitive(editable)
        self.save_button.set_sensitive(view is not None)
        self.export_button.set_visible(bool(document and any(k == 'sequence' for k, _, _ in document['frames'])))
        history = document.get('history') if document else None
        self.undo_button.set_sensitive(bool(editable and history and history.undo))
        self.redo_button.set_sensitive(bool(editable and history and history.redo))
        structure = document['structure'] if document else None
        self.rows = ops.atom_rows(structure) if structure is not None else []
        self.syncing = True
        try:
            self.store.splice(0, self.store.get_n_items(), [AtomItem(i) for i in range(len(self.rows))])
            if structure is not None:
                self.coordinates.set_selected(1 if structure.isCartesian() else 0)
                self.selective.set_active(structure.isSelective())
                cartesian = structure.isCartesian()
                for axis in range(3):
                    self.columns[('coordinate', axis)].set_title(('xyz' if cartesian else 'abc')[axis])
                    self.columns[('flag', axis)].set_visible(structure.isSelective())
        finally:
            self.syncing = False
        if structure is not None:
            self.fill_lattice(structure)
            if self.atom_stack.get_visible_child_name() == 'text':
                self.fill_text()
            else:
                self.text_dirty = False
        self.sync_table_selection(view)

