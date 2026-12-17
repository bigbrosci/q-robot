"""Bulk page: build with ASE (top left), import from the Materials Project (bottom left),
the current structure with preview and save on the right."""
from io import StringIO
import re
from p4vasp.gtk3 import Gtk, GLib
from p4vasp.gtk3.file_dialogs import entry
from p4vasp.gtk3.single_atom import InputFolderDialog
from p4vasp.ase_bulk import CRYSTALS, BulkTask, parameters
from p4vasp.bulk_geometry import TYPICAL_U


def section(title, child, scroll=True):
    """Framed section with a bold title; scroll=False keeps the whole child visible."""
    frame = Gtk.Frame()
    label = Gtk.Label(xalign=0)
    label.set_markup('<b>%s</b>' % GLib.markup_escape_text(title))
    frame.set_label_widget(label)
    child.set_border_width(8)
    if scroll:
        scrolled = Gtk.ScrolledWindow()
        scrolled.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        scrolled.add(child)
        child = scrolled
    frame.add(child)
    return frame


def repeat_row(widgets):
    box = Gtk.Box(spacing=6)
    for title, widget in zip(('n1', 'n2', 'n3'), widgets):
        widget.set_width_chars(3)
        box.pack_start(Gtk.Label(label=title), False, False, 0)
        box.pack_start(widget, True, True, 0)
    return box


class BulkPage(Gtk.Box):
    def __init__(self):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=8)
        self.set_border_width(8)
        self.result = None
        self.result_origin = None  # 'ase' or 'mp': which section made the current structure
        self.task = None
        self.alive = True
        self.directory = None
        self.preview_window = None
        grid = Gtk.Grid(column_spacing=10, row_spacing=8)
        self.name = entry('Cu')
        self.name.set_placeholder_text('Element / formula: Cu, Si, NaCl')
        self.crystal = Gtk.ComboBoxText()
        for name in CRYSTALS: self.crystal.append_text(name)
        self.crystal.set_active(1)
        self.mode = Gtk.ComboBoxText()
        for name in ('primitive', 'orthorhombic', 'cubic'): self.mode.append_text(name)
        self.mode.set_active(0)
        for row, (title, widget) in enumerate((('Element / formula', self.name),
                ('Crystal structure', self.crystal), ('Cell type', self.mode))):
            grid.attach(Gtk.Label(label=title, xalign=0), 0, row, 1, 1)
            grid.attach(widget, 1, row, 3, 1)
        self.fields = {}
        for index, (key, label, value) in enumerate((('a','a (Å)','3.615'), ('b','b (Å)',''),
                ('c','c (Å)',''), ('alpha','alpha (°)',''), ('u','u (fraction)','0.375'))):
            widget = entry(value)
            self.fields[key] = widget
            grid.attach(Gtk.Label(label=label, xalign=0), (index%2)*2, 3+index//2, 1, 1)
            grid.attach(widget, (index%2)*2+1, 3+index//2, 1, 1)
        self.repeat = [entry('1') for _ in range(3)]
        grid.attach(Gtk.Label(label='Supercell', xalign=0), 0, 6, 1, 1)
        grid.attach(repeat_row(self.repeat), 1, 6, 3, 1)
        self.settings = grid
        self.build_button = Gtk.Button(label='Build bulk')
        ase_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8)
        ase_box.pack_start(grid, False, False, 0)
        row = Gtk.Box(spacing=8)
        row.pack_start(self.build_button, False, False, 0)
        ase_box.pack_start(row, False, False, 0)
        note = Gtk.Label(xalign=0, label='Ideal crystal from a prototype; lattice values are your inputs, not optimized results.')
        note.set_line_wrap(True); note.get_style_context().add_class('dim-label')
        ase_box.pack_start(note, False, False, 0)
        self.ase_section = section('Build with ASE', ase_box, scroll=False)
        self.mp_section = section('Import from Materials Project', self.create_mp_box())  # scrolls on short screens
        left = Gtk.Paned(orientation=Gtk.Orientation.VERTICAL)
        left.pack1(self.ase_section, False, False)  # ASE keeps its form height; MP results get the rest
        left.pack2(self.mp_section, True, False)
        self.left_pane = left

        right_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        from p4vasp.Selection import Selection
        from p4vasp.gtk3.structure_view import StructureView
        self.structure_view = StructureView(self, editable=False, selected=Selection())
        self.structure_view.show_cell = True
        self.structure_view.default_zoom = 1.
        self.structure_view.set_size_request(260, 220)
        self.structure_view.set_hexpand(True); self.structure_view.set_vexpand(True)
        right_box.pack_start(self.structure_view, True, True, 0)
        self.summary = Gtk.Label(xalign=0)
        self.summary.set_line_wrap(True)
        self.summary.set_selectable(True)
        self.summary.set_max_width_chars(60)
        right_box.pack_start(self.summary, False, False, 0)
        actions = Gtk.Box(spacing=8)
        self.cancel_button = Gtk.Button(label='Cancel')
        self.preview_button = Gtk.Button(label='Open 3D window')
        self.save_button = Gtk.Button(label='Save POSCAR')
        for button in (self.cancel_button, self.preview_button, self.save_button):
            actions.pack_start(button, False, False, 0)
        right_box.pack_start(actions, False, False, 0)
        self.status = Gtk.Label(label='Build a crystal with ASE (top left) or import one from the Materials Project (bottom left).', xalign=0)
        self.status.set_line_wrap(True)
        self.status.set_max_width_chars(60)
        right_box.pack_start(self.status, False, False, 0)
        self.structure_section = section('Structure', right_box, scroll=False)
        self.structure_title = self.structure_section.get_label_widget()

        paned = Gtk.Paned(orientation=Gtk.Orientation.HORIZONTAL)
        paned.pack1(left, False, False)  # settings keep their width; the structure view grows
        paned.pack2(self.structure_section, True, False)
        self.paned = paned
        self.pack_start(paned, True, True, 0)
        self.build_button.connect('clicked', self.build)
        self.cancel_button.connect('clicked', self.cancel)
        self.preview_button.connect('clicked', self.preview)
        self.save_button.connect('clicked', self.save)
        for widget in (self.name, self.crystal, self.mode, *self.fields.values(), *self.repeat):
            widget.connect('changed', self.changed, 'ase')
        for widget in (self.mp_cell, *self.mp_repeat):
            widget.connect('changed', self.changed, 'mp')
        from p4vasp.gtk3.install_hint import InstallHint
        self.install_hint = InstallHint('ASE', 'install-science.sh')
        self.pack_end(self.install_hint, False, False, 0)
        self.connect('destroy', self.destroyed)
        self.update_fields()
        self.set_busy(False)

    # Materials Project ------------------------------------------------------------
    def create_mp_box(self):
        from p4vasp.mp_import import CELLS
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        row = Gtk.Box(spacing=6)
        self.mp_query = entry('')
        self.mp_query.set_placeholder_text('mp-149, Fe2O3 or Li-Fe-O')
        self.mp_query.connect('activate', self.mp_search)
        self.mp_search_button = Gtk.Button(label='Search')
        self.mp_search_button.connect('clicked', self.mp_search)
        row.pack_start(self.mp_query, True, True, 0); row.pack_start(self.mp_search_button, False, False, 0)
        box.pack_start(row, False, False, 0)
        # ID, formula, space group, E above hull, sites, notes
        self.mp_rows = Gtk.ListStore(str, str, str, str, str, str)
        self.mp_view = Gtk.TreeView(model=self.mp_rows)
        for index, title in enumerate(('ID', 'Formula', 'Space group', 'E above hull (eV/atom)', 'Sites', 'Notes')):
            column = Gtk.TreeViewColumn(title, Gtk.CellRendererText(), text=index)
            column.set_resizable(True); column.set_sort_column_id(index)
            self.mp_view.append_column(column)
        self.mp_view.get_selection().connect('changed', lambda *_: self.set_busy(self.task is not None))
        self.mp_view.connect('row-activated', lambda *_: self.mp_import())
        scrolled = Gtk.ScrolledWindow()
        scrolled.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        scrolled.set_min_content_height(110)
        scrolled.add(self.mp_view)
        box.pack_start(scrolled, True, True, 0)
        grid = Gtk.Grid(column_spacing=10, row_spacing=6)
        self.mp_cell = Gtk.ComboBoxText()
        for name in CELLS: self.mp_cell.append_text(name)
        self.mp_cell.set_active(0)
        self.mp_repeat = [entry('1') for _ in range(3)]
        grid.attach(Gtk.Label(label='Cell', xalign=0), 0, 0, 1, 1); grid.attach(self.mp_cell, 1, 0, 1, 1)
        grid.attach(Gtk.Label(label='Supercell', xalign=0), 0, 1, 1, 1); grid.attach(repeat_row(self.mp_repeat), 1, 1, 1, 1)
        box.pack_start(grid, False, False, 0)
        row = Gtk.Box(spacing=6)
        self.mp_import_button = Gtk.Button(label='Import selected')
        self.mp_import_button.connect('clicked', lambda *_: self.mp_import())
        row.pack_start(self.mp_import_button, False, False, 0)
        box.pack_start(row, False, False, 0)
        note = Gtk.Label(xalign=0, label='Computed (DFT-relaxed) structures. '
                                         'Set the API key in Settings › General.')
        note.set_line_wrap(True); note.get_style_context().add_class('dim-label')
        box.pack_start(note, False, False, 0)
        return box

    def mp_selected(self):
        model, rows = self.mp_view.get_selection().get_selected()
        return model[rows][0] if rows is not None else None

    def mp_task(self, request, label, done):
        from p4vasp.mp_key import load
        from p4vasp.mp_import import worker_command
        if self.task is not None: return
        key = load()[0]
        if not key:
            self.status.set_text('No Materials Project API key. Add it in Settings › General.')
            return
        request = dict(request, api_key=key)
        task = BulkTask(request, lambda result, error: GLib.idle_add(done, task, result, error),
                        timeout=60, command_factory=worker_command, label=label)
        self.task = task
        self.set_busy(True)
        self.status.set_text(label+'…')
        task.start()

    def mp_search(self, *_):
        from p4vasp.mp_import import parse_query
        query = self.mp_query.get_text().strip()
        try: parse_query(query)
        except ValueError as error:
            self.status.set_text(str(error)); return
        self.mp_task(dict(action='search', query=query), 'Searching the Materials Project', self.mp_found)

    def mp_found(self, task, result, error):
        if not self.alive or self.task is not task: return False
        self.task = None
        if task.cancelled.is_set(): error = 'Materials Project search cancelled.'
        if error:
            self.status.set_text(error)
        else:
            self.mp_rows.clear()
            for row in result['rows']:
                hull = row['energy_above_hull']
                notes = ', '.join(note for note, flag in (('stable', row['is_stable']), ('theoretical', row['theoretical'])) if flag)
                self.mp_rows.append([row['material_id'], row['formula'],
                                     '%s (%s)' % (row['spacegroup'], row['spacegroup_number']) if row['spacegroup'] else '',
                                     '' if hull is None else '%.3f' % hull, '' if row['nsites'] is None else str(row['nsites']), notes])
            shown = len(result['rows'])
            self.status.set_text(('No matching entries.' if not shown else
                                  'Showing %d of %d entries, lowest energy above hull first. Select one and click Import selected.'
                                  % (shown, result['total'])))
            if shown: self.mp_view.get_selection().select_path(Gtk.TreePath.new_first())
        self.set_busy(False)
        return False

    def mp_import(self):
        material_id = self.mp_selected()
        if material_id is None or self.task is not None: return
        request = dict(action='fetch', material_id=material_id, cell=self.mp_cell.get_active_text(),
                       repeat=[w.get_text().strip() for w in self.mp_repeat])
        self.clear_result()
        self.mp_task(request, 'Importing %s from the Materials Project' % material_id, self.finished)

    # Structure (right) ------------------------------------------------------------
    def notifyAtomSelection(self, selection, origin):  # StructureView owner hooks (read-only view)
        self.structure_view.queue_draw()

    def editable_source(self):
        return None

    def edit(self, *args, **kwargs):
        pass

    def show_structure(self):
        from p4vasp.gtk3.structure_view import structure_data
        data = None
        if self.result is not None:
            try:
                from p4vasp.Structure import Structure
                structure = Structure()
                structure.read(StringIO(self.result['poscar']))
                data = structure_data(structure)
            except Exception as error:
                self.status.set_text('Structure view: %s' % error)
        if data:
            self.structure_view.set_data(data)
            self.structure_view.pan = (0., 0., 0.)
        else:
            self.structure_view.data = None
        self.structure_view.set_selection([])
        source = (self.result or {}).get('source')
        title = ('Structure' if self.result is None else
                 'Structure — Materials Project %s' % source['material_id'] if source else 'Structure — ASE')
        self.structure_title.set_markup('<b>%s</b>' % GLib.markup_escape_text(title))
        self.structure_view.queue_draw()

    def clear_result(self):
        self.result = None
        self.result_origin = None
        self.summary.set_text('')
        self.close_preview()
        self.show_structure()

    def update_fields(self):
        crystal = self.crystal.get_active_text()
        active = CRYSTALS[crystal]
        for key, widget in self.fields.items(): widget.set_sensitive(key in active)
        u = self.fields['u']  # 1.18.0: a typical u for the prototype, unless the user typed their own
        if crystal in TYPICAL_U and u.get_text().strip() in ('',)+tuple(str(v) for v in TYPICAL_U.values()):
            u.set_text(str(TYPICAL_U[crystal]))

    def changed(self, widget=None, origin='ase'):
        """A setting changed: clear the structure only if that section made it."""
        self.update_fields()
        if self.result is None or self.result_origin != origin: return
        self.clear_result()
        self.preview_button.set_sensitive(False)
        self.save_button.set_sensitive(False)
        self.status.set_text('Settings changed. Click Build bulk to generate the new structure.' if origin == 'ase'
                             else 'Cell or supercell changed. Click Import selected to import again.')

    def request(self):
        result = {'name': self.name.get_text().strip(), 'crystal': self.crystal.get_active_text(),
                  'mode': self.mode.get_active_text(), 'repeat': [w.get_text().strip() for w in self.repeat]}
        result.update({key: widget.get_text().strip() for key, widget in self.fields.items()})
        parameters(result)
        return result

    def set_busy(self, busy):
        self.settings.set_sensitive(not busy)
        self.mp_query.set_sensitive(not busy)
        self.mp_search_button.set_sensitive(not busy)
        self.mp_cell.set_sensitive(not busy)
        for widget in self.mp_repeat: widget.set_sensitive(not busy)
        self.mp_import_button.set_sensitive(not busy and self.mp_selected() is not None)
        self.build_button.set_sensitive(not busy)
        self.cancel_button.set_sensitive(busy)
        self.preview_button.set_sensitive(not busy and self.result is not None)
        self.save_button.set_sensitive(not busy and self.result is not None)

    def build(self, *_):
        if self.task is not None: return
        try: request = self.request()
        except ValueError as error:
            self.status.set_text(str(error)); return
        self.clear_result()
        task = BulkTask(request, lambda result, error: GLib.idle_add(self.finished, task, result, error))
        self.task = task
        self.set_busy(True)
        self.status.set_text('Building bulk with ASE…')
        task.start()

    def finished(self, task, result, error):
        if not self.alive or self.task is not task: return False
        self.task = None
        if task.cancelled.is_set(): error = task.label+' cancelled.'
        if error:
            self.result = None
            self.status.set_text(error)
        else:
            self.result = result
            self.result_origin = 'mp' if result.get('source') else 'ase'
            rows = '\n'.join('  '+'  '.join('%.6g'%v for v in row) for row in result['cell'])
            source = result.get('source')
            if source:
                origin = '%s (%s) · Materials Project %s · %s cell\nSpace group %s (%s) · E above hull %s eV/atom' % (
                    source['material_id'], source['formula_pretty'], source['database_version'] or '', source['cell'],
                    source['spacegroup'], source['spacegroup_number'],
                    '?' if source['energy_above_hull'] is None else '%.3f' % source['energy_above_hull'])
                self.summary.set_text('%s · %d atoms\n%s\nCell vectors (Å):\n%s\nVolume: %.6g Å³' %
                                      (result['formula'], result['atoms'], origin, rows, result['volume']))
                self.status.set_text('Imported a computed (DFT-relaxed) structure. Preview or save POSCAR to a new folder; '
                                     'check the functional and lattice before reuse.')
            else:
                self.summary.set_text('%s · %d atoms · ASE %s\nCell vectors (Å):\n%s\nVolume: %.6g Å³' %
                                      (result['formula'], result['atoms'], result['ase_version'], rows, result['volume']))
                self.status.set_text('Bulk generated. Preview or save POSCAR to a new folder. Open the saved file in p4vasp for editing.')
        self.show_structure()
        self.set_busy(False)
        return False

    def cancel(self, *_):
        if self.task is not None:
            self.task.cancel()
            self.cancel_button.set_sensitive(False)
            self.status.set_text('Cancelling bulk generation…')

    def preview(self, *_):
        if self.result is None: return
        try:
            from p4vasp.Structure import Structure
            from p4vasp.gtk3.gas_phase import show_model_preview
            structure = Structure()
            structure.read(StringIO(self.result['poscar']))
            self.preview_window = show_model_preview(structure, 'Bulk preview — '+self.result['formula'],show_cell=True)
            self.preview_window.fitToStructure(include_cell=True)
            self.preview_window.redraw()
        except Exception as error: self.status.set_text(str(error))

    def parent_window(self):
        window = self.get_toplevel()
        return window if isinstance(window, Gtk.Window) else None

    def save(self, *_):
        if self.result is None: return
        from p4vasp.bulk_replay import bulk_contents
        from p4vasp.single_atom_inputs import write_contents
        result = self.result
        source = result.get('source')
        if source:
            import json
            name = re.sub('[^A-Za-z0-9_-]', '_', source['material_id']+'_'+result['formula'])
            contents = {'POSCAR': result['poscar'], 'mp_source.json': json.dumps(source, indent=2, ensure_ascii=False)+'\n'}
            summary = ('Creates a new folder with POSCAR and mp_source.json (Materials Project ID, database version, '
                       'cell choice and date; no API key).')
        else:
            name = re.sub('[^A-Za-z0-9_-]', '_', result['formula'])+'_bulk'
            contents = bulk_contents(result)
            summary = 'Creates a new folder with POSCAR, rebuild_bulk.py and rebuild_bulk.sh.'
        output = InputFolderDialog(self.parent_window(), result['formula'], self.directory,
            title='Save bulk POSCAR', folder_name=name, summary=summary,
            writer=lambda parent, name: write_contents(contents, parent, name),
            action_label='Save POSCAR').run()
        if output is not None:
            self.directory = output.parent
            self.status.set_text('Saved POSCAR and replay scripts in '+str(output))

    def close_preview(self):
        if self.preview_window is not None:
            if self.preview_window.win.getTitle().startswith('Bulk preview'):
                import cp4vasp
                self.preview_window.win.hide(); cp4vasp.VisSync()
            self.preview_window = None

    def destroyed(self, *_):
        self.alive = False
        if self.task is not None: self.task.cancel()
        self.close_preview()
