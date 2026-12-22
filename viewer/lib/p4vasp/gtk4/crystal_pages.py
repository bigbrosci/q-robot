"""建模 · 体相 and 表面 (1.x bulk and surface pages).

体相 builds an ideal crystal from an ASE prototype or imports a computed structure
from the Materials Project; 表面 cuts a slab from a metal preset, the structure
of the current tab or a POSCAR / CIF file. ASE and pymatgen run in the 1.x
short-lived workers (`ase_bulk`, `ase_surface`, `mp_import`), never in the GUI
process. A result opens in a new unsaved tab; 保存到新文件夹 writes the 1.x
folder (POSCAR with replay scripts, surface.json or mp_source.json).
"""
from io import StringIO
import json
import re
from p4vasp.i18n import tr

from p4vasp.gtk4 import Gio, GLib, Gtk, Adw
from p4vasp import structure_ops
from p4vasp.gtk4.model_panel import InstallHint, ModelPage, caption, short_error

CELL_MODES = (('primitive', tr('Primitive cell')), ('orthorhombic', tr('Orthorhombic cell')), ('cubic', tr('Cubic cell')))
MP_CELLS = (('as stored', tr('As in the database')), ('primitive', tr('Standard primitive cell')), ('conventional', tr('Conventional cell')))
LATTICE_FIELDS = (('a', 'a (Å)', '3.615'), ('b', 'b (Å)', ''), ('c', 'c (Å)', ''), ('alpha', 'α (°)', ''),
                  ('u', tr('u (fractional)'), '0.375'))
MISSING = re.compile(r'install-science|unavailable|could not start|no module|not bundle', re.I)


def dropdown(labels, selected=0):
    choice = Gtk.DropDown.new_from_strings(list(labels))
    choice.set_selected(selected)
    return choice


def safe_name(text):
    return re.sub(r'[^A-Za-z0-9_-]', '_', text)


class WorkerPage(ModelPage):
    """A page whose result comes from a short-lived science worker (one at a time)."""
    dependency = 'ASE'
    install_script, install_args = 'install-science.sh', ''
    missing = MISSING  # error text that means the dependency is not installed

    def __init__(self, window):
        super().__init__(window)
        self.task = None
        self.result = None
        self.result_view = None

    def result_section(self, save_tip, note=tr('Saves the structure as built and its replay information; for a structure edited in its tab, use “Save as POSCAR…” (Ctrl+S).')):
        """Status, install hint, result summary and 在新标签打开 / 保存到新文件夹 buttons."""
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        self.hint_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        self.hints = {}
        self.box.append(self.hint_box)
        self.heading(tr('Result'))
        self.summary = Gtk.Label(xalign=0, wrap=True, selectable=True, label=tr('No result yet.'))
        self.summary.add_css_class('caption')
        self.box.append(self.summary)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.open_button = Gtk.Button(label=tr('Open in a new tab'), tooltip_text=tr('Open this result in another tab'))
        self.open_button.connect('clicked', lambda *_: self.open_result())
        self.save_button = Gtk.Button(label=tr('Save to a new folder…'), tooltip_text=save_tip)
        self.save_button.connect('clicked', lambda *_: self.save())
        line.append(self.open_button)
        line.append(self.save_button)
        self.box.append(line)
        self.box.append(caption(note))

    def show_hint(self, visible):
        """Install command for the dependency of the last task (ASE or pymatgen)."""
        for hint in self.hints.values():
            hint.set_visible(False)
        if visible:
            if self.dependency not in self.hints:
                self.hints[self.dependency] = InstallHint(self.dependency, self.install_script, self.install_args)
                self.hint_box.append(self.hints[self.dependency])
            self.hints[self.dependency].set_visible(True)

    def hint_visible(self):
        return any(hint.get_visible() for hint in self.hints.values())

    def run(self, task, text):
        """Start task; its callback comes back on the GTK thread through GLib.idle_add."""
        self.task = task
        self.show_hint(False)
        self.set_status(text)
        self.set_busy(True)
        task.start()
        return task

    def callback(self, done):
        return lambda result, error: GLib.idle_add(self._finished, done, result, error)

    def _finished(self, done, result, error):
        task, self.task = self.task, None
        self.set_busy(False)
        if task is None:
            return GLib.SOURCE_REMOVE  # page shut down
        if task.cancelled.is_set():
            error = tr('Canceled.')
        if error:
            self.show_hint(bool(self.missing.search(error)))
            self.set_status(error, error=True)
        else:
            done(result)
        return GLib.SOURCE_REMOVE

    def cancel(self):
        if self.task is not None:
            self.task.cancel()
            self.cancel_button.set_sensitive(False)
            self.set_status(tr('Canceling…'))

    def shutdown(self):
        if self.task is not None:
            self.task.cancel()

    def show_result(self, result, summary, title):
        self.result = result
        self.summary.set_text(summary)
        self.result_title = title
        self.set_busy(False)
        return self.open_result()

    def clear_result(self, text):
        if self.result is not None:
            self.result = None
            self.summary.set_text(tr('The settings changed, so the result is no longer valid.')+text)
            self.set_busy(self.task is not None)

    def open_result(self):
        if self.result is None:
            return None
        try:
            structure = structure_ops.parse_poscar(self.result['poscar'])
        except Exception as error:
            self.set_status(tr('Cannot read the generated structure: %s') % short_error(error), error=True)
            return None
        self.result_view = self.window.open_structure(structure, self.result_title, self.directory)
        return self.result_view

    def save_folder(self, title, name, summary, contents, written):
        from p4vasp.single_atom_inputs import write_contents
        return self.folder_dialog(title, name, summary, lambda parent, folder: write_contents(contents, parent, folder),
                                  lambda target: self.set_status(tr('Saved to %s') % target), written)


class BulkPage(WorkerPage):
    """体相: ASE prototypes (top) and the Materials Project (bottom)."""
    title = tr('Bulk')

    def __init__(self, window):
        super().__init__(window)
        from p4vasp.ase_bulk import CRYSTALS
        self.crystals = list(CRYSTALS)
        self.mp_rows = []
        self.box.append(caption(tr('Build an ideal crystal from an ASE prototype (the lattice parameters are your input, not an optimized result), or import a computed (DFT-relaxed) structure from Materials Project. The result opens in a new tab.')))

        self.heading(tr('Build a crystal with ASE'))
        group = self.boxed()
        self.name = Gtk.Entry(text='Cu', placeholder_text=tr('Cu, Si, NaCl'), width_chars=10)
        self.row(group, tr('Element / formula'), self.name, subtitle=tr('One formula unit of the prototype, e.g. Cu, NaCl, CaF2'))
        self.crystal = dropdown(self.crystals, self.crystals.index('fcc'))
        self.row(group, tr('Crystal structure'), self.crystal)
        self.mode = dropdown([label for _, label in CELL_MODES])
        self.row(group, tr('Cell'), self.mode)
        self.fields, self.field_rows = {}, {}
        for key, label, value in LATTICE_FIELDS:
            self.fields[key] = self.entry(value, 7)
            self.field_rows[key] = self.row(group, label, self.fields[key])
        self.repeat = [self.entry('1', 3) for _ in range(3)]
        self.row(group, tr('Supercell n1 n2 n3'), *self.repeat)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label=tr('Build crystal'))
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label=tr('Cancel'), sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)

        self.heading('Materials Project')
        line = Gtk.Box(spacing=6)
        self.mp_query = Gtk.Entry(placeholder_text=tr('mp-149, Fe2O3 or Li-Fe-O'), hexpand=True)
        self.mp_query.connect('activate', lambda *_: self.mp_search())
        self.mp_search_button = Gtk.Button(label=tr('Search'))
        self.mp_search_button.connect('clicked', lambda *_: self.mp_search())
        line.append(self.mp_query)
        line.append(self.mp_search_button)
        self.box.append(line)
        self.mp_list = Gtk.ListBox(selection_mode=Gtk.SelectionMode.SINGLE)
        self.mp_list.add_css_class('boxed-list')
        self.mp_list.connect('row-selected', lambda *_: self.set_busy(self.task is not None))
        self.mp_list.connect('row-activated', lambda *_: self.mp_import())
        scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, max_content_height=260,
                                      propagate_natural_height=True, child=self.mp_list)
        self.mp_scroller = scroller
        scroller.set_visible(False)
        self.box.append(scroller)
        group = self.boxed()
        self.mp_cell = dropdown([label for _, label in MP_CELLS])
        self.row(group, tr('Cell'), self.mp_cell, subtitle=tr('Primitive / conventional cell from pymatgen symmetry analysis (symprec 0.1)'))
        self.mp_repeat = [self.entry('1', 3) for _ in range(3)]
        self.row(group, tr('Supercell n1 n2 n3'), *self.mp_repeat)
        self.mp_import_button = Gtk.Button(label=tr('Import selected'), sensitive=False)
        self.mp_import_button.connect('clicked', lambda *_: self.mp_import())
        self.box.append(self.mp_import_button)
        self.key_note = caption('')
        self.box.append(self.key_note)
        self.result_section(tr('POSCAR plus a replay script (ASE) or mp_source.json (Materials Project ID, version and date; no API key)'))

        for widget in (self.name, *self.fields.values(), *self.repeat):
            widget.connect('changed', lambda *_: self.changed('ase'))
        for widget in (self.crystal, self.mode):
            widget.connect('notify::selected', lambda *_: self.changed('ase'))
        for widget in self.mp_repeat:
            widget.connect('changed', lambda *_: self.changed('mp'))
        self.mp_cell.connect('notify::selected', lambda *_: self.changed('mp'))
        self.update_fields()
        self.update_key()
        self.set_busy(False)
        self.set_status(tr('Build a crystal at the top left, or search Materials Project below.'))

    # ---- ASE --------------------------------------------------------------------------
    def crystal_name(self):
        return self.crystals[self.crystal.get_selected()]

    def update_fields(self):
        from p4vasp.ase_bulk import CRYSTALS
        from p4vasp.bulk_geometry import TYPICAL_U
        crystal = self.crystal_name()
        needed = CRYSTALS[crystal]
        for key, row in self.field_rows.items():
            row.set_visible(key in needed)
        u = self.fields['u']  # 1.18.0: a typical u for the prototype, unless the user typed their own
        if crystal in TYPICAL_U and u.get_text().strip() in ('',)+tuple(str(v) for v in TYPICAL_U.values()):
            u.set_text(str(TYPICAL_U[crystal]))

    def changed(self, origin):
        self.update_fields()
        if self.result is not None and self.result.get('origin') == origin:
            self.clear_result(tr('Click “Build crystal” to generate it again.') if origin == 'ase' else tr('Click “Import selected” to import it again.'))

    def request(self):
        from p4vasp.ase_bulk import CRYSTALS, parameters
        crystal = self.crystal_name()
        request = {'name': self.name.get_text().strip(), 'crystal': crystal,
                   'mode': CELL_MODES[self.mode.get_selected()][0], 'repeat': [w.get_text().strip() for w in self.repeat]}
        request.update({key: self.fields[key].get_text().strip() for key in CRYSTALS[crystal]})
        parameters(request)
        return request

    def set_busy(self, busy):
        for widget in (self.name, self.crystal, self.mode, *self.fields.values(), *self.repeat, self.mp_query,
                       self.mp_search_button, self.mp_cell, *self.mp_repeat, self.build_button, self.mp_list):
            widget.set_sensitive(not busy)
        self.mp_import_button.set_sensitive(not busy and self.mp_selected() is not None)
        self.cancel_button.set_sensitive(busy)
        self.open_button.set_sensitive(not busy and self.result is not None)
        self.save_button.set_sensitive(not busy and self.result is not None)

    def build(self):
        from p4vasp.ase_bulk import BulkTask
        if self.task is not None:
            return None
        try:
            request = self.request()
        except ValueError as error:
            self.set_status(short_error(error), error=True)
            return None
        self.dependency = 'ASE'
        return self.run(BulkTask(request, self.callback(self.built)), tr('Building the crystal with ASE…'))

    def built(self, result):
        rows = '\n'.join('  '+'  '.join('%.6g' % v for v in row) for row in result['cell'])
        result['origin'] = 'mp' if result.get('source') else 'ase'
        source = result.get('source')
        if source:
            hull = '?' if source['energy_above_hull'] is None else '%.3f' % source['energy_above_hull']
            summary = (tr('%s · %d atoms · Materials Project %s (%s, %s)\nSpace group %s (%s) · E above hull %s eV/atom\nLattice vectors (Å):\n%s\nVolume %.6g Å³') % (
                           result['formula'], result['atoms'], source['material_id'], source['formula_pretty'],
                           source['database_version'] or tr('version unknown'), source['spacegroup'], source['spacegroup_number'],
                           hull, rows, result['volume']))
            title = '%s %s' % (source['material_id'], result['formula'])
            self.set_status(tr('Imported a computed (DFT-relaxed) structure; check the functional and lattice before reuse.'))
        else:
            request = result['request']
            summary = tr('%s · %d atoms · ASE %s (%s)\nLattice vectors (Å):\n%s\nVolume %.6g Å³') % (
                result['formula'], result['atoms'], result['ase_version'], request['crystal'], rows, result['volume'])
            title = tr('%s %s bulk') % (result['formula'], request['crystal'])
            self.set_status(tr('Built the ideal crystal and opened it in a new tab. The lattice is your input, not an optimized result.'))
        return self.show_result(result, summary, title)

    # ---- Materials Project ------------------------------------------------------------
    def update_key(self):
        from p4vasp.mp_key import load
        key, source = load()
        if not key:
            self.key_note.set_text(tr('No Materials Project API key: enter it in Settings › General, or set the MP_API_KEY environment variable.'))
        else:
            where = tr('Settings') if source == 'settings' else tr('environment variable %s') % source
            self.key_note.set_text(tr('Materials Project API key: set (from %s). The key goes only to the background process and is not written into results.') % where)
        return key

    def mp_selected(self):
        row = self.mp_list.get_selected_row()
        return getattr(row, 'material_id', None)

    def mp_task(self, request, text, done):
        from p4vasp.ase_bulk import BulkTask
        from p4vasp import mp_import
        if self.task is not None:
            return None
        key = self.update_key()
        if not key:
            self.set_status(tr('No Materials Project API key; see the note below.'), error=True)
            return None
        self.dependency = 'pymatgen'
        task = BulkTask(dict(request, api_key=key), self.callback(done), timeout=60,
                        command_factory=mp_import.worker_command, label='Materials Project')
        return self.run(task, text)

    def mp_search(self):
        from p4vasp.mp_import import parse_query
        query = self.mp_query.get_text().strip()
        try:
            parse_query(query)
        except ValueError:
            self.set_status(tr('Enter a Materials Project ID (mp-149), formula (Fe2O3) or chemical system (Li-Fe-O).'), error=True)
            return None
        return self.mp_task(dict(action='search', query=query), tr('Searching Materials Project…'), self.mp_found)

    def mp_found(self, result):
        self.mp_list.remove_all()
        for row in result['rows']:
            hull = row['energy_above_hull']
            notes = [text for text, flag in ((tr('stable'), row['is_stable']), (tr('theoretical'), row['theoretical'])) if flag]
            parts = ['%s (%s)' % (row['spacegroup'], row['spacegroup_number']) if row['spacegroup'] else '',
                     '' if hull is None else 'E above hull %.3f eV/atom' % hull,
                     '' if row['nsites'] is None else tr('%d sites') % row['nsites']] + notes
            item = Adw.ActionRow(title=GLib.markup_escape_text('%s · %s' % (row['material_id'], row['formula'])),
                                 subtitle=GLib.markup_escape_text(' · '.join(p for p in parts if p)), activatable=True)
            item.material_id = row['material_id']
            self.mp_list.append(item)
        shown = len(result['rows'])
        self.mp_scroller.set_visible(bool(shown))
        self.mp_scroller.set_min_content_height(min(260, 56*shown))  # the page's scroller would give it one row
        if shown:
            self.mp_list.select_row(self.mp_list.get_row_at_index(0))
            self.set_status(tr('Showing %d / %d entries, sorted by E above hull from low to high. Pick one and click “Import selected” (or double-click).') % (shown, result['total']))
        else:
            self.set_status(tr('No matching entries found.'))
        self.set_busy(False)

    def mp_import(self):
        material_id = self.mp_selected()
        if material_id is None or self.task is not None:
            return None
        request = dict(action='fetch', material_id=material_id, cell=MP_CELLS[self.mp_cell.get_selected()][0],
                       repeat=[w.get_text().strip() for w in self.mp_repeat])
        return self.mp_task(request, tr('Importing %s from Materials Project…') % material_id, self.built)

    # ---- save -------------------------------------------------------------------------
    def save(self):
        from p4vasp.bulk_replay import bulk_contents
        result = self.result
        if result is None:
            return None
        source = result.get('source')
        if source:
            contents = {'POSCAR': result['poscar'],
                        'mp_source.json': json.dumps(source, indent=2, ensure_ascii=False)+'\n'}
            return self.save_folder(tr('Save bulk · %s') % source['material_id'],
                                    safe_name(source['material_id']+'_'+result['formula']),
                                    tr('Creates a folder with POSCAR and mp_source.json (Materials Project ID, database version, cell choice and date; no API key).'), contents, tr('POSCAR, mp_source.json'))
        return self.save_folder(tr('Save bulk · %s') % result['formula'], safe_name(result['formula'])+'_bulk',
                                tr('Creates a folder with POSCAR, rebuild_bulk.py and rebuild_bulk.sh (regenerate with ASE).'),
                                bulk_contents(result), tr('POSCAR and replay script'))


class SurfacePage(WorkerPage):
    """表面: slab from a metal preset, the current tab or a bulk file (ASE)."""
    title = tr('surface').capitalize()
    SOURCES = (('preset', tr('Metal preset')), ('poscar', tr('Current tab')), ('file', tr('Open file…')))

    def __init__(self, window):
        super().__init__(window)
        from p4vasp.ase_surface import PRESETS
        self.presets = list(PRESETS)
        self.source = 'preset'
        self.source_poscar = None
        self.source_path = None
        self._syncing = False
        self.box.append(caption(tr('Cut a surface with ASE: metal presets use the standard surface cells; you can also cut from the structure in the current tab or a POSCAR / CIF file, with Miller indices relative to that cell. The result is a starting model, not optimized and not checked for stability.')))

        self.heading(tr('Source'))
        line = Gtk.Box(spacing=0, homogeneous=True)
        line.add_css_class('linked')
        self.source_buttons = {}
        group = None
        for key, label in self.SOURCES:
            button = Gtk.ToggleButton(label=label, group=group)
            group = group or button
            button.connect('clicked', lambda b, k=key: self.choose_source(k))
            line.append(button)
            self.source_buttons[key] = button
        self.box.append(line)
        self.source_label = caption('')
        self.box.append(self.source_label)

        group = self.boxed()
        self.preset = dropdown(self.presets)
        self.preset_row = self.row(group, tr('Metal surface'), self.preset)
        self.symbol = self.entry('Cu', 4)
        self.a = self.entry('3.615', 6)
        self.c = self.entry('', 6)
        self.lattice_row = self.row(group, tr('Element · a · c (Å)'), self.symbol, self.a, self.c,
                                    subtitle=tr('c is used only for hcp0001'))
        self.indices = [self.entry(v, 3) for v in (1, 1, 1)]
        self.row(group, tr('Miller indices h k l'), *self.indices)
        self.layers = self.entry('4', 4)
        self.layers_row = self.row(group, tr('Number of atomic layers'), self.layers)
        self.repeat = [self.entry('2', 3), self.entry('2', 3)]
        self.row(group, tr('In-plane repeat nx ny'), *self.repeat)
        self.vacuum = self.entry('10', 5)
        self.vacuum_row = self.row(group, tr('Vacuum (each side, Å)'), self.vacuum, subtitle=tr('The total vacuum is twice this value'))
        self.fixed = self.entry('2', 4)
        self.row(group, tr('Fixed bottom geometric layers'), self.fixed)
        self.tolerance = self.entry('0.3', 4)
        self.row(group, tr('Interlayer tolerance (Å)'), self.tolerance)
        placement = Gtk.Box(spacing=0)
        placement.add_css_class('linked')
        self.center_button = Gtk.ToggleButton(label=tr('Centered'), active=True)
        self.bottom_button = Gtk.ToggleButton(label=tr('At the bottom'), group=self.center_button)
        placement.append(self.center_button)
        placement.append(self.bottom_button)
        self.row(group, tr('Slab placement'), placement)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label=tr('Make surface'))
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label=tr('Cancel'), sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)
        self.result_section(tr('POSCAR, surface.json and replay scripts rebuild_surface.py / .sh'))

        for widget in (self.symbol, self.a, self.c, *self.indices, self.layers, *self.repeat, self.vacuum, self.fixed,
                       self.tolerance):
            widget.connect('changed', lambda *_: self.changed())
        self.preset.connect('notify::selected', lambda *_: self.changed())
        self.bottom_button.connect('toggled', lambda *_: self.changed())  # fires after the group switched
        self.source_buttons['preset'].set_active(True)
        self.update_fields()
        self.set_busy(False)
        self.set_status('')

    # ---- source -----------------------------------------------------------------------
    def choose_source(self, key):
        """金属预设; 当前标签 takes a snapshot of the tab's shown frame now; 打开文件… asks for a file."""
        if self._syncing:
            return
        if key == 'poscar':
            view = self.window.current_view()
            if view is None:
                self.set_status(tr('Open or create a tab with a bulk structure first.'), error=True)
                return self.sync_source()
            stream = StringIO()
            self.window.frame_structure(view).write(stream, newformat=1)
            self.source_poscar = stream.getvalue()
            self.source_title = view.document['title']
            self.set_source('poscar')
        elif key == 'file':
            self.choose_file()
            self.sync_source()
        else:
            self.set_source('preset')

    def sync_source(self):
        self._syncing = True
        try:
            self.source_buttons[self.source].set_active(True)
        finally:
            self._syncing = False

    def set_source(self, key):
        self.source = key
        self.sync_source()
        self.changed()

    def choose_file(self):
        dialog = Gtk.FileDialog(title=tr('Open bulk POSCAR / CIF'), modal=True)
        if self.directory:
            dialog.set_initial_folder(Gio.File.new_for_path(str(self.directory)))

        def done(dialog, result):
            try:
                chosen = dialog.open_finish(result)
            except GLib.Error:
                return  # cancelled
            if chosen is not None and chosen.get_path():
                self.use_file(chosen.get_path())
        dialog.open(self.window, None, done)
        return dialog

    def use_file(self, path):
        self.source_path = str(path)
        self.set_source('file')

    def update_fields(self):
        from p4vasp.ase_surface import PRESETS
        preset = self.source == 'preset'
        self.preset_row.set_visible(preset)
        self.lattice_row.set_visible(preset)
        self.c.set_sensitive(self.presets[self.preset.get_selected()] == 'hcp0001')
        self._syncing = True
        try:
            for widget, value in zip(self.indices, PRESETS[self.presets[self.preset.get_selected()]]):
                widget.set_sensitive(not preset)
                if preset and widget.get_text() != str(value):
                    widget.set_text(str(value))
        finally:
            self._syncing = False
        self.layers_row.set_title(tr('Number of atomic layers') if preset else tr('ASE equivalent layers'))
        bottom = self.bottom_button.get_active()
        self.vacuum_row.set_title(tr('Half of the total vacuum (Å)') if bottom else tr('Vacuum (each side, Å)'))
        self.vacuum_row.set_subtitle(tr('Lowest atom at z = 0.1 Å, the rest of the vacuum above') if bottom else tr('The total vacuum is twice this value'))
        if preset:
            self.source_label.set_text(tr("Metal presets use ASE's standard surface cells."))
        elif self.source == 'poscar':
            self.source_label.set_text(tr('Taken from tab %s (a snapshot from when “Current tab” was clicked); cut from this whole cell (supercell included).') % self.source_title)
        else:
            self.source_label.set_text(self.source_path or tr('Choose a periodic bulk POSCAR / CIF.'))

    def changed(self):
        if self._syncing:
            return
        self.update_fields()
        self.clear_result(tr('Click “Make surface” to generate it again.'))

    def request(self):
        from p4vasp.ase_surface import parameters
        request = dict(source=self.source, placement='bottom' if self.bottom_button.get_active() else 'center',
                       preset=self.presets[self.preset.get_selected()], symbol=self.symbol.get_text(),
                       a=self.a.get_text(), c=self.c.get_text(), indices=[w.get_text() for w in self.indices],
                       layers=self.layers.get_text(), repeat=[w.get_text() for w in self.repeat],
                       vacuum=self.vacuum.get_text(), fixed_layers=self.fixed.get_text(),
                       layer_tolerance=self.tolerance.get_text(), poscar=self.source_poscar or '',
                       path=self.source_path or '')
        return parameters(request)

    def set_busy(self, busy):
        for widget in (*self.source_buttons.values(), self.preset, self.symbol, self.a, *self.indices, self.layers,
                       *self.repeat, self.vacuum, self.fixed, self.tolerance, self.center_button, self.bottom_button,
                       self.build_button):
            widget.set_sensitive(not busy)
        self.c.set_sensitive(not busy and self.presets[self.preset.get_selected()] == 'hcp0001')
        for widget in self.indices:
            widget.set_sensitive(not busy and self.source != 'preset')
        self.cancel_button.set_sensitive(busy)
        self.open_button.set_sensitive(not busy and self.result is not None)
        self.save_button.set_sensitive(not busy and self.result is not None)

    def build(self):
        from p4vasp.ase_surface import SurfaceTask
        if self.task is not None:
            return None
        try:
            request = self.request()
        except ValueError as error:
            self.set_status(short_error(error), error=True)
            return None
        return self.run(SurfaceTask(request, self.callback(self.built)), tr('Cutting the surface with ASE…'))

    def built(self, result):
        place = tr('Centered: vacuum %.6g Å below, %.6g Å above') if result['placement'] == 'center' else tr('Bottom: %.6g Å below, %.6g Å above')
        summary = tr('%s · %d atoms · ASE %s\n%d geometric layers, %d atoms fixed. %s.') % (
            result['formula'], result['atoms'], result['ase_version'], result['geometric_layers'], result['fixed_atoms'],
            place % (result['vacuum_bottom'], result['vacuum_top']))
        label = result.get('source_label') or result['formula']
        if label == 'Bulk result':
            label = self.source_title if self.source == 'poscar' else result['formula']
        self.set_status(tr('Built the surface and opened it in a new tab. This is a starting model, not optimized and not checked for stability.'))
        return self.show_result(result, summary, tr('%s (%s) surface') % (label, ''.join(str(i) for i in result['request']['indices'])))

    def save(self):
        from p4vasp.surface_replay import surface_contents
        result = self.result
        if result is None:
            return None
        return self.save_folder(tr('Save surface · %s') % result['formula'], safe_name(result['formula'])+'_surface',
                                tr('Creates a folder with POSCAR, surface.json and the replay scripts rebuild_surface.py / rebuild_surface.sh. Existing folders are never overwritten.'), surface_contents(result), tr('POSCAR, surface.json and replay scripts'))
