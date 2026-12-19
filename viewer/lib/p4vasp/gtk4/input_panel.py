"""输入文件 (1.x INCAR generator and Generate POTCAR, new KPOINTS): pages that follow the current tab.

Decisions of 2026-12-13 (user): INCAR and POTCAR are migrated as pages (the
1.x POTCAR dialog and the one-click POTCAR button of the structure window are
one page); KPOINTS is new (always Gamma-centred, typed or from a k-point
spacing); 生成计算文件夹 writes POSCAR + the ticked INCAR / KPOINTS / POTCAR (no
DESCRIPTION) into a new folder; the 1.x New applet is not migrated.
The species and the INCAR system name come from the frame shown in the current
tab. Logic: the 1.x GTK-free `incar_generator` and `potcar` modules, so the
files are the same as in 1.x.
"""
from pathlib import Path
from p4vasp.i18n import enumeration, punct, tr

from p4vasp.gtk4 import Adw, Gio, GLib, Gtk
from p4vasp.gtk4.model_panel import ModelPage, caption, short_error

PAGES = (('models', tr('Models')), ('incar', 'INCAR'), ('kpoints', 'KPOINTS'), ('potcar', 'POTCAR'))
# Mutually exclusive presets and Q-robot's Frequency / NCORE exclusion (1.x IncarApplet).
EXCLUSIVE = ({'PBE', 'RPBE', 'R2SCAN', 'HSE06'}, {'Gas', 'Bulk', 'Slab'}, {'D3-0', 'D3-BJ', 'D4'},
             {'Opt', 'Single', 'TSopt', 'NEB', 'Dimer', 'MD', 'Frequency'}, {'Frequency', 'NCORE'})
CATEGORIES = {'Functional': tr('Functional'), 'Correction': tr('Correction'), 'Model': tr('Model'), 'System': tr('System'), 'Tasks': tr('Tasks')}


def resource_store():
    from p4vasp.resource_data import ResourceStore
    return ResourceStore()


def text_of(view):
    buffer = view.get_buffer()
    return buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), True)


def text_view(editable, height):
    view = Gtk.TextView(editable=editable, monospace=True, cursor_visible=editable, wrap_mode=Gtk.WrapMode.WORD_CHAR,
                        left_margin=6, right_margin=6, top_margin=4, bottom_margin=4)
    scroller = Gtk.ScrolledWindow(min_content_height=height, child=view)
    scroller.add_css_class('card')
    return view, scroller


class InputPage(ModelPage):
    """A page that reads the frame shown in the current tab."""

    def __init__(self, window):
        super().__init__(window)
        self.source = caption('')
        self.connect('map', lambda *_: self.refresh())

    def current(self):
        """(view, structure) of the current tab, or (None, None)."""
        view = self.window.current_view()
        if view is None or getattr(view, 'document', None) is None:
            return None, None
        return view, self.window.frame_structure(view)

    def folder(self):
        view = self.window.current_view()
        document = getattr(view, 'document', None)
        if document is None:
            return None
        return Path(self.window._folder(document))

    def save_dialog(self, title, name, callback):
        dialog = Gtk.FileDialog(title=title, modal=True, initial_name=name)
        folder = self.directory or self.folder()
        if folder:
            dialog.set_initial_folder(Gio.File.new_for_path(str(folder)))

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return  # cancelled
            if target is not None and target.get_path():
                callback(target.get_path())
        dialog.save(self.window, None, done)  # GTK asks before replacing a file
        return dialog

    def copy(self, text, what):
        self.get_clipboard().set(text)
        self.window.toast(tr('Copied %s') % what)


def frame_poscar(window, view):
    from io import StringIO
    stream = StringIO()
    window.frame_structure(view).write(stream, newformat=1)
    return stream.getvalue()


class ModelsPage(InputPage):
    """Keep all four input pages on the same structure and displayed frame."""
    title = tr('Models')

    def __init__(self, window):
        super().__init__(window)
        self.views = []
        self.selector = Gtk.DropDown()
        self.selection_handler = self.selector.connect('notify::selected', self.select)
        self.box.append(self.selector)
        self.box.append(self.source)
        self.heading('POSCAR')
        self.preview, scroll = text_view(False, 300)
        scroll.set_vexpand(True)
        self.box.append(scroll)
        window.tabs.connect('notify::n-pages', lambda *_: self.get_mapped() and self.refresh())

    def select(self, selector, *_):
        index = selector.get_selected()
        if index < len(self.views):
            self.window.tabs.set_selected_page(self.window.tabs.get_page(self.views[index]))

    def refresh(self):
        current = self.window.current_view()
        self.views = self.window.structure_views()
        titles = [self.window.tabs.get_page(view).get_title() for view in self.views]
        with self.selector.handler_block(self.selection_handler):
            if titles != getattr(self, 'titles', None) or self.selector.get_model() is None:
                self.titles = titles
                self.selector.set_model(Gtk.StringList.new(titles))
            self.selector.set_selected(self.views.index(current) if current in self.views else Gtk.INVALID_LIST_POSITION)
        self.selector.set_sensitive(bool(titles))
        self.source.set_text(tr('Creates a folder: POSCAR of the current frame of the current tab, plus the checked INCAR, KPOINTS and POTCAR')
                             if current else tr('Open or create a structure tab first, then choose it.'))
        self.preview.get_buffer().set_text(frame_poscar(self.window, current) if current else '')


class IncarPage(InputPage):
    """INCAR (1.x INCAR generator): presets, standard sections, custom tags, preview, save."""
    title = 'INCAR'

    def __init__(self, window):
        from p4vasp.incar_generator import load_presets
        super().__init__(window)
        self.config = load_presets()
        self.buttons = {}
        self.sections = {}
        self._updating = False
        self.box.append(caption(tr('Builds the INCAR from presets (Q-robot presets): standard blocks < presets < task < structure (MAGMOM, DFT+U) < custom parameters; later ones override earlier ones. Hover a button to see the parameters it sets.')))
        self.box.append(self.source)
        # Standard blocks first (VASP basics), each listing all its tags (1.14.1, shared with 1.x).
        from p4vasp.incar_generator import DEFAULT_SECTIONS, section_label, section_tooltip, visible_sections
        self.heading(tr('Standard blocks'))
        group = self.boxed()
        for key in visible_sections(self.config):
            params = self.config['standard'][key]
            check = Gtk.Switch(tooltip_text=section_tooltip(params), active=key in DEFAULT_SECTIONS)  # 1.14.2
            check.connect('notify::active', lambda *_: self.refresh())
            self.sections[key] = check
            self.row(group, section_label(key, params, tr), check)
        for category, tasks in self.config['categories'].items():
            self.heading(CATEGORIES.get(category, category))
            grid = Gtk.Grid(column_spacing=4, row_spacing=4, column_homogeneous=True)
            for index, (name, task) in enumerate(tasks.items()):
                button = Gtk.ToggleButton(label=name, tooltip_text='\n'.join('%s = %s' % item for item in task['params'].items()))
                button.connect('toggled', lambda b, n=name: self.preset_toggled(b, n))
                self.buttons[name] = button
                grid.attach(button, index % 4, index//4, 1, 1)
            self.box.append(grid)
        self.heading(tr('Custom parameters'))
        self.box.append(caption(tr('One TAG = value per line, overriding the presets, e.g. ENCUT = 520; SYSTEM works too.')))
        self.custom, scroller = text_view(True, 90)
        self.custom.get_buffer().connect('changed', lambda *_: self.refresh())
        self.box.append(scroller)
        self.heading(tr('Preview'))
        self.preview, scroller = text_view(False, 260)
        self.box.append(scroller)
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        line = Gtk.Box(spacing=6, homogeneous=True)
        reset = Gtk.Button(label=tr('Clear all'), tooltip_text=tr('Turns off all presets and sections and clears the custom parameters'))
        reset.connect('clicked', lambda *_: self.reset())
        self.copy_button = Gtk.Button(label=tr('Copy'))
        self.copy_button.connect('clicked', lambda *_: self.copy(text_of(self.preview), 'INCAR'))
        self.save_button = Gtk.Button(label=tr('Save INCAR…'))
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.save())
        for button in (reset, self.copy_button, self.save_button):
            line.append(button)
        self.box.append(line)

    def preset_toggled(self, button, name):
        if self._updating:
            return
        if button.get_active():
            self._updating = True
            try:
                for group in EXCLUSIVE:
                    if name in group:
                        for other in group - {name}:
                            self.buttons[other].set_active(False)
            finally:
                self._updating = False
        self.refresh()

    def reset(self):
        self._updating = True
        try:
            for widget in list(self.buttons.values())+list(self.sections.values()):
                widget.set_active(False)
            self.custom.get_buffer().set_text('')
        finally:
            self._updating = False
        self.refresh()

    def selected(self):
        return [name for name, button in self.buttons.items() if button.get_active()]

    def refresh(self):
        """Regenerate the preview for the current tab; returns the INCAR text or None."""
        from p4vasp.incar_generator import generate_incar, species_from_structure
        if self._updating:
            return None
        view, structure = self.current()
        try:
            species = species_from_structure(structure) if structure is not None else []
            if view is None:
                self.source.set_text(tr('No structure open: enter MAGMOM and DFT+U by hand in the custom parameters.'))
            else:
                self.source.set_text(tr('Structure: %s (%s)') % (view.document['title'], ' '.join('%s%d' % s for s in species)))
            name = getattr(structure, 'comment', '') if structure is not None else ''
            text = generate_incar(self.config, self.selected(), [k for k, s in self.sections.items() if s.get_active()],
                                  text_of(self.custom), species, name)
        except (ValueError, TypeError, AttributeError) as error:
            self.preview.get_buffer().set_text('')
            self.set_status(chinese_incar(error), error=True)
            for button in (self.copy_button, self.save_button):
                button.set_sensitive(False)
            return None
        self.preview.get_buffer().set_text(text)
        self.set_status(tr('Ready to save. Custom parameters take precedence over the task and standard presets.'))
        for button in (self.copy_button, self.save_button):
            button.set_sensitive(True)
        return text

    def save(self):
        if self.refresh() is None:
            return None
        return self.save_dialog(tr('Save INCAR'), 'INCAR', self.save_to)

    def save_to(self, path):
        text = self.refresh()
        if text is None:
            return False
        try:
            Path(path).write_text(text, encoding='utf-8')
        except OSError as error:
            self.set_status(tr('Save failed: %s') % short_error(error), error=True)
            return False
        self.directory = Path(path).parent
        self.set_status(tr('Saved %s') % path)
        self.window.toast(tr('Saved %s') % path)
        return True


def chinese_incar(error):
    text = str(error)
    if text.startswith('Custom parameters, line'):
        return tr('Custom parameters, line %s: write it as TAG = value.') % text.split('line ')[1].split(':')[0]
    if text.startswith('Load a geometry'):
        return tr('To use MAGMOM / DFT+U, open a structure with element names first, or write %s in the custom parameters.') % text.split('supply ')[1].split(' in ')[0]
    return text


class PotcarPage(InputPage):
    """POTCAR (1.x Generate POTCAR + one-click POTCAR): library, potential per species, save."""
    title = 'POTCAR'

    def __init__(self, window):
        super().__init__(window)
        self.store = resource_store()
        self.combos, self.names = [], []
        self.species = []
        self.picked = {}  # element: potential the user chose here (kept while switching tabs)
        self._building = False
        self.box.append(caption(tr('Builds the POTCAR in the element order of the current tab. Each element uses the potential you saved, otherwise the official VASP recommendation; change them one by one, and “Set as default” remembers the choice.')))
        self.box.append(self.source)
        self.heading(tr('Pseudopotential library'))
        line = Gtk.Box(spacing=6)
        self.library_choice = Gtk.DropDown.new_from_strings([])
        self.library_choice.set_hexpand(True)
        self.library_choice.connect('notify::selected', lambda *_: self._updating or self.refresh())
        browse = Gtk.Button(label=tr('Browse…'), tooltip_text=tr('Choose a library folder that contains element/POTCAR subfolders'))
        browse.connect('clicked', lambda *_: self.browse())
        line.append(self.library_choice)
        line.append(browse)
        self.box.append(line)
        self.library_note = caption('')
        self.box.append(self.library_note)
        self.libraries = []
        self._updating = False
        self.heading(tr('Potential for each element'))
        self.group = self.boxed()
        self.totals = caption('')
        self.box.append(self.totals)
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.defaults_button = Gtk.Button(label=tr('Set as default'), tooltip_text=tr('Remember this library and the choice for each element (used wherever a POTCAR is generated later)'))
        self.defaults_button.connect('clicked', lambda *_: self.save_defaults())
        self.beside_button = Gtk.Button(label=tr('Write next to the structure'), tooltip_text=tr('Writes POTCAR into the same folder as the structure file'))
        self.beside_button.connect('clicked', lambda *_: self.write_beside())
        self.save_button = Gtk.Button(label=tr('Save POTCAR…'))
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.save())
        for button in (self.defaults_button, self.beside_button, self.save_button):
            line.append(button)
        self.box.append(line)
        self.report = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.report.add_css_class('caption')
        self.box.append(self.report)
        self.load_libraries()

    # ---- library -----------------------------------------------------------------------
    def config(self):
        from p4vasp.potcar import settings
        return settings(self.store)

    def load_libraries(self, select=None):
        from p4vasp.potcar import DEFAULT_LIBRARY, choose_library, libraries, library_root
        found = [str(path) for path in libraries()]
        if select is None:
            try:
                select = str(choose_library(self.config()))
            except (OSError, ValueError):
                select = None
        if select and select not in found:
            found.append(select)
        self.libraries = found
        self._updating = True
        try:
            self.library_choice.set_model(Gtk.StringList.new(found))
            self.library_choice.set_selected(found.index(select) if select in found else Gtk.INVALID_LIST_POSITION)
        finally:
            self._updating = False
        if not found:
            self.library_note.set_text(tr('No POTCAR library found: copy element/POTCAR folders into %s, or click “Browse…” to choose a library folder.')
                                       % (library_root()/DEFAULT_LIBRARY))
        if self.get_mapped():
            self.refresh()

    def library(self):
        index = self.library_choice.get_selected()
        return Path(self.libraries[index]) if index < len(self.libraries) else None

    def browse(self):
        dialog = Gtk.FileDialog(title=tr('Choose the POTCAR library folder'), modal=True)
        current = self.library()
        if current is not None and current.is_dir():
            dialog.set_initial_folder(Gio.File.new_for_path(str(current)))

        def chosen(dialog, result):
            try:
                folder = dialog.select_folder_finish(result)
            except GLib.Error:
                return
            if folder is not None and folder.get_path():
                self.use_library(folder.get_path())
        dialog.select_folder(self.window, None, chosen)
        return dialog

    def use_library(self, path):
        self.load_libraries(str(Path(path).expanduser().resolve()))

    # ---- species and choices -----------------------------------------------------------
    def refresh(self):
        from p4vasp.potcar import check_name, potentials, preferred, structure_species
        from p4vasp.incar_generator import species_from_structure
        if self._updating:
            return
        while (row := self.group.get_row_at_index(0)) is not None:
            self.group.remove(row)
        self.combos, self.names, self.counts = [], [], []
        view, structure = self.current()
        try:
            self.species = structure_species(structure) if structure is not None else []
            self.counts = [count for _, count in species_from_structure(structure)] if structure is not None else []
        except ValueError as error:
            self.species = []
            self.source.set_text(tr('This structure has no element names: %s') % short_error(error))
        else:
            self.source.set_text(tr('Structure: %s (%s)') % (view.document['title'], ' '.join(self.species)) if view
                                 else tr('Open or create a structure tab first.'))
        library = self.library()
        available = {}
        if library is not None:
            try:
                available = potentials(library)
                self.library_note.set_text(tr('%s · official recommendation table %s') % (label_of(library),
                                                                self.config()['recommendation']['valid_since']))
            except (OSError, ValueError) as error:
                self.library_note.set_text(short_error(error))
        config = self.config()
        for symbol in self.species:
            element = check_name(symbol)
            names = [name for name in available if check_name(name) == element]
            combo = Gtk.DropDown.new_from_strings(names or [tr('(not in the library)')])
            default = symbol if symbol != element else (preferred(config, library, element) if library else '')
            default = self.picked.get(element) if self.picked.get(element) in names else default
            combo.set_selected(names.index(default) if default in names else Gtk.INVALID_LIST_POSITION)
            combo.set_sensitive(bool(names))
            combo.connect('notify::selected', lambda c, _pspec, e=element, n=names: self.picked_changed(c, e, n))
            row = self.row(self.group, element, combo)
            self.combos.append(combo)
            self.names.append((names, row))
        self.update()

    def picked_changed(self, combo, element, names):
        if combo.get_selected() < len(names):
            self.picked[element] = names[combo.get_selected()]
        self.update()

    def choices(self):
        """{species index: potential name}; raises ValueError when one is missing."""
        if not self.species:
            raise ValueError(tr('No elements: open or create a structure tab first.'))
        if self.library() is None:
            raise ValueError(tr('No POTCAR library.'))
        chosen = {}
        for index, (combo, (names, _)) in enumerate(zip(self.combos, self.names)):
            selected = combo.get_selected()
            if not names or selected >= len(names):
                raise ValueError(tr('%s has no usable potential: add one to the library, or choose one for it.') % self.species[index])
            chosen[index] = names[selected]
        return chosen

    def records(self):
        from p4vasp.potcar import plan
        records = plan(self.species, self.library(), self.config(), self.choices())
        for record, count in zip(records, self.counts):
            record['count'] = count
            record['electrons'] = count*record['zval']
        return records

    def update(self):
        """Per-row ZVAL / ENMAX, totals and button states."""
        try:
            records = self.records()
        except (OSError, ValueError) as error:
            records = None
            self.totals.set_text('')
            self.set_status(chinese_potcar(error), error=True)
        if records:
            for record, (_, row) in zip(records, self.names):
                row.set_subtitle('%s · ZVAL %g · ENMAX %g eV' % (record['name'], record['zval'], record['enmax']))
            self.totals.set_text(tr('Order %s · max ENMAX %.1f eV · %g valence electrons in total') % (
                ' → '.join(r['name'] for r in records), max(r['enmax'] for r in records),
                sum(r['electrons'] for r in records)))
            self.set_status(tr('Ready to save.'))
        view = self.window.current_view()
        has_file = bool(view is not None and getattr(view, 'document', None) and view.document['path'])
        for button in (self.defaults_button, self.save_button):
            button.set_sensitive(bool(records))
        self.beside_button.set_sensitive(bool(records) and has_file)
        return records

    # ---- output ------------------------------------------------------------------------
    def save_defaults(self):
        from p4vasp.potcar import save_preferences
        try:
            choices = {}
            for record in self.records():
                if choices.get(record['symbol'], record['name']) != record['name']:
                    raise ValueError(tr('Different potentials were chosen for the same element, so they cannot be saved as one default.'))
                choices[record['symbol']] = record['name']
            save_preferences(self.store, self.library(), choices)
        except (OSError, ValueError) as error:
            self.set_status(chinese_potcar(error), error=True)
            return False
        self.set_status(tr('Set this library and %s as the default.') % enumeration().join(punct('%s: %s') % item for item in choices.items()))
        return True

    def save(self):
        if not self.update():
            return None
        return self.save_dialog(tr('Save POTCAR'), 'POTCAR', self.save_to)

    def save_to(self, path, replace=True):
        """Write POTCAR at path (the save dialog already asked before replacing)."""
        from p4vasp.potcar import write_potcar
        try:
            records = self.records()
            output = Path(path).expanduser()
            if output.resolve().is_relative_to(self.library().resolve()):
                raise ValueError(tr('Cannot write into the pseudopotential library; choose a location outside it.'))
            write_potcar(records, output, overwrite=replace)
        except (OSError, ValueError) as error:
            self.set_status(tr('Not saved: %s') % chinese_potcar(error), error=True)
            return False
        self.directory = output.parent
        self.report.set_text(tr('Wrote %s\n%s · %s\nMax ENMAX %.1f eV · %g valence electrons in total') % (
            output, label_of(self.library()), ' → '.join(r['name'] for r in records),
            max(r['enmax'] for r in records), sum(r['electrons'] for r in records)))
        self.set_status(tr('Saved %s') % output)
        self.window.toast(tr('Saved %s') % output)
        return True

    def write_beside(self):
        """1.x one-click POTCAR: next to the structure file; an identical one is left alone, a different one asks."""
        folder = self.folder()
        view = self.window.current_view()
        if folder is None or view is None or not view.document['path']:
            self.set_status(tr('The new structure has no folder yet: save it as POSCAR first, or use “Save POTCAR…”.'), error=True)
            return None
        output = folder/'POTCAR'
        if Path(view.document['path']).resolve() == output.resolve():
            self.set_status(tr('The structure file itself is named POTCAR? Use “Save POTCAR…”.'), error=True)
            return None
        try:
            payload = b''.join(record['data'] for record in self.records())
        except (OSError, ValueError) as error:
            self.set_status(chinese_potcar(error), error=True)
            return None
        if not output.exists():
            return self.save_to(output, replace=False)
        if output.is_file() and output.read_bytes() == payload:
            self.set_status(tr('%s already has these potentials; nothing changed.') % output)
            return True
        dialog = Adw.AlertDialog(heading=tr('Replace the existing POTCAR?'), body=str(output))
        dialog.add_response('cancel', tr('Cancel'))
        dialog.add_response('replace', tr('Replace'))
        dialog.set_response_appearance('replace', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.connect('response', lambda d, response: response == 'replace' and self.save_to(output))
        dialog.present(self.window)
        self.replace_dialog = dialog
        return dialog


def label_of(library):
    from p4vasp.potcar import library_label
    return library_label(library).replace(' (version not verified)', tr('(version not verified)'))


def chinese_potcar(error):
    text = short_error(error)
    replacements = (('Cannot mix exchange-correlation families in one POTCAR.', tr('One POTCAR cannot mix potentials of different functionals.')),
                    ('Refusing to replace a symbolic link.', tr('Symbolic links are not replaced.')),
                    ('Output would overwrite a source potential.', tr('This would overwrite a potential file in the library.')),
                    ('No species supplied.', tr('No elements.')))
    for english, chinese in replacements:
        text = text.replace(english, chinese)
    return text


class KpointsPage(InputPage):
    """KPOINTS (new in V2): Gamma-centred mesh (never Monkhorst-Pack), typed or from a k-point spacing and the tab's cell."""
    title = 'KPOINTS'

    def __init__(self, window):
        super().__init__(window)
        self._updating = False
        self.box.append(caption(tr('Gamma-centered automatic-mesh KPOINTS (no Monkhorst-Pack). With a k-point spacing, N_i = ⌈|b_i| / spacing⌉ is computed from the cell of the current tab (|b_i| includes 2π, as in VASP KSPACING); a smaller spacing gives a denser mesh.')))
        self.box.append(self.source)
        self.heading(tr('Mesh'))
        self.by_spacing = self.toggles((('spacing', tr('From k-point spacing')), ('manual', tr('Enter N1 N2 N3'))))
        group = self.boxed()
        self.spacing = self.entry('0.25', 6)
        self.spacing_row = self.row(group, tr('k-point spacing (1/Å)'), self.spacing,
                                    subtitle=tr("VASP's KSPACING default is 0.5 (fairly coarse); test convergence yourself"))
        self.mesh = [self.entry('1', 3) for _ in range(3)]
        self.mesh_row = self.row(group, 'N1 N2 N3', *self.mesh)
        self.slab = Gtk.Switch()
        self.row(group, tr('Surface (N3 = 1)'), self.slab, subtitle=tr('Turn on when the third lattice vector points into vacuum'))
        for widget in [self.spacing]+self.mesh:
            widget.connect('changed', lambda *_: self.refresh())
        self.slab.connect('notify::active', lambda *_: self.refresh())
        self.info = caption('')
        self.box.append(self.info)
        self.heading(tr('Preview'))
        self.preview, scroller = text_view(False, 120)
        self.box.append(scroller)
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.copy_button = Gtk.Button(label=tr('Copy'))
        self.copy_button.connect('clicked', lambda *_: self.copy(text_of(self.preview), 'KPOINTS'))
        self.save_button = Gtk.Button(label=tr('Save KPOINTS…'))
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.save())
        line.append(self.copy_button)
        line.append(self.save_button)
        self.box.append(line)
        self.mode_changed()

    def toggles(self, items):
        box = Gtk.Box(homogeneous=True)
        box.add_css_class('linked')
        buttons, group = {}, None
        for key, label in items:
            button = Gtk.ToggleButton(label=label, group=group, active=group is None)
            group = group or button
            button.connect('toggled', lambda b: b.get_active() and self.mode_changed())
            buttons[key] = button
            box.append(button)
        self.box.append(box)
        return buttons

    def spacing_mode(self):
        return self.by_spacing['spacing'].get_active()

    def mode_changed(self):
        spacing = self.spacing_mode()
        if not spacing and hasattr(self, 'last_mesh'):  # start typing from the mesh just shown
            self._updating = True
            try:
                for entry, n in zip(self.mesh, self.last_mesh):
                    entry.set_text(str(n))
            finally:
                self._updating = False
        self.spacing_row.set_visible(spacing)
        self.mesh_row.set_visible(not spacing)
        if self.get_mapped():
            self.refresh()

    def text(self):
        """KPOINTS text for the current tab; raises ValueError (in Chinese)."""
        from p4vasp import kpoints_mesh
        from p4vasp.mode_render import structure_data
        view, structure = self.current()
        cell = structure_data(structure)['cell'] if structure is not None else None
        if self.spacing_mode():
            if cell is None:
                raise ValueError(tr('A k-point spacing needs a cell: open or create a structure tab first, or switch to entering the mesh.'))
            mesh = kpoints_mesh.mesh_from_spacing(cell, self.spacing.get_text(), self.slab.get_active())
            comment = 'k-spacing %s 1/A (Q-Robot)' % self.spacing.get_text().strip()
        else:
            mesh = kpoints_mesh.parse_mesh([entry.get_text() for entry in self.mesh], self.slab.get_active())
            comment = 'Automatic mesh (Q-Robot)'
        self.last_mesh = mesh
        info = tr('Mesh %d×%d×%d, %d k-points in total (before symmetry reduction)') % (*mesh, mesh[0]*mesh[1]*mesh[2])
        if cell is not None:
            actual = kpoints_mesh.spacings(cell, mesh)
            info += tr('; actual spacing %s 1/Å') % ' '.join('%.3f' % x for x in (actual[:2] if self.slab.get_active() else actual))
        self.info.set_text(info)
        return kpoints_mesh.kpoints_text(mesh, comment)

    def refresh(self):
        if self._updating or not hasattr(self, 'preview'):
            return None
        view, _ = self.current()
        self.source.set_text(tr('Structure: %s') % view.document['title'] if view else tr('No structure open: the mesh can only be entered by hand.'))
        try:
            text = self.text()
        except ValueError as error:
            self.preview.get_buffer().set_text('')
            self.info.set_text('')
            self.set_status(str(error), error=True)
            for button in (self.copy_button, self.save_button):
                button.set_sensitive(False)
            return None
        self.preview.get_buffer().set_text(text)
        self.set_status(tr('Ready to save.'))
        for button in (self.copy_button, self.save_button):
            button.set_sensitive(True)
        return text

    def save(self):
        if self.refresh() is None:
            return None
        return self.save_dialog(tr('Save KPOINTS'), 'KPOINTS', self.save_to)

    def save_to(self, path):
        text = self.refresh()
        if text is None:
            return False
        try:
            Path(path).write_text(text, encoding='utf-8')
        except OSError as error:
            self.set_status(tr('Save failed: %s') % short_error(error), error=True)
            return False
        self.directory = Path(path).parent
        self.set_status(tr('Saved %s') % path)
        self.window.toast(tr('Saved %s') % path)
        return True


class InputPanel(Gtk.Box):
    """输入文件 section: Models / INCAR / KPOINTS / POTCAR buttons over the pages."""

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.stack = Gtk.Stack(transition_type=Gtk.StackTransitionType.CROSSFADE, vexpand=True)
        self.prepared_folder = None
        self.models_page = ModelsPage(window)
        self.stack.add_named(self.models_page, 'models')
        self.incar_page = IncarPage(window)
        self.potcar_page = PotcarPage(window)
        self.stack.add_named(self.incar_page, 'incar')
        self.stack.add_named(self.potcar_page, 'potcar')
        self.kpoints_page = KpointsPage(window)
        self.stack.add_named(self.kpoints_page, 'kpoints')
        switcher = Gtk.Box(homogeneous=True, margin_top=8, margin_start=12, margin_end=12)
        switcher.add_css_class('linked')
        self.buttons = {}
        group = None
        for name, label in PAGES:
            button = Gtk.ToggleButton(label=label, group=group)
            group = group or button
            button.connect('toggled', lambda b, n=name: b.get_active() and self.stack.set_visible_child_name(n))
            switcher.append(button)
            self.buttons[name] = button
        self.append(switcher)
        self.append(self.stack)
        self.append(Gtk.Separator())
        bar = Gtk.Box(spacing=6, margin_top=6, margin_bottom=8, margin_start=12, margin_end=12)
        self.include = {}
        for name in ('INCAR', 'KPOINTS', 'POTCAR'):
            self.include[name] = Gtk.CheckButton(label=name, active=True, tooltip_text=tr("Write into the calculation folder (with that page's current settings)"))
            bar.append(self.include[name])
        self.folder_button = Gtk.Button(label=tr('Generate calculation folder…'), hexpand=True,
                                        tooltip_text=tr('Creates a folder: POSCAR of the current frame of the current tab, plus the checked INCAR, KPOINTS and POTCAR'))
        self.folder_button.add_css_class('suggested-action')
        self.folder_button.connect('clicked', lambda *_: self.generate())
        bar.append(self.folder_button)
        self.append(bar)
        self.show('models')

    def show(self, name):
        self.buttons[name].set_active(True)
        self.stack.set_visible_child_name(name)

    def refresh(self):
        """The current tab or its frame changed: refresh the page in view."""
        page = self.stack.get_visible_child()
        if isinstance(page, InputPage) and page.get_mapped():
            page.refresh()

    def contents(self):
        """Files of the folder; raises ValueError naming the page to fix."""
        view = self.window.current_view()
        if view is None or getattr(view, 'document', None) is None:
            raise ValueError(tr('Open or create a structure tab first.'))
        contents = {'POSCAR': frame_poscar(self.window, view)}
        if self.include['INCAR'].get_active():
            text = self.incar_page.refresh()
            if text is None:
                raise ValueError(tr('INCAR: %s') % self.incar_page.status.get_text())
            contents['INCAR'] = text
        if self.include['KPOINTS'].get_active():
            try:
                contents['KPOINTS'] = self.kpoints_page.text()
            except ValueError as error:
                raise ValueError(tr('KPOINTS: %s') % error) from None
        self.library = None
        if self.include['POTCAR'].get_active():
            page = self.potcar_page
            page.refresh()
            try:
                contents['POTCAR'] = b''.join(record['data'] for record in page.records())
            except (OSError, ValueError) as error:
                raise ValueError(tr('POTCAR: %s Or uncheck POTCAR.') % chinese_potcar(error)) from None
            self.library = page.library()
        return contents

    def generate(self):
        """生成计算文件夹: a new folder with POSCAR (current frame) and the ticked files; never overwrites."""
        from p4vasp.ase_neb import write_folders
        from p4vasp.gtk4.crystal_pages import safe_name
        from p4vasp.gtk4.model_panel import InputFolderDialog
        try:
            contents = self.contents()
        except ValueError as error:
            self.window.toast(str(error))
            return None
        library = self.library
        view = self.window.current_view()
        document = view.document
        parent = Path(self.window._folder(document)) if document['path'] else Path(document.get('folder') or Path.home())
        name = safe_name(document['title'].split('/')[0].strip() or 'calc')+'_vasp'
        files = enumeration().join(contents)

        def writer(folder, name):
            if library is not None and Path(folder).expanduser().resolve().is_relative_to(library.resolve()):
                raise ValueError(tr('Choose a folder outside the POTCAR library.'))
            return write_folders(contents, folder, name)

        def done(target):
            self.prepared_folder = Path(target)
            self.window.toast(tr('In %s, generated %s') % (target, files), tr('Run'), 'win.section', 'run')
        self.dialog = InputFolderDialog(self.window, tr('Generate calculation folder'), name, parent,
                                        tr("Creates a folder with %s (POSCAR is the frame currently shown in tab %s; the rest follow each page's current settings).") % (
                                            files, document['title']), writer, done)
        self.dialog.present(self.window)
        return self.dialog

    def register(self, search):
        def go(name):
            self.window.select_section('input')
            self.show(name)
        search.add(tr('Models') + ' · POSCAR', tr('Inputs Prep.'), lambda: go('models'), 'structure model preview')
        search.add(tr('INCAR builder'), tr('Inputs Prep.'), lambda: go('incar'), 'incar preset 预设 参数 functional 泛函')
        search.add(tr('POTCAR builder'), tr('Inputs Prep.'), lambda: go('potcar'), 'potcar pseudopotential paw 赝势 势')
        search.add(tr('KPOINTS builder'), tr('Inputs Prep.'), lambda: go('kpoints'), 'kpoints k 点 网格 monkhorst gamma kspacing 间距')
        search.add(tr('Generate calculation folder (POSCAR + INCAR + KPOINTS + POTCAR)'), tr('Inputs Prep.'),
                   lambda: (self.window.select_section('input'), self.generate()), 'folder calculation 文件夹 计算 输入')
