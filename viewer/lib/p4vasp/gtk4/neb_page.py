"""建模 · NEB (1.x Models › NEB): interpolate images between two end states.

The initial and final states come from open tabs or from POSCAR / CONTCAR files
(a calculation folder means its CONTCAR, else POSCAR). The 1.x ASE worker
(`ase_neb`, linear or IDPP) runs in a short-lived process. The images open as
an unsaved trajectory tab that the 显示 page steps or plays; 保存到新文件夹
writes 00 … NN/POSCAR with the optional INCAR (NEB tags) and POTCAR, as in 1.x.
"""
from io import StringIO
from p4vasp.i18n import enumeration, punct, tr
import os
from pathlib import Path
import re

from p4vasp.gtk4 import Gio, GLib, Gtk
from p4vasp import structure_ops
from p4vasp.gtk4.crystal_pages import WorkerPage, dropdown
from p4vasp.gtk4.model_panel import InputFolderDialog, caption, short_error

METHODS = (('idpp', tr('IDPP (recommended)')), ('linear', tr('Linear')))
STATE_NAMES = ('CONTCAR', 'POSCAR')
STATES = {'initial': tr('Initial state'), 'final': tr('End state')}
ERRORS = (  # common ase_neb messages, in Chinese
    (r'End states have (\d+) and (\d+) atoms', lambda m: tr('The initial and final states have %s and %s atoms; they must be equal.') % m.groups()),
    (r'Atom (\d+) is (\w+) in the initial state but (\w+) in the final state',
     lambda m: tr('Atom %s is %s in the initial state but %s in the final state; both states need the same atom order.') % m.groups()),
    (r'Cannot read the (initial|final) state as POSCAR: (.*)', lambda m: tr('Cannot read POSCAR (%s): %s') % (STATES[m[1]], m[2])),
    (r'End-state cells differ by up to (\S+) Å', lambda m: tr('The initial and final cells differ by up to %s Å; NEB needs identical cells.') % m[1]),
    (r'At most (\d+) atoms', lambda m: tr('At most %s atoms are supported.') % m[1]),
)


def state_file(path):
    """A calculation folder means its CONTCAR, else its POSCAR (1.x)."""
    path = Path(path)
    if path.is_dir():
        for name in STATE_NAMES:
            if (path/name).is_file():
                return path/name
        raise ValueError(tr('%s has no CONTCAR or POSCAR.') % path)
    return path


def chinese(error):
    """Common worker errors in Chinese; anything else stays as it is."""
    text = str(error)
    for pattern, translate in ERRORS:
        match = re.search(pattern, text)
        if match:
            return translate(match)
    return text


def contact_text(contact):
    (i, j), (a, b) = contact['atoms'], contact['symbols']
    return tr('%s%d–%s%d %.2f Å (limit %.2f)') % (a, i, b, j, contact['distance'], contact['limit'])


def describe(result):
    """Chinese version of the 1.x result summary."""
    count = len(result['images'])
    lines = [tr('%s · %d atoms · %d images (%s) · ASE %s') % (
                 result['formula'], result['atoms'], count, 'IDPP' if result['method'] == 'idpp' else tr('Linear'),
                 result['ase_version']),
             tr('Atoms moving > 0.05 Å: %d; largest end-to-end displacement %.3f Å (minimum image)') % (
                 result['moving_atoms'], result['max_displacement']),
             tr('INCAR: IMAGES = %d') % count]
    idpp = result.get('idpp')
    if idpp:
        if idpp['converged']:
            lines.append(tr('IDPP converged in %d steps (max force on the IDPP surface %.3f < %.2f eV/Å).') % (
                idpp['steps'], idpp['residual'], idpp['fmax']))
        else:
            lines.append(tr('Note: IDPP did not converge after %d steps (max force %.3f > %.2f eV/Å); check the images or add more.') % (
                idpp['steps'], idpp['residual'], idpp['fmax']))
    if result['moved_fixed']:
        lines.append(tr('Note: the fixed (F) coordinates of these atoms differ between the ends: %s.') % enumeration().join(map(str, result['moved_fixed'][:12])))
    flagged = [(folder, contacts) for folder, contacts in zip(result['folders'], result['contacts']) if contacts]
    if flagged:
        lines.append(tr('Atoms too close (check before running):'))
        for folder, contacts in flagged[:8]:
            lines.append(punct('  %s: %s%s') % (folder, contact_text(contacts[0]),
                                        tr(' (%d more pairs)') % (len(contacts)-1) if len(contacts) > 1 else ''))
    else:
        lines.append(tr('No atom pairs are too close in the endpoints or images.'))
    return '\n'.join(lines)


class EndState:
    """初态 / 终态: an open structure tab or a POSCAR / CONTCAR file (or a calculation folder)."""

    def __init__(self, page, title, role):
        self.page, self.role = page, role
        self.views, self.titles = [], []
        self.path = None  # chosen file
        page.heading(title)
        line = Gtk.Box(spacing=6)
        self.choice = Gtk.DropDown.new_from_strings([])
        self.choice.set_hexpand(True)
        self.choice.connect('notify::selected', lambda *_: page._syncing or page.changed())
        self.file_button = Gtk.Button(label=tr('File…'), tooltip_text=tr('Choose a POSCAR / CONTCAR (or a file in a calculation folder)'))
        self.file_button.connect('clicked', lambda *_: self.choose_file())
        line.append(self.choice)
        line.append(self.file_button)
        page.box.append(line)

    def items(self):
        return self.views + ([self.path] if self.path else [])

    def selected(self):
        """The chosen view, the chosen file path (str), or None."""
        items, index = self.items(), self.choice.get_selected()
        return items[index] if index < len(items) else None

    def update(self, views, titles, select=None):
        current = self.selected() if select is None else select
        self.views, self.titles = list(views), list(titles)
        labels = self.titles + ([tr('File: %s') % self.path] if self.path else [])
        self.choice.set_model(Gtk.StringList.new(labels))
        items = self.items()
        self.choice.set_selected(items.index(current) if current in items else Gtk.INVALID_LIST_POSITION)
        return current is not None and current not in items

    def use_file(self, path):
        self.path = str(path)
        page = self.page
        page._syncing = True
        try:
            self.update(self.views, self.titles, select=self.path)
        finally:
            page._syncing = False
        page.changed()

    def choose_file(self):
        dialog = Gtk.FileDialog(title=tr('Choose %s (POSCAR / CONTCAR)') % (tr('Initial state') if self.role == 'initial' else tr('End state')),
                                modal=True)
        folder = self.page.directory or self.page.start_folder()
        if folder:
            dialog.set_initial_folder(Gio.File.new_for_path(str(folder)))

        def done(dialog, result):
            try:
                chosen = dialog.open_finish(result)
            except GLib.Error:
                return  # cancelled
            if chosen is not None and chosen.get_path():
                self.use_file(chosen.get_path())
        dialog.open(self.page.window, None, done)
        return dialog

    def source(self):
        """(POSCAR text, folder beside it or None, label); raises ValueError."""
        name = tr('Initial state') if self.role == 'initial' else tr('End state')
        chosen = self.selected()
        if chosen is None:
            raise ValueError(tr('Choose %s: an open structure tab or a POSCAR / CONTCAR file.') % name)
        if isinstance(chosen, str):
            path = state_file(chosen)
            try:
                text = path.read_text(encoding='utf-8-sig')
            except (OSError, UnicodeDecodeError) as error:
                raise ValueError(tr('%s: cannot read file %s: %s') % (name, path, short_error(error))) from None
            return text, path.parent, str(path)
        stream = StringIO()
        self.page.window.frame_structure(chosen).write(stream, newformat=1)
        document = chosen.document
        folder = Path(self.page.window._folder(document)) if document['path'] else None
        return stream.getvalue(), folder, tr('Tab %s') % document['title']


class NebPage(WorkerPage):
    """NEB: end states, number of images, method; 插值 opens a trajectory tab; save 00…NN."""
    title = 'NEB'

    def __init__(self, window):
        super().__init__(window)
        from p4vasp.ase_neb import MAX_IMAGES
        self._syncing = False
        self.sources = None  # (initial text, final text, folders) of the current result
        self.box.append(caption(tr('Inserts NEB images between the initial and final states (ASE, linear or IDPP). The ends can come from open tabs or files; atom count and order must match. The result opens as a trajectory tab; play it under “Structure frames” in “Structure · View”.')))
        self.initial = EndState(self, tr('Initial state'), 'initial')
        self.final = EndState(self, tr('End state'), 'final')

        self.heading(tr('Interpolate'))
        group = self.boxed()
        self.images = Gtk.SpinButton.new_with_range(1, MAX_IMAGES, 1)
        self.images.set_value(4)
        self.images.connect('value-changed', lambda *_: self.changed())
        self.row(group, tr('Number of images'), self.images, subtitle=tr('Writes 01 … %02d; IMAGES in the INCAR') % 4)
        self.images_row = group.get_row_at_index(0)
        self.method = dropdown([label for _, label in METHODS])
        self.method.connect('notify::selected', lambda *_: self.changed())
        self.row(group, tr('Method'), self.method, subtitle=tr('IDPP keeps atoms from passing too close; linear interpolates the coordinates directly'))
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label=tr('Interpolate'))
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label=tr('Cancel'), sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)

        self.heading(tr('Save options'))
        group = self.boxed()
        self.write_incar = Gtk.Switch(active=True)
        self.row(group, tr('Write INCAR'), self.write_incar,
                 subtitle=tr('Copies the INCAR next to the initial state (otherwise the final state) and adds NEB parameters and IMAGES; without one, uses the INCAR presets'))
        self.write_potcar = Gtk.Switch(active=True)
        self.row(group, tr('Write POTCAR'), self.write_potcar, subtitle=tr('From the elements of the initial state, with the local POTCAR library and the default potentials in Settings'))
        self.result_section(tr('Creates a folder with 00 … NN/POSCAR (plus INCAR and POTCAR)'),
                            note=tr("Endpoint files are copied as they are; endpoints taken from tabs use the tab's current frame. Changes made in the trajectory tab are not written to the folder."))
        self.open_button.set_label(tr('Open the trajectory tab again'))
        window.tabs.connect('notify::n-pages', lambda *_: self.refresh_tabs())
        self.connect('map', lambda *_: self.refresh_tabs())
        self.set_busy(False)

    # ---- inputs ------------------------------------------------------------------------
    def refresh_tabs(self):
        """Offer the open structure tabs (not NEB results); keep each choice while it stays open."""
        from p4vasp.gtk4.structure_view import StructureView
        views, titles = [], []
        tabs = self.window.tabs
        for index in range(tabs.get_n_pages()):
            page = tabs.get_nth_page(index)
            child = page.get_child()
            if isinstance(child, StructureView):
                views.append(child)
                titles.append(page.get_title())
        self._syncing = True
        try:
            lost = [state.update(views, titles) for state in (self.initial, self.final)]
        finally:
            self._syncing = False
        if any(lost):
            self.changed()

    def start_folder(self):
        view = self.window.current_view()
        if view is not None and getattr(view, 'document', None):
            return self.window._folder(view.document)
        return None

    def changed(self):
        self.images_row.set_subtitle(tr('Writes 01 … %02d; IMAGES in the INCAR') % self.images.get_value_as_int())
        self.clear_result(tr('Please interpolate again.'))

    def request(self):
        from p4vasp.ase_neb import parameters
        initial, final = self.initial.source(), self.final.source()
        if self.initial.selected() == self.final.selected():
            raise ValueError(tr('The initial and final states come from the same source; choose two different structures.'))
        request = parameters(dict(initial=initial[0], final=final[0], images=self.images.get_value_as_int(),
                                  method=METHODS[self.method.get_selected()][0]))
        return request, (initial, final)

    # ---- worker ------------------------------------------------------------------------
    def set_busy(self, busy):
        self.build_button.set_sensitive(not busy)
        self.cancel_button.set_sensitive(busy)
        for button in (self.open_button, self.save_button):
            button.set_sensitive(not busy and self.result is not None)

    def build(self, command_factory=None):
        from p4vasp.ase_neb import NebTask
        if self.task is not None:
            return None
        try:
            request, ends = self.request()
        except ValueError as error:
            self.set_status(str(error), error=True)
            return None
        self.pending = ends
        task = NebTask(request, self.callback(self.built), command_factory=command_factory)
        return self.run(task, tr('Interpolating %d images with ASE (%s)…') % (
            request['images'], dict(METHODS)[request['method']]))

    def _finished(self, done, result, error):
        if error:
            error = chinese(error)
        return super()._finished(done, result, error)

    def built(self, result):
        (initial, initial_folder, initial_label), (final, final_folder, final_label) = self.pending
        self.sources = (initial, final, [folder for folder in (initial_folder, final_folder) if folder])
        self.labels = (initial_label, final_label)
        view = self.show_result(result, describe(result), tr('NEB %s (%d images)') % (result['formula'], len(result['images'])))
        if view is not None:
            self.set_status(tr('Opened as a trajectory tab: %s → %s. After checking each frame, use “Save to a new folder…” to write 00 … %s.') % (
                initial_label, final_label, result['folders'][-1]))

    def open_result(self):
        if self.result is None:
            return None
        folders = self.result['folders']
        try:
            contents = self.contents()
            structures = [structure_ops.parse_poscar(contents[folder+'/POSCAR']) for folder in folders]
        except Exception as error:
            self.set_status(tr('Cannot read the interpolated structures: %s') % short_error(error), error=True)
            return None
        self.result_view = self.window.open_trajectory(
            structures, self.result_title, tr('NEB images %s … %s (%d frames)') % (folders[0], folders[-1], len(folders)),
            self.default_parent(), (tr('Initial state %s') % folders[0], tr('End state %s') % folders[-1]))
        return self.result_view

    # ---- output ------------------------------------------------------------------------
    def base_incar(self):
        """(text, path) of the INCAR beside the initial, else final, state; (None, None) if none."""
        for folder in self.sources[2]:
            path = Path(folder)/'INCAR'
            if path.is_file():
                with open(path, encoding='utf-8-sig') as stream:
                    return stream.read(), path
        return None, None

    def incar(self):
        from p4vasp.ase_neb import neb_incar
        text, path = self.base_incar()
        return neb_incar(len(self.result['images']), text, str(path) if path else None, self.result['formula'])

    def potcar(self):
        from p4vasp.potcar import prepare_for_poscar_text
        from p4vasp.resource_data import ResourceStore
        return prepare_for_poscar_text(self.sources[0], ResourceStore())

    def contents(self, incar=None, potcar=None):
        from p4vasp.ase_neb import folder_contents
        return folder_contents(self.result, self.sources[0], self.sources[1], incar=incar, potcar=potcar)

    def default_parent(self):
        """Beside the end states (their common parent), else the last save folder."""
        folders = [str(folder) for folder in (self.sources[2] if self.sources else [])]
        if folders:
            try:
                return Path(os.path.commonpath(folders))
            except ValueError:
                return Path(folders[0])
        return self.directory

    def save(self):
        from p4vasp.ase_neb import write_folders
        if self.result is None:
            return None
        incar, incar_source = self.incar() if self.write_incar.get_active() else (None, None)
        if incar is not None and self.base_incar()[1] is None:
            incar_source = tr('INCAR presets (no INCAR next to the endpoints)')
        elif incar is not None:
            incar_source = str(self.base_incar()[1])
        potcar = None
        if self.write_potcar.get_active():
            try:
                potcar = self.potcar()
            except (OSError, ValueError) as error:
                self.set_status(tr('POTCAR: %s Check the POTCAR library and default potentials in Settings, or turn off “Write POTCAR” and save.') % short_error(error),
                                error=True)
                return None
        contents = self.contents(incar, potcar['payload'] if potcar else None)

        def writer(parent, name):
            if potcar and Path(parent).expanduser().resolve().is_relative_to(potcar['library']):
                raise ValueError(tr('Choose a folder outside the POTCAR library.'))
            return write_folders(contents, parent, name)

        folders = self.result['folders']
        summary = tr('Creates a folder with %s/POSCAR … %s/POSCAR%s%s. Endpoints are copied as they are.') % (
            folders[0], folders[-1], enumeration() + punct('INCAR (%s)') % incar_source if incar else '',
            enumeration() + punct('POTCAR (%s)') % enumeration().join(r['name'] for r in potcar['records']) if potcar else '')

        def done(target):
            self.directory = target.parent
            message = self.saved_message(target, incar_source if incar else None, potcar)
            self.set_status(message)
            self.window.toast(tr('Saved %d image folders to %s') % (len(folders), target), tr('Open %s/POSCAR') % folders[1],
                              'win.open-recent', str(target/folders[1]/'POSCAR'))
        self.dialog = InputFolderDialog(self.window, tr('Save NEB images'), 'neb', self.default_parent() or Path.cwd(),
                                        summary, writer, done)
        self.dialog.present(self.window)
        return self.dialog

    def saved_message(self, target, incar_source, potcar):
        images = len(self.result['images'])
        parts = [tr('In %s: wrote %d folders.') % (target, len(self.result['folders']))]
        parts.append(tr('INCAR from %s (IMAGES = %d).') % (incar_source, images) if incar_source
                     else tr('Set IMAGES = %d in the INCAR.') % images)
        if potcar:
            parts.append(tr('POTCAR: %s · %s · max ENMAX %.1f eV · %g valence electrons.') % (
                potcar['version'], enumeration().join(r['name'] for r in potcar['records']), potcar['cutoff'],
                potcar['electrons']))
        missing = [name for name, present in (('INCAR', incar_source), ('KPOINTS', False), ('POTCAR', potcar))
                   if not present]
        parts.append(tr('Add %s before running.') % enumeration().join(missing))
        return ''.join(parts)
