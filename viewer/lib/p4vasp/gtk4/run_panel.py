"""Local calculations on saved VASP inputs or an open structure frame."""
from pathlib import Path
import shlex
from gi.repository import Pango

from p4vasp import general_settings, vasp_run
from p4vasp.gtk4 import Adw, Gio, GLib, Gtk
from p4vasp.gtk4.input_panel import text_view
from p4vasp.i18n import tr


def caption():
    label = Gtk.Label(xalign=0, wrap=True, selectable=True, max_width_chars=30)
    label.set_wrap_mode(Pango.WrapMode.WORD_CHAR)
    label.add_css_class('caption')
    return label


# One page per method keeps unsaved trajectories and method-specific options.
METHODS = (('vasp', 'VASP'), ('fairchem', 'UMA'), ('mace', 'MACE'), ('uff', 'UFF'), ('emt', 'EMT'))


class RunPanel(Gtk.Box):
    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.method = Adw.ComboRow(title=tr('Method'), model=Gtk.StringList.new([label for _, label in METHODS]))
        choices = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE, margin_top=10, margin_start=12, margin_end=12)
        choices.add_css_class('boxed-list')
        choices.append(self.method)
        self.append(choices)
        self.stack = Gtk.Stack(vexpand=True, hhomogeneous=False, vhomogeneous=False)
        self.append(self.stack)
        self.vasp = VaspPage(window)
        self.stack.add_named(self.vasp, 'vasp')
        self.pages = {}
        self.method.connect('notify::selected', self.switch)
        window.connect('unrealize', self.shutdown)

    def shutdown(self, *_):
        for page in self.pages.values():
            page.shutdown()

    def enter(self):
        if self.method.get_selected() == 0:
            self.vasp.enter()

    def switch(self, *_):
        key, _ = METHODS[self.method.get_selected()]
        if key == 'vasp':
            self.vasp.enter()
        elif key not in self.pages:
            from p4vasp.gtk4.relax_page import RelaxPage
            self.pages[key] = RelaxPage(self.window, key)
            self.stack.add_named(self.pages[key], key)
        self.stack.set_visible_child_name(key)

    def show(self, key):
        if self.method.get_sensitive():
            self.method.set_selected([k for k, _ in METHODS].index(key))
        self.window.select_section('run')

    def register(self, search):
        for key, label in METHODS:
            action = tr('Local VASP') if key == 'vasp' else label + ' · ' + tr('Pre-relax')
            search.add(action, tr('Run'), lambda k=key: self.show(k), label + ' optimization')
        search.add(tr('AI pre-relax (machine-learning force field)'), tr('Run'),
                   lambda: self.show('mace'), 'relax mlip machine learning force field 预优化 力场')


class VaspPage(Gtk.ScrolledWindow):
    def __init__(self, window):
        super().__init__(hscrollbar_policy=Gtk.PolicyType.NEVER)
        self.window = window
        self.session = vasp_run.RunSession()
        self.folder = None
        self.manual_folder = None
        self.default_cores = None
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin_start=12,
                      margin_end=12, margin_top=12, margin_bottom=12)
        self.set_child(box)
        header = Gtk.Box(spacing=6)
        title = Gtk.Label(label=tr('Local VASP'), xalign=0, hexpand=True)
        title.add_css_class('title-3')
        header.append(title)
        settings = Gtk.Button(icon_name='preferences-system-symbolic', tooltip_text=tr('Settings'))
        settings.connect('clicked', self.settings)
        header.append(settings)
        box.append(header)
        self.path = caption()
        box.append(self.path)
        controls = Gtk.Box(spacing=6)
        self.browse = Gtk.Button(label=tr('Choose folder…'), hexpand=True)
        self.browse.connect('clicked', self.choose)
        controls.append(self.browse)
        refresh = Gtk.Button(icon_name='view-refresh-symbolic', tooltip_text=tr('Refresh'))
        refresh.connect('clicked', lambda *_: self.refresh())
        controls.append(refresh)
        box.append(controls)
        self.use_prepared = Gtk.Button(label=tr('Inputs Prep.') + ' → ' + tr('Run'))
        self.use_prepared.connect('clicked', lambda *_: self.select_folder(None))
        box.append(self.use_prepared)
        self.check = caption()
        box.append(self.check)
        row = Gtk.Box(spacing=6)
        self.files = Gtk.DropDown(hexpand=True)
        self.files.connect('notify::selected-item', self.inspect)
        row.append(self.files)
        self.structure = Gtk.Button(icon_name='view-grid-symbolic', tooltip_text=tr('Open')+' POSCAR')
        self.structure.connect('clicked', lambda *_: window.open_file(str(self.folder/'POSCAR')))
        row.append(self.structure)
        box.append(row)
        self.preview, scroll = text_view(False, 165)
        scroll.set_vexpand(True)
        box.append(scroll)
        row = Gtk.Box(spacing=8)
        row.append(Gtk.Label(label=tr('Cores'), xalign=0, hexpand=True))
        self.cores = Gtk.SpinButton.new_with_range(1, vasp_run.MAX_CORES, 1)
        row.append(self.cores)
        box.append(row)
        self.start = Gtk.Button(label=tr('Start'))
        self.start.add_css_class('suggested-action')
        self.start.connect('clicked', self.confirm)
        box.append(self.start)
        self.status = caption()
        box.append(self.status)

    def settings(self, *_):
        dialog = self.window.show_settings()
        dialog.connect('closed', lambda *_: self.load_defaults())

    def load_defaults(self):
        settings = general_settings.load(refresh=True)
        default = settings.get('vasp_cores', vasp_run.DEFAULT_CORES)
        if default != self.default_cores:
            self.cores.set_value(default)
            self.default_cores = default

    def enter(self):
        self.load_defaults()
        doc = self.window.current_document()
        if not self.session.running():
            self.folder = self.manual_folder or self.window.input_panel.prepared_folder
            if self.folder is None and doc and (doc.get('path') or doc.get('folder')):
                self.folder = Path(self.window._folder(doc))
        self.refresh()

    def select_folder(self, folder):
        self.manual_folder = folder
        self.enter()

    def choose(self, *_):
        dialog = Gtk.FileDialog(title=tr('Choose folder…'), modal=True)
        if self.folder:
            dialog.set_initial_folder(Gio.File.new_for_path(str(self.folder)))

        def chosen(dialog, result):
            try:
                selected = dialog.select_folder_finish(result)
            except GLib.Error:
                return
            if selected and selected.get_path():
                self.select_folder(Path(selected.get_path()))
        dialog.select_folder(self.window, None, chosen)

    def refresh(self):
        self.path.set_text(str(self.folder) if self.folder else tr('Choose folder…'))
        active = self.session.running()
        prepared = self.window.input_panel.prepared_folder
        self.use_prepared.set_visible(bool(prepared and (self.manual_folder or self.folder != prepared)))
        self.use_prepared.set_tooltip_text(str(prepared) if prepared else '')
        self.use_prepared.set_sensitive(not active)
        self.browse.set_sensitive(not active)
        self.cores.set_sensitive(not active)
        self.start.set_sensitive(False)
        self.structure.set_sensitive(bool(self.folder and (self.folder/'POSCAR').is_file()))
        selected = self.files.get_selected_item()
        previous = selected.get_string() if selected else 'INCAR'
        names = list(vasp_run.INPUTS)
        self.check.set_text('')
        if self.folder:
            try:
                names.extend(sorted(p.name for p in self.folder.iterdir()
                                    if p.name not in names and not p.name.startswith('.') and p.is_file()))
                missing = vasp_run.missing_inputs(self.folder)
                if missing:
                    self.check.set_text(tr('Missing or unreadable') + ' · ' + ', '.join(missing))
                else:
                    self.start.set_sensitive(not active)
            except (OSError, ValueError) as error:
                self.check.set_text(str(error))
        self.files.handler_block_by_func(self.inspect)
        self.files.set_model(Gtk.StringList.new(names))
        if previous in names:
            self.files.set_selected(names.index(previous))
        self.files.handler_unblock_by_func(self.inspect)
        self.files.set_sensitive(bool(self.folder))
        self.inspect()

    def inspect(self, *_):
        item = self.files.get_selected_item()
        text = ''
        if self.folder and item:
            path = self.folder/item.get_string()
            try:
                if path.is_file():
                    text = vasp_run.preview(path)
            except (ValueError, OSError) as error:
                text = str(error)
        self.preview.get_buffer().set_text(text)

    def confirm(self, *_):
        settings = general_settings.load(refresh=True)
        cores = self.cores.get_value_as_int()
        folder = self.folder
        try:
            argv = vasp_run.command(settings, cores)
        except ValueError as error:
            self.window.toast(str(error))
            return
        outputs = [name for name in vasp_run.RESULTS if (folder/name).exists()]
        body = str(folder)+'\n\n'+shlex.join(argv)
        if outputs:
            body += '\n\n'+tr('VASP may overwrite existing results.')+'\n'+', '.join(outputs)
        dialog = Adw.AlertDialog(heading=tr('Start local VASP?'), body=body)
        dialog.add_response('cancel', tr('Cancel'))
        dialog.add_response('start', tr('Start'))
        dialog.set_close_response('cancel')
        dialog.set_default_response('cancel')
        dialog.set_response_appearance('start', Adw.ResponseAppearance.DESTRUCTIVE if outputs
                                       else Adw.ResponseAppearance.SUGGESTED)

        def response(dialog, choice):
            if choice != 'start':
                return
            try:
                self.session.start(folder, settings, cores)
            except (OSError, ValueError) as error:
                self.window.toast(str(error))
            else:
                if self.poll():
                    self.refresh()
                    GLib.timeout_add_seconds(1, self.poll)
        dialog.connect('response', response)
        dialog.present(self.window)
        return dialog

    def poll(self):
        code = self.session.process.poll()
        self.window.run_panel.method.set_sensitive(code is not None)
        state = 'PID %d' % self.session.process.pid if code is None else tr('Exit code')+' %d' % code
        self.status.set_text(state+' · '+str(self.session.log))
        if code is None:
            return GLib.SOURCE_CONTINUE
        self.refresh()
        return GLib.SOURCE_REMOVE
