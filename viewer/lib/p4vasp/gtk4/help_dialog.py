"""Q-Robot tutorials, keyboard shortcuts and scientific resources."""
from p4vasp.branding import AGENT_GUIDE, INSTALL_GUIDE, NAME, VIEWER_GUIDE, WEBSITE
from p4vasp.gtk4 import Adw, Gdk, GLib, Gtk
from p4vasp.i18n import tr
from p4vasp.gtk4.layout import use_dialog_width

# Keep the copyable examples in Tutorials and F1 in sync.
START = (tr('Start'), 'text', [
    tr('Open a file with Ctrl+O or drop it here. Use Ctrl+K to find a tool.'),
])
EXAMPLES = (tr('Open files from a terminal'), 'commands', [
    ('qr', tr('Open the main window')),
    ('qr crystal.cif', tr('Open a file') + ' · CIF, XYZ, POSCAR, CONTCAR'),
    ('qr vasprun.xml', tr('Open a calculation: structure, energy, DOS, bands…')),
    ('qr molecule.xyz -o molecule.png --no-clobber', tr('Save a structure image without a window')),
])
TOOLS = (tr('Command-line tools (no window)'), 'commands', [
    ('qr list', tr('List core actions')),
    ('qr show get_abc', tr('Inspect an action before running it')),
    ('qr --read-only get_abc', tr('Read cell lengths, area and volume from CONTCAR or POSCAR')),
    ('qr list --json', tr('AI assistant') + ' · JSON'),
])
GUIDES = (tr('More'), 'links', [
    (tr('Viewer guide'), VIEWER_GUIDE),
    (tr('Installation'), INSTALL_GUIDE),
    (tr('Agent guide'), AGENT_GUIDE),
])
SECTIONS = [
    START,
    (tr('Settings'), 'text', [
        tr('Find a function: type its name or an English keyword in the search box at the top (Ctrl+K). Settings (Main menu › Settings…, Ctrl+,): theme, accent color, default sphere size, POTCAR library, Materials Project key, element colors and radii. Main menu › Copy structure summary for AI…: copies the composition and cell of the current structure (optionally with POSCAR and INCAR) to paste into any AI chat.'),
    ]),
    (tr('Global shortcuts'), 'keys', [
        ('Ctrl+O', tr('Open a file')),
        ('Ctrl+S', tr('Save the current frame as POSCAR')),
        ('F5', tr('Reload the current file (see new ionic steps while a calculation runs; asks first if there are unsaved edits)')),
        ('Ctrl+W', tr('Close the current tab (asks first if there are unsaved edits)')),
        ('Ctrl+Z / Ctrl+Shift+Z', tr('Undo / redo structure edits (up to 5 steps)')),
        ('Ctrl+K', tr('Search functions')),
        ('Ctrl+,', tr('Settings')),
        ('F1', tr('Help and shortcuts (this window)')),
        ('Ctrl+Q', tr('Exit')),
    ]),
    (tr('Mouse in the structure view'), 'keys', [
        (tr('Left drag'), tr('Rotate')),
        (tr('Ctrl + left drag'), tr('Moves the selected atoms when atoms are selected and the initial structure is shown; otherwise rotates about the line of sight')),
        (tr('Middle drag'), tr('Pan')),
        (tr('Right-drag / wheel'), tr('Zoom')),
        (tr('Shift + left-drag a box'), tr('Select or deselect the atoms in the box')),
        (tr('Drag a file or folder into the window'), tr('Opens it (POSCAR, CONTCAR, vasprun.xml, OUTCAR, XDATCAR, LOCPOT…)')),
    ]),
    (tr('Keyboard in the structure view'), 'keys', [
        (tr('Space'), tr('Select or deselect the atom under the mouse')),
        ('Esc', tr('Clear the selection; cancel a box or drag')),
        ('Delete', tr('Delete the selected atoms (when the initial structure is shown)')),
        ('← → ↑ ↓', tr('Move the selected atoms in the screen plane')),
        ('Shift + ← → ↑ ↓', tr('Rotate the selected atoms about their centroid')),
        (tr('× on an atom'), tr('The atom is fixed in at least one direction (selective dynamics F)')),
    ]),
    (tr('Plots (convergence, DOS, bands…)'), 'keys', [
        (tr('Wheel'), tr('Zoom; Shift zooms only the horizontal axis, Ctrl only the vertical axis')),
        (tr('Drag'), tr('Pan')),
        (tr('Double-click / “Fit all” button'), tr('Back to the full range')),
        (tr('Mouse over the plot'), tr('Shows the coordinates; 2D plots (STM) show the value at that point')),
        (tr('Export image… / Export CSV…'), tr('PNG (2× pixels), SVG and PDF use the current range; CSV has all the data')),
    ]),
    EXAMPLES, TOOLS, GUIDES,
]

USEFUL_TOOLS = [
    ('ASE', 'https://docs.ase-lib.org/'),
    ('Pymatgen', 'https://pymatgen.org/'),
    ('phonopy', 'https://phonopy.github.io/phonopy/'),
    ('Cantera', 'https://cantera.org/'),
]
USEFUL_LINKS = [
    ('VASPwiki', 'https://vasp.at/wiki/Main_page'),
    (NAME, WEBSITE),
    (tr('Viewer guide'), VIEWER_GUIDE),
]


def markup(text):
    return GLib.markup_escape_text(text)


def copy_text(widget, text):
    widget.get_clipboard().set(text)


def open_uri(window, url):
    """Open a web page in the default browser (tests replace this)."""
    Gtk.UriLauncher.new(url).launch(window, None, None, None)


class HelpDialog(Adw.Dialog):
    """帮助与快捷键: V2 mouse and keyboard, plots, command line; commands have a copy button."""

    def __init__(self, *, tutorial=False):
        title = tr('Q-Robot tutorials') if tutorial else tr('Help and shortcuts')
        sections = [START, EXAMPLES, TOOLS, GUIDES] if tutorial else SECTIONS
        super().__init__(title=title, content_width=720 if tutorial else 820, content_height=680)
        page = Adw.PreferencesPage()
        self.copy_buttons = {}
        self.links = []
        self.toasts = Adw.ToastOverlay(child=page)
        for heading, kind, rows in sections:
            group = Adw.PreferencesGroup(title=heading)
            if kind == 'text':
                for paragraph in rows:
                    label = Gtk.Label(label=paragraph, xalign=0, wrap=True, margin_bottom=6)  # selectable would grab focus and select all
                    group.add(label)
            for left, right in (rows if kind != 'text' else ()):
                if kind == 'links':
                    row = Gtk.LinkButton.new_with_label(right, left)
                    row.set_halign(Gtk.Align.START)
                    self.links.append(row)
                elif kind == 'commands':
                    row = Adw.ActionRow(title='<tt>%s</tt>' % markup(left), subtitle=markup(right))
                    button = Gtk.Button(icon_name='edit-copy-symbolic', tooltip_text=tr('Copy this command'), valign=Gtk.Align.CENTER)
                    button.add_css_class('flat')
                    button.connect('clicked', lambda b, t=left: self.copy(t))
                    row.add_suffix(button)
                    self.copy_buttons[left] = button
                else:
                    row = Adw.ActionRow(title=markup(right))
                    key = Gtk.Label(label=left, valign=Gtk.Align.CENTER, selectable=True)
                    key.add_css_class('dim-label')
                    row.add_prefix(key)
                    key.set_size_request(210, -1)
                    key.set_xalign(0)
                group.add(row)
            page.add(group)
        use_dialog_width(group)
        view = Adw.ToolbarView(content=self.toasts)
        view.add_top_bar(Adw.HeaderBar())
        self.set_child(view)

    def copy(self, text):
        copy_text(self, text)
        self.toasts.add_toast(Adw.Toast(title=tr('Copied: %s') % text, timeout=2))


class ResourcesDialog(Adw.Dialog):
    """资源: 数据库 (editable list), 工具 and 链接 cards; a click opens the page and copies its URL."""

    def __init__(self, window, store=None):
        super().__init__(title=tr('Resources'), content_width=860, content_height=600)
        from p4vasp.resource_data import ResourceStore
        self.window = window
        self.store = store or ResourceStore()
        self.editor = None
        self.stack = Adw.ViewStack(vexpand=True)
        self.cards = {}  # (page, name) → card button
        self.database_flow = self.flow()
        databases = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8)
        databases.append(self.scrolled(self.database_flow))
        edit = Gtk.Button(label=tr('Edit list…'), halign=Gtk.Align.START, margin_start=12, margin_bottom=6,
                          tooltip_text=tr('Edit data/resources/websites.json (checks the format and keeps a backup before saving)'))
        edit.connect('clicked', lambda *_: self.edit_list())
        self.edit_button = edit
        databases.append(edit)
        self.stack.add_titled_with_icon(databases, 'databases', tr('Database'), 'network-server-symbolic')
        tools = self.flow()
        self.fill(tools, [(name, '', url) for name, url in USEFUL_TOOLS], 'tools')
        self.stack.add_titled_with_icon(self.scrolled(tools), 'tools', tr('Tools'), 'applications-engineering-symbolic')
        links = self.flow()
        self.fill(links, [(name, '', url) for name, url in USEFUL_LINKS], 'links')
        self.stack.add_titled_with_icon(self.scrolled(links), 'links', tr('Links'), 'web-browser-symbolic')

        self.url = Gtk.Entry(editable=False, hexpand=True, placeholder_text=tr('Click a card to open it in the browser and copy the URL'))
        copy = Gtk.Button(icon_name='edit-copy-symbolic', tooltip_text=tr('Copy URL'))
        copy.connect('clicked', lambda *_: self.url.get_text() and self.copy_url(self.url.get_text()))
        bar = Gtk.Box(spacing=6, margin_start=12, margin_end=12, margin_top=6, margin_bottom=10)
        bar.append(self.url)
        bar.append(copy)
        self.status = Gtk.Label(xalign=0, margin_start=12, margin_end=12, wrap=True)
        self.status.add_css_class('dim-label')
        body = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        body.append(self.stack)
        body.append(bar)
        body.append(self.status)
        header = Adw.HeaderBar(title_widget=Adw.ViewSwitcher(stack=self.stack, policy=Adw.ViewSwitcherPolicy.WIDE))
        self.toasts = Adw.ToastOverlay(child=body)
        view = Adw.ToolbarView(content=self.toasts)
        view.add_top_bar(header)
        self.set_child(view)
        self.refresh()

    @staticmethod
    def flow():
        return Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, homogeneous=True, min_children_per_line=2,
                           max_children_per_line=4, column_spacing=8, row_spacing=8, valign=Gtk.Align.START,
                           margin_top=12, margin_bottom=12, margin_start=12, margin_end=12)

    @staticmethod
    def scrolled(child):
        return Gtk.ScrolledWindow(child=child, vexpand=True, hscrollbar_policy=Gtk.PolicyType.NEVER)

    def fill(self, flow, sites, page):
        flow.remove_all()
        for name, description, url in sites:
            box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=2, margin_top=8, margin_bottom=8)
            title = Gtk.Label(label=name, wrap=True, max_width_chars=22, justify=Gtk.Justification.CENTER)
            title.add_css_class('heading')
            box.append(title)
            if description:
                text = Gtk.Label(label=description, wrap=True, max_width_chars=26, justify=Gtk.Justification.CENTER)
                text.add_css_class('caption')
                text.add_css_class('dim-label')
                box.append(text)
            button = Gtk.Button(child=box, tooltip_text=url)
            button.add_css_class('card')
            button.connect('clicked', lambda b, n=name, u=url: self.open(n, u))
            self.cards[page, name] = button  # ASE and Pymatgen are both a database and a tool
            flow.append(button)

    def refresh(self):
        """Reread the database list (websites.json)."""
        from p4vasp.resource_data import validate
        for key in [key for key in self.cards if key[0] == 'databases']:
            del self.cards[key]
        try:
            sites = validate('websites', self.store.read('websites')[0])
        except Exception as error:
            self.database_flow.remove_all()
            self.database_flow.append(Gtk.Label(label=tr('Cannot read the database list: %s') % error, wrap=True))
            return False
        self.fill(self.database_flow, [(s['name'], s.get('description', ''), s['url']) for s in sites], 'databases')
        self.status.set_text(tr('%d databases.') % len(sites))
        return True

    def open(self, name, url):
        self.url.set_text(url)
        self.copy_url(url, quiet=True)
        try:
            open_uri(self.window, url)
            self.status.set_text(tr('%s: opened in the browser; URL copied.') % name)
        except Exception as error:
            self.status.set_text(tr('%s: cannot open the browser (%s); URL copied.') % (name, error))

    def copy_url(self, url, quiet=False):
        copy_text(self, url)
        if not quiet:
            self.toasts.add_toast(Adw.Toast(title=tr('URL copied'), timeout=2))

    def edit_list(self):
        if self.editor is not None:
            self.editor.present(self.window)
            return self.editor
        try:
            self.editor = ListEditor(self.store, 'websites', tr('Edit database list'), self.list_saved)
        except Exception as error:
            self.toasts.add_toast(Adw.Toast(title=tr('Cannot open: %s') % error))
            return None
        self.editor.connect('closed', lambda d: setattr(self, 'editor', None) if self.editor is d else None)
        self.editor.present(self.window)
        return self.editor

    def list_saved(self, key):
        self.refresh()


class ListEditor(Adw.Dialog):
    """Text editor for one bundled resource file: checked before saving, with a backup (1.x ResourceEditor)."""

    def __init__(self, store, key, title, on_saved=None):
        super().__init__(title=title, content_width=720, content_height=520)
        self.store, self.key, self.on_saved = store, key, on_saved
        self.text = Gtk.TextView(monospace=True, top_margin=6, bottom_margin=6, left_margin=8, right_margin=8)
        self.buffer = self.text.get_buffer()
        self.buffer.connect('changed', lambda *_: self.set_modified(True))
        self.path = Gtk.Label(label=str(store.path(key)), xalign=0, selectable=True, wrap=True)
        self.path.add_css_class('caption')
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True,
                                label=tr('This edits a file shipped with Q-Robot: the format is checked and a backup is kept in ~/.p4vasp/backups before saving; updating Q-Robot (git pull) conflicts if this file also changed upstream.'))
        self.status.add_css_class('dim-label')
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin_start=12, margin_end=12,
                      margin_top=6, margin_bottom=12)
        box.append(self.path)
        box.append(self.status)
        box.append(Gtk.ScrolledWindow(child=self.text, vexpand=True))
        header = Adw.HeaderBar(show_end_title_buttons=False, show_start_title_buttons=False)
        cancel = Gtk.Button(label=tr('Close'))
        cancel.connect('clicked', lambda *_: self.request_close())
        reload = Gtk.Button(icon_name='view-refresh-symbolic', tooltip_text=tr('Reload (discard unsaved changes)'))
        reload.connect('clicked', lambda *_: self.reload())
        self.save_button = Gtk.Button(label=tr('Save'))
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.save())
        header.pack_start(cancel)
        header.pack_end(self.save_button)
        header.pack_end(reload)
        view = Adw.ToolbarView(content=box)
        view.add_top_bar(header)
        self.set_child(view)
        self.set_can_close(False)
        self.connect('close-attempt', lambda *_: self.request_close())
        self.reload()

    def set_modified(self, value):
        self.modified = value
        self.set_title(('● ' if value else '')+self.get_title().lstrip('● '))

    def contents(self):
        return self.buffer.get_text(self.buffer.get_start_iter(), self.buffer.get_end_iter(), True)

    def reload(self):
        text, self.expected = self.store.read(self.key)
        self.buffer.set_text(text)
        self.set_modified(False)

    def save(self):
        try:
            self.expected, backup = self.store.save(self.key, self.contents(), self.expected)
        except Exception as error:
            self.status.set_text(tr('Not saved: %s') % error)
            self.status.remove_css_class('dim-label')
            self.status.add_css_class('error')
            return False
        self.set_modified(False)
        self.status.remove_css_class('error')
        self.status.set_text(tr('Saved. Backup: %s') % backup)
        if self.on_saved:
            self.on_saved(self.key)
        return True

    def request_close(self):
        """Ask before throwing away unsaved edits."""
        if not self.modified:
            self.force_close()
            return
        dialog = Adw.AlertDialog(heading=tr('Discard unsaved edits?'), body=tr('The list has unsaved changes.'))
        dialog.add_response('cancel', tr('Keep editing'))
        dialog.add_response('discard', tr('Discard'))
        dialog.set_response_appearance('discard', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.connect('response', lambda d, r: self.force_close() if r == 'discard' else None)
        dialog.present(self)
        self.alert = dialog
