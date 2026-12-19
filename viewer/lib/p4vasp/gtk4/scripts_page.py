"""Read-only browser for the same metadata as qr list --all and qr show."""
from gi.repository import Pango
from p4vasp.gtk4 import Adw, Gtk
from p4vasp.i18n import tr


# Example arguments are displayed only with the launcher's dry-run flag.
EXAMPLES = {
    'reformat': 'POSCAR d',
    'sort_atoms': 'POSCAR',
    'center_atoms': 'CONTCAR',
    'get_incar': '--list',
    'kp': '4 4 1',
    'check_converge': '. --skip-slurm',
    'plot_dft': '--type linear -i data.csv',
    'zpe': '-i OUTCAR',
}


def label(text, style=None, **kwargs):
    widget = Gtk.Label(label=text, xalign=0, wrap=True, wrap_mode=Pango.WrapMode.WORD_CHAR,
                       max_width_chars=65, **kwargs)
    if style:
        widget.add_css_class(style)
    return widget


class ScriptsPage(Gtk.Box):
    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=14,
                         margin_start=22, margin_end=22, margin_top=20, margin_bottom=16)
        self.window = window
        self.append(label(tr('Scripts'), 'title-1'))
        try:
            from actions.catalog import catalog
        except ImportError:
            self.append(Adw.StatusPage(title=tr('Script catalog unavailable'),
                                       description=tr('Open the viewer with qr from a full Q-Robot installation.'),
                                       icon_name='dialog-information-symbolic'))
            return
        self.records = catalog()
        self.groups = [None] + sorted({r['group'] for r in self.records.values()})
        controls = Gtk.Box(spacing=10)
        self.search = Gtk.SearchEntry(placeholder_text=tr('Search scripts, inputs or outputs'), hexpand=True)
        self.group = Gtk.DropDown.new_from_strings([tr('All groups')] + self.groups[1:])
        self.count = Gtk.Label(width_chars=8)
        self.count.add_css_class('dim-label')
        for widget in (self.search, self.group, self.count):
            controls.append(widget)
        self.append(controls)
        body = Gtk.Box(spacing=18, vexpand=True)
        self.append(body)
        self.list = Gtk.ListBox(selection_mode=Gtk.SelectionMode.BROWSE)
        self.list.add_css_class('navigation-sidebar')
        self.rows = {}
        # Lead with examples that can be previewed directly in the terminal.
        names = dict.fromkeys([*EXAMPLES, *self.records])
        for name in names:
            if name not in self.records:
                continue
            record = self.records[name]
            row = Gtk.ListBoxRow()
            row.name_key = name
            row.search_text = ' '.join([name, record['script'], record['description'],
                                        record['group'], *record['required_inputs'],
                                        *record['outputs']]).casefold()
            box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=2,
                          margin_start=6, margin_end=6, margin_top=5, margin_bottom=5)
            box.append(Gtk.Label(label=name, xalign=0, ellipsize=Pango.EllipsizeMode.END))
            box.append(label(record['group'], 'dim-label'))
            row.set_child(box)
            self.rows[name] = row
            self.list.append(row)
        self.index = Gtk.ScrolledWindow(child=self.list, width_request=225,
                                        hscrollbar_policy=Gtk.PolicyType.NEVER)
        body.append(self.index)
        body.append(Gtk.Separator(orientation=Gtk.Orientation.VERTICAL))
        self.details = Gtk.ScrolledWindow(hexpand=True, hscrollbar_policy=Gtk.PolicyType.NEVER)
        body.append(self.details)
        self.list.connect('row-selected', self.selected)
        self.search.connect('search-changed', self.filter_rows)
        self.group.connect('notify::selected', self.filter_rows)
        self.filter_rows()

    def filter_rows(self, *_):
        group = self.groups[self.group.get_selected()]
        words = self.search.get_text().casefold().split()
        matches = []
        for name, row in self.rows.items():
            show = ((not group or self.records[name]['group'] == group)
                    and all(word in row.search_text for word in words))
            row.set_visible(show)
            if show:
                matches.append(row)
        self.count.set_text(f'{len(matches)} / {len(self.records)}')
        self.index.get_vadjustment().set_value(0)
        if matches:
            self.list.select_row(matches[0])
        else:
            self.list.unselect_all()
            self.selected(self.list, None)

    def command(self, text, tooltip):
        box = Gtk.Box(spacing=10)
        box.add_css_class('card')
        code = label(text, 'monospace', selectable=True, hexpand=True, margin_start=14,
                     margin_top=12, margin_bottom=12)
        box.append(code)
        button = Gtk.Button(icon_name='edit-copy-symbolic', tooltip_text=tooltip,
                            valign=Gtk.Align.CENTER, margin_end=8)
        button.add_css_class('flat')
        def copy(_):
            button.get_clipboard().set(text)
            self.window.toast(tr('Copied'))
        button.connect('clicked', copy)
        box.append(button)
        return box

    def selected(self, _, row):
        self.current = row.name_key if row else None
        if not row:
            self.details.set_child(Adw.StatusPage(title=tr('No matching scripts'),
                                                  icon_name='system-search-symbolic'))
            return
        r = self.records[self.current]
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin_end=12,
                      margin_start=4, margin_top=4, margin_bottom=18)
        box.append(label(self.current, 'title-2', selectable=True))
        box.append(label(r['script'], 'dim-label', selectable=True))
        box.append(label(r['description'], selectable=True))
        if r.get('replacement'):
            box.append(label(tr('Use instead') + '   qr run ' + r['replacement'], 'warning', selectable=True))
        box.append(label(tr('Usage'), 'heading', margin_top=8))
        self.usage = r['usage'].replace('q-robot run ', 'qr run ', 1)
        if r['requires_confirm']:
            box.append(label(tr('This command includes --confirm. Review its effects before running it.'), 'warning'))
        box.append(self.command(self.usage, tr('Copy usage')))
        box.append(label(tr('Replace placeholders with your values. Brackets mark optional arguments and | separates alternatives.'), 'dim-label'))
        if self.current in EXAMPLES:
            example = f'qr run --dry-run {self.current} {EXAMPLES[self.current]}'
            box.append(label(tr('Preview example'), 'heading', margin_top=6))
            box.append(self.command(example, tr('Copy command')))
        for title, key in [(tr('Effects'), 'effects'), (tr('Required inputs'), 'required_inputs'),
                           (tr('Outputs'), 'outputs'), (tr('Dependencies'), 'dependencies'),
                           (tr('Notes'), 'notes')]:
            value = r.get(key)
            if value:
                box.append(label(title, 'heading', margin_top=6))
                box.append(label(' · '.join(value) if isinstance(value, list) else value, selectable=True))
        box.append(label(tr('Inspect without running'), 'heading', margin_top=6))
        box.append(self.command('qr show ' + self.current, tr('Copy command')))
        self.details.set_child(box)
        self.details.get_vadjustment().set_value(0)
