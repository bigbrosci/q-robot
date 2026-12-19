"""V2 设置窗口: 常规 (theme, accent, default sphere size, POTCAR library, MP key)
and 元素 (periodic table; per-element mass, radius, color, MAGMOM/U/J, default POTCAR).

Same files as 1.x Settings › General / Elements (p4vasp.general_settings,
p4vasp.resource_data, p4vasp.element_data, p4vasp.potcar, p4vasp.mp_key):
personal values live in ~/.p4vasp and survive Git updates.  Changes on 常规
apply at once (no Save button); the element editor saves with 保存.
AI 助手 (p4vasp.ai.settings, ~/.p4vasp/ai_settings.json, no key in it) also applies at once.
"""
import json
import math
import os
import sys
from pathlib import Path

from p4vasp.gtk4 import Adw, Gdk, Gio, GLib, Gtk
from p4vasp.i18n import punct, tr

APPEARANCES = (('light', tr('Light')), ('dark', tr('Dark')), ('system', tr('Follow system')))
ACCENT_NAMES = {'blue': tr('Blue'), 'pink': tr('Pink'), 'purple': tr('Purple'), 'green': tr('Green'), 'orange': tr('Orange'), 'teal': tr('Teal')}
SAVE_DELAY = 600  # ms after the last sphere-size step before writing the file


def accent_rgb(name, dark=False):
    """(r, g, b) 0–1 of an accent color (same colors as the 1.x structure views)."""
    from p4vasp.viewer_theme import ACCENTS, DARK, LIGHT
    base = DARK if dark else LIGHT
    return tuple(ACCENTS.get(name, ACCENTS['blue'])['dark' if dark else 'light'].get('accent', base['accent']))


def hex_color(rgb):
    return '#%02x%02x%02x' % tuple(round(255*min(1., max(0., v))) for v in rgb[:3])


def redraw(widget):
    """Queue a redraw of a widget and everything inside it (theme or element colors changed)."""
    widget.queue_draw()
    child = widget.get_first_child()
    while child is not None:
        redraw(child)
        child = child.get_next_sibling()


def chinese_error(error):
    text = str(error)
    if text.startswith('Sphere size must be'):
        return tr('Sphere size must be within %s.') % text.split('be ', 1)[1].rstrip('.')
    return text


class GeneralPage(Adw.PreferencesPage):
    def __init__(self, owner):
        super().__init__(title=tr('General'), icon_name='preferences-system-symbolic')
        self.owner, self.store = owner, owner.store
        self._loading = False
        self._sphere_timer = 0

        window = owner.window
        if getattr(window, 'community', False) or getattr(window, 'pilot', None):
            from p4vasp.qrobot_version import VERSION
            from datetime import datetime, timezone
            edition = Adw.PreferencesGroup(title='Q-Robot')
            if window.grant:
                title = 'Q-Robot Professional'
                expiry = datetime.fromtimestamp(window.grant['expires'], timezone.utc)
                note = tr('License %d · Seat %d') % (window.grant['license'], window.grant['seat'])
                note += ' · ' + tr('Expires %s') % expiry.strftime('%Y-%m-%d %H:%M:%S UTC')
            else:
                title = tr('Community Edition')
                note = (tr('Select a locked feature to register for one year.')
                        if window.pilot else tr('License activation is coming soon. Contact Support for updates.'))
            self.license_row = Adw.ActionRow(title=title + ' · v' + VERSION, subtitle=note)
            if window.grant:
                self.renew = Gtk.Button(label=tr('Renew Professional'), valign=Gtk.Align.CENTER)
                def renew(_):
                    owner.connect('closed', lambda *_: window.renew_license())
                    owner.close()
                self.renew.connect('clicked', renew)
                self.license_row.add_suffix(self.renew)
            edition.add(self.license_row)
            self.add(edition)

        group = Adw.PreferencesGroup(title=tr('Appearance'))
        self.theme_row = Adw.ComboRow(title=tr('Theme'), subtitle=tr('Colors of the whole window and the structure views'),
                                      model=Gtk.StringList.new([text for _, text in APPEARANCES]))
        self.theme_row.connect('notify::selected', lambda *_: self.theme_changed())
        group.add(self.theme_row)
        self.accent_row = Adw.ActionRow(title=tr('Accent color'), subtitle=tr('Tint of buttons, selected items and the structure view background'))
        box = Gtk.Box(spacing=4, valign=Gtk.Align.CENTER)
        self.accent_buttons = {}
        first = None
        from p4vasp.general_settings import ACCENTS
        for name in ACCENTS:
            swatch = Gtk.DrawingArea(content_width=14, content_height=14)
            swatch.set_draw_func(self.draw_swatch, name)
            button = Gtk.ToggleButton(child=swatch, tooltip_text=ACCENT_NAMES.get(name, name))
            button.add_css_class('flat')
            if first is None:
                first = button
            else:
                button.set_group(first)
            button.connect('toggled', self.accent_toggled, name)
            self.accent_buttons[name] = button
            box.append(button)
        self.accent_row.add_suffix(box)
        group.add(self.accent_row)
        from p4vasp.i18n import LANGUAGES
        self.language_row = Adw.ComboRow(title=tr('Language'),
                                         subtitle=tr('Language of menus, panels and messages. Applies when Q-Robot starts again.'),
                                         model=Gtk.StringList.new([name for _, name in LANGUAGES]))
        self.language_row.connect('notify::selected', lambda *_: self.language_changed())
        from p4vasp.gtk4.suggestion_marks import badge
        self.language_mark = badge('language')   # developed from a user's suggestion (p4vasp.suggestions)
        if self.language_mark is not None:
            self.language_row.add_suffix(self.language_mark)
        group.add(self.language_row)
        # ⓘ next to functions developed from users' suggestions (p4vasp.suggestions)
        self.marks_row = Adw.SwitchRow(title=tr('Suggestion marks'), subtitle=tr("Show ⓘ on functions developed from users' suggestions"),
                                       tooltip_text=tr('Rest the mouse on a ⓘ to see who suggested the function and what they asked for.'))
        self.marks_row.connect('notify::active', lambda *_: self.marks_changed())
        group.add(self.marks_row)
        self.add(group)

        group = Adw.PreferencesGroup(title=tr('Structure display'))
        from p4vasp.resource_data import SPHERE_SIZE_RANGE
        low, high = SPHERE_SIZE_RANGE
        self.sphere_row = Adw.SpinRow.new_with_range(low, high, .1)
        self.sphere_row.set_digits(1)
        self.sphere_row.set_title(tr('Default sphere size (×)'))
        self.sphere_row.set_subtitle(tr('Used for newly opened structures; the sphere slider on the Display page still changes only the current tab'))
        self.sphere_row.connect('notify::value', lambda *_: self.sphere_changed())
        group.add(self.sphere_row)
        # Cell line width (1.14.0, shared with 1.x): thicker lines keep repeated cells apart.
        from p4vasp.general_settings import CELL_LINE_WIDTH_RANGE
        self.cell_width_row = Adw.SpinRow.new_with_range(*CELL_LINE_WIDTH_RANGE, .5)
        self.cell_width_row.set_digits(1)
        self.cell_width_row.set_title(tr('Cell line width (px)'))
        self.cell_width_row.set_subtitle(tr('Thickness of the unit-cell lines in structure views. Open views redraw when you save.'))
        self.cell_width_row.connect('notify::value', lambda *_: self.cell_width_changed())
        group.add(self.cell_width_row)
        self.add(group)

        from p4vasp import vasp_run
        group = Adw.PreferencesGroup(title=tr('Local VASP'))
        self.run_paths = {}
        for key, title in [('vasp_executable', 'VASP'), ('mpi_executable', 'mpiexec')]:
            row = Adw.ActionRow(title=title, subtitle_selectable=True)
            choose = Gtk.Button(label=tr('Browse…'), valign=Gtk.Align.CENTER)
            choose.connect('clicked', lambda _, k=key: self.choose_program(k))
            row.add_suffix(choose)
            auto = Gtk.Button(label=tr('Auto'), valign=Gtk.Align.CENTER)
            auto.connect('clicked', lambda _, k=key: self.set_program(k, ''))
            row.add_suffix(auto)
            group.add(row)
            self.run_paths[key] = row
        self.run_cores = Adw.SpinRow.new_with_range(1, vasp_run.MAX_CORES, 1)
        self.run_cores.set_title(tr('Cores'))
        self.run_cores.connect('notify::value', self.save_cores)
        group.add(self.run_cores)
        _, url = vasp_run.mpi_help(sys.platform)
        group.add(Gtk.LinkButton.new_with_label(url, 'MPI'))
        self.add(group)

        group = Adw.PreferencesGroup(title='POTCAR', description=tr('Pseudopotential library used by default when writing POTCAR; Auto = search under database/.'))
        self.library_row = Adw.ActionRow(title=tr('Library folder'), subtitle_selectable=True)
        browse = Gtk.Button(label=tr('Browse…'), valign=Gtk.Align.CENTER)
        browse.connect('clicked', lambda *_: self.browse())
        self.auto_button = Gtk.Button(label=tr('Auto'), valign=Gtk.Align.CENTER, tooltip_text=tr('Clear: find the library under database/ automatically'))
        self.auto_button.connect('clicked', lambda *_: self.set_library(''))
        self.library_row.add_suffix(browse)
        self.library_row.add_suffix(self.auto_button)
        group.add(self.library_row)
        self.add(group)

        group = Adw.PreferencesGroup(title='Materials Project',
                                     description=tr('Used by Model › Bulk › Materials Project import. Stored in one file only you can read; never in Git, backups or generated folders.'))
        self.key_row = Adw.PasswordEntryRow(title='API key', show_apply_button=True)
        self.key_row.connect('apply', lambda *_: self.save_key())
        self.key_row.connect('changed', lambda *_: self.describe_key())
        group.add(self.key_row)
        self.key_info = Gtk.Label(xalign=0, wrap=True, selectable=True, margin_top=6)
        self.key_info.add_css_class('caption')
        self.key_info.add_css_class('dim-label')
        group.add(self.key_info)
        self.add(group)

        group = Adw.PreferencesGroup(description=tr('Personal settings are kept in ~/.p4vasp/resources (the key in ~/.p4vasp/mp_api_key) and survive Q-Robot updates. A backup of each file before saving is in ~/.p4vasp/backups.'))
        self.add(group)
        self.load()

    # ---- values ------------------------------------------------------------------------
    def save_cores(self, row, *_):
        if not self._loading:
            self.save(vasp_cores=int(row.get_value()))

    def choose_program(self, key):
        dialog = Gtk.FileDialog(title=self.run_paths[key].get_title(), modal=True)

        def chosen(dialog, result):
            try:
                file = dialog.open_finish(result)
            except GLib.Error:
                return
            if file and file.get_path():
                self.set_program(key, file.get_path())
        dialog.open(self.owner.parent_window(), None, chosen)

    def set_program(self, key, path):
        from p4vasp.vasp_run import executable
        if path:
            try:
                executable(path, key)
            except ValueError as error:
                self.owner.toast(str(error))
                return
        if self.save(**{key: path}):
            self.run_paths[key].set_subtitle(GLib.markup_escape_text(path or tr('Auto')))

    def load(self):
        from p4vasp.vasp_run import DEFAULT_CORES
        from p4vasp import general_settings, mp_key
        self._loading = True
        try:
            values = general_settings.load(self.store, refresh=True)
            names = [name for name, _ in APPEARANCES]
            appearance = values.get('appearance', general_settings.DEFAULT_APPEARANCE)
            self.theme_row.set_selected(names.index(appearance) if appearance in names else 0)
            accent = values.get('accent', general_settings.DEFAULT_ACCENT)
            self.accent_buttons.get(accent, self.accent_buttons['blue']).set_active(True)
            from p4vasp.i18n import LANGUAGES
            codes = [code for code, _ in LANGUAGES]
            language = values.get('language', 'en')
            self.language_row.set_selected(codes.index(language) if language in codes else 0)
            for key, row in self.run_paths.items():
                row.set_subtitle(GLib.markup_escape_text(values.get(key) or tr('Auto')))
            self.run_cores.set_value(values.get('vasp_cores', DEFAULT_CORES))
            self.sphere_row.set_value(float(values.get('sphere_size', general_settings.DEFAULT_SPHERE_SIZE)))
            self.marks_row.set_active(bool(values.get('suggestion_marks', True)))
            self.cell_width_row.set_value(general_settings.cell_line_width(values))
            self.potcar_text, self.potcar_original = self.store.read('potcar')
            self.library = json.loads(self.potcar_text)['library']
            self.mp_saved = mp_key.saved_key()
            self.key_row.set_text(self.mp_saved)
        finally:
            self._loading = False
        self.describe_library()
        self.describe_key()

    def save(self, **values):
        from p4vasp import general_settings
        try:
            general_settings.save(self.store, values)
        except Exception as error:
            self.owner.toast(tr('Not saved: %s') % chinese_error(error))
            self.load()
            return False
        return True

    def language_changed(self):
        if self._loading:
            return
        from p4vasp.i18n import LANGUAGES
        if self.save(language=LANGUAGES[self.language_row.get_selected()][0]):
            self.owner.toast(tr('Restart Q-Robot to apply the language.'))

    def marks_changed(self):
        if self._loading:
            return
        if self.save(suggestion_marks=self.marks_row.get_active()):
            self.owner.apply_theme()   # redraws; windows and pages opened later follow the setting

    def cell_width_changed(self):
        if self._loading:
            return
        from p4vasp import general_settings
        width = round(self.cell_width_row.get_value(), 1)
        if width != general_settings.cell_line_width(general_settings.load(self.store, refresh=True)) \
                and self.save(cell_line_width=width):
            self.owner.apply_theme()   # open structure views redraw with the new width

    def theme_changed(self):
        if self._loading:
            return
        value = APPEARANCES[self.theme_row.get_selected()][0]
        if self.save(appearance=value):
            self.owner.apply_theme()

    def accent_toggled(self, button, name):
        if self._loading or not button.get_active():
            return
        if self.save(accent=name):
            self.owner.apply_theme()

    def accent(self):
        return next((name for name, button in self.accent_buttons.items() if button.get_active()), 'blue')

    def draw_swatch(self, area, cr, width, height, name):
        from p4vasp.general_settings import dark_mode_active
        cr.arc(width/2, height/2, min(width, height)/2-1, 0, 2*math.pi)
        cr.set_source_rgb(*accent_rgb(name, dark_mode_active()))
        cr.fill()

    def sphere_changed(self):
        if self._loading:
            return
        if self._sphere_timer:
            GLib.source_remove(self._sphere_timer)
        self._sphere_timer = GLib.timeout_add(SAVE_DELAY, self.flush_sphere)

    def flush_sphere(self):
        """Write a pending sphere size (also when the window closes before the delay)."""
        if self._sphere_timer:
            GLib.source_remove(self._sphere_timer)
        self._sphere_timer = 0
        from p4vasp import general_settings
        size = round(self.sphere_row.get_value(), 1)
        try:
            current = float(general_settings.load(self.store, refresh=True)['sphere_size'])
        except Exception:
            current = None
        if size != current and self.save(sphere_size=size):
            self.owner.toast(tr('Default sphere size %.1f×: used for newly opened structures.') % size)
        return GLib.SOURCE_REMOVE

    # ---- POTCAR library ----------------------------------------------------------------
    def library_config(self, value):
        config = json.loads(self.potcar_text)
        config['library'] = str(Path(value).expanduser().resolve()) if value else ''
        return config

    def describe_library(self, value=None):
        from p4vasp.potcar import choose_library, potentials
        from p4vasp.gtk4.input_panel import label_of
        value = self.library if value is None else value
        mode = tr('Auto') if not value else tr('Chosen')
        try:
            folder = choose_library(self.library_config(value))
            self.library_row.set_subtitle(tr('%s: %s — %s, %d potentials') % (mode, folder, label_of(folder), len(potentials(folder))))
            return folder
        except Exception as error:
            self.library_row.set_subtitle(tr('%s: unavailable (%s)') % (mode, chinese_library_error(error)))
            return None

    def browse(self):
        from p4vasp.potcar import library_root
        dialog = Gtk.FileDialog(title=tr('Choose the POTCAR library folder'), modal=True)
        start = Path(self.library).expanduser() if self.library else library_root()
        if start.is_dir():
            dialog.set_initial_folder(Gio.File.new_for_path(str(start)))

        def chosen(dialog, result):
            try:
                folder = dialog.select_folder_finish(result)
            except GLib.Error:
                return
            if folder is not None and folder.get_path():
                self.set_library(folder.get_path())
        dialog.select_folder(self.owner.parent_window(), None, chosen)
        return dialog

    def set_library(self, value):
        """Save the library folder ('' = automatic) if it holds element/POTCAR folders."""
        if value and self.describe_library(value) is None:
            self.owner.toast(tr('Not saved: choose a library with element/POTCAR subfolders, or click Auto.'))
            self.describe_library()
            return False
        config = self.library_config(value)
        if config['library'] == self.library:
            self.describe_library()
            return True
        try:
            self.store.save('potcar', json.dumps(config, ensure_ascii=False, indent=2)+'\n', self.potcar_original)
        except Exception as error:
            self.owner.toast(tr('Not saved: %s') % error)
            self.load()
            return False
        self.load()
        self.owner.toast(tr('POTCAR library saved.'))
        self.owner.potcar_changed()
        return True

    # ---- Materials Project key ---------------------------------------------------------
    def describe_key(self):
        from p4vasp import mp_key
        text = self.key_row.get_text().strip()
        if text:
            try:
                mp_key.validate(text)
            except ValueError:
                self.key_info.set_text(tr('The key may contain only letters, digits, _ and -, 8–128 characters long.'))
                return
            state = tr('saved') if text == self.mp_saved else tr('not saved yet: press Enter or ✓ on the right to save')
            self.key_info.set_text(tr('Key %s (%s), stored in %s.') % (mp_key.masked(text), state, mp_key.key_path()))
            return
        key, source = mp_key.load()
        if source.startswith(('MP_', 'PMG_')):
            self.key_info.set_text(tr('No saved key; using the %s environment variable (%s).') % (source, mp_key.masked(key)))
        elif self.mp_saved:
            self.key_info.set_text(tr('Press Enter or ✓ to delete the saved key.'))
        else:
            self.key_info.set_text(tr('No key: copy it from the Dashboard / API page after signing in at materialsproject.org, paste it here and press Enter.'))

    def save_key(self):
        from p4vasp import mp_key
        key = self.key_row.get_text().strip()
        if key == self.mp_saved:
            self.describe_key()
            return True
        try:
            if key:
                mp_key.validate(key)
            mp_key.save(key)
        except Exception as error:
            self.owner.toast(tr('Not saved: %s') % error)
            self.describe_key()
            return False
        self.mp_saved = mp_key.saved_key()
        self.owner.toast(tr('Materials Project key saved.') if key else tr('Saved Materials Project key deleted.'))
        self.describe_key()
        return True


def chinese_library_error(error):
    text = str(error)
    if text.startswith('Several libraries found'):
        return tr('Several libraries found; click Browse… to choose one')
    for english, chinese in (('No POTCAR library. Copy element/POTCAR folders into ', tr('No POTCAR library: copy element/POTCAR folders into ')),
                             ('No element/POTCAR files in ', tr('No element/POTCAR files here: ')),
                             ('Library not found: ', tr('Library not found: '))):
        if text.startswith(english):
            return chinese+text[len(english):]
    return text


def tile_color(record):
    """Display fallback only (as 1.x): an unset color shows a neutral tile."""
    values = [record[field] for field in ('red', 'green', 'blue')]
    return tuple(values) if all(value is not None for value in values) else (.9, .9, .9)


class ElementsPage(Adw.PreferencesPage):
    def __init__(self, owner):
        super().__init__(title=tr('Elements'), icon_name='view-grid-symbolic')
        self.owner, self.store = owner, owner.store
        self.editor = None
        self.buttons = {}
        self.colors = {}
        self.provider = Gtk.CssProvider()
        group = Adw.PreferencesGroup(title=tr('Elements'),
                                     description=tr('Click an element to change its mass, display radius, color, default MAGMOM / U / J and default POTCAR.'))
        self.status = Gtk.Label(xalign=0, wrap=True, margin_bottom=6)
        self.status.add_css_class('dim-label')
        group.add(self.status)
        from p4vasp.element_data import NUMBERS, PERIODS
        self.grid = Gtk.Grid(column_spacing=2, row_spacing=2, column_homogeneous=True, row_homogeneous=True,
                             halign=Gtk.Align.CENTER)
        for row, period in enumerate(PERIODS):
            for symbol, column in period:
                label = Gtk.Label(use_markup=True, justify=Gtk.Justification.CENTER,
                                  label='<span size="small">%d</span>\n<b>%s</b>' % (NUMBERS[symbol], symbol))
                button = Gtk.Button(child=label, width_request=40, height_request=42)
                button.add_css_class('p4v-element-%s' % symbol)
                button.connect('clicked', lambda b, s=symbol: self.open_element(s))
                self.grid.attach(button, column, row + (1 if row >= 7 else 0), 1, 1)
                self.buttons[symbol] = button
        self.grid.attach(Gtk.Label(label=''), 0, 7, 1, 1)  # gap before lanthanides / actinides
        # Keep the wide periodic table accessible in narrower settings dialogs.
        group.add(Gtk.ScrolledWindow(child=self.grid, hscrollbar_policy=Gtk.PolicyType.AUTOMATIC,
                                     vscrollbar_policy=Gtk.PolicyType.NEVER))
        self.add(group)
        display = Gdk.Display.get_default()
        if display is not None:
            Gtk.StyleContext.add_provider_for_display(display, self.provider, Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION)
        self.connect('unrealize', lambda *_: self.remove_provider())
        self.load()

    def remove_provider(self):
        display = Gdk.Display.get_default()
        if display is not None:
            Gtk.StyleContext.remove_provider_for_display(display, self.provider)

    def load(self):
        from p4vasp.element_data import ElementData
        try:
            data = ElementData(self.store)
        except Exception as error:
            for button in self.buttons.values():
                button.set_sensitive(False)
            self.status.set_text(tr('Cannot read element data: %s') % error)
            return False
        css = []
        for record in data.catalog['elements']:
            symbol = record['symbol']
            color = tile_color(record)
            self.colors[symbol] = color
            brightness = sum(v*w for v, w in zip(color, (.2126, .7152, .0722)))
            css.append('.p4v-element-%s { background: %s; color: %s; border: 1px solid rgba(0,0,0,0.3); }'
                       % (symbol, hex_color(color), '#111111' if brightness > .45 else '#ffffff'))
            missing = any(record[field] is None for field in ('red', 'green', 'blue'))
            button = self.buttons[symbol]
            button.set_sensitive(True)
            button.set_tooltip_text(tr('%s (No. %d)\n%s\nClick to edit') % (symbol, record['number'],
                                    tr('No color set; shown in grey') if missing else 'RGB %s' % ', '.join(str(round(v*255)) for v in color)))
        self.provider.load_from_string('\n'.join(css)) if hasattr(self.provider, 'load_from_string') \
            else self.provider.load_from_data('\n'.join(css), -1)
        self.data = data
        self.status.set_text(tr('118 elements; the cell color is the atom color in structures. After saving, new structures and open tabs use the new colors and radii.'))
        return True

    def open_element(self, symbol):
        if self.editor is not None:
            self.editor.present(self.owner.parent_window())
            return self.editor
        try:
            self.editor = ElementEditor(self, symbol)
        except Exception as error:
            self.owner.toast(tr('Cannot open %s: %s') % (symbol, error))
            return None
        self.editor.connect('closed', self.editor_closed)
        self.editor.present(self.owner.parent_window())
        return self.editor

    def editor_closed(self, editor):
        if self.editor is editor:  # a late signal must not forget a newer editor
            self.editor = None

    def saved(self, symbol, changed):
        self.load()
        if changed:
            self.owner.elements_changed()
            self.owner.toast(tr('Saved %s.') % symbol)
        else:
            self.owner.toast(tr('%s has no changes.') % symbol)


class ElementEditor(Adw.Dialog):
    """One element: mass, display radius, color, MAGMOM / U / J defaults and default POTCAR (as 1.x)."""
    FIELDS = ((2, tr('Mass (u)'), ''), (3, tr('Display radius (Å)'), tr('Changes only the drawn sphere size, not bond detection')),
              (7, tr('Default MAGMOM (μB)'), tr('Used by the INCAR generator')), (8, tr('Default U (eV)'), tr('Used by the INCAR generator')), (9, tr('Default J (eV)'), tr('Used by the INCAR generator')))

    def __init__(self, page, symbol):
        from p4vasp.element_data import ElementData, NUMBERS
        super().__init__(title=tr('%s (No. %d)') % (symbol, NUMBERS[symbol]), content_width=520, content_height=640)
        self.page, self.symbol = page, symbol
        self.store = page.store
        self.data = ElementData(self.store)
        self.index = NUMBERS[symbol]-1
        self.original = self.data.rows[self.index]
        self._syncing = False

        header = Adw.HeaderBar(show_start_title_buttons=False, show_end_title_buttons=False)
        cancel = Gtk.Button(label=tr('Cancel'))
        cancel.connect('clicked', lambda *_: self.close())
        self.save_button = Gtk.Button(label=tr('Save'))
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.save())
        header.pack_start(cancel)
        header.pack_end(self.save_button)

        prefs = Adw.PreferencesPage()
        group = Adw.PreferencesGroup(title=tr('Data'), description=tr('Empty = not set.'))
        self.fields = {}
        for column, title, tip in self.FIELDS[:2]:
            group.add(self.entry_row(column, title, tip))
        self.color_row = Adw.ActionRow(title=tr('Color'), subtitle=tr('R G B (0–255)'))
        self.color_button = Gtk.ColorDialogButton(dialog=Gtk.ColorDialog(with_alpha=False, title=tr('Color of %s') % symbol),
                                                  valign=Gtk.Align.CENTER)
        for column in (4, 5, 6):
            entry = Gtk.Entry(text=self.original[column], width_chars=3, max_width_chars=3, valign=Gtk.Align.CENTER,
                              placeholder_text='—')
            entry.connect('changed', lambda *_: self.rgb_changed())
            entry.connect('activate', lambda *_: self.save())
            self.fields[column] = entry
            self.color_row.add_suffix(entry)
        self.color_row.add_suffix(self.color_button)
        group.add(self.color_row)
        for column, title, tip in self.FIELDS[2:]:
            group.add(self.entry_row(column, title, tip))
        prefs.add(group)
        rgba = Gdk.RGBA()
        rgba.red, rgba.green, rgba.blue = tile_color(self.data.catalog['elements'][self.index])
        rgba.alpha = 1.
        self.color_button.set_rgba(rgba)
        self.color_button.connect('notify::rgba', lambda *_: self.color_changed())

        self.potential = PotcarChoice(self.store, symbol)
        prefs.add(self.potential)
        self.error = Gtk.Label(xalign=0, wrap=True, selectable=True, margin_start=12, margin_end=12, margin_bottom=8)
        self.error.add_css_class('error')
        view = Adw.ToolbarView(content=prefs)
        view.add_top_bar(header)
        view.add_bottom_bar(self.error)
        self.set_child(view)

    def entry_row(self, column, title, tip):
        row = Adw.EntryRow(title=title, text=self.original[column], tooltip_text=tip or None)
        row.connect('changed', lambda *_: self.error.set_text(''))
        row.connect('entry-activated', lambda *_: self.save())
        self.fields[column] = row
        return row

    def rgb_changed(self):
        self.error.set_text('')
        if self._syncing:
            return
        from p4vasp.element_data import check_value
        try:
            values = [check_value(column, self.fields[column].get_text()) for column in (4, 5, 6)]
        except (ValueError, OverflowError):
            return  # reported on 保存, not at each keystroke
        if not all(values):
            return
        rgba = Gdk.RGBA()
        rgba.red, rgba.green, rgba.blue = [int(v)/255 for v in values]
        rgba.alpha = 1.
        self._syncing = True
        try:
            self.color_button.set_rgba(rgba)
        finally:
            self._syncing = False

    def color_changed(self):
        if self._syncing:
            return
        rgba = self.color_button.get_rgba()
        self._syncing = True
        try:
            for column, value in zip((4, 5, 6), (rgba.red, rgba.green, rgba.blue)):
                self.fields[column].set_text(str(round(value*255)))
        finally:
            self._syncing = False

    def save(self):
        """Validate everything, write the element table, then the POTCAR default (rolled back together)."""
        from p4vasp.element_data import COLUMNS, check_value
        rows = [row[:] for row in self.data.rows]
        try:
            for column, field in self.fields.items():
                try:
                    rows[self.index][column] = check_value(column, field.get_text())
                except (ValueError, OverflowError) as error:
                    raise ValueError(punct('%s: %s') % (COLUMNS[column], chinese_value_error(error))) from None
            self.potential.validate()
            previous = [row[:] for row in self.data.rows]
            backups = self.data.save(rows)
            try:
                result = self.potential.save()
            except Exception as error:
                try:
                    self.data.save(previous)
                except Exception as rollback:
                    raise RuntimeError(tr('Not fully saved; restore from the backup: %s; %s') % (backups, rollback)) from error
                raise
            changed = bool(backups) or result is not None
        except Exception as error:
            self.error.set_text(tr('Not saved: %s') % error)
            return False
        self.page.editor = None  # 'closed' can come later (animation)
        self.close()
        self.page.saved(self.symbol, changed)
        return True


def chinese_value_error(error):
    text = str(error)
    table = {'Use a finite number.': tr('Enter a finite number.'),
             'Mass, radius and RGB must be nonnegative.': tr('Mass, radius and RGB cannot be negative.'),
             'Atomic mass must be positive.': tr('Mass must be greater than 0.'),
             'RGB values must be integers between 0 and 255.': tr('RGB must be integers from 0 to 255.')}
    if text in table:
        return table[text]
    if text.startswith('could not convert string to float'):
        return tr('Enter a number.')
    return text


class PotcarChoice(Adw.PreferencesGroup):
    """默认 POTCAR of one element in the library chosen on 常规 (1.x ElementPotential)."""

    def __init__(self, store, symbol):
        super().__init__(title=tr('Default POTCAR'))
        from p4vasp.potcar import settings
        self.store, self.symbol = store, symbol
        self.config = settings(store)
        self.expected = store.read('potcar')[1]
        self.buttons = {}
        self.selected = None
        self._selecting = False
        self.folder = None
        self.flow = Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, min_children_per_line=2,
                                max_children_per_line=5, column_spacing=4, row_spacing=4)
        self.add(self.flow)
        self.metadata = Gtk.Label(xalign=0, wrap=True, selectable=True, margin_top=6)
        self.metadata.add_css_class('caption')
        self.add(self.metadata)
        self.refresh()

    def refresh(self):
        from p4vasp.potcar import check_name, choose_library, potentials, preferred
        from p4vasp.gtk4.input_panel import label_of
        self.flow.remove_all()
        self.buttons, self.selected = {}, None
        self.metadata.set_text('')
        try:
            self.folder = choose_library(self.config)
            choices = [name for name in potentials(self.folder) if check_name(name) == self.symbol]
        except (OSError, ValueError) as error:
            self.folder = None
            self.set_description(tr('No usable POTCAR library (choose one on the General page): %s') % error)
            return
        recommendation = self.config['recommendation']['standard'].get(self.symbol, tr('Not listed'))
        self.set_description(tr('Library: %s — %s\nVASP recommended for standard DFT: %s') % (self.folder, label_of(self.folder), recommendation))
        default = preferred(self.config, self.folder, self.symbol)
        for name in choices:
            button = Gtk.ToggleButton(label=name, tooltip_text=tr('%s chosen as default; click Save to apply') % name)
            button.connect('toggled', self.toggled, name)
            self.buttons[name] = button
            self.flow.append(button)
        if default in self.buttons:
            self.buttons[default].set_active(True)
        if not choices:
            self.metadata.set_text(tr('This library has no potential for this element.'))
        elif default not in choices:
            self.metadata.set_text(tr('The default potential is not in this library; choose one.'))

    def toggled(self, button, name):
        if self._selecting:
            return
        self._selecting = True
        try:
            if button.get_active():
                self.selected = name
                for other_name, other in self.buttons.items():
                    other.set_active(other_name == name)
            elif self.selected == name:
                button.set_active(True)  # keep exactly one choice
        finally:
            self._selecting = False
        self.describe()

    def describe(self):
        from p4vasp.potcar import potentials, read_potential
        if not self.selected:
            return
        try:
            record = read_potential(potentials(self.folder)[self.selected], self.selected)
            self.metadata.set_text('ZVAL %g    ENMAX %g eV\n%s' % (record['zval'], record['enmax'], record['title']))
        except (OSError, ValueError) as error:
            self.metadata.set_text(str(error))

    def validate(self):
        from p4vasp.potcar import potentials, read_potential
        if not self.selected:
            return None
        if self.store.read('potcar')[1] != self.expected:
            raise ValueError(tr('The POTCAR settings were changed elsewhere; close this window and open it again.'))
        read_potential(potentials(self.folder)[self.selected], self.selected)
        return self.selected

    def save(self):
        from p4vasp.potcar import save_preferences, settings
        name = self.validate()
        if not name:
            return None
        current = settings(self.store)
        if current['preferences'].get(str(self.folder), {}).get(self.symbol) == name:
            return None
        # remember=False: keep the library chosen on 常规 (automatic stays automatic)
        result = save_preferences(self.store, self.folder, {self.symbol: name}, remember=False, expected=self.expected)
        self.expected = self.store.read('potcar')[1]
        return result


class AiPage(Adw.PreferencesPage):
    """AI assistant: on/off, cloud or local, Claude effort, OpenAI-compatible service, Ollama address and model.

    Saved in ~/.p4vasp/ai_settings.json (p4vasp.ai.settings), which holds no key.
    """
    EFFORT_NAMES = (('low', tr('Low (fast, fewer tokens)')), ('medium', tr('Medium (default)')), ('high', tr('High')),
                    ('xhigh', tr('Extra high')), ('max', tr('Maximum (slowest)')))

    def __init__(self, owner):
        super().__init__(title=tr('AI assistant'), icon_name='chat-message-new-symbolic')
        from p4vasp.ai.providers import MODELS
        from p4vasp.gtk4.ai_panel import PROVIDER_NAMES
        self.owner = owner
        self._loading = False
        self.models = list(MODELS)
        group = Adw.PreferencesGroup(description=tr('The assistant reads INCAR, KPOINTS, POSCAR, CONTCAR, OUTCAR, OSZICAR and vasprun.xml in the calculation folder (never POTCAR) and changes INCAR only after you confirm each change.'))
        self.enabled_row = Adw.SwitchRow(title=tr('Use the AI assistant'), subtitle=tr('Off by default'))
        self.enabled_row.connect('notify::active', lambda *_: self.save())
        group.add(self.enabled_row)
        self.provider_row = Adw.ComboRow(title=tr('Model'), model=Gtk.StringList.new([n for _, n in PROVIDER_NAMES]))
        self.provider_row.connect('notify::selected', lambda *_: self.save())
        group.add(self.provider_row)
        self.add(group)

        group = Adw.PreferencesGroup(title=tr('Cloud: Claude'), description=tr('Always the cheapest Claude model, with prompt caching: the tools and earlier turns of a conversation are billed at about a tenth on later questions.'))
        self.model_row = Adw.ComboRow(title=tr('Claude model'))
        self.model_row.connect('notify::selected', lambda *_: self.save())
        group.add(self.model_row)
        self.effort_row = Adw.ComboRow(title=tr('Effort'), subtitle=tr('How thoroughly the model works; higher is slower and uses more tokens'),
                                       model=Gtk.StringList.new([n for _, n in self.EFFORT_NAMES]))
        self.effort_row.connect('notify::selected', lambda *_: self.save())
        group.add(self.effort_row)
        self.key_info = Gtk.Label(xalign=0, wrap=True, selectable=True, margin_top=6)
        self.key_info.add_css_class('caption')
        self.key_info.add_css_class('dim-label')
        group.add(self.key_info)
        self.add(group)

        from p4vasp.ai.providers import OPENAI_PRESETS
        self.services = [(key, name) for key, name, _url, _model in OPENAI_PRESETS] + [('custom', tr('Other (type the address)'))]
        group = Adw.PreferencesGroup(title=tr('DeepSeek, Qwen and other OpenAI-compatible services'))
        self.service_row = Adw.ComboRow(title=tr('Service'), model=Gtk.StringList.new([n for _, n in self.services]))
        self.service_row.connect('notify::selected', lambda *_: self.choose_service())
        group.add(self.service_row)
        self.openai_url_row = Adw.EntryRow(title=tr('Server address'), show_apply_button=True)
        self.openai_url_row.connect('apply', lambda *_: self.save())
        group.add(self.openai_url_row)
        self.openai_model_row = Adw.EntryRow(title=tr('Model name'), show_apply_button=True)
        self.openai_model_row.connect('apply', lambda *_: self.save())
        group.add(self.openai_model_row)
        self.openai_key_row = Adw.PasswordEntryRow(title=tr('Paste a new key here, then Apply'), show_apply_button=True)
        self.openai_key_row.set_tooltip_text(tr('Saved in ~/.p4vasp/api_keys.json, readable only by you; never shown again'))
        self.openai_key_row.connect('apply', lambda *_: self.save_key())
        group.add(self.openai_key_row)
        self.openai_info = Gtk.Label(xalign=0, wrap=True, selectable=True, margin_top=6)
        self.openai_info.add_css_class('caption')
        self.openai_info.add_css_class('dim-label')
        group.add(self.openai_info)
        self.add(group)

        group = Adw.PreferencesGroup(title=tr('Local: Ollama'), description=tr('A model running in Ollama (ollama.com) that supports tool calling; no key, and nothing leaves the computer when the address is this machine.'))
        self.url_row = Adw.EntryRow(title=tr('Server address'), show_apply_button=True)
        self.url_row.connect('apply', lambda *_: self.save())
        group.add(self.url_row)
        self.ollama_row = Adw.EntryRow(title=tr('Local model name'), show_apply_button=True)
        self.ollama_row.connect('apply', lambda *_: self.save())
        group.add(self.ollama_row)
        self.add(group)
        self.load()

    def load(self):
        from p4vasp.gtk4.ai_panel import PROVIDER_NAMES, load_settings
        settings = load_settings()
        self._loading = True
        self.enabled_row.set_active(settings.enabled)
        self.provider_row.set_selected([k for k, _ in PROVIDER_NAMES].index(settings.provider))
        ids = [m for m, _ in self.models]
        if settings.anthropic_model not in ids:
            self.models.append((settings.anthropic_model, settings.anthropic_model))  # a model saved by hand
        self.model_row.set_model(Gtk.StringList.new(['%s (%s)' % (name, model) for model, name in self.models]))
        self.model_row.set_selected([m for m, _ in self.models].index(settings.anthropic_model))
        self.effort_row.set_selected([k for k, _ in self.EFFORT_NAMES].index(settings.effort))
        self.url_row.set_text(settings.ollama_url)
        self.ollama_row.set_text(settings.ollama_model)
        from p4vasp.ai.providers import preset_of
        self.service_row.set_selected([k for k, _ in self.services].index(preset_of(settings.openai_url)))
        self.openai_url_row.set_text(settings.openai_url)
        self.openai_model_row.set_text(settings.openai_model)
        self._loading = False
        self.describe_key()

    def choose_service(self):
        """A preset fills the address and model name (both can still be edited)."""
        from p4vasp.ai.providers import OPENAI_PRESETS
        if self._loading:
            return False
        key = self.services[self.service_row.get_selected()][0]
        for preset, _name, url, model in OPENAI_PRESETS:
            if preset == key:
                self._loading = True
                self.openai_url_row.set_text(url)
                self.openai_model_row.set_text(model)
                self._loading = False
                return self.save()
        return False

    def save_key(self):
        """The key goes to the owner-only ~/.p4vasp/api_keys.json and is never shown again."""
        from p4vasp.ai.settings import save_key
        if not self.save():
            return False
        key = self.openai_key_row.get_text().strip()
        if key:
            from p4vasp.gtk4.ai_panel import load_settings
            try:
                save_key(load_settings().openai_url, key)
            except (OSError, ValueError) as error:
                self.owner.toast(tr('Not saved: %s') % tr(str(error)))
                return False
            self.openai_key_row.set_text('')
            self.describe_key()
            self.owner.toast(self.openai_key_row.get_title())   # e.g. "✓ Key saved (…abcd) — …" (2026-12-16)
            return True
        self.describe_key()
        return True

    def describe_key(self):
        from p4vasp.ai.settings import key_path, saved_api_key
        from p4vasp.gtk4.ai_panel import anthropic_missing, missing_note
        lines = []
        if anthropic_missing():
            lines.append(missing_note())
        if os.environ.get('ANTHROPIC_API_KEY'):
            lines.append(tr('Key: from the ANTHROPIC_API_KEY environment variable.'))
        elif saved_api_key():
            lines.append(tr('Key: from %s.') % key_path())
        else:
            lines.append(tr('Sign in once with `ant auth login` in a terminal (recommended), or set ANTHROPIC_API_KEY, or put the key in %s (readable only by you). Q-Robot never shows the key.') % key_path())
        self.key_info.set_text('\n'.join(lines))
        from p4vasp.ai.settings import key_env, keys_path, openai_key
        from p4vasp.gtk4.ai_panel import load_settings
        url = load_settings().openai_url
        key, source = openai_key(url)
        from p4vasp.ai.settings import key_entry_hint
        self.openai_key_row.set_title(key_entry_hint(url))   # says the key is stored (user request 2026-12-16)
        self.openai_info.set_text(tr('Key: from %s.') % source if key else
                                  tr('No key yet: get one from the service\'s website, paste it above and press Apply (kept in %s, readable only by you), or set %s.')
                                  % (keys_path(), key_env(url)))

    def save(self):
        if self._loading:
            return False
        from p4vasp.gtk4.ai_panel import PROVIDER_NAMES, load_settings, save_settings
        settings = load_settings()
        settings.enabled = self.enabled_row.get_active()
        settings.provider = PROVIDER_NAMES[self.provider_row.get_selected()][0]
        settings.anthropic_model = self.models[self.model_row.get_selected()][0]
        settings.effort = self.EFFORT_NAMES[self.effort_row.get_selected()][0]
        settings.ollama_url = self.url_row.get_text().strip()
        settings.ollama_model = self.ollama_row.get_text().strip() or settings.ollama_model
        settings.openai_url = self.openai_url_row.get_text().strip().rstrip('/') or settings.openai_url
        settings.openai_model = self.openai_model_row.get_text().strip() or settings.openai_model
        try:
            save_settings(settings)
        except (OSError, ValueError) as error:
            self.owner.toast(tr('Not saved: %s') % tr(str(error)))
            self.load()
            return False
        panel = getattr(self.owner.window, 'ai_panel', None) if self.owner.window is not None else None
        if panel is not None:
            panel.refresh()
        return True


class SettingsDialog(Adw.PreferencesDialog):
    """主菜单 › 设置… (Ctrl+,): 常规, 元素 and AI 助手 pages."""

    def __init__(self, window, store=None):
        super().__init__(title=tr('Settings'), content_width=900, content_height=680)
        from p4vasp.resource_data import ResourceStore
        self.window = window
        self.store = store or ResourceStore()
        self.general = GeneralPage(self)
        self.elements = ElementsPage(self)
        self.ai = None if getattr(window, "community", False) else AiPage(self)
        self.add(self.general)
        self.add(self.elements)
        if self.ai is not None:
            self.add(self.ai)
        self.connect('closed', lambda *_: self.general.flush_sphere())

    def parent_window(self):
        return self.window

    def show_page(self, name):
        self.set_visible_page({'elements': self.elements, 'ai': self.ai or self.general}.get(name, self.general))

    def toast(self, text):
        self.add_toast(Adw.Toast(title=text, timeout=4))

    def apply_theme(self):
        from p4vasp.gtk4.app import apply_appearance, apply_accent
        apply_appearance()
        apply_accent()
        for button in self.general.accent_buttons.values():
            button.get_child().queue_draw()
        if self.window is not None:
            redraw(self.window)

    def elements_changed(self):
        if self.window is not None and hasattr(self.window, 'refresh_elements'):
            self.window.refresh_elements()

    def potcar_changed(self):
        page = getattr(getattr(self.window, 'input_panel', None), 'potcar_page', None)
        if page is not None:
            page.load_library()
