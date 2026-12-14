"""V2 设置窗口: 常规 (theme, accent, default sphere size, POTCAR library, MP key)
and 元素 (periodic table; per-element mass, radius, color, MAGMOM/U/J, default POTCAR).

Same files as 1.x Settings › General / Elements (p4vasp.general_settings,
p4vasp.resource_data, p4vasp.element_data, p4vasp.potcar, p4vasp.mp_key):
personal values live in ~/.p4vasp and survive Git updates.  Changes on 常规
apply at once (no Save button); the element editor saves with 保存.
"""
import json
import math
from pathlib import Path

from p4vasp.gtk4 import Adw, Gdk, Gio, GLib, Gtk

APPEARANCES = (('light', '浅色'), ('dark', '深色'), ('system', '跟随系统'))
ACCENT_NAMES = {'blue': '蓝', 'pink': '粉', 'purple': '紫', 'green': '绿', 'orange': '橙', 'teal': '青'}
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
        return '球大小要在 %s 之间。' % text.split('be ', 1)[1].rstrip('.')
    return text


class GeneralPage(Adw.PreferencesPage):
    def __init__(self, owner):
        super().__init__(title='常规', icon_name='preferences-system-symbolic')
        self.owner, self.store = owner, owner.store
        self._loading = False
        self._sphere_timer = 0

        group = Adw.PreferencesGroup(title='外观')
        self.theme_row = Adw.ComboRow(title='主题', subtitle='整个窗口和结构视图的颜色',
                                      model=Gtk.StringList.new([text for _, text in APPEARANCES]))
        self.theme_row.connect('notify::selected', lambda *_: self.theme_changed())
        group.add(self.theme_row)
        self.accent_row = Adw.ActionRow(title='强调色', subtitle='按钮、选中项和结构视图背景的色调')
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
        self.add(group)

        group = Adw.PreferencesGroup(title='结构显示')
        from p4vasp.resource_data import SPHERE_SIZE_RANGE
        low, high = SPHERE_SIZE_RANGE
        self.sphere_row = Adw.SpinRow.new_with_range(low, high, .1)
        self.sphere_row.set_digits(1)
        self.sphere_row.set_title('默认球大小（×）')
        self.sphere_row.set_subtitle('新打开的结构使用；“显示”页的球大小滑块仍只改当前标签')
        self.sphere_row.connect('notify::value', lambda *_: self.sphere_changed())
        group.add(self.sphere_row)
        self.add(group)

        group = Adw.PreferencesGroup(title='POTCAR', description='生成 POTCAR 时默认用的赝势库；“自动”= 在 database/ 下自动找。')
        self.library_row = Adw.ActionRow(title='库文件夹', subtitle_selectable=True)
        browse = Gtk.Button(label='浏览…', valign=Gtk.Align.CENTER)
        browse.connect('clicked', lambda *_: self.browse())
        self.auto_button = Gtk.Button(label='自动', valign=Gtk.Align.CENTER, tooltip_text='清空：在 database/ 下自动找库')
        self.auto_button.connect('clicked', lambda *_: self.set_library(''))
        self.library_row.add_suffix(browse)
        self.library_row.add_suffix(self.auto_button)
        group.add(self.library_row)
        self.add(group)

        group = Adw.PreferencesGroup(title='Materials Project',
                                     description='建模 › 体相 › Materials Project 导入用。只存在你自己可读的一个文件里，'
                                                 '不进 Git、备份或生成的文件夹。')
        self.key_row = Adw.PasswordEntryRow(title='API key', show_apply_button=True)
        self.key_row.connect('apply', lambda *_: self.save_key())
        self.key_row.connect('changed', lambda *_: self.describe_key())
        group.add(self.key_row)
        self.key_info = Gtk.Label(xalign=0, wrap=True, selectable=True, margin_top=6)
        self.key_info.add_css_class('caption')
        self.key_info.add_css_class('dim-label')
        group.add(self.key_info)
        self.add(group)

        group = Adw.PreferencesGroup(description='个人设置保存在 ~/.p4vasp/resources（key 在 ~/.p4vasp/mp_api_key），'
                                                 '更新 p4vasp 不会覆盖。每次保存前的文件备份在 ~/.p4vasp/backups。')
        self.add(group)
        self.load()

    # ---- values ------------------------------------------------------------------------
    def load(self):
        from p4vasp import general_settings, mp_key
        self._loading = True
        try:
            values = general_settings.load(self.store, refresh=True)
            names = [name for name, _ in APPEARANCES]
            appearance = values.get('appearance', general_settings.DEFAULT_APPEARANCE)
            self.theme_row.set_selected(names.index(appearance) if appearance in names else 0)
            accent = values.get('accent', general_settings.DEFAULT_ACCENT)
            self.accent_buttons.get(accent, self.accent_buttons['blue']).set_active(True)
            self.sphere_row.set_value(float(values.get('sphere_size', general_settings.DEFAULT_SPHERE_SIZE)))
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
            self.owner.toast('没有保存：%s' % chinese_error(error))
            self.load()
            return False
        return True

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
            self.owner.toast('默认球大小 %.1f×：新打开的结构使用。' % size)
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
        mode = '自动' if not value else '指定'
        try:
            folder = choose_library(self.library_config(value))
            self.library_row.set_subtitle('%s：%s — %s，%d 个势' % (mode, folder, label_of(folder), len(potentials(folder))))
            return folder
        except Exception as error:
            self.library_row.set_subtitle('%s：不可用（%s）' % (mode, chinese_library_error(error)))
            return None

    def browse(self):
        from p4vasp.potcar import library_root
        dialog = Gtk.FileDialog(title='选择 POTCAR 库文件夹', modal=True)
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
            self.owner.toast('没有保存：选一个含 元素/POTCAR 子文件夹的库，或点“自动”。')
            self.describe_library()
            return False
        config = self.library_config(value)
        if config['library'] == self.library:
            self.describe_library()
            return True
        try:
            self.store.save('potcar', json.dumps(config, ensure_ascii=False, indent=2)+'\n', self.potcar_original)
        except Exception as error:
            self.owner.toast('没有保存：%s' % error)
            self.load()
            return False
        self.load()
        self.owner.toast('POTCAR 库已保存。')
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
                self.key_info.set_text('key 只能含字母、数字、_ 和 -，长 8–128 个字符。')
                return
            state = '已保存' if text == self.mp_saved else '还没保存：按回车或右边的 ✓ 保存'
            self.key_info.set_text('key %s（%s），保存在 %s。' % (mp_key.masked(text), state, mp_key.key_path()))
            return
        key, source = mp_key.load()
        if source.startswith(('MP_', 'PMG_')):
            self.key_info.set_text('没有保存 key；在用环境变量 %s（%s）。' % (source, mp_key.masked(key)))
        elif self.mp_saved:
            self.key_info.set_text('按回车或 ✓ 删除已保存的 key。')
        else:
            self.key_info.set_text('没有 key：在 materialsproject.org 登录后的 Dashboard / API 页复制，粘贴到这里再按回车。')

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
            self.owner.toast('没有保存：%s' % error)
            self.describe_key()
            return False
        self.mp_saved = mp_key.saved_key()
        self.owner.toast('Materials Project key 已保存。' if key else '已删除保存的 Materials Project key。')
        self.describe_key()
        return True


def chinese_library_error(error):
    text = str(error)
    if text.startswith('Several libraries found'):
        return '找到多个库，请点“浏览…”选一个'
    for english, chinese in (('No POTCAR library. Copy element/POTCAR folders into ', '没有 POTCAR 库：把 元素/POTCAR 文件夹复制到 '),
                             ('No element/POTCAR files in ', '这里没有 元素/POTCAR 文件：'),
                             ('Library not found: ', '找不到库：')):
        if text.startswith(english):
            return chinese+text[len(english):]
    return text


def tile_color(record):
    """Display fallback only (as 1.x): an unset color shows a neutral tile."""
    values = [record[field] for field in ('red', 'green', 'blue')]
    return tuple(values) if all(value is not None for value in values) else (.9, .9, .9)


class ElementsPage(Adw.PreferencesPage):
    def __init__(self, owner):
        super().__init__(title='元素', icon_name='view-grid-symbolic')
        self.owner, self.store = owner, owner.store
        self.editor = None
        self.buttons = {}
        self.colors = {}
        self.provider = Gtk.CssProvider()
        group = Adw.PreferencesGroup(title='元素',
                                     description='点一个元素，改它的质量、显示半径、颜色、默认 MAGMOM / U / J 和默认 POTCAR。')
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
        group.add(self.grid)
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
            self.status.set_text('读不了元素数据：%s' % error)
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
            button.set_tooltip_text('%s（%d 号）\n%s\n点击修改' % (symbol, record['number'],
                                    '没有设颜色，显示为灰色' if missing else 'RGB %s' % ', '.join(str(round(v*255)) for v in color)))
        self.provider.load_from_string('\n'.join(css)) if hasattr(self.provider, 'load_from_string') \
            else self.provider.load_from_data('\n'.join(css), -1)
        self.data = data
        self.status.set_text('118 个元素，格子颜色 = 结构里原子的颜色。保存后新打开的结构和已打开的标签都会用新的颜色和半径。')
        return True

    def open_element(self, symbol):
        if self.editor is not None:
            self.editor.present(self.owner.parent_window())
            return self.editor
        try:
            self.editor = ElementEditor(self, symbol)
        except Exception as error:
            self.owner.toast('打不开 %s：%s' % (symbol, error))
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
            self.owner.toast('已保存 %s。' % symbol)
        else:
            self.owner.toast('%s 没有改动。' % symbol)


class ElementEditor(Adw.Dialog):
    """One element: mass, display radius, color, MAGMOM / U / J defaults and default POTCAR (as 1.x)."""
    FIELDS = ((2, '质量（u）', ''), (3, '显示半径（Å）', '只改显示的球大小，不改成键判断'),
              (7, '默认 MAGMOM（μB）', 'INCAR 生成器用'), (8, '默认 U（eV）', 'INCAR 生成器用'), (9, '默认 J（eV）', 'INCAR 生成器用'))

    def __init__(self, page, symbol):
        from p4vasp.element_data import ElementData, NUMBERS
        super().__init__(title='%s（%d 号）' % (symbol, NUMBERS[symbol]), content_width=520, content_height=640)
        self.page, self.symbol = page, symbol
        self.store = page.store
        self.data = ElementData(self.store)
        self.index = NUMBERS[symbol]-1
        self.original = self.data.rows[self.index]
        self._syncing = False

        header = Adw.HeaderBar(show_start_title_buttons=False, show_end_title_buttons=False)
        cancel = Gtk.Button(label='取消')
        cancel.connect('clicked', lambda *_: self.close())
        self.save_button = Gtk.Button(label='保存')
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.save())
        header.pack_start(cancel)
        header.pack_end(self.save_button)

        prefs = Adw.PreferencesPage()
        group = Adw.PreferencesGroup(title='数据', description='留空 = 未设置。')
        self.fields = {}
        for column, title, tip in self.FIELDS[:2]:
            group.add(self.entry_row(column, title, tip))
        self.color_row = Adw.ActionRow(title='颜色', subtitle='R G B（0–255）')
        self.color_button = Gtk.ColorDialogButton(dialog=Gtk.ColorDialog(with_alpha=False, title='%s 的颜色' % symbol),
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
                    raise ValueError('%s：%s' % (COLUMNS[column], chinese_value_error(error))) from None
            self.potential.validate()
            previous = [row[:] for row in self.data.rows]
            backups = self.data.save(rows)
            try:
                result = self.potential.save()
            except Exception as error:
                try:
                    self.data.save(previous)
                except Exception as rollback:
                    raise RuntimeError('没有存完整，请用备份恢复：%s；%s' % (backups, rollback)) from error
                raise
            changed = bool(backups) or result is not None
        except Exception as error:
            self.error.set_text('没有保存：%s' % error)
            return False
        self.page.editor = None  # 'closed' can come later (animation)
        self.close()
        self.page.saved(self.symbol, changed)
        return True


def chinese_value_error(error):
    text = str(error)
    table = {'Use a finite number.': '要填有限的数字。',
             'Mass, radius and RGB must be nonnegative.': '质量、半径和 RGB 不能是负数。',
             'Atomic mass must be positive.': '质量要大于 0。',
             'RGB values must be integers between 0 and 255.': 'RGB 要填 0–255 的整数。'}
    if text in table:
        return table[text]
    if text.startswith('could not convert string to float'):
        return '要填数字。'
    return text


class PotcarChoice(Adw.PreferencesGroup):
    """默认 POTCAR of one element in the library chosen on 常规 (1.x ElementPotential)."""

    def __init__(self, store, symbol):
        super().__init__(title='默认 POTCAR')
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
            self.set_description('没有可用的 POTCAR 库（在“常规”页选库）：%s' % error)
            return
        recommendation = self.config['recommendation']['standard'].get(self.symbol, '未列出')
        self.set_description('库：%s — %s\nVASP 官方标准 DFT 推荐：%s' % (self.folder, label_of(self.folder), recommendation))
        default = preferred(self.config, self.folder, self.symbol)
        for name in choices:
            button = Gtk.ToggleButton(label=name, tooltip_text='选 %s 作默认，点“保存”后生效' % name)
            button.connect('toggled', self.toggled, name)
            self.buttons[name] = button
            self.flow.append(button)
        if default in self.buttons:
            self.buttons[default].set_active(True)
        if not choices:
            self.metadata.set_text('这个库里没有该元素的势。')
        elif default not in choices:
            self.metadata.set_text('默认的势这个库里没有，请选一个。')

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
            raise ValueError('POTCAR 设置在别处改过了，请关掉这个窗口重新打开。')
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


class SettingsDialog(Adw.PreferencesDialog):
    """主菜单 › 设置… (Ctrl+,): 常规 and 元素 pages."""

    def __init__(self, window, store=None):
        super().__init__(title='设置', content_width=900, content_height=680)
        from p4vasp.resource_data import ResourceStore
        self.window = window
        self.store = store or ResourceStore()
        self.general = GeneralPage(self)
        self.elements = ElementsPage(self)
        self.add(self.general)
        self.add(self.elements)
        self.connect('closed', lambda *_: self.general.flush_sphere())

    def parent_window(self):
        return self.window

    def show_page(self, name):
        self.set_visible_page(self.elements if name == 'elements' else self.general)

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
            page.load_libraries()
