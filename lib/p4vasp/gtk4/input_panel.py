"""输入文件 (1.x INCAR generator and Generate POTCAR): pages that follow the current tab.

Decisions of 2026-12-13 (user): INCAR and POTCAR are migrated as pages (the
1.x POTCAR dialog and the one-click POTCAR button of the structure window are
one page); KPOINTS (new, batch 2) and 生成计算文件夹 (POSCAR + INCAR + KPOINTS +
POTCAR, no DESCRIPTION; batch 2) follow; the 1.x New applet is not migrated.
The species and the INCAR system name come from the frame shown in the current
tab. Logic: the 1.x GTK-free `incar_generator` and `potcar` modules, so the
files are the same as in 1.x.
"""
from pathlib import Path

from p4vasp.gtk4 import Adw, Gio, GLib, Gtk
from p4vasp.gtk4.model_panel import ModelPage, caption, short_error

PAGES = (('incar', 'INCAR'), ('kpoints', 'KPOINTS'), ('potcar', 'POTCAR'))
# Mutually exclusive presets and Q-robot's Frequency / NCORE exclusion (1.x IncarApplet).
EXCLUSIVE = ({'PBE', 'RPBE', 'R2SCAN', 'HSE06'}, {'Gas', 'Bulk', 'Slab'}, {'D3-0', 'D3-BJ', 'D4'},
             {'Opt', 'Single', 'TSopt', 'NEB', 'Dimer', 'MD', 'Frequency'}, {'Frequency', 'NCORE'})
CATEGORIES = {'Functional': '泛函', 'Correction': '修正', 'Model': '模型', 'System': '系统', 'Tasks': '任务'}
SECTIONS = (('d_start', '起始（PREC、ISTART、ICHARG、GGA）'), ('d_elec', '电子步（ENCUT、EDIFF、ALGO…）'),
            ('d_ionic', '离子步（EDIFFG、NSW、IBRION…）'), ('d_ismear', '展宽（ISMEAR、SIGMA）'))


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
        self.window.toast('已复制 %s' % what)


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
        self.box.append(caption('按预设拼 INCAR（Q-robot 预设）：标准段落 < 各类预设 < 任务 < 结构（MAGMOM、DFT+U）< 自定义参数，'
                                '后面的覆盖前面的。悬停按钮可看它设的参数。'))
        self.box.append(self.source)
        for category, tasks in self.config['categories'].items():
            self.heading(CATEGORIES.get(category, category))
            grid = Gtk.Grid(column_spacing=4, row_spacing=4, column_homogeneous=True)
            for index, (name, task) in enumerate(tasks.items()):
                button = Gtk.ToggleButton(label=name, tooltip_text='\n'.join('%s = %s' % item for item in task['params'].items()))
                button.connect('toggled', lambda b, n=name: self.preset_toggled(b, n))
                self.buttons[name] = button
                grid.attach(button, index % 4, index//4, 1, 1)
            self.box.append(grid)
        self.heading('标准段落')
        group = self.boxed()
        for key, label in SECTIONS:
            check = Gtk.Switch(tooltip_text='\n'.join('%s = %s' % item for item in self.config['standard'][key].items()))
            check.connect('notify::active', lambda *_: self.refresh())
            self.sections[key] = check
            self.row(group, label, check)
        self.heading('自定义参数')
        self.box.append(caption('每行一个 TAG = value，覆盖预设，例如 ENCUT = 520；也可写 SYSTEM。'))
        self.custom, scroller = text_view(True, 90)
        self.custom.get_buffer().connect('changed', lambda *_: self.refresh())
        self.box.append(scroller)
        self.heading('预览')
        self.preview, scroller = text_view(False, 260)
        self.box.append(scroller)
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        line = Gtk.Box(spacing=6, homogeneous=True)
        reset = Gtk.Button(label='全部清空', tooltip_text='取消所有预设和段落，清空自定义参数')
        reset.connect('clicked', lambda *_: self.reset())
        self.copy_button = Gtk.Button(label='复制')
        self.copy_button.connect('clicked', lambda *_: self.copy(text_of(self.preview), 'INCAR'))
        self.save_button = Gtk.Button(label='保存 INCAR…')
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
                self.source.set_text('没有打开结构：MAGMOM、DFT+U 需要在自定义参数里手填。')
            else:
                self.source.set_text('结构：%s（%s）' % (view.document['title'], ' '.join('%s%d' % s for s in species)))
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
        self.set_status('可以保存。自定义参数优先于任务和标准预设。')
        for button in (self.copy_button, self.save_button):
            button.set_sensitive(True)
        return text

    def save(self):
        if self.refresh() is None:
            return None
        return self.save_dialog('保存 INCAR', 'INCAR', self.save_to)

    def save_to(self, path):
        text = self.refresh()
        if text is None:
            return False
        try:
            Path(path).write_text(text, encoding='utf-8')
        except OSError as error:
            self.set_status('保存失败：%s' % short_error(error), error=True)
            return False
        self.directory = Path(path).parent
        self.set_status('已保存 %s' % path)
        self.window.toast('已保存 %s' % path)
        return True


def chinese_incar(error):
    text = str(error)
    if text.startswith('Custom parameters, line'):
        return '自定义参数第 %s 行：要写成 TAG = value。' % text.split('line ')[1].split(':')[0]
    if text.startswith('Load a geometry'):
        return '要用 MAGMOM / DFT+U，先打开带元素名的结构，或在自定义参数里写 %s。' % text.split('supply ')[1].split(' in ')[0]
    return text


class PotcarPage(InputPage):
    """POTCAR (1.x Generate POTCAR + one-click POTCAR): library, potential per species, save."""
    title = 'POTCAR'

    def __init__(self, window):
        super().__init__(window)
        self.store = resource_store()
        self.combos, self.names = [], []
        self.species = []
        self.box.append(caption('按当前标签的元素顺序拼 POTCAR。每个元素默认用你保存过的势，否则用 VASP 官方推荐；'
                                '可逐个换，“设为默认”记住选择。'))
        self.box.append(self.source)
        self.heading('赝势库')
        line = Gtk.Box(spacing=6)
        self.library_choice = Gtk.DropDown.new_from_strings([])
        self.library_choice.set_hexpand(True)
        self.library_choice.connect('notify::selected', lambda *_: self._updating or self.refresh())
        browse = Gtk.Button(label='浏览…', tooltip_text='选一个含 元素/POTCAR 子文件夹的库文件夹')
        browse.connect('clicked', lambda *_: self.browse())
        line.append(self.library_choice)
        line.append(browse)
        self.box.append(line)
        self.library_note = caption('')
        self.box.append(self.library_note)
        self.libraries = []
        self._updating = False
        self.heading('各元素的势')
        self.group = self.boxed()
        self.totals = caption('')
        self.box.append(self.totals)
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.defaults_button = Gtk.Button(label='设为默认', tooltip_text='记住这个库和各元素的选择（以后各处生成 POTCAR 都用它）')
        self.defaults_button.connect('clicked', lambda *_: self.save_defaults())
        self.beside_button = Gtk.Button(label='写到结构旁', tooltip_text='写成结构文件同一文件夹里的 POTCAR')
        self.beside_button.connect('clicked', lambda *_: self.write_beside())
        self.save_button = Gtk.Button(label='保存 POTCAR…')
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
            self.library_note.set_text('没有找到 POTCAR 库：把 元素/POTCAR 文件夹复制到 %s，或点“浏览…”选库文件夹。'
                                       % (library_root()/DEFAULT_LIBRARY))
        if self.get_mapped():
            self.refresh()

    def library(self):
        index = self.library_choice.get_selected()
        return Path(self.libraries[index]) if index < len(self.libraries) else None

    def browse(self):
        dialog = Gtk.FileDialog(title='选择 POTCAR 库文件夹', modal=True)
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
            self.source.set_text('这个结构没有元素名：%s' % short_error(error))
        else:
            self.source.set_text('结构：%s（%s）' % (view.document['title'], ' '.join(self.species)) if view
                                 else '先打开或建一个结构标签。')
        library = self.library()
        available = {}
        if library is not None:
            try:
                available = potentials(library)
                self.library_note.set_text('%s · 官方推荐表 %s' % (label_of(library),
                                                                self.config()['recommendation']['valid_since']))
            except (OSError, ValueError) as error:
                self.library_note.set_text(short_error(error))
        config = self.config()
        for symbol in self.species:
            element = check_name(symbol)
            names = [name for name in available if check_name(name) == element]
            combo = Gtk.DropDown.new_from_strings(names or ['（库里没有）'])
            default = symbol if symbol != element else (preferred(config, library, element) if library else '')
            combo.set_selected(names.index(default) if default in names else Gtk.INVALID_LIST_POSITION)
            combo.set_sensitive(bool(names))
            combo.connect('notify::selected', lambda *_: self.update())
            row = self.row(self.group, element, combo)
            self.combos.append(combo)
            self.names.append((names, row))
        self.update()

    def choices(self):
        """{species index: potential name}; raises ValueError when one is missing."""
        if not self.species:
            raise ValueError('没有元素：先打开或建一个结构标签。')
        if self.library() is None:
            raise ValueError('没有 POTCAR 库。')
        chosen = {}
        for index, (combo, (names, _)) in enumerate(zip(self.combos, self.names)):
            selected = combo.get_selected()
            if not names or selected >= len(names):
                raise ValueError('%s 没有可用的势：在库里补上，或给它选一个。' % self.species[index])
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
            self.totals.set_text('顺序 %s · 最大 ENMAX %.1f eV · 共 %g 个价电子' % (
                ' → '.join(r['name'] for r in records), max(r['enmax'] for r in records),
                sum(r['electrons'] for r in records)))
            self.set_status('可以保存。')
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
                    raise ValueError('同一元素选了不同的势，不能存成一个默认。')
                choices[record['symbol']] = record['name']
            save_preferences(self.store, self.library(), choices)
        except (OSError, ValueError) as error:
            self.set_status(chinese_potcar(error), error=True)
            return False
        self.set_status('已把这个库和 %s 设为默认。' % '、'.join('%s：%s' % item for item in choices.items()))
        return True

    def save(self):
        if not self.update():
            return None
        return self.save_dialog('保存 POTCAR', 'POTCAR', self.save_to)

    def save_to(self, path, replace=True):
        """Write POTCAR at path (the save dialog already asked before replacing)."""
        from p4vasp.potcar import write_potcar
        try:
            records = self.records()
            output = Path(path).expanduser()
            if output.resolve().is_relative_to(self.library().resolve()):
                raise ValueError('不能写进赝势库里，请选库以外的位置。')
            write_potcar(records, output, overwrite=replace)
        except (OSError, ValueError) as error:
            self.set_status('没有保存：%s' % chinese_potcar(error), error=True)
            return False
        self.directory = output.parent
        self.report.set_text('已写 %s\n%s · %s\n最大 ENMAX %.1f eV · 共 %g 个价电子' % (
            output, label_of(self.library()), ' → '.join(r['name'] for r in records),
            max(r['enmax'] for r in records), sum(r['electrons'] for r in records)))
        self.set_status('已保存 %s' % output)
        self.window.toast('已保存 %s' % output)
        return True

    def write_beside(self):
        """1.x one-click POTCAR: next to the structure file; an identical one is left alone, a different one asks."""
        folder = self.folder()
        view = self.window.current_view()
        if folder is None or view is None or not view.document['path']:
            self.set_status('新建的结构还没有文件夹：先另存为 POSCAR，或用“保存 POTCAR…”。', error=True)
            return None
        output = folder/'POTCAR'
        if Path(view.document['path']).resolve() == output.resolve():
            self.set_status('结构文件本身叫 POTCAR？请用“保存 POTCAR…”。', error=True)
            return None
        try:
            payload = b''.join(record['data'] for record in self.records())
        except (OSError, ValueError) as error:
            self.set_status(chinese_potcar(error), error=True)
            return None
        if not output.exists():
            return self.save_to(output, replace=False)
        if output.is_file() and output.read_bytes() == payload:
            self.set_status('%s 已经是这些势，没有改动。' % output)
            return True
        dialog = Adw.AlertDialog(heading='替换已有的 POTCAR？', body=str(output))
        dialog.add_response('cancel', '取消')
        dialog.add_response('replace', '替换')
        dialog.set_response_appearance('replace', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.connect('response', lambda d, response: response == 'replace' and self.save_to(output))
        dialog.present(self.window)
        self.replace_dialog = dialog
        return dialog


def label_of(library):
    from p4vasp.potcar import library_label
    return library_label(library).replace(' (version not verified)', '（版本未核验）')


def chinese_potcar(error):
    text = short_error(error)
    replacements = (('Cannot mix exchange-correlation families in one POTCAR.', '一个 POTCAR 里不能混用不同泛函的势。'),
                    ('Refusing to replace a symbolic link.', '不替换符号链接。'),
                    ('Output would overwrite a source potential.', '会覆盖库里的势文件。'),
                    ('No species supplied.', '没有元素。'))
    for english, chinese in replacements:
        text = text.replace(english, chinese)
    return text


class InputPanel(Gtk.Box):
    """输入文件 section: INCAR / KPOINTS / POTCAR buttons over the pages."""

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.stack = Gtk.Stack(transition_type=Gtk.StackTransitionType.CROSSFADE, vexpand=True)
        self.incar_page = IncarPage(window)
        self.potcar_page = PotcarPage(window)
        self.stack.add_named(self.incar_page, 'incar')
        self.stack.add_named(self.potcar_page, 'potcar')
        later = Adw.StatusPage(title='KPOINTS', description='Gamma / Monkhorst-Pack 网格（手填或按 k 点间距由晶胞算）和'
                                                          '“生成计算文件夹”在输入文件组第 2 批搬入。')
        later.add_css_class('compact')
        self.stack.add_named(later, 'kpoints')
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
        self.show('incar')

    def show(self, name):
        self.buttons[name].set_active(True)
        self.stack.set_visible_child_name(name)

    def refresh(self):
        """The current tab or its frame changed: refresh the page in view."""
        page = self.stack.get_visible_child()
        if isinstance(page, InputPage) and page.get_mapped():
            page.refresh()

    def register(self, search):
        def go(name):
            self.window.select_section('input')
            self.show(name)
        search.add('INCAR 生成', '输入文件', lambda: go('incar'), 'incar preset 预设 参数 functional 泛函')
        search.add('POTCAR 生成', '输入文件', lambda: go('potcar'), 'potcar pseudopotential paw 赝势 势')
        search.add('KPOINTS（第 2 批）', '输入文件', lambda: go('kpoints'), 'kpoints k 点 网格 monkhorst gamma')
