"""建模 (1.x Models applet): 单原子, 分子 here, 体相 and 表面 in `crystal_pages`, 吸附 in `adsorption_page`; NEB / 预优化 follow.

Decisions of 2026-12-13 (user: 按建议): a built structure opens in a new
document tab marked unsaved (●), so the 结构 group views, edits, measures,
exports and saves it; the pages have no 3D preview or Save POSCAR of their own.
生成计算文件夹 writes INCAR, KPOINTS and POSCAR into a new folder, as in 1.x.
The INCAR / POSCAR text, the XYZ library and the SMILES worker are the 1.x
GTK-free modules (single_atom_inputs, gas_phase_inputs, smiles_builder).
"""
import html
import os
import re
import shlex
import sys
from pathlib import Path

from p4vasp.gtk4 import Adw, Gio, GLib, Gtk
from p4vasp import structure_ops
from p4vasp.element_data import NUMBERS, PERIODS, SYMBOLS

PAGES = (('atom', '单原子'), ('molecule', '分子'), ('bulk', '体相'), ('surface', '表面'),
         ('adsorption', '吸附'), ('neb', 'NEB'), ('relax', '预优化'))
# Pages of later batches: (title, what 1.x offers, batch), shown until they are migrated.
LATER = {
    'relax': ('AI 预优化', '用 MACE 等机器学习力场预优化当前结构', '第 5 批'),
}
LIBRARY_STATUS = {'Ready': '可用', 'Confirm charge / multiplicity': '请确认电荷和多重度'}


def caption(text, css='dim-label'):
    label = Gtk.Label(label=text, xalign=0, wrap=True)
    label.add_css_class(css)
    label.add_css_class('caption')
    return label


def config_markup(text):
    """'[Ar] 3d^6 4s^2' with superscripts."""
    return re.sub(r'\^(\d+)', r'<sup>\1</sup>', html.escape(text))


def term_markup(text):
    """'5D_4' as ⁵D₄ (Pango markup); other text escaped."""
    term = re.fullmatch(r'(\d+)([A-Z]°?)_(.+)', text)
    if term:
        return '<sup>%s</sup>%s<sub>%s</sub>' % (term[1], term[2], html.escape(term[3]))
    return html.escape(text)


def short_error(error):
    return (str(error).strip().splitlines() or [type(error).__name__])[0]


class InstallHint(Gtk.Box):
    """Copyable install command for an optional dependency (never run here; 1.x InstallHint)."""

    def __init__(self, dependency, script):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=4)
        from p4vasp.model_worker import bundled_worker
        import p4vasp
        path = Path(p4vasp.p4vasp_home).resolve()/'install'/script
        self.command = ''
        if bundled_worker() is not None:
            text = '%s 已随程序附带，不需要另装。' % dependency
        elif sys.platform != 'win32' and not getattr(sys, 'frozen', False) and path.is_file():
            self.command = 'bash '+shlex.quote(str(path))
            text = '缺少 %s？在终端运行这条命令安装，然后重试：' % dependency
        else:
            text = '缺少 %s；这个版本没有附带安装脚本，请按安装说明安装。' % dependency
        self.append(caption(text))
        if self.command:
            line = Gtk.Box(spacing=6)
            self.entry = Gtk.Entry(text=self.command, editable=False, hexpand=True)
            self.copy_button = Gtk.Button(label='复制')
            self.copy_button.connect('clicked', lambda *_: self.copy())
            line.append(self.entry)
            line.append(self.copy_button)
            self.append(line)

    def copy(self):
        self.get_clipboard().set(self.command)
        self.copy_button.set_label('已复制')


class InputFolderDialog(Adw.Dialog):
    """生成计算文件夹: folder name + parent folder; writer(parent, name) makes it (1.x InputFolderDialog).

    The writer refuses an existing folder, so nothing is overwritten. done(path) runs after success.
    """

    def __init__(self, window, title, folder_name, folder, summary, writer, done):
        super().__init__(title=title, content_width=480, content_height=300)
        self.window, self.writer, self.done = window, writer, done
        header = Adw.HeaderBar(show_start_title_buttons=False, show_end_title_buttons=False)
        cancel = Gtk.Button(label='取消')
        cancel.connect('clicked', lambda *_: self.close())
        self.create_button = Gtk.Button(label='生成')
        self.create_button.add_css_class('suggested-action')
        self.create_button.connect('clicked', lambda *_: self.create())
        header.pack_start(cancel)
        header.pack_end(self.create_button)
        grid = Gtk.Grid(column_spacing=8, row_spacing=8, margin_top=12, margin_bottom=16, margin_start=16,
                        margin_end=16)
        self.name = Gtk.Entry(text=folder_name, hexpand=True)
        self.name.connect('activate', lambda *_: self.create())
        self.folder = Gtk.Entry(text=str(folder or Path.home()), hexpand=True)
        browse = Gtk.Button(label='浏览…')
        browse.connect('clicked', lambda *_: self.browse())
        grid.attach(Gtk.Label(label='文件夹名', xalign=0), 0, 0, 1, 1)
        grid.attach(self.name, 1, 0, 2, 1)
        grid.attach(Gtk.Label(label='保存在', xalign=0), 0, 1, 1, 1)
        grid.attach(self.folder, 1, 1, 1, 1)
        grid.attach(browse, 2, 1, 1, 1)
        grid.attach(caption(summary), 0, 2, 3, 1)
        self.error = caption('', 'error')
        self.error.set_visible(False)
        grid.attach(self.error, 0, 3, 3, 1)
        view = Adw.ToolbarView(content=grid)
        view.add_top_bar(header)
        self.set_child(view)
        self.set_focus(self.name)

    def browse(self):
        dialog = Gtk.FileDialog(title='选择保存位置', modal=True)
        current = Path(self.folder.get_text().strip()).expanduser()
        if current.is_dir():
            dialog.set_initial_folder(Gio.File.new_for_path(str(current)))

        def chosen(dialog, result):
            try:
                folder = dialog.select_folder_finish(result)
            except GLib.Error:
                return  # cancelled
            if folder is not None and folder.get_path():
                self.folder.set_text(folder.get_path())
        dialog.select_folder(self.window, None, chosen)

    def create(self):
        try:
            target = self.writer(self.folder.get_text().strip(), self.name.get_text())
        except Exception as error:
            self.error.set_text(short_error(error))
            self.error.set_visible(True)
            return None
        self.close()
        self.done(Path(target))
        return Path(target)


class PeriodicDialog(Adw.Dialog):
    """周期表: click an element to choose it."""

    def __init__(self, chosen, current=None):
        super().__init__(title='选择元素', content_width=760)
        self.buttons = {}
        grid = Gtk.Grid(column_spacing=2, row_spacing=2, column_homogeneous=True, row_homogeneous=True,
                        margin_top=8, margin_bottom=12, margin_start=12, margin_end=12)
        for row, period in enumerate(PERIODS):
            for symbol, column in period:
                label = Gtk.Label(use_markup=True, justify=Gtk.Justification.CENTER,
                                  label='<span size="small">%d</span>\n<b>%s</b>' % (NUMBERS[symbol], symbol))
                button = Gtk.Button(child=label, tooltip_text='%s（%d 号）' % (symbol, NUMBERS[symbol]),
                                    width_request=38, height_request=40)
                if symbol == current:
                    button.add_css_class('suggested-action')
                button.connect('clicked', lambda b, s=symbol: (self.close(), chosen(s)))
                grid.attach(button, column, row + (1 if row >= 7 else 0), 1, 1)
                self.buttons[symbol] = button
        grid.attach(Gtk.Label(label=''), 0, 7, 1, 1)  # gap before lanthanides / actinides
        view = Adw.ToolbarView(content=grid)
        view.add_top_bar(Adw.HeaderBar())
        self.set_child(view)


class ModelPage(Gtk.Box):
    """Scrolled page with a title, headings and boxed rows (like the 结构 pages)."""
    title = ''

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.directory = None  # parent folder of the last generated input folder
        self.box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin_top=12, margin_bottom=12,
                           margin_start=12, margin_end=12)
        label = Gtk.Label(label=self.title, xalign=0)
        label.add_css_class('title-4')
        self.box.append(label)
        scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, vexpand=True)
        scroller.set_child(self.box)
        self.append(scroller)

    def heading(self, text):
        label = Gtk.Label(label=text, xalign=0, margin_top=4)
        label.add_css_class('heading')
        self.box.append(label)
        return label

    def boxed(self):
        group = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
        group.add_css_class('boxed-list')
        self.box.append(group)
        return group

    @staticmethod
    def row(group, title, *widgets, subtitle=None):
        item = Adw.ActionRow(title=title, subtitle=subtitle or '')
        for widget in widgets:
            widget.set_valign(Gtk.Align.CENTER)
            item.add_suffix(widget)
        if len(widgets) == 1 and isinstance(widgets[0], Gtk.Switch):
            item.set_activatable_widget(widgets[0])
        group.append(item)
        return item

    @staticmethod
    def entry(text='', width=6, placeholder=''):
        return Gtk.Entry(text=str(text), width_chars=width, max_width_chars=width+2, xalign=1,
                         placeholder_text=placeholder)

    def preview_box(self):
        """Collapsed 'INCAR 预览' with a read-only monospace text."""
        self.preview = Gtk.TextView(editable=False, monospace=True, cursor_visible=False,
                                    wrap_mode=Gtk.WrapMode.WORD_CHAR)
        scroller = Gtk.ScrolledWindow(min_content_height=220, child=self.preview)
        scroller.add_css_class('card')
        self.expander = Gtk.Expander(label='INCAR 预览', child=scroller)
        self.box.append(self.expander)

    def actions(self):
        """Status line and 在新标签打开 / 生成计算文件夹… buttons."""
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        line = Gtk.Box(spacing=6, homogeneous=True, margin_top=4)
        self.open_button = Gtk.Button(label='在新标签打开', tooltip_text='在新的文档标签里显示，可编辑、测量、导出图片和另存为')
        self.open_button.connect('clicked', lambda *_: self.open_tab())
        self.generate_button = Gtk.Button(label='生成计算文件夹…', tooltip_text='新建文件夹，写入 INCAR、KPOINTS、POSCAR')
        self.generate_button.add_css_class('suggested-action')
        self.generate_button.connect('clicked', lambda *_: self.generate())
        line.append(self.open_button)
        line.append(self.generate_button)
        self.box.append(line)

    def set_status(self, text, error=False):
        self.status.set_text(text)
        if error:
            self.status.add_css_class('error')
        else:
            self.status.remove_css_class('error')

    def folder_dialog(self, title, folder_name, summary, writer, created, written='INCAR、KPOINTS、POSCAR'):
        def done(target):
            self.directory = target.parent
            created(target)
            self.window.toast('已在 %s 生成 %s' % (target, written), '打开 POSCAR', 'win.open-recent',
                              str(target/'POSCAR'))
        self.dialog = InputFolderDialog(self.window, title, folder_name, self.directory or Path.cwd(), summary,
                                        writer, done)
        self.dialog.present(self.window)
        return self.dialog


class SingleAtomPage(ModelPage):
    """单原子 (1.x single atom + Single atom dialog): element, NIST reference, settings, inputs."""
    title = '单原子'

    def __init__(self, window):
        super().__init__(window)
        from p4vasp.incar_generator import load_presets
        self.config = load_presets()
        self.symbol = None
        self.saved = {}  # settings used for each element's last generated folder (1.x input_settings)
        self._updating = False
        self.box.append(caption('孤立原子的计算：INCAR、Gamma 1×1×1 KPOINTS、原子在盒子中心的 POSCAR。'))

        self.heading('元素')
        line = Gtk.Box(spacing=6)
        self.symbol_entry = Gtk.Entry(placeholder_text='元素符号，如 Fe', hexpand=True)
        self.symbol_entry.connect('changed', lambda *_: self.symbol_typed())
        table = Gtk.Button(label='周期表…')
        table.connect('clicked', lambda *_: self.periodic_table())
        line.append(self.symbol_entry)
        line.append(table)
        self.box.append(line)
        self.info = self.boxed()
        self.links = Gtk.Box(spacing=12)
        self.box.append(self.links)
        self.box.append(caption('NIST 中性自由原子参考，不强加轨道占据；带电或 DFT 状态可能不同，LS 标记可能只是近似。'))

        self.heading('计算设置')
        group = self.boxed()
        self.charge = self.entry('0')
        self.row(group, '电荷', self.charge)
        self.ispin = Gtk.DropDown.new_from_strings(['1 不自旋极化', '2 自旋极化'])
        self.ispin.set_selected(1)
        self.row(group, 'ISPIN', self.ispin)
        self.magmom = self.entry('', placeholder='可选')
        self.magmom.set_tooltip_text('初始磁矩，不是最终磁矩；不固定自旋且留空时不写 MAGMOM')
        self.use_reference = Gtk.Button(label='用原子 2S')
        self.use_reference.connect('clicked', lambda *_: self.apply_reference())
        self.row(group, 'MAGMOM (μB)', self.magmom, self.use_reference)
        self.constrain = Gtk.Switch()
        self.row(group, '固定自旋（NUPDOWN）', self.constrain, subtitle='固定 N↑ − N↓；MAGMOM 留空时取 NUPDOWN')
        self.nupdown = self.entry('', placeholder='N↑ − N↓')
        self.row(group, 'NUPDOWN', self.nupdown)
        self.zval = self.entry('', placeholder='可选')
        self.zval.set_tooltip_text('所选 POTCAR 的 ZVAL；填了才能算 NELECT 并检查电子数奇偶')
        self.row(group, 'POTCAR ZVAL', self.zval)
        self.cell = [self.entry(value, 4) for value in (13, 14, 15)]
        self.row(group, '盒子 x y z (Å)', *self.cell)
        self.moment_note = caption('')
        self.box.append(self.moment_note)
        self.preview_box()
        self.actions()
        for widget in (self.charge, self.magmom, self.nupdown, self.zval, *self.cell):
            widget.connect('changed', lambda *_: self.update())
        self.ispin.connect('notify::selected', lambda *_: self.update())
        self.constrain.connect('notify::active', lambda *_: self.constrain_changed())
        self.update()

    # ---- element --------------------------------------------------------------------
    def periodic_table(self):
        self.table_dialog = PeriodicDialog(self.choose, self.symbol)
        self.table_dialog.present(self.window)
        return self.table_dialog

    def symbol_typed(self):
        text = self.symbol_entry.get_text().strip()
        text = text[:1].upper()+text[1:].lower()
        if text in SYMBOLS and text != self.symbol:
            self.choose(text)

    def choose(self, symbol):
        """Show the element's reference and its last used settings."""
        from p4vasp.atomic_reference import crystal_reference, reference
        from p4vasp.element_data import ElementData
        from p4vasp.resource_data import ResourceStore
        self.symbol = symbol
        if self.symbol_entry.get_text().strip().lower() != symbol.lower():
            self.symbol_entry.set_text(symbol)
        self.reference = reference(symbol)
        crystal = crystal_reference(symbol)
        element = ElementData(ResourceStore()).rows[NUMBERS[symbol]-1]
        ref = self.reference
        spin, multiplicity = ref.get('spin'), ref.get('multiplicity')
        while (item := self.info.get_row_at_index(0)) is not None:
            self.info.remove(item)
        for title, markup in (('元素', html.escape('%s（%d 号）' % (ref.get('name', symbol), NUMBERS[symbol]))),
                              ('质量 (u)', html.escape(element[2] or '未知')),
                              ('基态电子组态', config_markup(ref.get('configuration', '未知'))),
                              ('基态能级', term_markup(ref.get('term', '未知'))),
                              ('S（由 LS 标记）', '未知' if spin is None else '%g' % spin),
                              ('多重度 2S + 1', '未知' if multiplicity is None else str(multiplicity)),
                              ('常温常压相', html.escape(crystal.get('ambient_phase', '未知'))),
                              ('固体结构', html.escape(crystal.get('structure', '未知')))):
            item = Adw.ActionRow(title=title, subtitle=markup, subtitle_selectable=True)
            item.add_css_class('property')
            self.info.append(item)
        while (child := self.links.get_first_child()) is not None:
            self.links.remove(child)
        self.links.append(Gtk.LinkButton(label='NIST 原子参考', uri=ref.get('source', {}).get('url', 'https://physics.nist.gov/asd')))
        self.links.append(Gtk.LinkButton(label='晶体结构参考', uri=crystal.get('url', 'https://aflow.org/p/struk_A.html')))
        atomic = '未知' if spin is None else '%g μB' % (2*spin)
        preset = (element[7]+' μB') if element[7] else '未设置'
        self.moment_note.set_text('“用原子 2S”：NIST 中性自由原子 LS 自旋，2S = %s。设置里的元素磁矩预设：%s（另一来源）。'
                                  '两者都不保证 DFT 收敛后的磁矩。' % (atomic, preset))
        saved = self.saved.get(symbol, {})
        self._updating = True
        try:
            self.charge.set_text(str(saved.get('charge', 0)))
            self.ispin.set_selected(int(saved.get('ispin', 2))-1)
            self.magmom.set_text('' if saved.get('magmom') is None else '%g' % saved['magmom'])
            self.constrain.set_active(saved.get('nupdown') is not None)
            self.nupdown.set_text('' if saved.get('nupdown') is None else str(saved['nupdown']))
            self.zval.set_text('' if saved.get('zval') is None else '%g' % saved['zval'])
            for field, value in zip(self.cell, saved.get('cell', (13, 14, 15))):
                field.set_text('%g' % float(value))
        finally:
            self._updating = False
        self.update()

    # ---- settings -------------------------------------------------------------------
    def suggestion(self):
        """2S of the neutral free atom (NIST), for a neutral atom up to Rn."""
        try:
            neutral = int(self.charge.get_text()) == 0
        except ValueError:
            neutral = False
        multiplicity = self.reference.get('multiplicity') if self.symbol else None
        return multiplicity-1 if neutral and multiplicity and NUMBERS[self.symbol] <= 86 else None

    def apply_reference(self):
        value = self.suggestion()
        if value is not None:
            self.magmom.set_text(str(value))
            if self.constrain.get_active():
                self.nupdown.set_text(str(value))

    def constrain_changed(self):
        value = self.suggestion()
        if self.constrain.get_active() and not self.nupdown.get_text().strip() and value is not None:
            self.nupdown.set_text(str(value))
        self.update()

    def request(self):
        spin = self.ispin.get_selected()+1
        target = self.nupdown.get_text() if spin == 2 and self.constrain.get_active() else None
        if target is not None and not target.strip():
            raise ValueError('固定自旋时请填 NUPDOWN')
        return dict(charge=self.charge.get_text(), ispin=spin, magmom=self.magmom.get_text() if spin == 2 else None,
                    nupdown=target, zval=self.zval.get_text(), cell=[field.get_text() for field in self.cell])

    def contents(self):
        from p4vasp.single_atom_inputs import input_contents
        if self.symbol is None:
            raise ValueError('先选元素：输入元素符号或点“周期表…”')
        return input_contents(self.symbol, self.config, self.request())

    def update(self):
        if self._updating:
            return
        self._updating = True
        try:
            spin = self.ispin.get_selected() == 1
            self.magmom.set_sensitive(spin)
            self.constrain.set_sensitive(spin)
            if not spin:
                self.constrain.set_active(False)
            self.nupdown.set_sensitive(spin and self.constrain.get_active())
            self.use_reference.set_sensitive(spin and self.symbol is not None and self.suggestion() is not None)
            try:
                files = self.contents()
            except (ValueError, TypeError, OverflowError) as error:
                self.preview.get_buffer().set_text('')
                self.set_status(short_error(error), error=self.symbol is not None)
                ready = False
            else:
                self.preview.get_buffer().set_text(files['INCAR'])
                self.set_status('带电模板：选好 POTCAR 后在 INCAR 里补上 NELECT 再运行。'
                                if 'SET_AFTER_POTCAR' in files['INCAR'] else '%s 单原子：设置可用。' % self.symbol)
                ready = True
            self.open_button.set_sensitive(ready)
            self.generate_button.set_sensitive(ready)
        finally:
            self._updating = False

    # ---- results --------------------------------------------------------------------
    def open_tab(self):
        try:
            structure = structure_ops.parse_poscar(self.contents()['POSCAR'])
        except Exception as error:
            self.set_status(short_error(error), error=True)
            return None
        return self.window.open_structure(structure, '%s 单原子' % self.symbol, self.directory)

    def generate(self):
        from p4vasp.single_atom_inputs import settings_values, write_contents
        try:
            request = self.request()
            files = self.contents()
        except (ValueError, TypeError, OverflowError) as error:
            self.set_status(short_error(error), error=True)
            return None
        symbol, pending = self.symbol, 'SET_AFTER_POTCAR' in files['INCAR']

        def created(target):
            self.saved[symbol] = settings_values(symbol, request)
            self.set_status('已在 %s 生成 INCAR、KPOINTS、POSCAR。%s' % (target, '运行 VASP 前请补上 NELECT。' if pending else ''))
        return self.folder_dialog('生成单原子计算 · %s' % symbol, symbol+'_single_atom',
                                  '新建文件夹，写入 INCAR、Gamma 1×1×1 KPOINTS 和原子居中的 POSCAR。' +
                                  ('\n带电模板：选好 POTCAR 后补上 NELECT。' if pending else ''),
                                  lambda parent, name: write_contents(files, parent, name), created)


class MoleculePage(ModelPage):
    """分子 (1.x gas phase): XYZ library or SMILES (RDKit), charge, multiplicity, box, inputs."""
    title = '分子'

    def __init__(self, window, folder=None):
        super().__init__(window)
        from p4vasp.gas_phase_inputs import library_path
        self.folder = Path(folder) if folder is not None else library_path()
        self.molecule = None
        self.generated = None  # last SMILES result (a Molecule without path)
        self.generated_note = ''
        self.smiles_settings = ('0', '1')
        self.task = None
        self._filling = False
        self.box.append(caption('分子库里的 XYZ 文件（坐标 Å，每个文件一帧），或输入 SMILES 由 RDKit 生成 3D 构型并用力场预优化。'
                                '分子几何保持不变，只放进盒子中心。'))

        self.heading('分子库')
        self.library = Gtk.ListBox(selection_mode=Gtk.SelectionMode.SINGLE)
        self.library.add_css_class('boxed-list')
        self.library.connect('row-selected', lambda *_: self._filling or self.load_selection())
        self.box.append(self.library)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.refresh_button = Gtk.Button(label='刷新')
        self.refresh_button.connect('clicked', lambda *_: self.refresh())
        self.folder_button = Gtk.Button(label='打开库文件夹', tooltip_text=str(self.folder))
        self.folder_button.connect('clicked', lambda *_: self.open_folder())
        line.append(self.refresh_button)
        line.append(self.folder_button)
        self.box.append(line)

        self.heading('SMILES')
        line = Gtk.Box(spacing=6)
        self.smiles_entry = Gtk.Entry(placeholder_text='如 CCO（乙醇）', hexpand=True)
        self.smiles_entry.connect('activate', lambda *_: self.build_smiles())
        self.build_button = Gtk.Button(label='生成 3D')
        self.build_button.connect('clicked', lambda *_: self.build_smiles())
        self.cancel_button = Gtk.Button(label='取消', sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel_smiles())
        for widget in (self.smiles_entry, self.build_button, self.cancel_button):
            line.append(widget)
        self.box.append(line)
        self.install_hint = InstallHint('RDKit', 'install-science.sh')
        self.install_hint.set_visible(False)
        self.box.append(self.install_hint)

        self.heading('计算设置')
        group = self.boxed()
        self.charge = self.entry('0')
        self.multiplicity = self.entry('1')
        self.row(group, '电荷', self.charge)
        self.row(group, '多重度 2S + 1', self.multiplicity)
        self.cell = [self.entry('', 4) for _ in range(3)]
        self.row(group, '盒子 Lx Ly Lz (Å)', *self.cell, subtitle='默认：分子尺寸加两侧各 6 Å，至少 13 × 14 × 15')
        self.preview_box()
        self.actions()
        for widget in (self.charge, self.multiplicity, *self.cell):
            widget.connect('changed', lambda *_: self.update())
        self.refresh()

    # ---- library --------------------------------------------------------------------
    def rows(self):
        found, index = [], 0
        while (item := self.library.get_row_at_index(index)) is not None:
            found.append(item)
            index += 1
        return found

    def add_row(self, title, subtitle, molecule):
        item = Adw.ActionRow(title=GLib.markup_escape_text(title), subtitle=GLib.markup_escape_text(subtitle))
        item.molecule = molecule
        self.library.append(item)
        return item

    def refresh(self):
        """Read the library again, keeping the selected molecule if it is unchanged."""
        from p4vasp.gas_phase_inputs import scan_library
        if self.task is not None:
            return
        old = self.molecule
        self._filling = True
        restore = None
        try:
            self.library.remove_all()
            try:
                found = scan_library(self.folder)
            except OSError as error:
                found = []
                self.set_status('读不了分子库：%s' % short_error(error), error=True)
            for path, molecule, error in found:
                if molecule is None:
                    self.add_row(path.name, '读不了：'+error, None).set_sensitive(False)
                    continue
                ready = molecule.charge is not None and molecule.multiplicity is not None
                status = LIBRARY_STATUS['Ready' if ready else 'Confirm charge / multiplicity']
                item = self.add_row(molecule.name, '%s · %d 个原子 · %s' % (path.name, len(molecule.symbols), status),
                                    molecule)
                if old is not None and old == molecule:
                    restore = item
            if self.generated is not None:
                item = self.add_row(self.generated.name, 'SMILES · %d 个原子 · 力场预优化的初始构型' % len(self.generated.symbols),
                                    self.generated)
                if old is self.generated:
                    restore = item
            if restore is not None:
                self.library.select_row(restore)
        finally:
            self._filling = False
        if restore is None:
            self.molecule = None
            self.load_selection()
        elif not found and self.generated is None:
            self.set_status('分子库里没有 XYZ 文件；放进库文件夹后点“刷新”。')

    def select(self, molecule):
        for item in self.rows():
            if item.molecule is molecule:
                self.library.select_row(item)
                return item
        return None

    def open_folder(self):
        launcher = Gtk.FileLauncher.new(Gio.File.new_for_path(str(self.folder)))
        launcher.launch(self.window, None, None)

    def load_selection(self):
        """Fill charge, multiplicity and the suggested box from the chosen molecule (1.x behaviour)."""
        from p4vasp.gas_phase_inputs import suggested_cell
        item = self.library.get_selected_row()
        molecule = getattr(item, 'molecule', None)
        self.molecule = molecule
        self._filling = True
        try:
            if molecule is None:
                self.charge.set_text('0')
                self.multiplicity.set_text('1')
                for field in self.cell:
                    field.set_text('')
            elif molecule.path is None:  # SMILES: formal charge, multiplicity 1 (blank for radicals)
                self.charge.set_text(self.smiles_settings[0])
                self.multiplicity.set_text(self.smiles_settings[1])
            else:
                self.charge.set_text('' if molecule.charge is None else str(molecule.charge))
                self.multiplicity.set_text('' if molecule.multiplicity is None else str(molecule.multiplicity))
            if molecule is not None:
                for field, length in zip(self.cell, suggested_cell(molecule)):
                    field.set_text(str(length))
        finally:
            self._filling = False
        self.update()

    # ---- settings -------------------------------------------------------------------
    def lengths(self):
        try:
            return tuple(float(field.get_text()) for field in self.cell)
        except ValueError:
            raise ValueError('盒子长度请填三个数（Å）')

    def values(self):
        """(molecule, charge, multiplicity, cell) after the 1.x checks."""
        from p4vasp.gas_phase_inputs import input_contents
        if self.molecule is None:
            raise ValueError('先在分子库里选一个分子，或用 SMILES 生成')
        charge, multiplicity = self.charge.get_text().strip(), self.multiplicity.get_text().strip()
        if not charge or not multiplicity:
            raise ValueError('请填电荷和多重度（文件或 SMILES 没有给出）')
        cell = self.lengths()
        files = input_contents(self.molecule, charge, multiplicity, cell)
        return self.molecule, charge, multiplicity, cell, files

    def update(self):
        if self._filling:
            return
        busy = self.task is not None
        try:
            molecule, charge, _, _, files = self.values()
        except (ValueError, TypeError, OverflowError) as error:
            self.preview.get_buffer().set_text('')
            self.set_status(short_error(error), error=self.molecule is not None)
            ready = False
        else:
            self.preview.get_buffer().set_text(files['INCAR'])
            if molecule.path is None:
                text = self.generated_note+' 请确认电荷和多重度。'
            else:
                text = '%s：几何保持不变，不加原子也不重排。请确认电荷、多重度和盒子。' % molecule.name
            if int(charge):
                text += ' 带电模板：选好 POTCAR 后在 INCAR 里补上 NELECT。'
            self.set_status(text)
            ready = True
        self.open_button.set_sensitive(ready and not busy)
        self.generate_button.set_sensitive(ready and not busy)

    # ---- results --------------------------------------------------------------------
    def open_tab(self):
        from p4vasp.gas_phase_inputs import poscar
        try:
            molecule, _, _, cell, _ = self.values()
            structure = structure_ops.parse_poscar(poscar(molecule, cell))
        except Exception as error:
            self.set_status(short_error(error), error=True)
            return None
        return self.window.open_structure(structure, '%s 分子' % molecule.name, self.directory)

    def generate(self):
        from p4vasp.gas_phase_inputs import write_inputs
        try:
            molecule, charge, multiplicity, cell, _ = self.values()
        except (ValueError, TypeError, OverflowError) as error:
            self.set_status(short_error(error), error=True)
            return None
        stem = molecule.path.stem if molecule.path is not None else 'smiles_molecule'
        stem = re.sub(r'[^A-Za-z0-9_-]+', '_', stem).strip('_') or 'molecule'
        pending = int(charge) != 0
        return self.folder_dialog(
            '生成气相分子计算 · %s' % molecule.name, stem+'_gas_phase',
            '新建文件夹，写入 INCAR、KPOINTS、POSCAR。盒子 %s Å，分子几何不变。%s' % (
                ' × '.join('%g' % x for x in cell), '\n带电模板：选好 POTCAR 后补上 NELECT。' if pending else ''),
            lambda parent, name: write_inputs(molecule, charge, multiplicity, cell, parent, name),
            lambda target: self.set_status('已在 %s 生成 INCAR、KPOINTS、POSCAR。' % target))

    # ---- SMILES ---------------------------------------------------------------------
    def set_busy(self, busy):
        for widget in (self.build_button, self.smiles_entry, self.library, self.refresh_button,
                       self.charge, self.multiplicity, *self.cell):
            widget.set_sensitive(not busy)
        self.cancel_button.set_sensitive(busy)
        self.update()

    def build_smiles(self):
        from p4vasp.smiles_builder import SmilesTask
        if self.task is not None:
            return None
        text = self.smiles_entry.get_text().strip()
        if not text:
            self.set_status('请输入 SMILES，例如 CCO。', error=True)
            return None
        task = SmilesTask(text, lambda result, error: GLib.idle_add(self.smiles_finished, task, result, error))
        self.task = task
        self.install_hint.set_visible(False)
        self.set_busy(True)
        self.set_status('正在生成 3D 构型并用力场优化…')
        task.start()
        return task

    def cancel_smiles(self):
        if self.task is not None:
            self.task.cancel()
            self.cancel_button.set_sensitive(False)
            self.set_status('正在取消…')

    def smiles_finished(self, task, result, error):
        from p4vasp.smiles_builder import molecule_from_result
        if self.task is not task:
            return GLib.SOURCE_REMOVE
        self.task = None
        self.set_busy(False)
        if task.cancelled.is_set():
            error = '已取消 SMILES 生成。'
        if not error:
            try:
                self.generated = molecule_from_result(result)
            except Exception as problem:
                error = short_error(problem)
        if error:
            missing = re.search(r'rdkit|no module|not found|scientific', error, re.I)
            self.install_hint.set_visible(bool(missing))
            self.set_status('SMILES 生成失败：%s' % error, error=True)
            return GLib.SOURCE_REMOVE
        # Charge from the SMILES (formal charge); multiplicity 1 unless radicals leave it to the user.
        radical = result.get('warning', '').lower().count('radical')
        self.smiles_settings = (str(int(result.get('charge') or 0)), '' if radical else '1')
        self.generated_note = ('%s 力场收敛（%.6g kcal/mol），取 %d 个收敛构象中能量最低的；这是初始构型，不是 DFT 结果。%s' % (
            result['forcefield'], result['energy'], result['converged_conformers'], result.get('warning', ''))).strip()
        self.molecule = None
        self.refresh()
        self.select(self.generated)
        self.open_tab()
        self.update()
        return GLib.SOURCE_REMOVE

    def shutdown(self):
        if self.task is not None:
            self.task.cancel()


class ModelPanel(Gtk.Box):
    """建模 section: page buttons (two rows) over the pages."""

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.stack = Gtk.Stack(transition_type=Gtk.StackTransitionType.CROSSFADE, vexpand=True)
        self.atom_page = SingleAtomPage(window)
        self.molecule_page = MoleculePage(window)
        self.stack.add_named(self.atom_page, 'atom')
        self.stack.add_named(self.molecule_page, 'molecule')
        from p4vasp.gtk4.crystal_pages import BulkPage, SurfacePage
        self.bulk_page = BulkPage(window)
        self.surface_page = SurfacePage(window)
        self.stack.add_named(self.bulk_page, 'bulk')
        self.stack.add_named(self.surface_page, 'surface')
        from p4vasp.gtk4.adsorption_page import AdsorptionPage
        self.adsorption_page = AdsorptionPage(window)
        self.stack.add_named(self.adsorption_page, 'adsorption')
        from p4vasp.gtk4.neb_page import NebPage
        self.neb_page = NebPage(window)
        self.stack.add_named(self.neb_page, 'neb')
        for name, (title, tools, batch) in LATER.items():
            page = Adw.StatusPage(title=title, description='%s\n\n建模组%s搬入 V2；现在请用 1.x 界面（p4v.py）。' % (tools, batch))
            page.add_css_class('compact')
            self.stack.add_named(page, name)
        switcher = Gtk.Grid(column_spacing=4, row_spacing=4, column_homogeneous=True, margin_top=8,
                            margin_start=12, margin_end=12)
        self.buttons = {}
        group = None
        for index, (name, label) in enumerate(PAGES):
            button = Gtk.ToggleButton(label=label, group=group)
            group = group or button
            button.connect('toggled', lambda b, n=name: b.get_active() and self.stack.set_visible_child_name(n))
            switcher.attach(button, index % 4, index//4, 1, 1)
            self.buttons[name] = button
        self.append(switcher)
        self.append(self.stack)
        self.show('atom')
        window.connect('unrealize', lambda *_: [page.shutdown() for page in (self.molecule_page, self.bulk_page,
                                                                             self.surface_page, self.neb_page)])  # stop workers

    def show(self, name):
        self.buttons[name].set_active(True)
        self.stack.set_visible_child_name(name)

    def register(self, search):
        """Ctrl+K entries for the 建模 pages."""
        def go(name):
            self.window.select_section('model')
            self.show(name)
        search.add('单原子', '建模', lambda: go('atom'), 'single atom isolated element periodic 孤立原子 周期表 元素')
        search.add('分子 / SMILES', '建模', lambda: go('molecule'), 'molecule gas phase smiles xyz rdkit 气相 分子库')
        search.add('生成计算文件夹（单原子 / 分子）', '建模', lambda: go('atom'), 'incar kpoints poscar inputs 输入')
        search.add('体相（ASE 晶体）', '建模', lambda: go('bulk'), 'bulk crystal ase fcc bcc hcp 晶体 体相')
        search.add('Materials Project 导入', '建模', lambda: go('bulk'), 'materials project mp import 导入 数据库')
        search.add('表面（切表面、slab）', '建模', lambda: go('surface'), 'surface slab miller vacuum 表面 真空 切面')
        search.add('吸附（放置分子）', '建模', lambda: go('adsorption'), 'adsorption adsorbate site 吸附 吸附位 顶位 桥位 空位')
        search.add('NEB（插值中间像）', '建模', lambda: go('neb'), 'neb idpp interpolation images transition 过渡态 插值 中间像')
        for name, (title, _, batch) in LATER.items():
            search.add('%s（%s）' % (title, batch), '建模', lambda n=name: go(n), name)
