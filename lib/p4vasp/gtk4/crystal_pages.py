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

from p4vasp.gtk4 import Gio, GLib, Gtk, Adw
from p4vasp import structure_ops
from p4vasp.gtk4.model_panel import InstallHint, ModelPage, caption, short_error

CELL_MODES = (('primitive', '原胞'), ('orthorhombic', '正交胞'), ('cubic', '立方胞'))
MP_CELLS = (('as stored', '数据库原样'), ('primitive', '标准原胞'), ('conventional', '惯用胞'))
LATTICE_FIELDS = (('a', 'a (Å)', '3.615'), ('b', 'b (Å)', ''), ('c', 'c (Å)', ''), ('alpha', 'α (°)', ''),
                  ('u', 'u（分数）', '0.375'))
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

    def result_section(self, save_tip, note='保存的是建好时的结构和重放信息；在标签里改过的结构请用“另存为 POSCAR…”（Ctrl+S）。'):
        """Status, install hint, result summary and 在新标签打开 / 保存到新文件夹 buttons."""
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)
        self.hint_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        self.hints = {}
        self.box.append(self.hint_box)
        self.heading('结果')
        self.summary = Gtk.Label(xalign=0, wrap=True, selectable=True, label='还没有结果。')
        self.summary.add_css_class('caption')
        self.box.append(self.summary)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.open_button = Gtk.Button(label='在新标签打开', tooltip_text='再开一个这个结果的标签')
        self.open_button.connect('clicked', lambda *_: self.open_result())
        self.save_button = Gtk.Button(label='保存到新文件夹…', tooltip_text=save_tip)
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
            error = '已取消。'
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
            self.set_status('正在取消…')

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
            self.summary.set_text('设置改了，结果已作废。'+text)
            self.set_busy(self.task is not None)

    def open_result(self):
        if self.result is None:
            return None
        try:
            structure = structure_ops.parse_poscar(self.result['poscar'])
        except Exception as error:
            self.set_status('读不了生成的结构：%s' % short_error(error), error=True)
            return None
        self.result_view = self.window.open_structure(structure, self.result_title, self.directory)
        return self.result_view

    def save_folder(self, title, name, summary, contents, written):
        from p4vasp.single_atom_inputs import write_contents
        return self.folder_dialog(title, name, summary, lambda parent, folder: write_contents(contents, parent, folder),
                                  lambda target: self.set_status('已保存到 %s' % target), written)


class BulkPage(WorkerPage):
    """体相: ASE prototypes (top) and the Materials Project (bottom)."""
    title = '体相'

    def __init__(self, window):
        super().__init__(window)
        from p4vasp.ase_bulk import CRYSTALS
        self.crystals = list(CRYSTALS)
        self.mp_rows = []
        self.box.append(caption('用 ASE 原型建理想晶体（晶格参数是你的输入，不是优化结果），或从 Materials Project 导入'
                                '计算（DFT 弛豫）结构。结果开成新标签。'))

        self.heading('用 ASE 建晶体')
        group = self.boxed()
        self.name = Gtk.Entry(text='Cu', placeholder_text='Cu、Si、NaCl', width_chars=10)
        self.row(group, '元素 / 化学式', self.name, subtitle='一个原型化学式单位，如 Cu、NaCl、CaF2')
        self.crystal = dropdown(self.crystals, self.crystals.index('fcc'))
        self.row(group, '晶体结构', self.crystal)
        self.mode = dropdown([label for _, label in CELL_MODES])
        self.row(group, '晶胞', self.mode)
        self.fields, self.field_rows = {}, {}
        for key, label, value in LATTICE_FIELDS:
            self.fields[key] = self.entry(value, 7)
            self.field_rows[key] = self.row(group, label, self.fields[key])
        self.repeat = [self.entry('1', 3) for _ in range(3)]
        self.row(group, '扩胞 n1 n2 n3', *self.repeat)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label='建晶体')
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label='取消', sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)

        self.heading('Materials Project')
        line = Gtk.Box(spacing=6)
        self.mp_query = Gtk.Entry(placeholder_text='mp-149、Fe2O3 或 Li-Fe-O', hexpand=True)
        self.mp_query.connect('activate', lambda *_: self.mp_search())
        self.mp_search_button = Gtk.Button(label='搜索')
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
        self.row(group, '晶胞', self.mp_cell, subtitle='原胞 / 惯用胞按 pymatgen 对称性分析（symprec 0.1）')
        self.mp_repeat = [self.entry('1', 3) for _ in range(3)]
        self.row(group, '扩胞 n1 n2 n3', *self.mp_repeat)
        self.mp_import_button = Gtk.Button(label='导入所选', sensitive=False)
        self.mp_import_button.connect('clicked', lambda *_: self.mp_import())
        self.box.append(self.mp_import_button)
        self.key_note = caption('')
        self.box.append(self.key_note)
        self.result_section('POSCAR 和重放脚本（ASE）或 mp_source.json（Materials Project 编号、版本、日期，不含 API key）')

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
        self.set_status('左上建晶体，或在下面搜索 Materials Project。')

    # ---- ASE --------------------------------------------------------------------------
    def crystal_name(self):
        return self.crystals[self.crystal.get_selected()]

    def update_fields(self):
        from p4vasp.ase_bulk import CRYSTALS
        needed = CRYSTALS[self.crystal_name()]
        for key, row in self.field_rows.items():
            row.set_visible(key in needed)

    def changed(self, origin):
        self.update_fields()
        if self.result is not None and self.result.get('origin') == origin:
            self.clear_result('点“建晶体”重新生成。' if origin == 'ase' else '点“导入所选”重新导入。')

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
        return self.run(BulkTask(request, self.callback(self.built)), '正在用 ASE 建晶体…')

    def built(self, result):
        rows = '\n'.join('  '+'  '.join('%.6g' % v for v in row) for row in result['cell'])
        result['origin'] = 'mp' if result.get('source') else 'ase'
        source = result.get('source')
        if source:
            hull = '?' if source['energy_above_hull'] is None else '%.3f' % source['energy_above_hull']
            summary = ('%s · %d 个原子 · Materials Project %s（%s，%s）\n空间群 %s (%s) · E above hull %s eV/atom\n'
                       '晶格矢量 (Å)：\n%s\n体积 %.6g Å³' % (
                           result['formula'], result['atoms'], source['material_id'], source['formula_pretty'],
                           source['database_version'] or '版本未知', source['spacegroup'], source['spacegroup_number'],
                           hull, rows, result['volume']))
            title = '%s %s' % (source['material_id'], result['formula'])
            self.set_status('已导入计算（DFT 弛豫）结构；再用前请核对泛函和晶格。')
        else:
            request = result['request']
            summary = '%s · %d 个原子 · ASE %s（%s）\n晶格矢量 (Å)：\n%s\n体积 %.6g Å³' % (
                result['formula'], result['atoms'], result['ase_version'], request['crystal'], rows, result['volume'])
            title = '%s %s 体相' % (result['formula'], request['crystal'])
            self.set_status('已建好理想晶体，开在新标签里。晶格是输入值，不是优化结果。')
        return self.show_result(result, summary, title)

    # ---- Materials Project ------------------------------------------------------------
    def update_key(self):
        from p4vasp.mp_key import load
        key, source = load()
        if not key:
            self.key_note.set_text('没有 Materials Project API key：在 1.x 的 Settings › General 里填，或设环境变量 '
                                   'MP_API_KEY（V2 的设置页以后搬）。')
        else:
            where = '1.x 设置' if source == 'settings' else '环境变量 %s' % source
            self.key_note.set_text('Materials Project API key：已设置（来自%s）。key 只交给后台进程，不写进结果。' % where)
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
            self.set_status('没有 Materials Project API key，见下方说明。', error=True)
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
            self.set_status('请输入 Materials Project 编号（mp-149）、化学式（Fe2O3）或化学体系（Li-Fe-O）。', error=True)
            return None
        return self.mp_task(dict(action='search', query=query), '正在搜索 Materials Project…', self.mp_found)

    def mp_found(self, result):
        self.mp_list.remove_all()
        for row in result['rows']:
            hull = row['energy_above_hull']
            notes = [text for text, flag in (('稳定', row['is_stable']), ('理论', row['theoretical'])) if flag]
            parts = ['%s (%s)' % (row['spacegroup'], row['spacegroup_number']) if row['spacegroup'] else '',
                     '' if hull is None else 'E above hull %.3f eV/atom' % hull,
                     '' if row['nsites'] is None else '%d 个位点' % row['nsites']] + notes
            item = Adw.ActionRow(title=GLib.markup_escape_text('%s · %s' % (row['material_id'], row['formula'])),
                                 subtitle=GLib.markup_escape_text(' · '.join(p for p in parts if p)), activatable=True)
            item.material_id = row['material_id']
            self.mp_list.append(item)
        shown = len(result['rows'])
        self.mp_scroller.set_visible(bool(shown))
        self.mp_scroller.set_min_content_height(min(260, 56*shown))  # the page's scroller would give it one row
        if shown:
            self.mp_list.select_row(self.mp_list.get_row_at_index(0))
            self.set_status('显示 %d / %d 条，按 E above hull 从低到高。选一条点“导入所选”（或双击）。' % (shown, result['total']))
        else:
            self.set_status('没有找到匹配的条目。')
        self.set_busy(False)

    def mp_import(self):
        material_id = self.mp_selected()
        if material_id is None or self.task is not None:
            return None
        request = dict(action='fetch', material_id=material_id, cell=MP_CELLS[self.mp_cell.get_selected()][0],
                       repeat=[w.get_text().strip() for w in self.mp_repeat])
        return self.mp_task(request, '正在从 Materials Project 导入 %s…' % material_id, self.built)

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
            return self.save_folder('保存体相 · %s' % source['material_id'],
                                    safe_name(source['material_id']+'_'+result['formula']),
                                    '新建文件夹，写入 POSCAR 和 mp_source.json（Materials Project 编号、数据库版本、晶胞选择和'
                                    '日期；不含 API key）。', contents, 'POSCAR、mp_source.json')
        return self.save_folder('保存体相 · %s' % result['formula'], safe_name(result['formula'])+'_bulk',
                                '新建文件夹，写入 POSCAR、rebuild_bulk.py 和 rebuild_bulk.sh（用 ASE 重新生成）。',
                                bulk_contents(result), 'POSCAR 和重放脚本')


class SurfacePage(WorkerPage):
    """表面: slab from a metal preset, the current tab or a bulk file (ASE)."""
    title = '表面'
    SOURCES = (('preset', '金属预设'), ('poscar', '当前标签'), ('file', '打开文件…'))

    def __init__(self, window):
        super().__init__(window)
        from p4vasp.ase_surface import PRESETS
        self.presets = list(PRESETS)
        self.source = 'preset'
        self.source_poscar = None
        self.source_path = None
        self._syncing = False
        self.box.append(caption('用 ASE 切表面：金属预设用标准表面晶胞；也可以从当前标签的结构或 POSCAR / CIF 文件切，'
                                'Miller 指数相对所给晶胞。得到的是初始模型，未优化，也未检验稳定性。'))

        self.heading('来源')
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
        self.preset_row = self.row(group, '金属表面', self.preset)
        self.symbol = self.entry('Cu', 4)
        self.a = self.entry('3.615', 6)
        self.c = self.entry('', 6)
        self.lattice_row = self.row(group, '元素 · a · c (Å)', self.symbol, self.a, self.c,
                                    subtitle='c 只用于 hcp0001')
        self.indices = [self.entry(v, 3) for v in (1, 1, 1)]
        self.row(group, 'Miller 指数 h k l', *self.indices)
        self.layers = self.entry('4', 4)
        self.layers_row = self.row(group, '原子层数', self.layers)
        self.repeat = [self.entry('2', 3), self.entry('2', 3)]
        self.row(group, '面内重复 nx ny', *self.repeat)
        self.vacuum = self.entry('10', 5)
        self.vacuum_row = self.row(group, '真空（每侧，Å）', self.vacuum, subtitle='总真空是这个值的两倍')
        self.fixed = self.entry('2', 4)
        self.row(group, '固定底部几何层数', self.fixed)
        self.tolerance = self.entry('0.3', 4)
        self.row(group, '层间容差 (Å)', self.tolerance)
        placement = Gtk.Box(spacing=0)
        placement.add_css_class('linked')
        self.center_button = Gtk.ToggleButton(label='居中', active=True)
        self.bottom_button = Gtk.ToggleButton(label='底部', group=self.center_button)
        placement.append(self.center_button)
        placement.append(self.bottom_button)
        self.row(group, '板的位置', placement)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label='建表面')
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label='取消', sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)
        self.result_section('POSCAR、surface.json 和重放脚本 rebuild_surface.py / .sh')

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
                self.set_status('先打开或建一个体相结构的标签。', error=True)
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
        dialog = Gtk.FileDialog(title='打开体相 POSCAR / CIF', modal=True)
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
        self.layers_row.set_title('原子层数' if preset else 'ASE 等效层数')
        bottom = self.bottom_button.get_active()
        self.vacuum_row.set_title('总真空的一半 (Å)' if bottom else '真空（每侧，Å）')
        self.vacuum_row.set_subtitle('最低原子 z = 0.1 Å，其余真空在上方' if bottom else '总真空是这个值的两倍')
        if preset:
            self.source_label.set_text('金属预设用 ASE 的标准表面晶胞。')
        elif self.source == 'poscar':
            self.source_label.set_text('取自标签 %s（点“当前标签”时的快照）；按这个完整晶胞（含扩胞）切。' % self.source_title)
        else:
            self.source_label.set_text(self.source_path or '选择一个周期性体相 POSCAR / CIF。')

    def changed(self):
        if self._syncing:
            return
        self.update_fields()
        self.clear_result('点“建表面”重新生成。')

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
        return self.run(SurfaceTask(request, self.callback(self.built)), '正在用 ASE 切表面…')

    def built(self, result):
        place = '居中：下方真空 %.6g Å，上方 %.6g Å' if result['placement'] == 'center' else '底部：下方 %.6g Å，上方 %.6g Å'
        summary = '%s · %d 个原子 · ASE %s\n%d 个几何层，%d 个原子固定。%s。' % (
            result['formula'], result['atoms'], result['ase_version'], result['geometric_layers'], result['fixed_atoms'],
            place % (result['vacuum_bottom'], result['vacuum_top']))
        label = result.get('source_label') or result['formula']
        if label == 'Bulk result':
            label = self.source_title if self.source == 'poscar' else result['formula']
        self.set_status('已建好表面，开在新标签里。这是初始模型，未优化，也未检验稳定性。')
        return self.show_result(result, summary, '%s (%s) 表面' % (label, ''.join(str(i) for i in result['request']['indices'])))

    def save(self):
        from p4vasp.surface_replay import surface_contents
        result = self.result
        if result is None:
            return None
        return self.save_folder('保存表面 · %s' % result['formula'], safe_name(result['formula'])+'_surface',
                                '新建文件夹，写入 POSCAR、surface.json 和重放脚本 rebuild_surface.py / rebuild_surface.sh。'
                                '已有的文件夹不会被覆盖。', surface_contents(result), 'POSCAR、surface.json 和重放脚本')
