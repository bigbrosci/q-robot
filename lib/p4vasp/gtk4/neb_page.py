"""建模 · NEB (1.x Models › NEB): interpolate images between two end states.

The initial and final states come from open tabs or from POSCAR / CONTCAR files
(a calculation folder means its CONTCAR, else POSCAR). The 1.x ASE worker
(`ase_neb`, linear or IDPP) runs in a short-lived process. The images open as
an unsaved trajectory tab that the 显示 page steps or plays; 保存到新文件夹
writes 00 … NN/POSCAR with the optional INCAR (NEB tags) and POTCAR, as in 1.x.
"""
from io import StringIO
import os
from pathlib import Path
import re

from p4vasp.gtk4 import Gio, GLib, Gtk
from p4vasp import structure_ops
from p4vasp.gtk4.crystal_pages import WorkerPage, dropdown
from p4vasp.gtk4.model_panel import InputFolderDialog, caption, short_error

METHODS = (('idpp', 'IDPP（推荐）'), ('linear', '线性'))
STATE_NAMES = ('CONTCAR', 'POSCAR')
STATES = {'initial': '初态', 'final': '终态'}
ERRORS = (  # common ase_neb messages, in Chinese
    (r'End states have (\d+) and (\d+) atoms', lambda m: '初态和终态分别有 %s 和 %s 个原子，必须相同。' % m.groups()),
    (r'Atom (\d+) is (\w+) in the initial state but (\w+) in the final state',
     lambda m: '原子 %s 在初态是 %s、在终态是 %s；两态的原子顺序必须一致。' % m.groups()),
    (r'Cannot read the (initial|final) state as POSCAR: (.*)', lambda m: '读不了%s的 POSCAR：%s' % (STATES[m[1]], m[2])),
    (r'End-state cells differ by up to (\S+) Å', lambda m: '初态和终态的晶胞最多差 %s Å；NEB 要求晶胞相同。' % m[1]),
    (r'At most (\d+) atoms', lambda m: '最多支持 %s 个原子。' % m[1]),
)


def state_file(path):
    """A calculation folder means its CONTCAR, else its POSCAR (1.x)."""
    path = Path(path)
    if path.is_dir():
        for name in STATE_NAMES:
            if (path/name).is_file():
                return path/name
        raise ValueError('%s 里没有 CONTCAR 或 POSCAR。' % path)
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
    return '%s%d–%s%d %.2f Å（阈值 %.2f）' % (a, i, b, j, contact['distance'], contact['limit'])


def describe(result):
    """Chinese version of the 1.x result summary."""
    count = len(result['images'])
    lines = ['%s · %d 个原子 · %d 个中间像（%s）· ASE %s' % (
                 result['formula'], result['atoms'], count, 'IDPP' if result['method'] == 'idpp' else '线性',
                 result['ase_version']),
             '移动 > 0.05 Å 的原子：%d 个；两端最大位移 %.3f Å（最小镜像）' % (
                 result['moving_atoms'], result['max_displacement']),
             'INCAR：IMAGES = %d' % count]
    idpp = result.get('idpp')
    if idpp:
        if idpp['converged']:
            lines.append('IDPP 在 %d 步收敛（IDPP 面上最大力 %.3f < %.2f eV/Å）。' % (
                idpp['steps'], idpp['residual'], idpp['fmax']))
        else:
            lines.append('注意：IDPP 走了 %d 步仍未收敛（最大力 %.3f > %.2f eV/Å），请检查各像或增加像数。' % (
                idpp['steps'], idpp['residual'], idpp['fmax']))
    if result['moved_fixed']:
        lines.append('注意：这些原子的固定（F）坐标在两端不同：%s。' % '、'.join(map(str, result['moved_fixed'][:12])))
    flagged = [(folder, contacts) for folder, contacts in zip(result['folders'], result['contacts']) if contacts]
    if flagged:
        lines.append('距离过近（运行前请检查）：')
        for folder, contacts in flagged[:8]:
            lines.append('  %s：%s%s' % (folder, contact_text(contacts[0]),
                                        '（另有 %d 对）' % (len(contacts)-1) if len(contacts) > 1 else ''))
    else:
        lines.append('端点和各像里没有过近的原子对。')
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
        self.file_button = Gtk.Button(label='文件…', tooltip_text='选 POSCAR / CONTCAR（或计算文件夹里的文件）')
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
        labels = self.titles + (['文件：%s' % self.path] if self.path else [])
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
        dialog = Gtk.FileDialog(title='选择%s（POSCAR / CONTCAR）' % ('初态' if self.role == 'initial' else '终态'),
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
        name = '初态' if self.role == 'initial' else '终态'
        chosen = self.selected()
        if chosen is None:
            raise ValueError('请选择%s：已打开的结构标签或 POSCAR / CONTCAR 文件。' % name)
        if isinstance(chosen, str):
            path = state_file(chosen)
            try:
                text = path.read_text(encoding='utf-8-sig')
            except (OSError, UnicodeDecodeError) as error:
                raise ValueError('读不了%s文件 %s：%s' % (name, path, short_error(error))) from None
            return text, path.parent, str(path)
        stream = StringIO()
        self.page.window.frame_structure(chosen).write(stream, newformat=1)
        document = chosen.document
        folder = Path(self.page.window._folder(document)) if document['path'] else None
        return stream.getvalue(), folder, '标签 %s' % document['title']


class NebPage(WorkerPage):
    """NEB: end states, number of images, method; 插值 opens a trajectory tab; save 00…NN."""
    title = 'NEB'

    def __init__(self, window):
        super().__init__(window)
        from p4vasp.ase_neb import MAX_IMAGES
        self._syncing = False
        self.sources = None  # (initial text, final text, folders) of the current result
        self.box.append(caption('在初态和终态之间插入 NEB 中间像（ASE，线性或 IDPP）。两端可取已打开的标签或文件；原子数和顺序'
                                '必须一致。结果开成轨迹标签，用“结构 · 显示”的“结构帧”播放。'))
        self.initial = EndState(self, '初态', 'initial')
        self.final = EndState(self, '终态', 'final')

        self.heading('插值')
        group = self.boxed()
        self.images = Gtk.SpinButton.new_with_range(1, MAX_IMAGES, 1)
        self.images.set_value(4)
        self.images.connect('value-changed', lambda *_: self.changed())
        self.row(group, '中间像数', self.images, subtitle='写入 01 … %02d；INCAR 的 IMAGES' % 4)
        self.images_row = group.get_row_at_index(0)
        self.method = dropdown([label for _, label in METHODS])
        self.method.connect('notify::selected', lambda *_: self.changed())
        self.row(group, '方法', self.method, subtitle='IDPP 避免原子穿越过近；线性是直接按坐标插值')
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label='插值')
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label='取消', sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)

        self.heading('保存选项')
        group = self.boxed()
        self.write_incar = Gtk.Switch(active=True)
        self.row(group, '写 INCAR', self.write_incar,
                 subtitle='复制初态（否则终态）旁的 INCAR 并加 NEB 参数和 IMAGES；没有则用 INCAR 预设')
        self.write_potcar = Gtk.Switch(active=True)
        self.row(group, '写 POTCAR', self.write_potcar, subtitle='按初态的元素，用本地 POTCAR 库和设置里的默认势')
        self.result_section('新建文件夹，写入 00 … NN/POSCAR（及 INCAR、POTCAR）',
                            note='端点文件按原样复制；取自标签的端点写的是标签当前帧。轨迹标签里的改动不会写进文件夹。')
        self.open_button.set_label('再开轨迹标签')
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
        self.images_row.set_subtitle('写入 01 … %02d；INCAR 的 IMAGES' % self.images.get_value_as_int())
        self.clear_result('请重新插值。')

    def request(self):
        from p4vasp.ase_neb import parameters
        initial, final = self.initial.source(), self.final.source()
        if self.initial.selected() == self.final.selected():
            raise ValueError('初态和终态是同一个来源；请选两个不同的结构。')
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
        return self.run(task, '正在用 ASE 插值 %d 个中间像（%s）…' % (
            request['images'], dict(METHODS)[request['method']]))

    def _finished(self, done, result, error):
        if error:
            error = chinese(error)
        return super()._finished(done, result, error)

    def built(self, result):
        (initial, initial_folder, initial_label), (final, final_folder, final_label) = self.pending
        self.sources = (initial, final, [folder for folder in (initial_folder, final_folder) if folder])
        self.labels = (initial_label, final_label)
        view = self.show_result(result, describe(result), 'NEB %s（%d 像）' % (result['formula'], len(result['images'])))
        if view is not None:
            self.set_status('已开成轨迹标签：%s → %s。逐帧检查后，用“保存到新文件夹…”写 00 … %s。' % (
                initial_label, final_label, result['folders'][-1]))

    def open_result(self):
        if self.result is None:
            return None
        folders = self.result['folders']
        try:
            contents = self.contents()
            structures = [structure_ops.parse_poscar(contents[folder+'/POSCAR']) for folder in folders]
        except Exception as error:
            self.set_status('读不了插值的结构：%s' % short_error(error), error=True)
            return None
        self.result_view = self.window.open_trajectory(
            structures, self.result_title, 'NEB 像 %s … %s（%d 帧）' % (folders[0], folders[-1], len(folders)),
            self.default_parent(), ('初态 %s' % folders[0], '终态 %s' % folders[-1]))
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
            incar_source = 'INCAR 预设（端点旁没有 INCAR）'
        elif incar is not None:
            incar_source = str(self.base_incar()[1])
        potcar = None
        if self.write_potcar.get_active():
            try:
                potcar = self.potcar()
            except (OSError, ValueError) as error:
                self.set_status('POTCAR：%s 请在设置里检查 POTCAR 库和默认势，或关掉“写 POTCAR”后保存。' % short_error(error),
                                error=True)
                return None
        contents = self.contents(incar, potcar['payload'] if potcar else None)

        def writer(parent, name):
            if potcar and Path(parent).expanduser().resolve().is_relative_to(potcar['library']):
                raise ValueError('请选 POTCAR 库以外的文件夹。')
            return write_folders(contents, parent, name)

        folders = self.result['folders']
        summary = '新建文件夹，写入 %s/POSCAR … %s/POSCAR%s%s。端点按原样复制。' % (
            folders[0], folders[-1], '、INCAR（%s）' % incar_source if incar else '',
            '、POTCAR（%s）' % '、'.join(r['name'] for r in potcar['records']) if potcar else '')

        def done(target):
            self.directory = target.parent
            message = self.saved_message(target, incar_source if incar else None, potcar)
            self.set_status(message)
            self.window.toast('已保存 %d 个像文件夹到 %s' % (len(folders), target), '打开 %s/POSCAR' % folders[1],
                              'win.open-recent', str(target/folders[1]/'POSCAR'))
        self.dialog = InputFolderDialog(self.window, '保存 NEB 像', 'neb', self.default_parent() or Path.cwd(),
                                        summary, writer, done)
        self.dialog.present(self.window)
        return self.dialog

    def saved_message(self, target, incar_source, potcar):
        images = len(self.result['images'])
        parts = ['已在 %s 写入 %d 个文件夹。' % (target, len(self.result['folders']))]
        parts.append('INCAR 来自 %s（IMAGES = %d）。' % (incar_source, images) if incar_source
                     else '请在 INCAR 里设 IMAGES = %d。' % images)
        if potcar:
            parts.append('POTCAR：%s · %s · 最大 ENMAX %.1f eV · %g 个价电子。' % (
                potcar['version'], '、'.join(r['name'] for r in potcar['records']), potcar['cutoff'],
                potcar['electrons']))
        missing = [name for name, present in (('INCAR', incar_source), ('KPOINTS', False), ('POTCAR', potcar))
                   if not present]
        parts.append('运行前请补上 %s。' % '、'.join(missing))
        return ''.join(parts)
