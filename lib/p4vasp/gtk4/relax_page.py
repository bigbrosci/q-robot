"""建模 · 预优化: relax a tab's structure with a machine-learned force field (`p4v relax`).

New in V2 (1.x has only the command line). The structure shown in the chosen tab is
relaxed in the background by bin/mlip_relax.py with the model's own environment
(`p4vasp.mlip_task`); the steps open as an unsaved trajectory tab (优化前 / 优化后 /
优化步), and 保存到新文件夹 writes the relaxed POSCAR, the input and the relax record.
Model energies are not VASP energies; the page says so.
"""
from io import StringIO
import re
import time

from p4vasp.gtk4 import GLib, Gtk
from p4vasp import structure_ops
from p4vasp.gtk4.crystal_pages import WorkerPage, dropdown, safe_name
from p4vasp.gtk4.model_panel import InputFolderDialog, caption, short_error
from p4vasp.mlip_task import DEVICES, MODELS, OPTIMIZERS, TASKS

MISSING = re.compile(r'install-mlip|no (mace|fairchem) installation|environment', re.I)
BACKENDS = {'mace': 'MACE', 'fairchem': 'FAIR Chemistry', 'emt': 'ASE'}


class RelaxPage(WorkerPage):
    """预优化: source tab, model, optimizer settings; 开始 runs p4v relax; trajectory tab; save folder."""
    title = 'AI 预优化'
    missing = MISSING

    def __init__(self, window):
        super().__init__(window)
        self._syncing = False
        self.views = []
        self.timer = None
        self.box.append(caption('用机器学习力场（MACE、Meta UMA）在本机快速预优化结构，得到 VASP 的初始结构（同命令行 p4v relax）。'
                                '力场能量不是 VASP 能量，只用优化后的结构；最终以 VASP 为准。'))

        self.heading('结构')
        self.source = Gtk.DropDown.new_from_strings([])
        self.source.connect('notify::selected', lambda *_: self._syncing or self.changed())
        self.box.append(self.source)
        self.box.append(caption('取这个标签当前显示的那一帧；POSCAR 里固定（F F F）的原子保持不动。'))

        self.heading('力场')
        group = self.boxed()
        self.model = dropdown([label for _, label in MODELS])
        self.model.connect('notify::selected', lambda *_: self.model_changed())
        self.row(group, '模型', self.model, subtitle='首次使用时自动下载模型')
        self.task_choice = dropdown([label for _, label in TASKS])
        self.task_choice.connect('notify::selected', lambda *_: self.changed())
        self.task_row = self.row(group, '任务（task）', self.task_choice, subtitle='UMA 需要：表面＋吸附物用 oc20，体相用 omat')
        self.device = dropdown(['自动', 'CPU', 'CUDA（NVIDIA GPU）'])
        self.device.connect('notify::selected', lambda *_: self.changed())
        self.row(group, '设备', self.device)

        self.heading('优化')
        group = self.boxed()
        self.fmax = self.entry('0.05', 6)
        self.row(group, 'fmax (eV/Å)', self.fmax, subtitle='只统计可移动原子')
        self.steps = self.entry('500', 6)
        self.row(group, '最多步数', self.steps)
        self.optimizer = dropdown(OPTIMIZERS)
        self.row(group, '优化器', self.optimizer)
        self.cell = Gtk.Switch()
        self.row(group, '同时优化晶胞', self.cell, subtitle='只用于体相（FrechetCellFilter）')
        self.single = Gtk.Switch()
        self.row(group, '只算单点', self.single, subtitle='只给能量和最大力，不优化、不开标签')
        for widget in (self.fmax, self.steps):
            widget.connect('changed', lambda *_: self.changed())
        for widget in (self.cell, self.single):
            widget.connect('notify::active', lambda *_: self.changed())
        self.optimizer.connect('notify::selected', lambda *_: self.changed())

        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label='开始预优化')
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label='取消', sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)
        self.result_section('新建文件夹，写入优化后的 POSCAR、原结构 POSCAR_initial、轨迹 relax_mlip.traj 和记录 relax_mlip.json',
                            note='保存的是力场优化后的结构；在轨迹标签里看到的任一帧也可以用“另存为 POSCAR…”（Ctrl+S）单独保存。')
        self.open_button.set_label('再开轨迹标签')
        window.tabs.connect('notify::n-pages', lambda *_: self.refresh_tabs())
        self.connect('map', lambda *_: self.refresh_tabs())
        self.model_changed()
        self.set_busy(False)

    # ---- inputs ------------------------------------------------------------------------
    def refresh_tabs(self):
        """Offer the open structure tabs; the current tab is chosen when nothing is."""
        from p4vasp.gtk4.structure_view import StructureView
        current = self.chosen_view()
        views, titles = [], []
        tabs = self.window.tabs
        for index in range(tabs.get_n_pages()):
            page = tabs.get_nth_page(index)
            child = page.get_child()
            if isinstance(child, StructureView):
                views.append(child)
                titles.append(page.get_title())
        if current not in views:
            current = self.window.current_view()
        self._syncing = True
        try:
            self.views = views
            self.source.set_model(Gtk.StringList.new(titles))
            self.source.set_selected(views.index(current) if current in views else Gtk.INVALID_LIST_POSITION)
        finally:
            self._syncing = False

    def chosen_view(self):
        index = self.source.get_selected()
        return self.views[index] if index < len(self.views) else None

    def model_changed(self):
        from p4vasp.mlip_launcher import backend_of
        self.task_row.set_visible(backend_of(MODELS[self.model.get_selected()][0]) == 'fairchem')
        self.changed()

    def changed(self):
        if hasattr(self, 'summary'):
            self.clear_result('请重新预优化。')

    def request(self):
        from p4vasp.mlip_task import options
        view = self.chosen_view()
        if view is None:
            raise ValueError('先打开或建一个结构标签，再选它。')
        request = options(MODELS[self.model.get_selected()][0], TASKS[self.task_choice.get_selected()][0],
                          self.fmax.get_text(), self.steps.get_text(), OPTIMIZERS[self.optimizer.get_selected()],
                          self.cell.get_active(), self.single.get_active(), DEVICES[self.device.get_selected()])
        stream = StringIO()
        self.window.frame_structure(view).write(stream, newformat=1)
        return request, stream.getvalue(), view

    # ---- worker ------------------------------------------------------------------------
    def set_busy(self, busy):
        self.build_button.set_sensitive(not busy)
        self.cancel_button.set_sensitive(busy)
        has_tab = self.result is not None and not self.result.get('mode', '').startswith('single')
        for button in (self.open_button, self.save_button):
            button.set_sensitive(not busy and has_tab)

    def build(self):
        from p4vasp.mlip_task import RelaxTask, install_target
        if self.task is not None:
            return None
        try:
            request, poscar, view = self.request()
        except ValueError as error:
            self.set_status(str(error), error=True)
            return None
        self.dependency = BACKENDS[request['backend']]
        self.install_script, self.install_args = 'install-mlip.sh', '%s --cpu' % install_target(request['backend'])
        self.source_title = view.document['title']
        self.source_folder = self.window._folder(view.document) if view.document['path'] else None
        if self.result is not None:
            self.discard()
            self.result = None
            self.summary.set_text('还没有结果。')
        self.started = time.monotonic()
        text = '正在用 %s %s（%s）…' % (request['model'], '算单点' if request['single'] else '预优化', self.source_title)
        task = self.run(RelaxTask(poscar, request, self.callback(self.built)), text)
        self.timer = GLib.timeout_add_seconds(1, self.tick, text)
        return task

    def tick(self, text):
        if self.task is None:
            self.timer = None
            return GLib.SOURCE_REMOVE
        self.set_status('%s已用 %d 秒；首次使用会先下载模型。' % (text, time.monotonic()-self.started))
        return GLib.SOURCE_CONTINUE

    def built(self, result):
        lines = ['%s · %d 个原子（%d 个固定）· %s（%s %s，%s）· %.1f 秒' % (
            result['formula'], result['natoms'], result['fixed_atoms'], result['model'], result['backend'],
            result.get('backend_version') or '', result['device'], result['seconds'])]
        if result['mode'] == 'single point':
            lines.append('单点：E = %.6f eV，最大力 %.4f eV/Å' % (result['e_eV'], result['fmax_eV_per_A']))
            self.result = result
            self.summary.set_text('\n'.join(lines+['力场能量不是 VASP 能量。']))
            self.set_busy(False)
            self.set_status('单点算完（没有写文件、没有开标签）。')
            return
        state = '已收敛' if result['converged'] else '未收敛'
        lines.append('%s：%d 步，E %.6f → %.6f eV，最大力 %.4f → %.4f eV/Å（目标 %g）' % (
            state, result['steps'], result['e_initial_eV'], result['e_final_eV'], result['fmax_initial_eV_per_A'],
            result['fmax_final_eV_per_A'], result['fmax_target_eV_per_A']))
        if result.get('cell_relaxed') and result.get('volume_A3'):
            lines.append('晶胞也已优化，体积 %.2f Å³' % result['volume_A3'])
        if len(result['frames']) < result['steps']+1:
            lines.append('轨迹较长，标签里均匀取了 %d 帧（含首末帧）。' % len(result['frames']))
        lines.append('力场能量不是 VASP 能量，只用优化后的结构。')
        view = self.show_result(result, '\n'.join(lines), '%s 预优化（%s）' % (self.source_title, result['model']))
        if view is not None:
            self.set_status('%s。轨迹已开成新标签；用“保存到新文件夹…”写出优化后的 POSCAR。' % (
                '已收敛' if result['converged'] else '没有在 %d 步内收敛，结构仍已写出' % result['steps']),
                error=not result['converged'])

    def open_result(self):
        if self.result is None or 'frames' not in self.result:
            return None
        try:
            structures = [structure_ops.parse_poscar(text) for text in self.result['frames']]
        except Exception as error:
            self.set_status('读不了优化轨迹：%s' % short_error(error), error=True)
            return None
        self.result_view = self.window.open_trajectory(
            structures, self.result_title, 'MLIP 优化步（%d 帧）' % len(structures), self.source_folder,
            ('优化前', '优化后'))
        return self.result_view

    def discard(self):
        """Remove the scratch folder of the previous result."""
        import shutil
        if self.result and self.result.get('folder'):
            shutil.rmtree(self.result['folder'], ignore_errors=True)

    def clear_result(self, text):
        if self.result is not None:
            self.discard()
        super().clear_result(text)

    def shutdown(self):
        super().shutdown()
        self.discard()

    # ---- output ------------------------------------------------------------------------
    def save(self):
        from p4vasp.ase_neb import write_folders
        from p4vasp.mlip_task import save_contents
        if self.result is None or 'frames' not in self.result:
            return None
        try:
            contents = save_contents(self.result)
        except OSError as error:
            self.set_status('临时结果已不在：%s 请重新预优化。' % short_error(error), error=True)
            return None
        name = '%s_mlip' % safe_name(self.source_title.split('/')[0] or 'structure')

        def done(target):
            self.directory = target.parent
            self.set_status('已在 %s 写入 POSCAR（优化后）、POSCAR_initial、relax_mlip.traj、relax_mlip.json。'
                            '加 INCAR、KPOINTS、POTCAR 后用 VASP 继续优化。' % target)
            self.window.toast('已保存预优化结果到 %s' % target, '打开 POSCAR', 'win.open-recent', str(target/'POSCAR'))
        self.dialog = InputFolderDialog(self.window, '保存预优化结果', name, self.directory or self.source_folder or GLib.get_home_dir(),
                                        '新建文件夹，写入优化后的 POSCAR、原结构 POSCAR_initial、轨迹和记录（%s）。' % self.result['model'],
                                        lambda parent, folder: write_folders(contents, parent, folder), done)
        self.dialog.present(self.window)
        return self.dialog
