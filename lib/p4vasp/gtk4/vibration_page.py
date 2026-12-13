"""分析 · 振动 (1.x Analysis › Vibrations: modes, animation, displacement, thermochemistry).

Decisions of 2026-12-13 (user: 按建议): the mode animation plays in a structure
tab (a trajectory of one period, so 显示 can also step it and 导出轨迹 saves
it), a displaced structure opens as a new unsaved tab, and thermochemistry runs
in the background. Reading the OUTCAR, the energy of another OUTCAR and the
thermochemistry stay in the 1.x ASE worker (`p4vasp.vibrations`), so the modes
and numbers are the same as 1.x; the result and replay script are saved with
`thermo_replay` as in 1.x.
"""
import math
import os
import re
from pathlib import Path

from p4vasp import vibrations
from p4vasp.gtk4 import Adw, Gio, GLib, Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage
from p4vasp.gtk4.model_panel import InstallHint, caption, short_error

FRAMES = 24          # animation frames per period
PERIOD = 1.5         # seconds per period (1.x default)
MODELS = (('harmonic', '谐振子（表面、吸附物）'), ('gas', '理想气体（孤立分子）'))
STATES = (('minimum', '极小点'), ('ts', '过渡态'))
GEOMETRIES = (('nonlinear', '非线性'), ('linear', '线性'), ('monatomic', '单原子'))
EV_TO_KJ_MOL = 1.602176634e-19*6.02214076e23/1000
MISSING = re.compile(r'install-science|unavailable|could not start|cannot start|no module', re.I)


def outcar_path(document):
    """The frequency OUTCAR of a document: the file itself, or OUTCAR beside it."""
    if not document.get('path'):
        raise ValueError('新建的结构没有计算文件。')
    path = Path(document['path'])
    if path.name.upper().startswith('OUTCAR'):
        return path
    if (path.parent/'OUTCAR').is_file():
        return path.parent/'OUTCAR'
    raise ValueError('振动分析要用频率计算的 OUTCAR（IBRION = 5/6，当前文件旁边没有 OUTCAR）。')


def mode_structures(data, mode_index, amplitude, count=FRAMES):
    """One period of a mode: positions + amplitude·sin(2πi/count)·vector (1.x animation)."""
    from io import StringIO
    from p4vasp.Structure import Structure
    mode = data['modes'][mode_index]
    frames = []
    for i in range(count):
        factor = amplitude*math.sin(2*math.pi*i/count)
        structure = Structure()
        structure.read(StringIO(data['poscar']))
        structure.setCartesian()
        for atom, (position, vector) in enumerate(zip(data['positions'], mode['vectors'])):
            structure[atom] = [position[j]+factor*vector[j] for j in range(3)]
        structure.comment = 'Mode %d animation %d/%d' % (mode['index'], i+1, count)
        frames.append(structure)
    return frames


def frequency_text(mode):
    return '%.2f%s cm⁻¹' % (mode['cm1'], ' i' if mode['imaginary'] else '')


def result_rows(result):
    """(label, equation, eV text, kJ/mol text) as the 1.x result table."""
    gas = result['request_settings']['model'] == 'gas'
    kind = result['kind']
    base = 'H' if gas else 'U'
    rows = (('electronic_energy_eV', '电子能 E', 'E_DFT'),
            ('ZPE_eV', '零点能 ZPE', '½ Σ hν'),
            ('U_eV', '内能 U', 'E + ZPE + U_th' if gas else 'E + ZPE + U_v'),
            ('H_eV', '焓 H', 'U + k_B T' if gas else '—'),
            ('S_eV_per_K', '熵 S（每 K）', 'Σ S_i' if gas else 'S_v'),
            ('TS_eV', 'T × S', 'T × S'),
            ('correction_eV', '校正 Δ' + kind, base + ' − E − TS'),
            ('free_energy_eV', ('吉布斯自由能 ' if kind == 'G' else '亥姆霍兹自由能 ') + kind, base + ' − TS'))
    table = []
    for key, label, equation in rows:
        value = result[key]
        if key == 'free_energy_eV' and result['electronic_energy_eV'] is None:
            value = None
        form = '%.8f' if key == 'S_eV_per_K' else '%.6f'
        unit = (' eV/K', ' kJ/(mol·K)') if key == 'S_eV_per_K' else (' eV', ' kJ/mol')
        table.append((label, equation, '—' if value is None else form % value + unit[0],
                      '—' if value is None else form % (value*EV_TO_KJ_MOL) + unit[1]))
    return table


class VibrationPage(AnalysisPage):
    title = '振动模式与热化学'
    key = 'vibrations'
    plot_key = ''
    intro = ('读频率计算的 OUTCAR（IBRION = 5/6），和 1.x 的 Vibrations 相同：点一个模式就在结构标签里循环播放；'
             '虚频可以把结构沿模式推一下开成新标签；热化学在后台用 ASE 算。')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.task = None
        self.thermo = None
        self.mode = None
        self.animation = None      # (view, document) of the animation tab
        self.timer = None
        self.frame = 0
        self.energy_source = None
        self.hint = InstallHint('ASE', 'install-science.sh')
        self.hint.set_visible(False)
        self.box.append(self.hint)

        self.heading('模式')
        self.mode_note = caption('')
        self.box.append(self.mode_note)
        self.modes = self.boxed()

        self.heading('动画')
        group = self.boxed()
        self.play_button = Gtk.ToggleButton(icon_name='media-playback-start-symbolic', tooltip_text='播放 / 暂停')
        self.play_button.connect('toggled', lambda *_: self.play_toggled())
        self.row(group, '在结构标签里播放', self.play_button, subtitle='点上面的模式也会开始播放')
        self.amplitude = Gtk.SpinButton.new_with_range(.1, 10, .1)
        self.amplitude.set_digits(1)
        self.amplitude.set_value(1)
        self.amplitude.connect('value-changed', lambda *_: self.mode is not None and self.animate(self.mode))
        self.row(group, '振幅 ×', self.amplitude, subtitle='乘在模式位移矢量上，只为看清楚，无量纲')

        self.heading('位移结构')
        group = self.boxed()
        self.scale = Gtk.SpinButton.new_with_range(-1, 1, .1)
        self.scale.set_digits(1)
        self.row(group, '比例 × 模式矢量', self.scale, subtitle='−1 到 1；只对虚频（沿反应坐标推出过渡态）')
        self.displace_button = Gtk.Button(label='在新标签打开位移结构')
        self.displace_button.connect('clicked', lambda *_: self.open_displaced())
        self.box.append(self.displace_button)

        self.heading('热化学')
        group = self.boxed()
        self.model = Gtk.DropDown.new_from_strings([label for _, label in MODELS])
        self.model.connect('notify::selected', lambda *_: self.model_changed())
        self.row(group, '模型', self.model)
        self.state = Gtk.DropDown.new_from_strings([label for _, label in STATES])
        self.state.connect('notify::selected', lambda *_: self.invalidate())
        self.row(group, '驻点', self.state, subtitle='只是标签；虚频一律不计入')
        self.temperature = Gtk.Entry(text='298.15', width_chars=9)
        self.row(group, '温度（K）', self.temperature)
        self.pressure = Gtk.Entry(text='101325', width_chars=9)
        self.gas_rows = [self.row(group, '压强（Pa）', self.pressure)]
        self.geometry = Gtk.DropDown.new_from_strings([label for _, label in GEOMETRIES])
        self.geometry.connect('notify::selected', lambda *_: self.propose_modes())
        self.gas_rows.append(self.row(group, '分子几何', self.geometry))
        self.spin = Gtk.Entry(text='0', width_chars=9)
        self.gas_rows.append(self.row(group, '自旋 S', self.spin, subtitle='不是多重度：O₂ 三重态填 1'))
        self.symmetry = Gtk.Entry(text='1', width_chars=9)
        self.gas_rows.append(self.row(group, '对称数 σ', self.symmetry))
        line = Gtk.Box(spacing=4)
        self.energy = Gtk.Entry(width_chars=12, hexpand=True, placeholder_text='空着只算校正')
        self.energy_button = Gtk.Button(label='取其他 OUTCAR…', tooltip_text='读另一个 OUTCAR 最后一个离子步的能量')
        self.energy_button.connect('clicked', lambda *_: self.choose_energy())
        line.append(self.energy)
        line.append(self.energy_button)
        self.row(group, '电子能 E（eV）', line)
        for entry in (self.temperature, self.pressure, self.spin, self.symmetry, self.energy):
            entry.connect('changed', lambda *_: self.invalidate())
        self.box.append(caption('低于 50 cm⁻¹ 的实频按 50 cm⁻¹ 计；虚频全部不计入（同 1.x）。'))
        buttons = Gtk.Box(spacing=6)
        self.compute_button = Gtk.Button(label='计算热化学', hexpand=True)
        self.compute_button.add_css_class('suggested-action')
        self.compute_button.connect('clicked', lambda *_: self.compute())
        self.cancel_button = Gtk.Button(label='取消', sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        buttons.append(self.compute_button)
        buttons.append(self.cancel_button)
        self.box.append(buttons)
        self.status = caption('')
        self.status.set_selectable(True)
        self.box.append(self.status)
        self.conditions = caption('')
        self.box.append(self.conditions)
        self.results = self.boxed()
        self.save_button = Gtk.Button(label='保存结果与 Python 脚本…')
        self.save_button.connect('clicked', lambda *_: self.save_dialog())
        self.box.append(self.save_button)
        self.model_changed()
        self.show_result(None)
        self.controls()

    # ---- data -----------------------------------------------------------------
    def read(self, document):
        path = outcar_path(document)
        return vibrations.load(path), str(path)

    def _read(self, document, result, error):
        if error is not None and document is self.loading:
            self.hint.set_visible(bool(MISSING.search(str(error))))
        return super()._read(document, result, error)

    def set_ready(self, ready):
        self.controls()

    def cleared(self):
        self.stop()
        self.mode = None
        self.show_modes()
        self.show_result(None)
        self.mode_note.set_text('')
        self.controls()

    def loaded(self):
        super().loaded()
        self.hint.set_visible(False)
        data = self.data
        imaginary = sum(m['imaginary'] for m in data['modes'])
        self.mode_note.set_text('%d 个模式（%d 个虚频）；%s；质量：%s。%s' % (
            len(data['modes']), imaginary, data['vector_convention'], data['mass_source'], ' '.join(data['warnings'])))
        self.apply_energy(data.get('electronic_energy_source'))
        self.mode = None
        self.show_modes()
        self.propose_modes()
        self.show_result(None)
        self.controls()

    def show_modes(self):
        while (row := self.modes.get_row_at_index(0)) is not None:
            self.modes.remove(row)
        self.checks = []
        if self.data is None:
            self.row(self.modes, '没有模式')
            return
        for index, mode in enumerate(self.data['modes']):
            row = Adw.ActionRow(title='模式 %d' % mode['index'], subtitle=frequency_text(mode)+('（虚频）' if mode['imaginary'] else ''),
                                activatable=True)
            check = Gtk.CheckButton(active=not mode['imaginary'] and mode['cm1'] > 0, valign=Gtk.Align.CENTER,
                                    sensitive=not mode['imaginary'], tooltip_text='计入理想气体热化学')
            check.connect('toggled', lambda *_: (self.invalidate(), self.update_count()))
            check.set_visible(self.model_key() == 'gas')
            row.add_prefix(check)
            if mode['imaginary']:
                row.add_css_class('error')
            row.connect('activated', lambda r, i=index: self.select_mode(i))
            self.modes.append(row)
            self.checks.append(check)

    def controls(self):
        ready = self.data is not None
        busy = self.task is not None
        imaginary = ready and self.mode is not None and self.data['modes'][self.mode]['imaginary']
        self.play_button.set_sensitive(ready)
        self.scale.set_sensitive(imaginary)
        self.displace_button.set_sensitive(imaginary)
        for widget in (self.compute_button, self.energy_button):
            widget.set_sensitive(ready and not busy)
        self.cancel_button.set_sensitive(busy)
        self.save_button.set_sensitive(self.thermo is not None and not busy)

    # ---- animation ----------------------------------------------------------------
    def select_mode(self, index):
        self.mode = index
        self.scale.set_value(0)
        self.controls()
        self.animate(index)
        self.play_button.set_active(True)

    def animate(self, index):
        """Open (or refill) the animation tab with one period of the mode."""
        from p4vasp.gtk4 import documents
        mode = self.data['modes'][index]
        frames = mode_structures(self.data, index, self.amplitude.get_value())
        title = '%s · 振动' % self.document['title']
        document = documents.new_trajectory(frames, title, '模式 %d（%s）' % (mode['index'], frequency_text(mode)),
                                            os.path.dirname(self.path), ('平衡结构', '平衡结构'))
        document['modified'] = False  # nothing to save: the OUTCAR has it
        document['analysis_source'] = self.document
        view = self.animation_view()
        if view is None:
            view = self.window.add_document(document)  # selects the new tab
            self.same_zoom(view)
        else:
            view.document = document
            page = self.window.tabs.get_page(view)
            page.set_title(title)
        self.animation = view
        self.frame = 0
        self.show_animation_frame()
        self.window.refresh_panel()
        self.window.set_status('模式 %d：%s，振幅 × %g。暂停后可在“结构 · 显示”里逐帧看，或导出轨迹。' % (
            mode['index'], frequency_text(mode), self.amplitude.get_value()))
        return view

    def same_zoom(self, view):
        """Zoom of the calculation's own structure tab (a molecule in a big box stays visible)."""
        source = self.window.structure_view_of(self.document)
        if source is not None:
            view.default_zoom, view.zoom = source.default_zoom, source.zoom
        view.queue_draw()

    def animation_view(self):
        view = self.animation
        tabs = self.window.tabs
        if view is None or not any(tabs.get_nth_page(i).get_child() is view for i in range(tabs.get_n_pages())):
            self.animation = None
            return None
        return view

    def show_animation_frame(self):
        from p4vasp.gtk4 import documents
        view = self.animation_view()
        if view is None:
            return False
        view.frame = ('sequence', self.frame)
        view.show_frame(documents.frame_data(view.document, 'sequence', self.frame))
        return True

    def play_toggled(self):
        if self.play_button.get_active():
            if self.data is None:
                self.play_button.set_active(False)
                return
            if self.animation_view() is None:
                self.mode = self.mode or 0
                self.animate(self.mode)
                self.controls()
            self.play_button.set_icon_name('media-playback-pause-symbolic')
            if self.timer is None:
                self.timer = GLib.timeout_add(int(PERIOD*1000/FRAMES), self.tick)
        else:
            self.play_button.set_icon_name('media-playback-start-symbolic')
            if self.timer is not None:
                GLib.source_remove(self.timer)
                self.timer = None

    def tick(self):
        if self.animation_view() is None:
            self.timer = None
            self.play_button.set_active(False)
            return GLib.SOURCE_REMOVE
        self.frame = (self.frame+1) % FRAMES
        self.show_animation_frame()
        return GLib.SOURCE_CONTINUE

    def stop(self):
        if self.play_button.get_active():
            self.play_button.set_active(False)

    def open_displaced(self):
        if self.mode is None:
            return None
        scale = round(self.scale.get_value(), 1)
        try:
            structure = vibrations.displaced_structure(self.data, self.mode, scale)
        except ValueError as error:
            self.window.toast(str(error))
            return None
        self.stop()
        name = 'POSCAR_mode%03d_s%+.1f' % (self.data['modes'][self.mode]['index'], scale)
        from p4vasp.gtk4 import documents
        document = documents.new_document(structure, name, os.path.dirname(self.path))
        document['analysis_source'] = self.document  # before the tab is selected: the page keeps its data
        view = self.window.add_document(document)
        self.same_zoom(view)
        self.window.set_status('已在新标签打开 %s（未保存）：模式 %d 的位移 × %+.1f。用“另存为 POSCAR…”（Ctrl+S）保存。' % (
            name, self.data['modes'][self.mode]['index'], scale))
        return view

    # ---- thermochemistry ------------------------------------------------------------
    def model_key(self):
        return MODELS[self.model.get_selected()][0]

    def model_changed(self):
        gas = self.model_key() == 'gas'
        for row in self.gas_rows:
            row.set_visible(gas)
        for check in getattr(self, 'checks', []):
            check.set_visible(gas)
        if gas:
            self.propose_modes()
        self.invalidate()
        self.update_count()

    def needed_modes(self):
        return vibrations.gas_mode_count(self.data, GEOMETRIES[self.geometry.get_selected()][0])

    def propose_modes(self):
        """Gas: tick the highest real modes, as many as the geometry needs (1.x gas dialog)."""
        if self.data is None or not getattr(self, 'checks', None):
            return
        modes = self.data['modes']
        real = sorted((i for i, m in enumerate(modes) if not m['imaginary'] and m['cm1'] > 0),
                      key=lambda i: modes[i]['cm1'], reverse=True)
        chosen = set(real[:self.needed_modes()])
        for i, check in enumerate(self.checks):
            check.set_active(i in chosen)
        self.update_count()

    def update_count(self):
        if self.data is None or self.model_key() != 'gas':
            return
        chosen = sum(check.get_active() for check in self.checks)
        self.status.set_text('理想气体：已勾选 %d 个模式，%s分子需要 %d 个（平动、转动要排除）。' % (
            chosen, dict(GEOMETRIES)[GEOMETRIES[self.geometry.get_selected()][0]], self.needed_modes()))

    def apply_energy(self, record):
        self.energy_source = record
        self.energy.set_text('' if record is None else repr(float(record['value_eV'])))
        if record is None:
            self.energy.set_tooltip_text('OUTCAR 里没有第一个离子步的能量：手填，或取其他 OUTCAR。')
        else:
            step = '第一个离子步' if record['ionic_step'] == 1 else '最后一个离子步'
            self.energy.set_tooltip_text('取自%s：%s\n%s\n可以改。' % (step, record['quantity'], record['path']))

    def request(self):
        modes = self.data['modes']
        gas = self.model_key() == 'gas'
        try:
            temperature = float(self.temperature.get_text())
            pressure = float(self.pressure.get_text()) if gas else 101325.
            if not (math.isfinite(temperature) and temperature > 0 and math.isfinite(pressure) and pressure > 0):
                raise ValueError
        except ValueError:
            raise ValueError('温度和压强要填正数。') from None
        text = self.energy.get_text().strip()
        if text:
            try:
                float(text)
            except ValueError:
                raise ValueError('电子能要填数字（eV），或空着只算校正。') from None
        if gas:
            try:
                spin, symmetry = float(self.spin.get_text()), int(self.symmetry.get_text())
                if spin < 0 or abs(2*spin-round(2*spin)) > 1e-8 or symmetry < 1:
                    raise ValueError
            except ValueError:
                raise ValueError('自旋 S 要填 0、0.5、1 …，对称数要填正整数。') from None
            selected = [i for i, check in enumerate(self.checks) if check.get_active()]
            if len(selected) != self.needed_modes():
                raise ValueError('理想气体要正好勾选 %d 个模式（现在 %d 个）。' % (self.needed_modes(), len(selected)))
        else:
            selected = [i for i, m in enumerate(modes) if not m['imaginary'] and m['cm1'] > 0]
        request = dict(action='thermo', data=self.data, selected=selected, model=self.model_key(),
                       state=STATES[self.state.get_selected()][0], geometry=GEOMETRIES[self.geometry.get_selected()][0],
                       confirm_exclusions=gas, temperature=self.temperature.get_text().strip(),
                       pressure=self.pressure.get_text().strip(), symmetry=self.symmetry.get_text().strip(),
                       spin=self.spin.get_text().strip(), energy=text)
        provenance = None
        if text:
            provenance = {'reader': 'manual'}
            if self.energy_source and float(text) == self.energy_source['value_eV']:
                provenance = self.energy_source
        request['energy_source'] = provenance
        return request

    def compute(self):
        if self.data is None or self.task is not None:
            return None
        try:
            request = self.request()
        except ValueError as error:
            self.set_status(str(error), error=True)
            return None
        self.show_result(None)
        return self.start(request, 'thermo', '正在后台计算热化学…')

    def choose_energy(self):
        dialog = Gtk.FileDialog(title='取能量的 OUTCAR（最后一个离子步）', modal=True)
        dialog.set_initial_folder(Gio.File.new_for_path(os.path.dirname(self.path)))

        def done(dialog, result):
            try:
                target = dialog.open_finish(result)
            except GLib.Error:
                return
            if target is not None and target.get_path():
                self.read_energy(target.get_path())
        dialog.open(self.window, None, done)
        self.energy_dialog = dialog
        return dialog

    def read_energy(self, path):
        return self.start(dict(action='energy', path=str(path), step='last'), 'energy', '正在读最后一个离子步的能量…')

    def start(self, request, kind, text):
        task = vibrations.task(request, lambda result, error: GLib.idle_add(self._finished, task, kind, result, error))
        self.task = task
        self.set_status(text)
        self.controls()
        task.start()
        return task

    def _finished(self, task, kind, result, error):
        if self.task is not task:
            return GLib.SOURCE_REMOVE
        self.task = None
        if error:
            self.hint.set_visible(bool(MISSING.search(error)))
            self.set_status('没能完成：%s' % error, error=True)
        elif kind == 'energy':
            self.apply_energy(result)
            self.set_status('电子能已换成所选 OUTCAR 最后一个离子步的能量；模式不变。')
        else:
            self.show_result(result)
            GLib.timeout_add(100, self.reveal_result)  # after the table is laid out
            self.set_status('热化学算好了（ASE %s）。%s' % (result['ase_version'], ' '.join(result['warnings'])))
        self.controls()
        return GLib.SOURCE_REMOVE

    def cancel(self):
        if self.task is not None:
            self.task.cancel()
            self.task = None
            self.set_status('已取消。')
        self.controls()

    def shutdown(self):
        if self.task is not None:
            self.task.cancel()
            self.task = None
        if self.timer is not None:
            GLib.source_remove(self.timer)
            self.timer = None

    def invalidate(self):
        if getattr(self, 'thermo', None) is not None:
            self.show_result(None)
            self.controls()

    def set_status(self, text, error=False):
        self.status.set_text(text)
        (self.status.add_css_class if error else self.status.remove_css_class)('error')

    def show_result(self, result):
        self.thermo = result
        while (row := self.results.get_row_at_index(0)) is not None:
            self.results.remove(row)
        if result is None:
            self.conditions.set_text('')
            self.row(self.results, '还没有结果', subtitle='选模型后点“计算热化学”')
            return
        settings = result['request_settings']
        text = 'T = %g K' % result['temperature_K']
        if result['pressure_Pa'] is not None:
            text += '，P = %g Pa，%s，S = %s，σ = %s' % (result['pressure_Pa'], dict(GEOMETRIES)[settings['geometry']],
                                                     settings['spin'], settings['symmetry'])
        text += '；计入模式 %s' % ' '.join(map(str, result['selected_modes']))
        self.conditions.set_text(text)
        for label, equation, ev, molar in result_rows(result):
            value = Gtk.Label(label='%s\n%s' % (ev, molar), justify=Gtk.Justification.RIGHT, selectable=True, xalign=1)
            row = self.row(self.results, label, value, subtitle=equation)
            if label.startswith('校正'):
                row.add_css_class('accent')

    def reveal_result(self):
        """Scroll the page down to the result table (1.x reveal_result)."""
        adjustment = self.get_first_child().get_vadjustment()
        adjustment.set_value(adjustment.get_upper()-adjustment.get_page_size())
        return GLib.SOURCE_REMOVE

    def save_dialog(self):
        dialog = Gtk.FileDialog(title='保存热化学结果（.json）与重放脚本（.py）', modal=True,
                                initial_name='thermochemistry.json')
        dialog.set_initial_folder(Gio.File.new_for_path(os.path.dirname(self.path)))

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return
            if target is not None and target.get_path():
                self.save(target.get_path())
        dialog.save(self.window, None, done)
        self.file_dialog = dialog
        return dialog

    def save(self, path):
        from p4vasp.thermo_replay import save_thermochemistry
        try:
            report, script = save_thermochemistry(path, self.data, self.thermo)
        except FileExistsError:
            self.window.toast('没有覆盖：%s 或同名 .py 已存在，换个文件名。' % os.path.basename(path))
            return False
        except Exception as error:
            self.window.toast('没能保存：%s' % short_error(error))
            return False
        self.window.toast('已保存 %s 和 %s（python %s 可重算，需要 ASE）' % (report, script, script.name))
        return True
