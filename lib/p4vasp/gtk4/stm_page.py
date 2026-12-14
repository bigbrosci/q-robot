"""分析 · STM (1.x Analysis › STM), two-dimensional.

Decisions of 2026-12-13 (user: 按建议): V2 first shows STM as a 2D image in a
plot tab in the centre (the 3D view waits for phase 3). The image uses the same
constant-height plane and constant-current search as 1.x (`p4vasp.stm_data`),
the 1.x grey scale with its lower / upper limits, contrast functions and
inversion, and repeats the cell n1 × n2 times on the true (skewed) cell. The
atoms of the top layer can be drawn on it. Zoom, pan, export (PNG / SVG / PDF,
CSV of the grid) and the value under the pointer come from the plot tab.
"""
import os

from p4vasp import plot_model, stm_data
from p4vasp.gtk4 import Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage
from p4vasp.gtk4.model_panel import caption

MODES = (('current', '恒流（等密度面的高度）'), ('height', '恒高（一个网格平面上的密度）'))
DIRECTIONS = (('X', '沿 a（X）'), ('Y', '沿 b（Y）'), ('Z', '沿 c（Z）'))
INTERPOLATIONS = (('linear', '线性'), ('cubic', '三次'))
TIP_GAP = 2.0  # Å above the highest atom: first constant-height plane


def charge_files(folder):
    """PARCHG files of a folder (PARCHG first, then PARCHG.* and PARCHG_SMOOTH, sorted)."""
    try:
        names = sorted(name for name in os.listdir(folder) if name.upper().startswith('PARCHG')
                       and os.path.isfile(os.path.join(folder, name)))
    except OSError:
        return []
    return sorted(names, key=lambda name: (name != 'PARCHG', name))


def spin(low, high, step, value, digits=0):
    button = Gtk.SpinButton.new_with_range(low, high, step)
    button.set_digits(digits)
    button.set_value(value)
    return button


class StmPage(AnalysisPage):
    title = 'STM（二维）'
    key = plot_key = 'stm'
    intro = ('部分电荷密度 PARCHG 的 STM 图，和 1.x 的 STM 相同：恒流取等密度面的高度，恒高取一个网格平面上的密度；'
             '图在中间的新标签里，滚轮缩放、拖动平移，指针处显示数值。三维 STM 放在阶段 3。')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.file_name = None
        self.isovalue = 0.
        self.cache = {}
        self.colors = {}
        self.last_axes = None
        self.heading('数据')
        group = self.boxed()
        self.file = Gtk.DropDown.new_from_strings([])
        self.file.connect('notify::selected', lambda *_: self.choose_file())
        self.row(group, '文件', self.file)
        self.mode = Gtk.DropDown.new_from_strings([label for _, label in MODES])
        self.mode.connect('notify::selected', lambda *_: self.mode_changed())
        self.row(group, '模式', self.mode)
        self.direction = Gtk.DropDown.new_from_strings([label for _, label in DIRECTIONS])
        self.direction.set_selected(2)
        self.direction.connect('notify::selected', lambda *_: self.direction_changed())
        self.row(group, '针尖方向', self.direction)

        self.current_group = self.boxed()
        self.iso_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 100, 1)
        self.iso_scale.set_size_request(150, -1)
        self.iso_scale.set_draw_value(False)
        self.iso_scale.connect('value-changed', lambda *_: self.iso_from_scale())
        self.iso_entry = Gtk.Entry(width_chars=10, tooltip_text='等值密度；回车确认')
        self.iso_entry.connect('activate', lambda *_: self.iso_from_entry())
        self.row(self.current_group, '等值密度', self.iso_scale, self.iso_entry,
                 subtitle='滑块同 1.x：σ·exp(−0.15·s)，σ 为整个文件的标准差')
        self.interpolation = Gtk.DropDown.new_from_strings([label for _, label in INTERPOLATIONS])
        self.interpolation.connect('notify::selected', lambda *_: self.redraw())
        self.row(self.current_group, '高度插值', self.interpolation)

        self.height_group = self.boxed()
        self.plane_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 1, 1)
        self.plane_scale.set_size_request(150, -1)
        self.plane_scale.set_draw_value(False)
        self.plane_scale.connect('value-changed', lambda *_: (self.update_plane_label(), self.redraw()))
        self.plane_label = caption('')
        self.plane_label.set_wrap(False)
        self.row(self.height_group, '针尖高度', self.plane_scale, self.plane_label)

        self.heading('显示')
        group = self.boxed()
        self.auto = Gtk.Switch(active=True)
        self.auto.connect('notify::active', lambda *_: (self.update_limits_sensitive(), self.redraw()))
        self.row(group, '范围取图的最小–最大', self.auto)
        self.lo_entry = Gtk.Entry(width_chars=10)
        self.hi_entry = Gtk.Entry(width_chars=10)
        for entry in (self.lo_entry, self.hi_entry):
            entry.connect('activate', lambda *_: self.redraw())
        self.row(group, '下限 / 上限', self.lo_entry, self.hi_entry, subtitle='关掉上面的开关后可改；回车确认')
        self.contrast = Gtk.DropDown.new_from_strings([label for _, label in plot_model.CLAMPS])
        self.contrast.connect('notify::selected', lambda *_: self.redraw())
        self.row(group, '对比度函数', self.contrast)
        self.inverse = Gtk.Switch()
        self.inverse.connect('notify::active', lambda *_: self.redraw())
        self.row(group, '反色', self.inverse)
        self.repeat1, self.repeat2 = spin(1, 20, 1, 2), spin(1, 20, 1, 2)
        for button in (self.repeat1, self.repeat2):
            button.connect('value-changed', lambda *_: self.redraw())
        self.row(group, '重复晶胞', self.repeat1, Gtk.Label(label='×'), self.repeat2)
        self.atoms_switch = Gtk.Switch(active=True)
        self.atoms_switch.connect('notify::active', lambda *_: self.redraw())
        self.depth = spin(0, 20, 0.1, 1.0, 1)
        self.depth.connect('value-changed', lambda *_: self.redraw())
        self.row(group, '画出表层原子', self.atoms_switch, subtitle='最高原子以下这个厚度内的原子（Å）')
        self.row(group, '表层厚度（Å）', self.depth)

        self.heading('后处理')
        group = self.boxed()
        self.upsample = spin(1, 4, 1, 1)
        self.upsample.connect('value-changed', lambda *_: self.redraw())
        self.row(group, '插值倍数', self.upsample, subtitle='周期三次插值，每格分成几份（1 = 不插值）')
        self.sigma = spin(0, 3, 0.05, 0, 2)
        self.sigma.connect('value-changed', lambda *_: self.redraw())
        self.row(group, '高斯平滑 σ（Å）', self.sigma, subtitle='0 = 不平滑；在图的平面内平滑')

        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        self.draw_button = Gtk.Button(label='画图')
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        self.box.append(self.draw_button)
        self.mode_changed(redraw=False)
        self.update_limits_sensitive()

    # ---- data ---------------------------------------------------------------
    def folder_of(self, document):
        if not document.get('path'):
            raise ValueError('新建的结构没有计算文件。')
        return os.path.dirname(document['path'])

    def read(self, document):
        folder = self.folder_of(document)
        names = charge_files(folder)
        if not names:
            raise ValueError('STM 要用部分电荷密度 PARCHG（LPARD = .TRUE.，当前文件旁边没有）。')
        name = self.file_name if self.file_name in names else names[0]
        volume = stm_data.read(os.path.join(folder, name))
        volume['files'] = names
        return volume, os.path.join(folder, name)

    def choose_file(self):
        model = self.file.get_model()
        index = self.file.get_selected()
        if self.data is None or model is None or index >= model.get_n_items():
            return
        name = model.get_string(index)
        if name != os.path.basename(self.path):
            self.file_name = name
            self.load(force=True)

    def set_ready(self, ready):
        self.draw_button.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')
        self.cache = {}

    def loaded(self):
        super().loaded()
        self.cache = {}
        files = self.data.get('files', [os.path.basename(self.path)])
        current = os.path.basename(self.path)
        if [self.file.get_model().get_string(i) for i in range(self.file.get_model().get_n_items())] != files:
            self.file.set_model(Gtk.StringList.new(files))
        if current in files:
            self.file.set_selected(files.index(current))
        self.direction_changed(redraw=False)
        self.iso_from_scale(redraw=False)
        self.update_summary()

    # ---- controls -----------------------------------------------------------
    def axis(self):
        return self.direction.get_selected()

    def mode_key(self):
        return MODES[self.mode.get_selected()][0]

    def mode_changed(self, redraw=True):
        current = self.mode_key() == 'current'
        self.current_group.set_visible(current)
        self.height_group.set_visible(not current)
        if redraw:
            self.redraw()

    def direction_changed(self, redraw=True):
        """New tip direction: plane slider over its planes, starting TIP_GAP Å above the top atom."""
        if self.data is None:
            return
        axis = self.axis()
        planes = self.data['grid'][axis]
        length = stm_data.frame(self.data, axis)['length']
        start = int(round((stm_data.top_height(self.data, axis)+TIP_GAP)/length*planes)) % planes
        self.plane_scale.set_range(0, planes-1)
        self.plane_scale.set_value(start)
        self.update_plane_label()
        if redraw:
            self.redraw()

    def update_plane_label(self):
        if self.data is None:
            self.plane_label.set_text('')
            return
        axis, n = self.axis(), self.plane()
        length = stm_data.frame(self.data, axis)['length']
        self.plane_label.set_text('%.2f Å（平面 %d）' % (n*length/self.data['grid'][axis], n))

    def plane(self):
        return int(round(self.plane_scale.get_value()))

    def iso_from_scale(self, redraw=True):
        if self.data is None:
            return
        self.isovalue = stm_data.isovalue(self.data, self.iso_scale.get_value())
        self.iso_entry.set_text('%.4g' % self.isovalue)
        if redraw:
            self.redraw()

    def iso_from_entry(self):
        try:
            value = float(self.iso_entry.get_text())
        except ValueError:
            self.window.toast('等值密度要填数字。')
            return
        self.isovalue = value
        self.redraw()

    def update_limits_sensitive(self):
        for entry in (self.lo_entry, self.hi_entry):
            entry.set_sensitive(not self.auto.get_active())

    def redraw(self):
        if self.data is not None:
            self.update_plot(select=False)

    # ---- image --------------------------------------------------------------
    def values(self):
        """(values, label, description) of the current settings, cached."""
        axis, mode = self.axis(), self.mode_key()
        cubic = INTERPOLATIONS[self.interpolation.get_selected()][0] == 'cubic'
        upsample, sigma = int(self.upsample.get_value()), round(self.sigma.get_value(), 3)
        key = (axis, mode, self.isovalue if mode == 'current' else self.plane(), cubic, upsample, sigma)
        if key not in self.cache:
            if mode == 'current':
                raw, found = stm_data.current_plane(self.data, axis, self.isovalue, cubic=cubic, with_found=True)
                label = '高度 (Å)'
                what = '恒流，等值密度 %.4g（%s插值，从真空平面 %d 往下找）' % (
                    self.isovalue, '三次' if cubic else '线性', stm_data.vacuum_plane(self.data, axis))
                if not found.all():
                    what += '；%d 个点找不到这么大的密度，高度记为 0，可把等值密度调小' % (found.size-int(found.sum()))
            else:
                raw = stm_data.height_plane(self.data, axis, self.plane())
                label = '密度（文件原值）'
                what = '恒高，%s' % self.plane_label.get_text()
            geometry = stm_data.frame(self.data, axis)
            values = stm_data.smooth(stm_data.upsample(raw, upsample), geometry['u'], geometry['v'], sigma)
            self.cache = {key: (values, label, what)}  # one entry: the grid can be large
        return self.cache[key]

    def limits(self, values):
        low, high = float(values.min()), float(values.max())
        if self.auto.get_active():
            self.lo_entry.set_text('%.6g' % low)
            self.hi_entry.set_text('%.6g' % high)
            return low, high
        try:
            return float(self.lo_entry.get_text()), float(self.hi_entry.get_text())
        except ValueError:
            raise ValueError('下限和上限要填数字。')

    def color(self, symbol):
        if symbol not in self.colors:
            color = (0.8, 0.8, 0.8)
            try:
                from p4vasp.util import getAtomtypes
                record = getAtomtypes().getRecordForElement(symbol)
                if record is not None:
                    color = (record.red, record.green, record.blue)
            except Exception:  # a missing table keeps grey markers
                pass
            self.colors[symbol] = color
        return self.colors[symbol]

    def atom_series(self, image):
        if not self.atoms_switch.get_active():
            return []
        found = stm_data.atoms(self.data, self.axis(), self.depth.get_value())
        (ux, uy), (vx, vy) = image.u, image.v
        n1, n2 = image.repeat
        series = []
        for symbol in dict.fromkeys(atom[0] for atom in found):
            xs, ys = [], []
            for name, x, y, _ in found:
                if name == symbol:
                    for a in range(n1):
                        for b in range(n2):
                            xs.append(x+a*ux+b*vx)
                            ys.append(y+a*uy+b*vy)
            series.append(plot_model.Series(symbol, xs, ys, color=self.color(symbol), line=False, marker=5))
        return series

    def keep_view(self):
        axes = (self.axis(), int(self.repeat1.get_value()), int(self.repeat2.get_value()))
        same, self.last_axes = axes == self.last_axes, axes
        return same

    def make_plot(self):
        values, label, what = self.values()
        low, high = self.limits(values)
        geometry = stm_data.frame(self.data, self.axis())
        image = plot_model.Image(values, geometry['u'], geometry['v'],
                                 (int(self.repeat1.get_value()), int(self.repeat2.get_value())), low, high,
                                 plot_model.CLAMPS[self.contrast.get_selected()][0], self.inverse.get_active(), label)
        first, second = stm_data.IN_PLANE[self.axis()]
        self.update_summary(values, what)
        return plot_model.Plot('%s · STM（%s）' % (self.document['title'], os.path.basename(self.path)),
                               'x (Å，沿 %s)' % 'abc'[first], 'y (Å)', self.atom_series(image),
                               note=what.split('（')[0], image=image)

    def plot_title(self):
        return '%s · STM' % self.document['title']

    def update_summary(self, values=None, what=''):
        data = self.data
        lines = ['%s：网格 %d × %d × %d，%d 个原子。' % (os.path.basename(self.path), *data['grid'], len(data['symbols']))]
        if values is not None:
            low, high, average, sigma = stm_data.statistics(values)
            lines.append('%s。' % what)
            lines.append('图上：最小 %.6g，最大 %.6g，平均 %.6g，σ %.6g（%d × %d 点）。' % (
                low, high, average, sigma, *values.shape))
        self.summary.set_text('\n'.join(lines))
