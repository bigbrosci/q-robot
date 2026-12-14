"""分析 · 声子色散 and 速度自相关 (1.x Analysis › Phonon dispersion, Phonon k-points path, VAC).

Decisions of 2026-12-13 (user: 按建议): the k-point path is edited as a table on
the page (1.x Phonon k-points path; the GLUT path window is not carried over),
read from and saved to the DYNA file as in 1.x; plots open as tabs in the centre.
Numbers come from `phonon_data` (1.x PhononsCalculation with numpy) and
`vac_data` (1.x VAC applet).
"""
import os

from p4vasp import phonon_data, plot_model, vac_data
from p4vasp.gtk4 import Gio, GLib, Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage, xml_system
from p4vasp.gtk4.model_panel import caption, short_error

SHOW = (('vac', '速度自相关 VAC'), ('spectrum', '振动谱（VAC 的傅里叶变换）'))
ATOMS = (('all', '全部原子'), ('selected', '结构标签里选中的原子'))


def spin(low, high, step, value, digits=0):
    button = Gtk.SpinButton.new_with_range(low, high, step)
    button.set_digits(digits)
    button.set_value(value)
    return button


class PhononPage(AnalysisPage):
    title = '声子色散'
    key = plot_key = 'phonon'
    intro = ('用 vasprun.xml 里的原胞、超胞和力常数沿 k 点路径算声子频率，和 1.x 的 Phonon dispersion 相同；'
             '路径在下面的表格里改（1.x 的 Phonon k-points path），读写计算文件夹里的 DYNA。')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading('k 点路径（倒格子坐标）')
        self.path_source = caption('')
        self.box.append(self.path_source)
        self.grid = Gtk.Grid(column_spacing=4, row_spacing=4)
        self.box.append(self.grid)
        self.path_rows = []
        buttons = Gtk.Box(spacing=6)
        add = Gtk.Button(label='添加一段', tooltip_text='从上一段的终点开始')
        add.connect('clicked', lambda *_: self.add_row())
        buttons.append(add)
        self.save_button = Gtk.Button(label='保存 DYNA…')
        self.save_button.connect('clicked', lambda *_: self.save())
        buttons.append(self.save_button)
        reload_button = Gtk.Button(label='重新读取', tooltip_text='重新读 vasprun.xml 和 DYNA')
        reload_button.connect('clicked', lambda *_: self.load(force=True))
        buttons.append(reload_button)
        self.box.append(buttons)
        group = self.boxed()
        self.size = spin(2, 1000, 1, 51)
        self.row(group, '每段点数', self.size, subtitle='同 1.x DYNA 的点数')
        self.unit = Gtk.DropDown.new_from_strings([label for _, label, _ in phonon_data.UNITS])
        self.unit.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, '频率单位', self.unit)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        self.draw_button = Gtk.Button(label='画图')
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        self.box.append(self.draw_button)
        self.box.append(caption('负的频率是虚频（λ < 0）。单位换算假定力常数为 eV/Å²、质量为 amu（VASP 的单位）；'
                                '1.x 画的是未换算的 √λ，可选“1.x 原值”。'))
        self.set_path(phonon_data.default_path()['segments'])

    # ---- the path table -----------------------------------------------------
    def set_path(self, segments):
        while (child := self.grid.get_first_child()) is not None:
            self.grid.remove(child)
        for column, text in enumerate(('起点', 'kx', 'ky', 'kz', '终点', 'kx', 'ky', 'kz')):
            label = Gtk.Label(label=text, xalign=0)
            label.add_css_class('dim-label')
            self.grid.attach(label, column, 0, 1, 1)
        self.path_rows = []
        for segment in segments:
            self.add_row(segment)

    def add_row(self, segment=None):
        if segment is None:
            last = self.segments(strict=False)
            start = (last[-1][2], last[-1][3]) if last else ('Γ', (0., 0., 0.))
            segment = [start[0], start[1], '', start[1]]
        label1, k1, label2, k2 = segment
        entries = [Gtk.Entry(text=label1, width_chars=3)]
        entries += [Gtk.Entry(text='%g' % v, width_chars=5) for v in k1]
        entries += [Gtk.Entry(text=label2, width_chars=3)]
        entries += [Gtk.Entry(text='%g' % v, width_chars=5) for v in k2]
        remove = Gtk.Button(icon_name='list-remove-symbolic', tooltip_text='删除这一段')
        remove.add_css_class('flat')
        row = len(self.path_rows)+1
        for column, entry in enumerate(entries):
            entry.connect('activate', lambda *_: self.update_plot(select=False))
            self.grid.attach(entry, column, row, 1, 1)
        self.grid.attach(remove, len(entries), row, 1, 1)
        record = (entries, remove)
        remove.connect('clicked', lambda *_, r=record: self.remove_row(r))
        self.path_rows.append(record)

    def remove_row(self, record):
        if len(self.path_rows) <= 1:
            self.window.toast('路径至少要有一段。')
            return
        segments = [s for s, r in zip(self.segments(strict=False), self.path_rows) if r is not record]
        self.set_path(segments)
        self.update_plot(select=False)

    def segments(self, strict=True):
        """[label1, k1, label2, k2] from the table; strict raises on a bad number."""
        found = []
        for index, (entries, _) in enumerate(self.path_rows):
            texts = [entry.get_text().strip() for entry in entries]
            try:
                k1 = tuple(float(t.replace(',', '.')) for t in texts[1:4])
                k2 = tuple(float(t.replace(',', '.')) for t in texts[5:8])
            except ValueError:
                if strict:
                    raise ValueError('第 %d 段的 k 点要填数字。' % (index+1))
                continue
            found.append([texts[0], k1, texts[4], k2])
        return found

    def dyna(self):
        source = (self.data or {}).get('dyna') or phonon_data.default_path()
        return dict(source, size=int(self.size.get_value()), segments=self.segments())

    def save(self):
        folder = os.path.dirname(self.path) if self.path else None
        dialog = Gtk.FileDialog(title='保存 DYNA', modal=True, initial_name='DYNA')
        if folder and os.path.isdir(folder):
            dialog.set_initial_folder(Gio.File.new_for_path(folder))

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return
            if target is not None and target.get_path():
                self.save_to(target.get_path())
        dialog.save(self.window, None, done)
        self.save_dialog = dialog

    def save_to(self, path):
        try:
            phonon_data.write_dyna(path, self.dyna())
        except Exception as error:
            self.window.toast('没能保存：%s' % short_error(error))
            return False
        self.window.toast('已保存 %s' % path)
        return True

    # ---- data ---------------------------------------------------------------
    def read(self, document):
        system, path = xml_system(document, '声子色散')
        data = phonon_data.read(system)
        model = phonon_data.Model(data)
        dyna_path = os.path.join(os.path.dirname(path), 'DYNA')
        dyna = None
        if os.path.isfile(dyna_path):
            dyna = phonon_data.read_dyna(dyna_path, data['primitive'][0])
        return dict(data=data, model=model, dyna=dyna, dyna_path=dyna_path if dyna else None), path

    def set_ready(self, ready):
        self.draw_button.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')

    def loaded(self):
        super().loaded()
        dyna = self.data['dyna'] or phonon_data.default_path()
        self.set_path(dyna['segments'])
        self.size.set_value(dyna['size'])
        self.path_source.set_text('路径来自 %s' % self.data['dyna_path'] if self.data['dyna_path'] else
                                  '文件夹里没有 DYNA，先用 Γ → X；改好后可“保存 DYNA…”。')
        data = self.data['data']
        self.summary.set_text('原胞 %d 个原子（%s），超胞 %d 个原子。' % (
            len(data['masses']), ' '.join(data['symbols']), data['force_constants'].shape[1]))

    def unit_of(self):
        return phonon_data.UNITS[self.unit.get_selected()]

    def plot_title(self):
        return '%s · 声子色散' % self.document['title']

    def make_plot(self):
        dyna = self.dyna()
        if not dyna['segments']:
            raise ValueError('路径至少要有一段。')
        lattice = self.data['data']['primitive'][0]
        points, distance, ticks = phonon_data.path_points(dyna, lattice)
        omega = self.data['model'].frequencies(points)
        _, unit, factor = self.unit_of()
        bands = [[w[b]*factor for w in omega] for b in range(len(omega[0]))]
        lowest = min(min(band) for band in bands)
        data = self.data['data']
        self.summary.set_text('原胞 %d 个原子（%s），超胞 %d 个原子；%d 个 k 点，%d 条声子支。\n最低 %.4g %s%s' % (
            len(data['masses']), ' '.join(data['symbols']), data['force_constants'].shape[1], len(points),
            len(bands), lowest, unit, '（有虚频）' if lowest < -1e-6*abs(factor) else ''))
        series = [plot_model.Series('声子支 %d' % (b+1), distance, band, color=plot_model.PALETTE[0], points=False,
                                    legend=False) for b, band in enumerate(bands)]
        return plot_model.Plot('%s · 声子色散' % self.document['title'], '', '频率（%s）' % unit, series,
                               xticks=ticks, hlines=[(0., '')], limits=(distance[0], distance[-1], None, None))


class VacPage(AnalysisPage):
    title = '速度自相关（VAC）'
    key = plot_key = 'vac'
    intro = ('分子动力学 vasprun.xml 的速度自相关函数和它的傅里叶变换（振动谱），和 1.x 的 VAC 相同；'
             '可只算结构标签里选中的原子。')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.cache = {}
        self.heading('数据')
        group = self.boxed()
        self.skip = spin(0, 1000000, 1, 0)
        self.row(group, '跳过前几步', self.skip, subtitle='改了以后点“重新读取”')
        self.atoms = Gtk.DropDown.new_from_strings([label for _, label in ATOMS])
        self.atoms.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, '原子', self.atoms)
        self.unwrap = Gtk.Switch(active=True)
        self.unwrap.connect('notify::active', lambda *_: self.update_plot(select=False))
        self.row(group, '穿过晶胞边界时取最近像', self.unwrap,
                 subtitle='V2 新增；关掉就和 1.x 一样直接用折回晶胞的坐标')
        self.heading('画什么')
        group = self.boxed()
        self.show_kind = Gtk.DropDown.new_from_strings([label for _, label in SHOW])
        self.show_kind.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, '图', self.show_kind)
        self.window_kind = Gtk.DropDown.new_from_strings([label for _, label in vac_data.WINDOWS])
        self.window_kind.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, '窗函数', self.window_kind)
        self.smooth = Gtk.Switch()
        self.smooth.connect('notify::active', lambda *_: self.update_plot(select=False))
        self.row(group, 'Savitzky–Golay 平滑', self.smooth)
        self.left, self.right, self.terms = spin(0, 200, 1, 5), spin(0, 200, 1, 5), spin(0, 10, 1, 3)
        for button in (self.left, self.right, self.terms):
            button.connect('value-changed', lambda *_: self.smooth.get_active() and self.update_plot(select=False))
        self.row(group, '平滑：左 / 右 / 多项式项数', self.left, self.right, self.terms)
        self.limit = spin(100, 100000, 100, 5000)
        self.limit.connect('value-changed', lambda *_: self.update_plot(select=False))
        self.row(group, '谱的横轴上限（cm⁻¹）', self.limit, subtitle='1.x 固定 5000')
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        buttons = Gtk.Box(spacing=6)
        self.draw_button = Gtk.Button(label='画图', hexpand=True)
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        buttons.append(self.draw_button)
        reload_button = Gtk.Button(label='重新读取')
        reload_button.connect('clicked', lambda *_: self.load(force=True))
        buttons.append(reload_button)
        self.box.append(buttons)

    def read(self, document):
        system, path = xml_system(document, 'VAC')
        return vac_data.read(system, int(self.skip.get_value())), path

    def set_ready(self, ready):
        self.draw_button.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')
        self.cache = {}

    def loaded(self):
        super().loaded()
        self.cache = {}
        self.update_summary()

    def chosen_atoms(self):
        if ATOMS[self.atoms.get_selected()][0] == 'all':
            return None
        view = self.window.structure_view_of(self.document)
        atoms = view.selected_atoms() if view is not None else []
        if not atoms:
            raise ValueError('还没有选中原子：到 %s 的结构标签里点选原子后再画。' % self.document['title'])
        return atoms

    def vac(self):
        atoms = self.chosen_atoms()
        key = (None if atoms is None else tuple(atoms), self.unwrap.get_active())
        if key not in self.cache:
            velocities = vac_data.velocities(self.data, atoms, unwrap=self.unwrap.get_active())
            self.cache = {key: vac_data.vac(velocities)}
        return self.cache[key], atoms

    def update_summary(self, extra=''):
        data = self.data
        potim = '%g fs' % data['potim'] if data['potim'] else '不知道（按 1 fs 算，谱的横轴不对）'
        self.summary.set_text('%d 步（跳过前 %d 步，用 %d 步），%d 个原子，POTIM %s。%s' % (
            data['steps'], data['skip'], len(data['fractional']), data['fractional'].shape[1], potim, extra))

    def plot_title(self):
        return '%s · VAC' % self.document['title']

    def make_plot(self):
        values, atoms = self.vac()
        which = '选中原子 %s' % ' '.join(str(i+1) for i in atoms[:12]) if atoms is not None else '全部原子'
        self.update_summary('\n%s；%d 个 VAC 点。' % (which, len(values)))
        title = self.document['title']
        if SHOW[self.show_kind.get_selected()][0] == 'vac':
            steps = list(range(len(values)))
            return plot_model.Plot('%s · 速度自相关' % title, '步（相对第一个速度）', 'VAC', [
                plot_model.Series('VAC', steps, values, points=False)], note=which, hlines=[(0., '')])
        smoothing = ((int(self.left.get_value()), int(self.right.get_value()), int(self.terms.get_value()))
                     if self.smooth.get_active() else None)
        wavenumbers, intensity = vac_data.spectrum(values, self.data['potim'],
                                                   vac_data.WINDOWS[self.window_kind.get_selected()][0], smoothing)
        high = min(self.limit.get_value(), wavenumbers[-1]) if len(wavenumbers) > 1 else None
        return plot_model.Plot('%s · 振动谱' % title, '波数 (cm⁻¹)', '强度（任意单位）', [
            plot_model.Series('谱', wavenumbers, intensity, points=False)], note=which,
            limits=(0., high, None, None))
