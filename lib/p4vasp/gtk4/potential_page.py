"""分析 · 局域势 and 介电函数 (1.x Analysis › Local potential, Dielectric function).

Decisions of 2026-12-13 (user: 按建议): plots open as tabs in the centre like the
other analyses. 局域势 draws the plane minimum / average / maximum of LOCPOT along
a, b or c as in 1.x (default c, the usual slab normal) and adds E_F, the
vacuum-level estimate and the work function. 介电函数 draws the chosen real and
imaginary components of one <dielectricfunction> of vasprun.xml as in 1.x, the
imaginary part dashed in the colour of its component, and lists ε₁ at the lowest
energy.
"""
from pathlib import Path

from p4vasp import dielectric_data, locpot_data, plot_model
from p4vasp.gtk4 import Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage, xml_system
from p4vasp.gtk4.model_panel import caption

DIRECTIONS = (('X', '沿 a（X）'), ('Y', '沿 b（Y）'), ('Z', '沿 c（Z）'))
STATISTICS = (('minimum', '最小'), ('average', '平均'), ('maximum', '最大'))
PARTS = (('both', '实部 ε₁ 和虚部 ε₂'), ('imag', '只画虚部 ε₂'), ('real', '只画实部 ε₁'))


def locpot_path(document):
    """LOCPOT of a document: the file itself, or LOCPOT beside it."""
    if not document.get('path'):
        raise ValueError('新建的结构没有计算文件。')
    path = Path(document['path'])
    if path.name.upper().startswith('LOCPOT'):
        return path
    if (path.parent/'LOCPOT').is_file():
        return path.parent/'LOCPOT'
    raise ValueError('局域势要用 LOCPOT（LVTOT = .TRUE. 或 LVHAR = .TRUE.，当前文件旁边没有）。')


def toggles(page, labels, active):
    """A row of linked toggle buttons; returns {key: button}."""
    box = Gtk.Box(spacing=0, halign=Gtk.Align.END)
    box.add_css_class('linked')
    buttons = {}
    for key, label in labels:
        button = Gtk.ToggleButton(label=label, active=key in active)
        button.connect('toggled', lambda *_: page.update_plot(select=False))
        box.append(button)
        buttons[key] = button
    return box, buttons


class LocpotPage(AnalysisPage):
    title = '局域势（平面平均）'
    key = plot_key = 'locpot'
    intro = 'LOCPOT 每个网格平面上的最小、平均、最大值，和 1.x 的 Local potential 相同；另给出 E_F、真空能级估计和功函数。'

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading('曲线')
        group = self.boxed()
        self.direction = Gtk.DropDown.new_from_strings([label for _, label in DIRECTIONS])
        self.direction.set_selected(2)
        self.direction.connect('notify::selected', lambda *_: (self.update_summary(), self.update_plot(select=False)))
        self.row(group, '方向', self.direction)
        box, self.statistics = toggles(self, STATISTICS, ('minimum', 'average', 'maximum'))
        self.row(group, '画哪些', box)
        self.fermi_switch = Gtk.Switch(active=True)
        self.fermi_switch.connect('notify::active', lambda *_: self.update_plot(select=False))
        self.row(group, '标出 E_F 和真空能级', self.fermi_switch)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        buttons = Gtk.Box(spacing=6)
        self.draw_button = Gtk.Button(label='画图', hexpand=True)
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        buttons.append(self.draw_button)
        reload_button = Gtk.Button(label='重新读取', tooltip_text='LOCPOT 或 E_F 换了以后重新读')
        reload_button.connect('clicked', lambda *_: self.load(force=True))
        buttons.append(reload_button)
        self.box.append(buttons)
        self.box.append(caption('功函数 = 真空能级 − E_F。真空能级取平均势的最大值，只适合有真空层的平板；'
                                '偶极修正（LDIPOL）后两侧真空能级不同，请看图判断。'))

    def read(self, document):
        path = locpot_path(document)
        data = locpot_data.read(str(path))
        data['efermi'], data['efermi_source'] = locpot_data.fermi_level(str(path.parent))
        return data, str(path)

    def set_ready(self, ready):
        self.draw_button.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')

    def loaded(self):
        super().loaded()
        self.update_summary()

    def axis(self):
        return DIRECTIONS[self.direction.get_selected()][0]

    def update_summary(self):
        if self.data is None:
            return
        axis, data = self.axis(), self.data
        level, where = locpot_data.vacuum(data, axis)
        lines = ['网格 %d × %d × %d；沿 %s 长 %.3f Å，%d 个平面。' % (
            *data['grid'], axis, data['lengths'][locpot_data.AXES.index(axis)], data['grid'][locpot_data.AXES.index(axis)]),
            '平均势最大值（真空能级估计）：%.4f eV，位于 %.3f Å。' % (level, where)]
        if data['efermi'] is None:
            lines.append('没找到 E_F（旁边没有带 efermi 的 vasprun.xml 或 OUTCAR），不能算功函数。')
        else:
            lines.append('E_F = %.4f eV（%s）；功函数 ≈ %.4f eV。' % (data['efermi'], data['efermi_source'],
                                                               level-data['efermi']))
        self.summary.set_text('\n'.join(lines))

    def plot_title(self):
        return '%s · 局域势' % self.document['title']

    def make_plot(self):
        axis, data = self.axis(), self.data
        x = locpot_data.positions(data, axis)
        series = [plot_model.Series(label, x, data['planes'][axis][index], points=False)
                  for index, (key, label) in enumerate(STATISTICS) if self.statistics[key].get_active()]
        if not series:
            raise ValueError('最小、平均、最大至少选一条。')
        lines = []
        if self.fermi_switch.get_active():
            lines.append((locpot_data.vacuum(data, axis)[0], '真空能级'))
            if data['efermi'] is not None:
                lines.append((data['efermi'], 'E_F'))
        return plot_model.Plot('%s · 局域势（%s 方向）' % (self.document['title'], axis), '%s (Å)' % axis,
                               '局域势 (eV)', series, hlines=lines)


class DielectricPage(AnalysisPage):
    title = '介电函数'
    key = plot_key = 'dielectric'
    intro = 'vasprun.xml 里的介电函数（LOPTICS 或线性响应），和 1.x 的 Dielectric function 相同；虚部用同色虚线。'

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading('曲线')
        group = self.boxed()
        self.function = Gtk.DropDown.new_from_strings([])
        self.function.connect('notify::selected', lambda *_: (self.update_summary(), self.update_plot(select=False)))
        self.row(group, '哪个函数', self.function)
        self.part = Gtk.DropDown.new_from_strings([label for _, label in PARTS])
        self.part.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, '实部 / 虚部', self.part)
        box, self.components = toggles(self, [(c, c) for c in dielectric_data.COMPONENTS], ('xx', 'yy', 'zz'))
        self.row(group, '分量', box)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        self.draw_button = Gtk.Button(label='画图')
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        self.box.append(self.draw_button)

    def read(self, document):
        system, path = xml_system(document, '介电函数')
        return dielectric_data.read(system), path

    def set_ready(self, ready):
        self.draw_button.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')
        self.function.set_model(Gtk.StringList.new([]))

    def loaded(self):
        super().loaded()
        self.function.set_model(Gtk.StringList.new([f['title'] for f in self.data]))
        self.function.set_selected(0)
        self.update_summary()

    def current(self):
        index = self.function.get_selected()
        if self.data is None or index >= len(self.data):
            return None
        return self.data[index]

    def update_summary(self):
        function = self.current()
        if function is None:
            return
        energy = function['imag']['energy']
        static = dielectric_data.static(function)
        self.summary.set_text('%d 个能量点，%.3g 到 %.3g eV。\n最低能量处的 ε₁（静态介电常数，能量从 0 开始时）：%s' % (
            len(energy), min(energy), max(energy),
            '，'.join('%s %.4g' % (c, v) for c, v in static.items() if c in ('xx', 'yy', 'zz'))))

    def plot_title(self):
        return '%s · 介电函数' % self.document['title']

    def make_plot(self):
        function, part = self.current(), PARTS[self.part.get_selected()][0]
        chosen = [c for c in dielectric_data.COMPONENTS if self.components[c].get_active()]
        if function is None or not chosen:
            raise ValueError('至少选一个分量。')
        series = []
        for index, component in enumerate(dielectric_data.COMPONENTS):
            if component not in chosen:
                continue
            color = plot_model.PALETTE[index % len(plot_model.PALETTE)]
            for name, symbol, dash in (('real', 'ε₁', False), ('imag', 'ε₂', True)):
                values = function[name].get(component)
                if part in (name, 'both') and values:
                    series.append(plot_model.Series('%s %s' % (symbol, component), function[name]['energy'], values,
                                                    color=color, points=False, dash=dash))
        if not series:
            raise ValueError('这个介电函数没有所选的分量。')
        return plot_model.Plot('%s · %s' % (self.document['title'], function['title']), '能量 (eV)', '介电函数 ε', series,
                               hlines=[(0., '')] if part != 'imag' else [])
