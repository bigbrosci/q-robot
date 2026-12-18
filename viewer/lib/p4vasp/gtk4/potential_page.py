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
from p4vasp.i18n import punct, tr

from p4vasp import dielectric_data, locpot_data, plot_model
from p4vasp.gtk4 import Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage, xml_system
from p4vasp.gtk4.model_panel import caption

DIRECTIONS = (('X', tr('Along a (X)')), ('Y', tr('Along b (Y)')), ('Z', tr('Along c (Z)')))
STATISTICS = (('minimum', tr('Min')), ('average', tr('Avg')), ('maximum', tr('Max')))
PARTS = (('both', tr('Real part ε₁ and imaginary part ε₂')), ('imag', tr('Imaginary part ε₂ only')), ('real', tr('Real part ε₁ only')))


def locpot_path(document):
    """LOCPOT of a document: the file itself, or LOCPOT beside it."""
    if not document.get('path'):
        raise ValueError(tr('A new structure has no calculation files.'))
    path = Path(document['path'])
    if path.name.upper().startswith('LOCPOT'):
        return path
    if (path.parent/'LOCPOT').is_file():
        return path.parent/'LOCPOT'
    raise ValueError(tr('The local potential needs LOCPOT (LVTOT = .TRUE. or LVHAR = .TRUE.; none next to the current file).'))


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
    title = tr('Local potential (planar average)')
    key = plot_key = 'locpot'
    intro = tr('Minimum, average and maximum of LOCPOT on each grid plane, as 1.x Local potential; also gives E_F, an estimate of the vacuum level and the work function.')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading(tr('Curves'))
        group = self.boxed()
        self.direction = Gtk.DropDown.new_from_strings([label for _, label in DIRECTIONS])
        self.direction.set_selected(2)
        self.direction.connect('notify::selected', lambda *_: (self.update_summary(), self.update_plot(select=False)))
        self.row(group, tr('Direction'), self.direction)
        box, self.statistics = toggles(self, STATISTICS, ('minimum', 'average', 'maximum'))
        self.row(group, tr('What to draw'), box)
        self.fermi_switch = Gtk.Switch(active=True)
        self.fermi_switch.connect('notify::active', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Mark E_F and the vacuum level'), self.fermi_switch)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        buttons = Gtk.Box(spacing=6)
        self.draw_button = Gtk.Button(label=tr('Plot'), hexpand=True)
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        buttons.append(self.draw_button)
        reload_button = Gtk.Button(label=tr('Reload file'), tooltip_text=tr('Read again after LOCPOT or E_F changed'))
        reload_button.connect('clicked', lambda *_: self.load(force=True))
        buttons.append(reload_button)
        self.box.append(buttons)
        self.box.append(caption(tr('Work function = vacuum level − E_F. The vacuum level is the maximum of the average potential, which suits only slabs with a vacuum layer; with a dipole correction (LDIPOL) the two sides differ, so judge from the plot.')))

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
        lines = [tr('Grid %d × %d × %d; along %s %.3f Å, %d planes.') % (
            *data['grid'], axis, data['lengths'][locpot_data.AXES.index(axis)], data['grid'][locpot_data.AXES.index(axis)]),
            tr('Maximum of the average potential (vacuum level estimate): %.4f eV, at %.3f Å.') % (level, where)]
        if data['efermi'] is None:
            lines.append(tr('E_F not found (no vasprun.xml or OUTCAR with efermi alongside), so the work function cannot be computed.'))
        else:
            lines.append(tr('E_F = %.4f eV (%s); work function ≈ %.4f eV.') % (data['efermi'], data['efermi_source'],
                                                               level-data['efermi']))
        self.summary.set_text('\n'.join(lines))

    def plot_title(self):
        return tr('%s · Local potential') % self.document['title']

    def make_plot(self):
        axis, data = self.axis(), self.data
        x = locpot_data.positions(data, axis)
        series = [plot_model.Series(label, x, data['planes'][axis][index], points=False)
                  for index, (key, label) in enumerate(STATISTICS) if self.statistics[key].get_active()]
        if not series:
            raise ValueError(tr('Choose at least one of minimum, average and maximum.'))
        lines = []
        if self.fermi_switch.get_active():
            lines.append((locpot_data.vacuum(data, axis)[0], tr('Vacuum level')))
            if data['efermi'] is not None:
                lines.append((data['efermi'], 'E_F'))
        return plot_model.Plot(tr('%s · Local potential (%s direction)') % (self.document['title'], axis), '%s (Å)' % axis,
                               tr('Local potential (eV)'), series, hlines=lines)


class DielectricPage(AnalysisPage):
    title = tr('Dielectric function')
    key = plot_key = 'dielectric'
    intro = tr('The dielectric function in vasprun.xml (LOPTICS or linear response), as 1.x Dielectric function; the imaginary part is a dashed line of the same color.')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading(tr('Curves'))
        group = self.boxed()
        self.function = Gtk.DropDown.new_from_strings([])
        self.function.connect('notify::selected', lambda *_: (self.update_summary(), self.update_plot(select=False)))
        self.row(group, tr('Which function'), self.function)
        self.part = Gtk.DropDown.new_from_strings([label for _, label in PARTS])
        self.part.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Real / imaginary'), self.part)
        box, self.components = toggles(self, [(c, c) for c in dielectric_data.COMPONENTS], ('xx', 'yy', 'zz'))
        self.row(group, tr('Components'), box)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        self.draw_button = Gtk.Button(label=tr('Plot'))
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        self.box.append(self.draw_button)

    def read(self, document):
        system, path = xml_system(document, tr('Dielectric function'))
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
        self.summary.set_text(tr('%d energy points, %.3g to %.3g eV.\nε₁ at the lowest energy (static dielectric constant when energies start at 0): %s') % (
            len(energy), min(energy), max(energy),
            punct(', ').join('%s %.4g' % (c, v) for c, v in static.items() if c in ('xx', 'yy', 'zz'))))

    def plot_title(self):
        return tr('%s · Dielectric function') % self.document['title']

    def make_plot(self):
        function, part = self.current(), PARTS[self.part.get_selected()][0]
        chosen = [c for c in dielectric_data.COMPONENTS if self.components[c].get_active()]
        if function is None or not chosen:
            raise ValueError(tr('Choose at least one component.'))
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
            raise ValueError(tr('This dielectric function has none of the chosen components.'))
        return plot_model.Plot('%s · %s' % (self.document['title'], function['title']), tr('Energy (eV)'), tr('Dielectric function ε'), series,
                               hlines=[(0., '')] if part != 'imag' else [])
