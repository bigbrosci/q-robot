"""分析 · 电子结构 (1.x Analysis › DOS + bands, Local DOS + bands control, d-band analysis).

Decisions of 2026-12-13 (user: 按建议): DOS and bands are migrated, IPR is not;
the 1.x local-DOS line list becomes the curve list of this page (atoms typed or
taken from the selection in the structure tab), drawn as DOS curves and, on
bands, as fat-band markers; d 带中心 keeps the 1.x pymatgen worker
(`dos_analysis`), so its numbers are the same as 1.x and `p4v dos`.
Data and sums: `p4vasp.electronic_data`.
"""
import os
from p4vasp.i18n import enumeration, punct, tr
import re
import threading
from pathlib import Path

from p4vasp import electronic_data, plot_model
from p4vasp.gtk4 import GLib, Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage, xml_system
from p4vasp.gtk4.model_panel import InstallHint, caption, short_error

MODES = (('dos', 'DOS'), ('dos_vertical', tr('DOS (energy vertical)')), ('bands', tr('Bands')), ('bands_dos', tr('Bands + DOS')))
TOTAL_COLOR = (0.15, 0.15, 0.15)
DOWN_COLOR = (0.75, 0.2, 0.2)
FAT_RADIUS = 9.  # marker radius (px) of the largest fat-band weight
DBAND_ORBITALS = ('d', 'p', 's', 'f', 'dxy', 'dyz', 'dxz', 'dz2', 'dx2')
DBAND_SPINS = (('both', tr('Up + down')), ('up', tr('Spin up only')), ('down', tr('Spin down only')))
DBAND_ROWS = {'center': tr('%s-band center'), 'width (standard deviation)': tr('%s-band width (standard deviation)'),
              'filling (selected window)': tr('%s-band filling (chosen window)'), 'upper edge (Hilbert)': tr('%s-band upper edge (Hilbert)')}
MISSING = re.compile(r'pymatgen|install-science|no module|unavailable', re.I)


def parse_atoms(text, symbols):
    """0-based atoms from '1-4 7', 'Fe Ni' or both; None for empty / 全部 / all."""
    text = text.strip()
    if not text or text.lower() in ('all', tr('all')):
        return None
    atoms = set()
    for part in re.split(r'[\s,，]+', text):
        if re.fullmatch(r'[A-Za-z]{1,2}', part):
            found = [i for i, symbol in enumerate(symbols) if symbol == part.capitalize()]
            if not found:
                raise ValueError(tr('The structure has no element %s.') % part)
            atoms.update(found)
            continue
        match = re.fullmatch(r'(\d+)(?:-(\d+))?', part)
        if not match:
            raise ValueError(tr('Write atoms as numbers like 1-4 7 (starting at 1) or element symbols; empty means all atoms.'))
        first, last = int(match[1]), int(match[2] or match[1])
        if first < 1 or last < first or last > len(symbols):
            raise ValueError(tr('Atom number %s is not between 1 and %d.') % (part, len(symbols)))
        atoms.update(range(first-1, last))
    return sorted(atoms)


def selection_text(view):
    atoms = view.selected_atoms() if view is not None else []
    return electronic_data.compact(atoms)


class Curve:
    """One projected curve: DOS values and fat-band weights, computed in a worker thread."""

    def __init__(self, name, atoms, orbital, spin, scale, atoms_text):
        self.name, self.atoms, self.orbital, self.spin, self.scale = name, atoms, orbital, spin, scale
        self.atoms_text = atoms_text
        self.dos = None        # (values, values_down or None)
        self.weights = None    # {spin channel: [k][band]}
        self.error = None


class DosBandsPage(AnalysisPage):
    title = tr('DOS and Bands')
    key = 'electronic'
    plot_key = 'dos'
    intro = (tr('Total DOS, projected DOS (chosen atoms and orbitals) and bands from vasprun.xml, as 1.x DOS + bands; curves are also drawn as fat bands. Energies are relative to the Fermi energy.'))

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.curves = []
        self.heading(tr('Graph'))
        group = self.boxed()
        self.mode = Gtk.DropDown.new_from_strings([label for _, label in MODES])
        self.mode.connect('notify::selected', lambda *_: self.redraw())
        self.row(group, tr('What to plot'), self.mode)
        line = Gtk.Box(spacing=4)
        self.emin = Gtk.SpinButton.new_with_range(-100, 100, .5)
        self.emax = Gtk.SpinButton.new_with_range(-100, 100, .5)
        self.emin.set_digits(1)
        self.emax.set_digits(1)
        self.emin.set_value(-6)
        self.emax.set_value(6)
        for spin in (self.emin, self.emax):
            spin.connect('value-changed', lambda *_: self.redraw())
        line.append(self.emin)
        line.append(Gtk.Label(label=tr('to')))
        line.append(self.emax)
        self.row(group, tr('Energy range'), line, subtitle=tr('E − E_F (eV)'))
        self.total_switch = Gtk.Switch(active=True)
        self.total_switch.connect('notify::active', lambda *_: self.redraw())
        self.row(group, tr('total DOS'), self.total_switch)
        self.fat_switch = Gtk.Switch(active=True)
        self.fat_switch.connect('notify::active', lambda *_: self.redraw())
        self.row(group, tr('Fat bands'), self.fat_switch, subtitle=tr("Draws dots on the bands sized by each curve's projection weight"))

        self.heading(tr('Projected curves'))
        self.curve_list = self.boxed()
        self.empty_row = self.row(self.curve_list, tr('No curves yet'), subtitle=tr('Choose atoms and orbitals below and click “Add curve”'))
        group = self.boxed()
        line = Gtk.Box(spacing=4)
        self.atoms_entry = Gtk.Entry(placeholder_text=tr('Empty = all; 1-4 7 or Fe'), width_chars=14, hexpand=True)
        selected = Gtk.Button(label=tr('Take selected atoms'), tooltip_text=tr("Atoms selected in this file's structure tab"))
        selected.connect('clicked', lambda *_: self.use_selection())
        line.append(self.atoms_entry)
        line.append(selected)
        self.row(group, tr('Atom'), line)
        self.orbital = Gtk.DropDown.new_from_strings([label for _, label in electronic_data.ORBITALS])
        self.orbital.set_selected(3)  # d
        self.row(group, tr('Orbital'), self.orbital)
        self.spin = Gtk.DropDown.new_from_strings([label for _, label in electronic_data.SPINS])
        self.spin_row = self.row(group, tr('Spin'), self.spin)
        self.scale = Gtk.SpinButton.new_with_range(0.01, 1000, 0.5)
        self.scale.set_digits(2)
        self.scale.set_value(1)
        self.row(group, tr('Scale'), self.scale, subtitle=tr('Affects only the height of the DOS curve'))
        self.add_button = Gtk.Button(label=tr('Add curve'))
        self.add_button.connect('clicked', lambda *_: self.add_curve())
        self.box.append(self.add_button)

        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        buttons = Gtk.Box(spacing=6)
        self.draw_button = Gtk.Button(label=tr('Plot'), hexpand=True)
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        buttons.append(self.draw_button)
        self.reload_button = Gtk.Button(label=tr('Reload file'))
        self.reload_button.connect('clicked', lambda *_: self.load(force=True))
        buttons.append(self.reload_button)
        self.box.append(buttons)

    # ---- data -----------------------------------------------------------------
    def read(self, document):
        system, path = xml_system(document, tr('DOS and Bands'))
        dos = bands = None
        errors = []
        try:
            dos = electronic_data.load_dos(system)
        except Exception as error:
            errors.append(tr('DOS: %s') % short_error(error))
        kpoints = Path(path).parent/'KPOINTS'
        try:
            text = kpoints.read_text(errors='replace') if kpoints.is_file() else None
            bands = electronic_data.load_bands(system, text)
        except Exception as error:
            errors.append(tr('Bands: %s') % short_error(error))
        if dos is None and bands is None:
            raise ValueError(punct('; ').join(errors))
        return dict(dos=dos, bands=bands, errors=errors, curves=[]), path

    def set_ready(self, ready):
        for widget in (self.draw_button, self.add_button):
            widget.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')
        self.show_curves([])

    def loaded(self):
        super().loaded()
        dos, bands = self.data['dos'], self.data['bands']
        parts = []
        if dos is not None:
            parts.append(tr('E_F = %.4f eV; %s; projected orbitals: %s') % (
                dos['efermi'], {1: tr('no spin'), 2: tr('spin-polarized'), 4: tr('noncollinear')}.get(dos['spins'], tr('%d spin channels') % dos['spins']),
                ' '.join(dos['fields']) or tr('None')))
            parts += dos['notes']
        if bands is not None:
            nbands = len(bands['bands'][0][0]) if bands['bands'] and bands['bands'][0] else 0
            parts.append(tr('Bands: %d k-points, %d bands%s') % (len(bands['distance']), nbands,
                                                   tr(', with projections (fat bands available)') if bands['projected'] is not None else ''))
            parts += bands['notes']
        parts += self.data['errors']
        self.summary.set_text('\n'.join(parts))
        self.spin_row.set_sensitive(dos is not None and dos['spins'] == 2)
        self.show_curves(self.data['curves'])

    # ---- curves -----------------------------------------------------------------
    def symbols(self):
        return list(self.document['data']['symbols'])

    def use_selection(self):
        view = self.window.structure_view_of(self.document) if self.document is not None else None
        text = selection_text(view)
        if not text:
            self.window.toast(tr("No atoms selected yet: select atoms in this file's structure tab first."))
            return
        self.atoms_entry.set_text(text)

    def add_curve(self):
        if self.data is None:
            return None
        try:
            atoms = parse_atoms(self.atoms_entry.get_text(), self.symbols())
        except ValueError as error:
            self.window.toast(str(error))
            return None
        orbital = electronic_data.ORBITALS[self.orbital.get_selected()][0]
        dos = self.data['dos']
        spins = dos['spins'] if dos is not None else len(self.data['bands']['bands'])
        spin = electronic_data.SPINS[self.spin.get_selected()][0] if spins == 2 else 'sum'
        name = electronic_data.curve_name(atoms, self.symbols(), orbital, spin, spins)
        curve = Curve(name, atoms, orbital, spin, self.scale.get_value(), self.atoms_entry.get_text())
        self.data['curves'].append(curve)
        self.show_curves(self.data['curves'])
        self.compute(curve)
        return curve

    def compute(self, curve):
        data, document = self.data, self.document
        self.window.set_status(tr('Computing curve %s…') % curve.name)

        def work():
            errors = []
            if data['dos'] is not None and data['dos']['partial'] is not None:
                try:
                    curve.dos = electronic_data.dos_curve(data['dos'], curve.atoms, curve.orbital, curve.spin, curve.scale)
                except Exception as error:
                    errors.append(short_error(error))
            elif data['dos'] is not None:
                errors.append(tr('This calculation has no projected DOS (needs LORBIT ≥ 10)'))
            bands = data['bands']
            if bands is not None and bands['projected'] is not None:
                try:
                    used = {'up': [0], 'down': [1]}.get(curve.spin, range(len(bands['projected'])))
                    curve.weights = {s: electronic_data.band_weights(bands, curve.atoms, curve.orbital, s) for s in used}
                except Exception as error:
                    errors.append(tr('Fat bands: %s') % short_error(error))
            curve.error = punct('; ').join(errors) or None
            GLib.idle_add(self._computed, document, curve)
        threading.Thread(target=work, daemon=True).start()

    def _computed(self, document, curve):
        if document is self.document:
            self.show_curves(self.data['curves'])
            if curve.error:
                self.window.toast(tr('Curve %s: %s') % (curve.name, curve.error))
            else:
                self.window.set_status(tr('Added curve %s') % curve.name)
            self.update_plot(select=self.window.plot_tab(document, self.plot_key) is None)
        return GLib.SOURCE_REMOVE

    def remove_curve(self, curve):
        self.data['curves'].remove(curve)
        self.show_curves(self.data['curves'])
        self.redraw()

    def show_curves(self, curves):
        while (row := self.curve_list.get_row_at_index(0)) is not None:
            self.curve_list.remove(row)
        if not curves:
            self.curve_list.append(self.empty_row)
            return
        for curve in curves:
            orbital = dict(electronic_data.ORBITALS)[curve.orbital]
            detail = punct('%s; %s') % (orbital, dict(electronic_data.SPINS)[curve.spin]) if curve.spin != 'sum' else orbital
            if curve.scale != 1:
                detail += punct('; ×%g') % curve.scale
            if curve.dos is None and curve.weights is None:
                detail += punct('; %s') % (curve.error or tr('computing…'))
            remove = Gtk.Button(icon_name='user-trash-symbolic', tooltip_text=tr('Remove this curve'))
            remove.add_css_class('flat')
            remove.connect('clicked', lambda *_, c=curve: self.remove_curve(c))
            row = self.row(self.curve_list, curve.name, remove, subtitle=detail)
            row.curve = curve

    # ---- plot -------------------------------------------------------------------
    def mode_key(self):
        return MODES[self.mode.get_selected()][0]

    def redraw(self):
        self.update_plot(select=False)

    def window_limits(self):
        low, high = self.emin.get_value(), self.emax.get_value()
        if low >= high:
            raise ValueError(tr('The lower end of the energy range must be below the upper end.'))
        return low, high

    def dos_series(self, vertical):
        dos = self.data['dos']
        if dos is None:
            raise ValueError(tr('This calculation has no DOS.'))
        series = []

        def add(name, values, color, legend=True, dash=False):
            x, y = (values, dos['energies']) if vertical else (dos['energies'], values)
            series.append(plot_model.Series(name, x, y, color=color, points=False, legend=legend, dash=dash))
        if self.total_switch.get_active():
            add(tr('total DOS'), dos['total'][0], TOTAL_COLOR)
            if len(dos['total']) == 2:
                add(tr('total DOS'), [-v for v in dos['total'][1]], TOTAL_COLOR, legend=False)
        for index, curve in enumerate(self.data['curves']):
            if curve.dos is None:
                continue
            color = plot_model.PALETTE[index % len(plot_model.PALETTE)]
            add(curve.name, curve.dos[0], color)
            if curve.dos[1] is not None:
                add(curve.name, curve.dos[1], color, legend=False)
        if not series:
            raise ValueError(tr('The total DOS is off and there are no projected curves yet.'))
        return series

    def dos_plot(self, vertical, low, high, title=''):
        series = self.dos_series(vertical)
        center = self.document.get('analysis', {}).get('dband_center')
        lines = [(0., 'E_F')] + ([center] if center is not None and center[0] is not None else [])
        if vertical:
            return plot_model.Plot(title, tr('DOS (states/eV)'), 'E − E_F (eV)', series, limits=(None, None, low, high),
                                   hlines=lines)
        return plot_model.Plot(title, 'E − E_F (eV)', tr('DOS (states/eV)'), series, limits=(low, high, None, None),
                               vlines=lines)

    def bands_plot(self, low, high, title):
        bands = self.data['bands']
        if bands is None:
            raise ValueError(tr('This calculation has no band data.'))
        x = bands['distance']
        series = []
        spins = len(bands['bands'])
        for s, channel in enumerate(bands['bands']):
            color, name = (TOTAL_COLOR, tr('spin up')) if s == 0 else (DOWN_COLOR, tr('spin down'))
            for b in range(len(channel[0])):
                series.append(plot_model.Series(name if spins == 2 else tr('Band %d') % (b+1), x, [k[b] for k in channel],
                                                color=color, points=False, dash=s == 1, legend=spins == 2 and b == 0))
        curves = [c for c in self.data['curves'] if c.weights] if self.fat_switch.get_active() else []
        largest = max((max(max(row) for row in weights) for c in curves for weights in c.weights.values()), default=0.)
        for index, curve in enumerate(self.data['curves']):
            if curve not in curves:
                continue
            color = plot_model.PALETTE[index % len(plot_model.PALETTE)]
            first = True
            for s, weights in curve.weights.items():
                energies = bands['bands'][min(s, spins-1)]
                for b in range(len(energies[0])):
                    series.append(plot_model.Series(curve.name, x, [k[b] for k in energies], color=color, line=False,
                                                    weights=[w[b] for w in weights],
                                                    size_scale=FAT_RADIUS/largest if largest else 0., legend=first))
                    first = False
        ticks = bands['ticks'] or None
        return plot_model.Plot(title, tr('k path'), 'E − E_F (eV)', series, limits=(x[0], x[-1], low, high),
                               xticks=ticks if ticks and any(label for _, label in ticks) else
                               [(p, '') for p, _ in ticks] if ticks else None, hlines=[(0., 'E_F')])

    def make_plot(self):
        low, high = self.window_limits()
        mode = self.mode_key()
        title = '%s · %s' % (self.document['title'], dict(MODES)[mode])
        if mode == 'dos':
            return self.dos_plot(False, low, high, title)
        if mode == 'dos_vertical':
            return self.dos_plot(True, low, high, title)
        plot = self.bands_plot(low, high, title)
        if mode == 'bands_dos':
            side = self.dos_plot(True, low, high)
            side.xlabel, side.ylabel = 'DOS', ''
            plot.side = side
        return plot

    def plot_title(self):
        return tr('%s · DOS and bands') % self.document['title']


class DbandPage(AnalysisPage):
    """d 带中心 and related moments with the 1.x pymatgen worker (`dos_analysis`)."""
    title = tr('d-band center')
    key = 'dband'
    plot_key = 'dos'
    intro = (tr('Computes the band center, width, filling and upper edge of the projected DOS of the chosen atoms with pymatgen, as 1.x d-band analysis and the `p4v dos` command (run in a separate Python process). Results are marked on the DOS plot of “DOS and bands”.'))

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.task = None
        self.result = None
        self.heading(tr('Selection'))
        group = self.boxed()
        line = Gtk.Box(spacing=4)
        self.atoms_entry = Gtk.Entry(placeholder_text=tr('Empty = all; 1-4 7 or Fe'), width_chars=14, hexpand=True)
        selected = Gtk.Button(label=tr('Take selected atoms'))
        selected.connect('clicked', lambda *_: self.use_selection())
        line.append(self.atoms_entry)
        line.append(selected)
        self.row(group, tr('Atom'), line)
        self.orbital = Gtk.DropDown.new_from_strings(
            [dict(electronic_data.ORBITALS).get(name, name) for name in DBAND_ORBITALS])
        self.row(group, tr('Orbital'), self.orbital)
        self.spin = Gtk.DropDown.new_from_strings([label for _, label in DBAND_SPINS])
        self.row(group, tr('Spin'), self.spin)
        line = Gtk.Box(spacing=4)
        self.emin = Gtk.Entry(placeholder_text=tr('all'), width_chars=6)
        self.emax = Gtk.Entry(placeholder_text=tr('all'), width_chars=6)
        line.append(self.emin)
        line.append(Gtk.Label(label=tr('to')))
        line.append(self.emax)
        self.row(group, tr('Energy range'), line, subtitle=tr('E − E_F (eV); empty uses the whole DOS'))
        buttons = Gtk.Box(spacing=6)
        self.run_button = Gtk.Button(label=tr('Analysis'), hexpand=True)
        self.run_button.add_css_class('suggested-action')
        self.run_button.connect('clicked', lambda *_: self.start())
        self.cancel_button = Gtk.Button(label=tr('Cancel'), sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        buttons.append(self.run_button)
        buttons.append(self.cancel_button)
        self.box.append(buttons)
        self.status = caption('')
        self.status.set_selectable(True)
        self.box.append(self.status)
        self.hint = InstallHint('pymatgen', 'install-science.sh')
        self.hint.set_visible(False)
        self.box.append(self.hint)
        self.heading(tr('Result'))
        self.results = self.boxed()
        self.notes = caption('')
        self.box.append(self.notes)
        line = Gtk.Box(spacing=6, homogeneous=True)
        self.copy_button = Gtk.Button(label=tr('Copy results'))
        self.copy_button.connect('clicked', lambda *_: self.copy())
        self.csv_button = Gtk.Button(label=tr('Export CSV…'))
        self.csv_button.connect('clicked', lambda *_: self.save_dialog('d-band-analysis.csv', self.save_csv))
        self.script_button = Gtk.Button(label=tr('Export script…'), tooltip_text=tr('Python and Bash replay scripts (no p4vasp needed)'))
        self.script_button.connect('clicked', lambda *_: self.save_dialog('d-band-analysis.py', self.save_script))
        for button in (self.copy_button, self.csv_button, self.script_button):
            line.append(button)
        self.box.append(line)
        self.show_result(None)

    def read(self, document):
        """The vasprun.xml or DOSCAR the worker reads (no parsing here)."""
        if not document.get('path'):
            raise ValueError(tr('A new structure has no calculation files.'))
        path = Path(document['path'])
        if path.name.upper() == 'DOSCAR' or path.suffix.lower() == '.xml':
            return None, str(path)
        for name in ('vasprun.xml', 'DOSCAR'):
            if (path.parent/name).is_file():
                return None, str(path.parent/name)
        raise ValueError(tr('d-band analysis needs vasprun.xml or DOSCAR (neither is next to the current file).'))

    def load(self, force=False):
        document = self.window.analysis_document()
        if document is not self.document:
            self.cancel()
            self.show_result(None)
        super().load(force)

    def _read(self, document, result, error):
        # data is None for this page: keep the path, mark loaded
        if document is not self.loading:
            return GLib.SOURCE_REMOVE
        self.loading = None
        if error is not None:
            self.path = None
            self.source.set_text(tr('No data could be read: %s') % short_error(error))
            return GLib.SOURCE_REMOVE
        self.data, self.path = True, result[1]
        document['analysis'][self.key] = (True, self.path)
        self.loaded()
        return GLib.SOURCE_REMOVE

    def set_ready(self, ready):
        self.run_button.set_sensitive(ready and self.task is None)

    def use_selection(self):
        view = self.window.structure_view_of(self.document) if self.document is not None else None
        text = selection_text(view)
        if not text:
            self.window.toast(tr("No atoms selected yet: select atoms in this file's structure tab first."))
            return
        self.atoms_entry.set_text(text)

    def request(self):
        atoms = parse_atoms(self.atoms_entry.get_text(), list(self.document['data']['symbols']))
        request = dict(path=self.path, orbital=DBAND_ORBITALS[self.orbital.get_selected()],
                       spin=DBAND_SPINS[self.spin.get_selected()][0])
        if atoms is not None:
            request['atoms'] = [i+1 for i in atoms]
        for key, entry in (('emin', self.emin), ('emax', self.emax)):
            text = entry.get_text().strip()
            try:
                request[key] = float(text) if text else None
            except ValueError:
                raise ValueError(tr('Enter numbers for the energy range (eV), or leave it empty.')) from None
        return request

    def start(self, command_factory=None):
        from p4vasp.ase_bulk import BulkTask
        from p4vasp.dos_analysis import worker_command
        if self.path is None:
            return None
        try:
            request = self.request()
        except ValueError as error:
            self.set_status(str(error), error=True)
            return None
        self.show_result(None)
        self.hint.set_visible(False)
        task = BulkTask(request, lambda result, error: GLib.idle_add(self._finished, task, result, error),
                        timeout=120, command_factory=command_factory or worker_command, label='d-band analysis')
        self.task = task
        self.set_status(tr('Reading the projected DOS and analyzing…'))
        self.run_button.set_sensitive(False)
        self.cancel_button.set_sensitive(True)
        task.start()
        return task

    def _finished(self, task, result, error):
        if self.task is not task:
            return GLib.SOURCE_REMOVE
        self.task = None
        self.cancel_button.set_sensitive(False)
        self.run_button.set_sensitive(self.path is not None)
        if error:
            self.hint.set_visible(bool(MISSING.search(error)))
            self.set_status(tr('Analysis failed: %s') % error, error=True)
            return GLib.SOURCE_REMOVE
        self.show_result(result)
        center = next((value for name, value, _ in result['rows'] if name.endswith('center')), None)
        self.document.setdefault('analysis', {})['dband_center'] = (center, tr('%s-band center') % result['band_label'])
        self.panel.dos_page.redraw()
        self.set_status(tr('Atoms %s; %s; %s; E − E_F %.4g to %.4g eV. %s') % (
            electronic_data.compact([i-1 for i in result['atoms']]), result['orbital'],
            dict(DBAND_SPINS)[result['spin']], result['emin'], result['emax'],
            tr('Sum: total over the chosen atoms and spin channels, not averaged per atom.')))
        return GLib.SOURCE_REMOVE

    def cancel(self):
        if self.task is not None:
            self.task.cancel()
            self.task = None
            self.cancel_button.set_sensitive(False)
            self.run_button.set_sensitive(self.path is not None)
            self.set_status(tr('Canceled.'))

    def shutdown(self):
        if self.task is not None:
            self.task.cancel()
            self.task = None

    def set_status(self, text, error=False):
        self.status.set_text(text)
        (self.status.add_css_class if error else self.status.remove_css_class)('error')

    def rows(self, result):
        label = result['band_label']
        rows = []
        for name, value, unit in result['rows']:
            key = name.split('-band ', 1)[-1]
            title = DBAND_ROWS[key] % label if key in DBAND_ROWS else name
            rows.append((title, tr('Cannot compute') if value is None else '%.3f' % value, unit))
        return rows

    def show_result(self, result):
        self.result = result
        while (row := self.results.get_row_at_index(0)) is not None:
            self.results.remove(row)
        if result is None:
            self.row(self.results, tr('No result yet'))
        else:
            for title, value, unit in self.rows(result):
                self.row(self.results, title, Gtk.Label(label='%s %s' % (value, unit), selectable=True))
        self.notes.set_text('\n'.join(result.get('notes', [])) if result else '')
        for button in (self.copy_button, self.csv_button, self.script_button):
            button.set_sensitive(result is not None)

    def copy(self):
        if self.result is not None:
            text = '\n'.join('\t'.join(row) for row in self.rows(self.result))
            self.get_clipboard().set(text)
            self.window.toast(tr('d-band results copied'))

    def save_dialog(self, name, callback):
        from p4vasp.gtk4 import Gio
        dialog = Gtk.FileDialog(title=tr('Export'), modal=True, initial_name=name)
        folder = os.path.dirname(self.path) if self.path else None
        if folder:
            dialog.set_initial_folder(Gio.File.new_for_path(folder))

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return
            if target is not None and target.get_path():
                callback(target.get_path())
        dialog.save(self.window, None, done)
        return dialog

    def save_csv(self, path):
        from p4vasp.dos_analysis import save_result
        try:
            if os.path.exists(path):
                os.remove(path)  # the file dialog already asked before replacing
            save_result(path, self.result)
        except Exception as error:
            self.window.toast(tr('Could not export: %s') % short_error(error))
            return False
        self.window.toast(tr('Exported %s') % path)
        return True

    def save_script(self, path):
        from p4vasp.dos_replay import save_scripts
        try:
            paths = save_scripts(path, self.result)
        except Exception as error:
            self.window.toast(tr('Could not export the script: %s') % short_error(error))
            return False
        self.window.toast(tr('Exported %s') % enumeration().join(str(p) for p in paths))
        return True
