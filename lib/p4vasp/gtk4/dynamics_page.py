"""分析 · 声子色散 and 速度自相关 (1.x Analysis › Phonon dispersion, Phonon k-points path, VAC).

Decisions of 2026-12-13 (user: 按建议): the k-point path is edited as a table on
the page (1.x Phonon k-points path; the GLUT path window is not carried over),
read from and saved to the DYNA file as in 1.x; plots open as tabs in the centre.
Numbers come from `phonon_data` (1.x PhononsCalculation with numpy) and
`vac_data` (1.x VAC applet).
"""
import os
from p4vasp.i18n import tr

from p4vasp import phonon_data, plot_model, vac_data
from p4vasp.gtk4 import Gio, GLib, Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage, xml_system
from p4vasp.gtk4.model_panel import caption, short_error

SHOW = (('vac', tr('Velocity autocorrelation VAC')), ('spectrum', tr('Vibrational spectrum (Fourier transform of the VAC)')))
ATOMS = (('all', tr('All atoms')), ('selected', tr('Atoms selected in the structure tab')))


def spin(low, high, step, value, digits=0):
    button = Gtk.SpinButton.new_with_range(low, high, step)
    button.set_digits(digits)
    button.set_value(value)
    return button


class PhononPage(AnalysisPage):
    title = tr('Phonon dispersion')
    key = plot_key = 'phonon'
    intro = (tr('Computes phonon frequencies along a k-point path from the primitive cell, supercell and force constants in vasprun.xml, as 1.x Phonon dispersion; edit the path in the table below (1.x Phonon k-points path), which reads and writes DYNA in the calculation folder.'))

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading(tr('k-point path (reciprocal coordinates)'))
        self.path_source = caption('')
        self.box.append(self.path_source)
        self.grid = Gtk.Grid(column_spacing=4, row_spacing=4)
        self.box.append(self.grid)
        self.path_rows = []
        buttons = Gtk.Box(spacing=6)
        add = Gtk.Button(label=tr('Add a segment'), tooltip_text=tr('Starts at the end of the previous segment'))
        add.connect('clicked', lambda *_: self.add_row())
        buttons.append(add)
        self.save_button = Gtk.Button(label=tr('Save DYNA…'))
        self.save_button.connect('clicked', lambda *_: self.save())
        buttons.append(self.save_button)
        reload_button = Gtk.Button(label=tr('Reload file'), tooltip_text=tr('Read vasprun.xml and DYNA again'))
        reload_button.connect('clicked', lambda *_: self.load(force=True))
        buttons.append(reload_button)
        self.box.append(buttons)
        group = self.boxed()
        self.size = spin(2, 1000, 1, 51)
        self.row(group, tr('Points per segment'), self.size, subtitle=tr('Same as the point count in 1.x DYNA'))
        self.unit = Gtk.DropDown.new_from_strings([label for _, label, _ in phonon_data.UNITS])
        self.unit.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Frequency unit'), self.unit)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        self.draw_button = Gtk.Button(label=tr('Plot'))
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        self.box.append(self.draw_button)
        self.box.append(caption(tr('Negative frequencies are imaginary (λ < 0). Unit conversion assumes force constants in eV/Å² and masses in amu (VASP units); 1.x plotted the unconverted √λ, available as “1.x raw values”.')))
        self.set_path(phonon_data.default_path()['segments'])

    # ---- the path table -----------------------------------------------------
    def set_path(self, segments):
        while (child := self.grid.get_first_child()) is not None:
            self.grid.remove(child)
        for column, text in enumerate((tr('Start point'), 'kx', 'ky', 'kz', tr('End point'), 'kx', 'ky', 'kz')):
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
        remove = Gtk.Button(icon_name='list-remove-symbolic', tooltip_text=tr('Remove this segment'))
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
            self.window.toast(tr('The path needs at least one segment.'))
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
                    raise ValueError(tr('The k-points of segment %d must be numbers.') % (index+1))
                continue
            found.append([texts[0], k1, texts[4], k2])
        return found

    def dyna(self):
        source = (self.data or {}).get('dyna') or phonon_data.default_path()
        return dict(source, size=int(self.size.get_value()), segments=self.segments())

    def save(self):
        folder = os.path.dirname(self.path) if self.path else None
        dialog = Gtk.FileDialog(title=tr('Save DYNA'), modal=True, initial_name='DYNA')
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
            self.window.toast(tr('Could not save: %s') % short_error(error))
            return False
        self.window.toast(tr('Saved %s') % path)
        return True

    # ---- data ---------------------------------------------------------------
    def read(self, document):
        system, path = xml_system(document, tr('Phonon dispersion'))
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
        self.path_source.set_text(tr('Path from %s') % self.data['dyna_path'] if self.data['dyna_path'] else
                                  tr('No DYNA in the folder, so Γ → X is used for now; after editing you can “Save DYNA…”.'))
        data = self.data['data']
        self.summary.set_text(tr('Primitive cell %d atoms (%s), supercell %d atoms.') % (
            len(data['masses']), ' '.join(data['symbols']), data['force_constants'].shape[1]))

    def unit_of(self):
        return phonon_data.UNITS[self.unit.get_selected()]

    def plot_title(self):
        return tr('%s · Phonon dispersion') % self.document['title']

    def make_plot(self):
        dyna = self.dyna()
        if not dyna['segments']:
            raise ValueError(tr('The path needs at least one segment.'))
        lattice = self.data['data']['primitive'][0]
        points, distance, ticks = phonon_data.path_points(dyna, lattice)
        omega = self.data['model'].frequencies(points)
        _, unit, factor = self.unit_of()
        bands = [[w[b]*factor for w in omega] for b in range(len(omega[0]))]
        lowest = min(min(band) for band in bands)
        data = self.data['data']
        self.summary.set_text(tr('Primitive cell %d atoms (%s), supercell %d atoms; %d k-points, %d phonon branches.\nLowest %.4g %s%s') % (
            len(data['masses']), ' '.join(data['symbols']), data['force_constants'].shape[1], len(points),
            len(bands), lowest, unit, tr(' (imaginary modes present)') if lowest < -1e-6*abs(factor) else ''))
        series = [plot_model.Series(tr('Branch %d') % (b+1), distance, band, color=plot_model.PALETTE[0], points=False,
                                    legend=False) for b, band in enumerate(bands)]
        return plot_model.Plot(tr('%s · Phonon dispersion') % self.document['title'], '', tr('Frequency (%s)') % unit, series,
                               xticks=ticks, hlines=[(0., '')], limits=(distance[0], distance[-1], None, None))


class VacPage(AnalysisPage):
    title = tr('Velocity autocorrelation (VAC)')
    key = plot_key = 'vac'
    intro = (tr('Velocity autocorrelation function of a molecular dynamics vasprun.xml and its Fourier transform (vibrational spectrum), as 1.x VAC; can be limited to the atoms selected in the structure tab.'))

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.cache = {}
        self.heading(tr('Data'))
        group = self.boxed()
        self.skip = spin(0, 1000000, 1, 0)
        self.row(group, tr('Skip first steps'), self.skip, subtitle=tr('After changing it, click “Reload file”'))
        self.atoms = Gtk.DropDown.new_from_strings([label for _, label in ATOMS])
        self.atoms.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Atom'), self.atoms)
        self.unwrap = Gtk.Switch(active=True)
        self.unwrap.connect('notify::active', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Use the nearest image across cell boundaries'), self.unwrap,
                 subtitle=tr('New in V2; turn off to use the wrapped coordinates directly, as 1.x'))
        self.heading(tr('What to plot'))
        group = self.boxed()
        self.show_kind = Gtk.DropDown.new_from_strings([label for _, label in SHOW])
        self.show_kind.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Graph'), self.show_kind)
        self.window_kind = Gtk.DropDown.new_from_strings([label for _, label in vac_data.WINDOWS])
        self.window_kind.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Window function'), self.window_kind)
        self.smooth = Gtk.Switch()
        self.smooth.connect('notify::active', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Savitzky–Golay smoothing'), self.smooth)
        self.left, self.right, self.terms = spin(0, 200, 1, 5), spin(0, 200, 1, 5), spin(0, 10, 1, 3)
        for button in (self.left, self.right, self.terms):
            button.connect('value-changed', lambda *_: self.smooth.get_active() and self.update_plot(select=False))
        self.row(group, tr('Smoothing: left / right / polynomial terms'), self.left, self.right, self.terms)
        self.limit = spin(100, 100000, 100, 5000)
        self.limit.connect('value-changed', lambda *_: self.update_plot(select=False))
        self.row(group, tr('Spectrum axis maximum (cm⁻¹)'), self.limit, subtitle=tr('Fixed at 5000 in 1.x'))
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        buttons = Gtk.Box(spacing=6)
        self.draw_button = Gtk.Button(label=tr('Plot'), hexpand=True)
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        buttons.append(self.draw_button)
        reload_button = Gtk.Button(label=tr('Reload file'))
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
            raise ValueError(tr('No atoms selected yet: select atoms in the structure tab of %s, then plot.') % self.document['title'])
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
        potim = '%g fs' % data['potim'] if data['potim'] else tr('unknown (1 fs assumed; the spectrum axis is wrong)')
        self.summary.set_text(tr('%d steps (skipped first %d, used %d), %d atoms, POTIM %s. %s') % (
            data['steps'], data['skip'], len(data['fractional']), data['fractional'].shape[1], potim, extra))

    def plot_title(self):
        return '%s · VAC' % self.document['title']

    def make_plot(self):
        values, atoms = self.vac()
        which = tr('Selected atoms %s') % ' '.join(str(i+1) for i in atoms[:12]) if atoms is not None else tr('All atoms')
        self.update_summary(tr('\n%s; %d VAC points.') % (which, len(values)))
        title = self.document['title']
        if SHOW[self.show_kind.get_selected()][0] == 'vac':
            steps = list(range(len(values)))
            return plot_model.Plot(tr('%s · Velocity autocorrelation') % title, tr('Step (relative to the first velocity)'), 'VAC', [
                plot_model.Series('VAC', steps, values, points=False)], note=which, hlines=[(0., '')])
        smoothing = ((int(self.left.get_value()), int(self.right.get_value()), int(self.terms.get_value()))
                     if self.smooth.get_active() else None)
        wavenumbers, intensity = vac_data.spectrum(values, self.data['potim'],
                                                   vac_data.WINDOWS[self.window_kind.get_selected()][0], smoothing)
        high = min(self.limit.get_value(), wavenumbers[-1]) if len(wavenumbers) > 1 else None
        return plot_model.Plot(tr('%s · Vibrational spectrum') % title, tr('Wavenumber (cm⁻¹)'), tr('Intensity (arb. units)'), [
            plot_model.Series(tr('Spectrum'), wavenumbers, intensity, points=False)], note=which,
            limits=(0., high, None, None))
