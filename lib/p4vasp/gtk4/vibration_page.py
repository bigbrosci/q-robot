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
from p4vasp.i18n import punct, tr
import os
import re
from pathlib import Path

from p4vasp import vibrations
from p4vasp.gtk4 import Adw, Gio, GLib, Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage
from p4vasp.gtk4.model_panel import InstallHint, caption, short_error

FRAMES = 24          # animation frames per period
PERIOD = 1.5         # seconds per period (1.x default)
MODELS = (('harmonic', tr('Harmonic (surfaces, adsorbates)')), ('gas', tr('Ideal gas (isolated molecule)')))
STATES = (('minimum', tr('Minimum')), ('ts', tr('Transition state')))
GEOMETRIES = (('nonlinear', tr('nonlinear')), ('linear', tr('Linear')), ('monatomic', tr('monatomic')))
EV_TO_KJ_MOL = 1.602176634e-19*6.02214076e23/1000
MISSING = re.compile(r'install-science|unavailable|could not start|cannot start|no module', re.I)


def outcar_path(document):
    """The frequency OUTCAR of a document: the file itself, or OUTCAR beside it."""
    if not document.get('path'):
        raise ValueError(tr('A new structure has no calculation files.'))
    path = Path(document['path'])
    if path.name.upper().startswith('OUTCAR'):
        return path
    if (path.parent/'OUTCAR').is_file():
        return path.parent/'OUTCAR'
    raise ValueError(tr('Vibrational analysis needs the OUTCAR of a frequency calculation (IBRION = 5/6; there is no OUTCAR next to the current file).'))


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
    rows = (('electronic_energy_eV', tr('Electronic energy E'), 'E_DFT'),
            ('ZPE_eV', tr('Zero-point energy ZPE'), '½ Σ hν'),
            ('U_eV', tr('Internal energy U'), 'E + ZPE + U_th' if gas else 'E + ZPE + U_v'),
            ('H_eV', tr('Enthalpy H'), 'U + k_B T' if gas else '—'),
            ('S_eV_per_K', tr('Entropy S (per K)'), 'Σ S_i' if gas else 'S_v'),
            ('TS_eV', 'T × S', 'T × S'),
            ('correction_eV', tr('Correction Δ') + kind, base + ' − E − TS'),
            ('free_energy_eV', (tr('Gibbs free energy ') if kind == 'G' else tr('Helmholtz free energy ')) + kind, base + ' − TS'))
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
    title = tr('Vibrational modes and thermochemistry')
    key = 'vibrations'
    plot_key = ''
    intro = (tr('Reads the OUTCAR of a frequency calculation (IBRION = 5/6), as 1.x Vibrations: click a mode to loop it in the structure tab; for an imaginary mode the structure can be pushed along the mode into a new tab; thermochemistry is computed in the background with ASE.'))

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

        self.heading(tr('Mode'))
        self.mode_note = caption('')
        self.box.append(self.mode_note)
        self.modes = self.boxed()

        self.heading(tr('Animate'))
        group = self.boxed()
        self.play_button = Gtk.ToggleButton(icon_name='media-playback-start-symbolic', tooltip_text=tr('Play / Pause'))
        self.play_button.connect('toggled', lambda *_: self.play_toggled())
        self.row(group, tr('Play in the structure tab'), self.play_button, subtitle=tr('Clicking a mode above also starts playback'))
        self.amplitude = Gtk.SpinButton.new_with_range(.1, 10, .1)
        self.amplitude.set_digits(1)
        self.amplitude.set_value(1)
        self.amplitude.connect('value-changed', lambda *_: self.mode is not None and self.animate(self.mode))
        self.row(group, tr('Amp. ×'), self.amplitude, subtitle=tr('Multiplies the mode displacement vector, only for visibility; dimensionless'))

        self.heading(tr('Displaced structure'))
        group = self.boxed()
        self.scale = Gtk.SpinButton.new_with_range(-1, 1, .1)
        self.scale.set_digits(1)
        self.row(group, tr('Scale × mode vector'), self.scale, subtitle=tr('−1 to 1; imaginary modes only (push off the transition state along the reaction coordinate)'))
        self.displace_button = Gtk.Button(label=tr('Open the displaced structure in a new tab'))
        self.displace_button.connect('clicked', lambda *_: self.open_displaced())
        self.box.append(self.displace_button)

        self.heading(tr('Thermochemistry'))
        group = self.boxed()
        self.model = Gtk.DropDown.new_from_strings([label for _, label in MODELS])
        self.model.connect('notify::selected', lambda *_: self.model_changed())
        self.row(group, tr('Model'), self.model)
        self.state = Gtk.DropDown.new_from_strings([label for _, label in STATES])
        self.state.connect('notify::selected', lambda *_: self.invalidate())
        self.row(group, tr('Stationary point'), self.state, subtitle=tr('Only a label; imaginary modes are never counted'))
        self.temperature = Gtk.Entry(text='298.15', width_chars=9)
        self.row(group, tr('Temperature (K)'), self.temperature)
        self.pressure = Gtk.Entry(text='101325', width_chars=9)
        self.gas_rows = [self.row(group, tr('Pressure (Pa)'), self.pressure)]
        self.geometry = Gtk.DropDown.new_from_strings([label for _, label in GEOMETRIES])
        self.geometry.connect('notify::selected', lambda *_: self.propose_modes())
        self.gas_rows.append(self.row(group, tr('Molecular geometry'), self.geometry))
        self.spin = Gtk.Entry(text='0', width_chars=9)
        self.gas_rows.append(self.row(group, tr('Spin S'), self.spin, subtitle=tr('Not the multiplicity: enter 1 for triplet O₂')))
        self.symmetry = Gtk.Entry(text='1', width_chars=9)
        self.gas_rows.append(self.row(group, tr('Symmetry number σ'), self.symmetry))
        line = Gtk.Box(spacing=4)
        self.energy = Gtk.Entry(width_chars=12, hexpand=True, placeholder_text=tr('Leave empty to compute only the correction'))
        self.energy_button = Gtk.Button(label=tr('Take another OUTCAR…'), tooltip_text=tr('Reads the energy of the last ionic step of another OUTCAR'))
        self.energy_button.connect('clicked', lambda *_: self.choose_energy())
        line.append(self.energy)
        line.append(self.energy_button)
        self.row(group, tr('Electronic energy E (eV)'), line)
        for entry in (self.temperature, self.pressure, self.spin, self.symmetry, self.energy):
            entry.connect('changed', lambda *_: self.invalidate())
        self.box.append(caption(tr('Real frequencies below 50 cm⁻¹ count as 50 cm⁻¹; imaginary modes are never counted (as 1.x).')))
        buttons = Gtk.Box(spacing=6)
        self.compute_button = Gtk.Button(label=tr('Get Thermochemistry'), hexpand=True)
        self.compute_button.add_css_class('suggested-action')
        self.compute_button.connect('clicked', lambda *_: self.compute())
        self.cancel_button = Gtk.Button(label=tr('Cancel'), sensitive=False)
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
        self.save_button = Gtk.Button(label=tr('Save results and Python script…'))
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
        self.mode_note.set_text(tr('%d modes (%d imaginary); %s; masses: %s. %s') % (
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
            self.row(self.modes, tr('No modes'))
            return
        for index, mode in enumerate(self.data['modes']):
            row = Adw.ActionRow(title=tr('Mode %d') % mode['index'], subtitle=frequency_text(mode)+(tr(' (imaginary)') if mode['imaginary'] else ''),
                                activatable=True)
            check = Gtk.CheckButton(active=not mode['imaginary'] and mode['cm1'] > 0, valign=Gtk.Align.CENTER,
                                    sensitive=not mode['imaginary'], tooltip_text=tr('Include in ideal-gas thermochemistry'))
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
        title = tr('%s · Vibrations') % self.document['title']
        document = documents.new_trajectory(frames, title, tr('Mode %d (%s)') % (mode['index'], frequency_text(mode)),
                                            os.path.dirname(self.path), (tr('Equilibrium structure'), tr('Equilibrium structure')))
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
        self.window.set_status(tr('Mode %d: %s, amplitude × %g. After pausing, step through frames in “Structure · Display” or export the trajectory.') % (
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
        self.window.set_status(tr('Opened %s in a new tab (unsaved): mode %d displacement × %+.1f. Save it with “Save as POSCAR…” (Ctrl+S).') % (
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
        self.status.set_text(tr('Ideal gas: %d modes checked; a %s molecule needs %d (translations and rotations excluded).') % (
            chosen, dict(GEOMETRIES)[GEOMETRIES[self.geometry.get_selected()][0]], self.needed_modes()))

    def apply_energy(self, record):
        self.energy_source = record
        self.energy.set_text('' if record is None else repr(float(record['value_eV'])))
        if record is None:
            self.energy.set_tooltip_text(tr('OUTCAR has no energy for the first ionic step: enter it by hand or take another OUTCAR.'))
        else:
            step = tr('the first ionic step') if record['ionic_step'] == 1 else tr('the last ionic step')
            self.energy.set_tooltip_text(tr('Taken from %s: %s\n%s\nYou can edit it.') % (step, record['quantity'], record['path']))

    def request(self):
        modes = self.data['modes']
        gas = self.model_key() == 'gas'
        try:
            temperature = float(self.temperature.get_text())
            pressure = float(self.pressure.get_text()) if gas else 101325.
            if not (math.isfinite(temperature) and temperature > 0 and math.isfinite(pressure) and pressure > 0):
                raise ValueError
        except ValueError:
            raise ValueError(tr('Temperature and pressure must be positive numbers.')) from None
        text = self.energy.get_text().strip()
        if text:
            try:
                float(text)
            except ValueError:
                raise ValueError(tr('Enter a number for the electronic energy (eV), or leave it empty to compute only the correction.')) from None
        if gas:
            try:
                spin, symmetry = float(self.spin.get_text()), int(self.symmetry.get_text())
                if spin < 0 or abs(2*spin-round(2*spin)) > 1e-8 or symmetry < 1:
                    raise ValueError
            except ValueError:
                raise ValueError(tr('Spin S must be 0, 0.5, 1 …, and the symmetry number a positive integer.')) from None
            selected = [i for i, check in enumerate(self.checks) if check.get_active()]
            if len(selected) != self.needed_modes():
                raise ValueError(tr('Ideal gas needs exactly %d modes checked (now %d).') % (self.needed_modes(), len(selected)))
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
        return self.start(request, 'thermo', tr('Computing thermochemistry in the background…'))

    def choose_energy(self):
        dialog = Gtk.FileDialog(title=tr('OUTCAR to take the energy from (last ionic step)'), modal=True)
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
        return self.start(dict(action='energy', path=str(path), step='last'), 'energy', tr('Reading the energy of the last ionic step…'))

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
            self.set_status(tr('Could not finish: %s') % error, error=True)
        elif kind == 'energy':
            self.apply_energy(result)
            self.set_status(tr('The electronic energy now comes from the last ionic step of the chosen OUTCAR; the modes are unchanged.'))
        else:
            self.show_result(result)
            GLib.timeout_add(100, self.reveal_result)  # after the table is laid out
            self.set_status(tr('Thermochemistry done (ASE %s). %s') % (result['ase_version'], ' '.join(result['warnings'])))
        self.controls()
        return GLib.SOURCE_REMOVE

    def cancel(self):
        if self.task is not None:
            self.task.cancel()
            self.task = None
            self.set_status(tr('Canceled.'))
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
            self.row(self.results, tr('No result yet'), subtitle=tr('Choose a model, then click “Compute thermochemistry”'))
            return
        settings = result['request_settings']
        text = 'T = %g K' % result['temperature_K']
        if result['pressure_Pa'] is not None:
            text += punct(', P = %g Pa, %s, S = %s, σ = %s') % (result['pressure_Pa'], dict(GEOMETRIES)[settings['geometry']],
                                                     settings['spin'], settings['symmetry'])
        text += tr('; modes included: %s') % ' '.join(map(str, result['selected_modes']))
        self.conditions.set_text(text)
        for label, equation, ev, molar in result_rows(result):
            value = Gtk.Label(label='%s\n%s' % (ev, molar), justify=Gtk.Justification.RIGHT, selectable=True, xalign=1)
            row = self.row(self.results, label, value, subtitle=equation)
            if equation.endswith(' − E − TS'):
                row.add_css_class('accent')

    def reveal_result(self):
        """Scroll the page down to the result table (1.x reveal_result)."""
        adjustment = self.get_first_child().get_vadjustment()
        adjustment.set_value(adjustment.get_upper()-adjustment.get_page_size())
        return GLib.SOURCE_REMOVE

    def save_dialog(self):
        dialog = Gtk.FileDialog(title=tr('Save the thermochemistry result (.json) and replay script (.py)'), modal=True,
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
            self.window.toast(tr('Not overwritten: %s or a .py of the same name exists; choose another file name.') % os.path.basename(path))
            return False
        except Exception as error:
            self.window.toast(tr('Could not save: %s') % short_error(error))
            return False
        self.window.toast(tr('Saved %s and %s (python %s recomputes it; needs ASE)') % (report, script, script.name))
        return True
