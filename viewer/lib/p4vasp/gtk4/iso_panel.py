"""显示 › Isosurface (1.x Control › Isosurface): file, subtraction, level, downsampling, points, ± surfaces.

Settings are kept per tab in view.iso; the grid (view.iso_volume) and the
triangles (view.iso_mesh) are computed by p4vasp.iso_mesh in a worker thread,
and results of a superseded request are dropped. Changing the level, the
negative surface or points reuses the loaded grid; the file, subtraction and
downsampling read the file again.
"""
import os
import threading

from p4vasp import iso_mesh
from p4vasp.gtk4 import Gio, GLib, Gtk
from p4vasp.i18n import punct, tr

DEFAULT = dict(source=None, subtract=None, level=None, factors=(2, 2, 2), points=False, negative=True)


def folder_of(document):
    path = document.get('path') if document else None
    if not path:
        return document.get('folder') if document else None
    return path if os.path.isdir(path) else os.path.dirname(path)


class IsoPanel(Gtk.Box):
    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        self.window = window
        self.syncing = False
        self.request = 0
        self.busy = False
        self.sources = [None]

        top = Gtk.Box(spacing=6)
        self.source_choice = Gtk.DropDown.new_from_strings([tr('None')])
        self.source_choice.set_hexpand(True)
        self.source_choice.set_tooltip_text(tr('Volumetric file next to the structure (CHG, CHGCAR, ELFCAR, LOCPOT, PARCHG)'))
        self.source_choice.connect('notify::selected', lambda *_: self._source_chosen())
        top.append(self.source_choice)
        self.file_button = Gtk.Button(label=tr('File…'), tooltip_text=tr('Open another volumetric file'))
        self.file_button.connect('clicked', lambda *_: self.choose_file('source'))
        top.append(self.file_button)
        self.append(top)

        subtract = Gtk.Box(spacing=6)
        self.subtract_button = Gtk.Button(label=tr('Subtract file…'),
                                          tooltip_text=tr('Show this file minus another one on the same grid (e.g. charge density difference)'))
        self.subtract_button.connect('clicked', lambda *_: self.choose_file('subtract'))
        subtract.append(self.subtract_button)
        self.subtract_label = Gtk.Label(xalign=0, hexpand=True, ellipsize=3)
        self.subtract_label.add_css_class('dim-label')
        subtract.append(self.subtract_label)
        self.subtract_clear = Gtk.Button(icon_name='edit-clear-symbolic', tooltip_text=tr('Do not subtract'))
        self.subtract_clear.connect('clicked', lambda *_: self.change(subtract=None, reload=True))
        subtract.append(self.subtract_clear)
        self.append(subtract)

        level = Gtk.Box(spacing=6)
        level.append(Gtk.Label(label=tr('Level')))
        self.level_entry = Gtk.Entry(hexpand=True, input_purpose=Gtk.InputPurpose.NUMBER,
                                     tooltip_text=tr('Isosurface value in the units of the file; Enter applies'))
        self.level_entry.connect('activate', lambda *_: self.apply_level())
        level.append(self.level_entry)
        self.level_buttons = {}
        for name, label in (('minimum', tr('Min')), ('average', tr('Avg')), ('maximum', tr('Max'))):
            button = Gtk.Button(label=label)
            button.connect('clicked', lambda b, n=name: self.level_from(n))
            level.append(button)
            self.level_buttons[name] = button
        self.append(level)

        sample = Gtk.Box(spacing=6)
        sample.append(Gtk.Label(label=tr('Downsample')))
        self.factor_spins = []
        for axis in 'abc':
            spin = Gtk.SpinButton.new_with_range(1, 8, 1)
            spin.set_value(2)
            spin.set_tooltip_text(tr('Merge this many grid points along %s (lowered to a divisor of the grid)') % axis)
            spin.connect('value-changed', lambda *_: self._factors_changed())
            sample.append(spin)
            self.factor_spins.append(spin)
        for factors in ((1, 1, 1), (2, 2, 2)):
            button = Gtk.Button(label='%d%d%d' % factors)
            button.connect('clicked', lambda b, f=factors: self.set_factors(f))
            sample.append(button)
        self.append(sample)

        options = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
        options.add_css_class('boxed-list')
        self.points_switch = Gtk.Switch(valign=Gtk.Align.CENTER)
        self.points_switch.connect('notify::active', lambda *_: self._switched('points', self.points_switch))
        self.negative_switch = Gtk.Switch(active=True, valign=Gtk.Align.CENTER)
        self.negative_switch.connect('notify::active', lambda *_: self._switched('negative', self.negative_switch))
        from p4vasp.gtk4 import Adw
        for title, subtitle, switch in ((tr('Draw as points'), '', self.points_switch),
                                        (tr('Negative surface (−level)'), tr('Red; the positive surface is blue'), self.negative_switch)):
            row = Adw.ActionRow(title=title, subtitle=subtitle)
            row.add_suffix(switch)
            row.set_activatable_widget(switch)
            options.append(row)
        self.append(options)
        self.status = Gtk.Label(xalign=0, wrap=True)
        self.status.add_css_class('caption')
        self.status.add_css_class('dim-label')
        self.append(self.status)
        self.controls = [self.subtract_button, self.subtract_clear, self.level_entry, options]+list(self.level_buttons.values())+self.factor_spins

    # ---- state ------------------------------------------------------------------------------
    def view(self):
        return self.window.current_view()

    def settings(self, view):
        if view.iso is None:
            view.iso = dict(DEFAULT)
        return view.iso

    def refresh(self):
        """Show the current tab's isosurface settings."""
        view = self.view()
        self.syncing = True
        try:
            document = getattr(view, 'document', None)
            folder = folder_of(document)
            found = [os.path.join(folder, name) for name in iso_mesh.FILES
                     if folder and os.path.isfile(os.path.join(folder, name))]
            iso = self.settings(view) if view is not None else dict(DEFAULT)
            if iso['source'] and iso['source'] not in found:
                found.append(iso['source'])
            if [None]+found != self.sources:  # replacing the model re-emits notify::selected
                self.sources = [None]+found
                self.source_choice.set_model(Gtk.StringList.new([tr('None')]+[os.path.basename(p) for p in found]))
            if self.source_choice.get_selected() != self.sources.index(iso['source']):
                self.source_choice.set_selected(self.sources.index(iso['source']))
            self.subtract_label.set_text(os.path.basename(iso['subtract']) if iso['subtract'] else '')
            self.subtract_clear.set_visible(bool(iso['subtract']))
            self.level_entry.set_text('' if iso['level'] is None else '%.6g' % iso['level'])
            for spin, factor in zip(self.factor_spins, iso['factors']):
                spin.set_value(factor)
            self.points_switch.set_active(iso['points'])
            self.negative_switch.set_active(iso['negative'])
            for widget in [self.source_choice, self.file_button]:
                widget.set_sensitive(view is not None)
            for widget in self.controls:
                widget.set_sensitive(view is not None and iso['source'] is not None)
            self.describe(view)
        finally:
            self.syncing = False

    def describe(self, view, text=None):
        if text is None:
            text = ''
            volume = getattr(view, 'iso_volume', None) if view is not None else None
            mesh = getattr(view, 'iso_mesh', None) if view is not None else None
            if volume is not None and mesh is not None:
                count = sum(len(mesh[s][0])//3 for s in ('positive', 'negative') if mesh.get(s) is not None)
                text = tr('%d triangles at ±%.4g; grid %s (downsampled %s); min %.4g, avg %.4g, max %.4g') % (
                    count, mesh['level'], '×'.join(map(str, volume['grid'])), '×'.join(map(str, volume['factors'])),
                    volume['minimum'], volume['average'], volume['maximum'])
                if volume.get('mismatch'):
                    text += punct('; ')+tr('the file’s cell differs from the structure')
        self.status.set_text(text)
        self.status.set_visible(bool(text))

    # ---- changes ----------------------------------------------------------------------------
    def change(self, reload=False, remesh=False, **values):
        view = self.view()
        if self.syncing or view is None:
            return
        iso = self.settings(view)
        iso.update(values)
        if iso['source'] is None:
            view.iso_volume = None
            view.set_isosurface(None)
            self.refresh()
            return
        if reload or view.iso_volume is None:
            self.compute(view, read=True)
        elif remesh:
            self.compute(view, read=False)
        elif view.iso_mesh is not None:
            view.set_isosurface({k: view.iso_mesh[k] for k in ('level', 'positive', 'negative')}, iso['points'])
        self.refresh()

    def _source_chosen(self):
        index = self.source_choice.get_selected()
        view = self.view()
        if self.syncing or view is None or not 0 <= index < len(self.sources):
            return
        if self.sources[index] != self.settings(view)['source']:  # GTK may repeat a frozen notify
            self.change(source=self.sources[index], level=None, reload=True)

    def _factors_changed(self):
        view = self.view()
        factors = tuple(int(spin.get_value()) for spin in self.factor_spins)
        if not self.syncing and view is not None and factors != self.settings(view)['factors']:
            self.change(factors=factors, reload=True)

    def set_factors(self, factors):
        self.syncing = True
        try:
            for spin, factor in zip(self.factor_spins, factors):
                spin.set_value(factor)
        finally:
            self.syncing = False
        self._factors_changed()

    def _switched(self, name, switch):
        view = self.view()
        if not self.syncing and view is not None and switch.get_active() != self.settings(view)[name]:
            self.change(remesh=name == 'negative', **{name: switch.get_active()})

    def apply_level(self):
        text = self.level_entry.get_text().strip().replace(',', '.')
        try:
            level = float(text)
        except ValueError:
            self.window.toast(tr('Not a number: %s') % text)
            return
        self.change(level=level, remesh=True)

    def level_from(self, name):
        """Min / Avg / Max of the loaded grid (1.x buttons)."""
        view = self.view()
        if view is not None and view.iso_volume is not None:
            self.change(level=view.iso_volume[name], remesh=True)

    def choose_file(self, role):
        view = self.view()
        if view is None:
            return None
        dialog = Gtk.FileDialog(title=tr('Volumetric file (CHGCAR format)') if role == 'source' else tr('File to subtract'), modal=True)
        folder = folder_of(view.document)
        if folder:
            dialog.set_initial_folder(Gio.File.new_for_path(folder))

        def done(dialog, result):
            try:
                chosen = dialog.open_finish(result)
            except GLib.Error:
                return
            if chosen is not None and chosen.get_path():
                self.use_file(role, chosen.get_path())
        dialog.open(self.window, None, done)
        return dialog

    def use_file(self, role, path):
        if role == 'source':
            self.change(source=path, level=None, reload=True)
        else:
            self.change(subtract=path, reload=True)

    # ---- worker -----------------------------------------------------------------------------
    def compute(self, view, read):
        """Read (if read) and triangulate in a thread; the newest request wins."""
        self.request += 1
        request = self.request
        iso = dict(view.iso)
        volume = None if read else view.iso_volume
        structure_cell = view.data['cell'] if view.data else None
        self.busy = True
        self.describe(view, tr('Computing the isosurface of %s…') % os.path.basename(iso['source']))
        self.window.set_status(tr('Computing the isosurface of %s…') % os.path.basename(iso['source']))

        def work():
            try:
                loaded = volume or iso_mesh.load(iso['source'], iso['subtract'], iso['factors'])
                if structure_cell is not None:
                    import numpy
                    loaded['mismatch'] = not numpy.allclose(loaded['lattice'], structure_cell, atol=1e-3)
                level = iso['level'] if iso['level'] is not None else loaded['average']
                mesh = iso_mesh.mesh(loaded, level, iso['negative'])
                result, error = (loaded, mesh, level), None
            except Exception as problem:
                result, error = None, problem
            GLib.idle_add(self._done, view, request, result, error)
        threading.Thread(target=work, daemon=True).start()

    def _done(self, view, request, result, error):
        if request != self.request:
            return GLib.SOURCE_REMOVE  # superseded
        self.busy = False
        if error is not None:
            self.window.toast(tr('Cannot draw the isosurface: %s') % error)
            view.iso_volume = None
            view.set_isosurface(None)
            view.iso['source'] = None
        else:
            loaded, mesh, level = result
            view.iso_volume = loaded
            view.iso['level'] = level
            view.set_isosurface(mesh, view.iso['points'])
            self.window.set_status(tr('Isosurface of %s ready') % os.path.basename(view.iso['source']))
        if view is self.view():
            self.refresh()
        return GLib.SOURCE_REMOVE
