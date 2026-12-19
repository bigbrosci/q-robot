"""Read a NEB root or the parent of an open image, independent of path generation."""
from pathlib import Path

from p4vasp import plot_model
from p4vasp.gtk4 import GLib, Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage
from p4vasp.gtk4.model_panel import caption
from p4vasp.i18n import tr


class NebResultsPage(AnalysisPage):
    key = plot_key = 'neb_results'
    title = tr('NEB results')
    intro = tr('Select the NEB folder with all image OUTCAR files. Barriers use sampled energies and do not confirm convergence.')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        buttons = Gtk.Box(spacing=6)
        choose = Gtk.Button(label=tr('Choose folder…'), hexpand=True)
        choose.connect('clicked', self.choose)
        buttons.append(choose)
        self.reload = Gtk.Button(icon_name='view-refresh-symbolic', tooltip_text=tr('Refresh'))
        self.reload.connect('clicked', lambda *_: self.read_folder(self.document, force=True))
        buttons.append(self.reload)
        self.box.append(buttons)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        self.plot_button = Gtk.Button(label=tr('Plot'))
        self.plot_button.add_css_class('suggested-action')
        self.plot_button.connect('clicked', lambda *_: self.update_plot(select=True))
        self.box.append(self.plot_button)
        self.table = Gtk.Label(xalign=0, selectable=True)
        self.table.add_css_class('monospace')
        self.box.append(self.table)

    def choose(self, *_):
        def chosen(dialog, result):
            try:
                file = dialog.select_folder_finish(result)
            except GLib.Error:
                return
            if file and file.get_path():
                folder = Path(file.get_path())
                self.read_folder(dict(path=None, folder=str(folder), title=folder.name), force=True)
        Gtk.FileDialog(title=self.title, modal=True).select_folder(self.window, None, chosen)

    def load(self, force=False):
        doc = self.window.analysis_document()
        if doc is None or not (doc.get('path') or doc.get('folder')):
            if self.document is None:
                self.source.set_text('')
                self.set_ready(False)
            return
        self.read_folder(doc, force)

    def read_folder(self, document, force=False):
        if document is None:
            return
        if force:
            document.get('analysis', {}).pop(self.key, None)
        if self.loading is not document:
            self.loading = None
        super().load(force, document)

    def read(self, document):
        from brain.neb import read_profile
        root = Path(self.window._folder(document))
        if root.name.isdigit() and not (root/'00').is_dir():
            root = root.parent
        return read_profile(root), str(root)

    def cleared(self):
        self.summary.set_text('')
        self.table.set_text('')

    def set_ready(self, ready):
        self.plot_button.set_sensitive(ready)
        self.reload.set_sensitive(self.document is not None and self.loading is None)

    def _read(self, document, result, error):
        outcome = super()._read(document, result, error)
        self.reload.set_sensitive(self.document is not None and self.loading is None)
        return outcome

    def loaded(self):
        super().loaded()
        profile = self.data
        self.summary.set_text('\n'.join(f'{label}   {value:.4f} eV' for label, value in (
            (tr('Forward barrier'), profile.forward), (tr('Reverse barrier'), profile.reverse),
            (tr('Reaction energy'), profile.reaction))))
        rows = ['      E(σ→0) / eV     ΔE / eV']
        rows.extend(f'{name:>3} {e:14.6f} {delta:11.6f}'
                    for name, e, delta in zip(profile.names, profile.energies, profile.relative))
        self.table.set_text('\n'.join(rows))

    def make_plot(self):
        profile = self.data
        series = plot_model.Series('ΔE', list(range(len(profile.names))), list(profile.relative))
        return plot_model.Plot(self.title, tr('Image index'), 'ΔE (eV)', [series],
                               'OUTCAR · energy(sigma→0)', xticks=list(enumerate(profile.names))
                               if len(profile.names) <= 16 else None)
