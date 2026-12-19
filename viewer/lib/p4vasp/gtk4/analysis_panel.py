"""分析 (1.x Analysis applets): an entry list with file hints, then one page per analysis.

Decisions of 2026-12-13 (user: 按建议): the 1.x analysis overview becomes this
entry list, which says for the current tab's folder whether the needed file is
there; plots open as tabs in the centre (`plot_view`), controls stay here.
Batches 1–6 brought every entry (收敛, DOS / 能带 / d 带, 振动 + 热化学, 局域势 +
介电, STM 二维, 声子色散 + VAC); stage 3 added K 点与布里渊区 (gtk4/reciprocal_view.py); an entry with a batch name would be one still to
migrate, shown dimmed with a hint to use 1.x.
"""
import os
from p4vasp.i18n import enumeration, punct, tr
import threading

from p4vasp import convergence_data, plot_model
from p4vasp.gtk4 import Adw, GLib, Gtk
from p4vasp.gtk4.model_panel import ModelPage, caption, short_error

# Analyses with a ⓘ: developed from a user's suggestion (p4vasp.suggestions).
SUGGESTED = {'dos': 'dos_plot'}
# (group, ((key, title, needed files (any one), batch or None when available, search words), ...))
ENTRIES = (
    (tr('Electronic structure'), (('dos', tr('DOS and Bands'), ('vasprun.xml',), None,
                  'dos bands pdos ldos fat band 态密度 能带 局域态密度 投影 胖能带'),
                 ('dband', tr('d-band center'), ('vasprun.xml', 'DOSCAR'), None, 'd-band center width filling pymatgen d带 带中心'),
                 ('kpoints', tr('k-points and Brillouin zone'), ('vasprun.xml', 'IBZKPT', 'KPOINTS'), None,
                  'k-points brillouin zone reciprocal ibzkpt kpoints path K 点 布里渊区 倒空间 倒格子 高对称点'))),
    (tr('Structure relaxation'), (('convergence', tr('Energy and force convergence'), ('vasprun.xml',), None,
                  'convergence energy forces relax 收敛 能量 力 离子步'),)),
    ('NEB', (('neb_results', tr('NEB results'), ('00/OUTCAR',), None,
              'neb results image barrier activation energy 势垒 反应路径'),)),
    (tr('Vibrations'), (('vibrations', tr('Vibrational modes and thermochemistry'), ('OUTCAR',), None,
              'vibrations frequency thermochemistry zpe 振动 频率 热化学 零点能'),)),
    (tr('Potential and dielectric'), (('locpot', tr('Local potential (planar average)'), ('LOCPOT',), None, 'local potential locpot work function 局域势 功函数'),
                 ('dielectric', tr('Dielectric function'), ('vasprun.xml',), None, 'dielectric optics loptics epsilon 介电 光学'))),
    (tr('Scanning tunneling microscopy'), (('stm', tr('STM (2D)'), ('PARCHG',), None, 'stm parchg constant current height 扫描隧道 恒流 恒高'),)),
    (tr('Phonons and dynamics'), (('phonon', tr('Phonon dispersion'), ('vasprun.xml',), None, 'phonon dispersion dyna force constants 声子 色散 k 点路径'),
                    ('vac', tr('Velocity autocorrelation (VAC)'), ('vasprun.xml',), None, 'vac velocity autocorrelation md spectrum 速度自相关 分子动力学 振动谱'))),
)
CURVES = (('energy', tr('Energy')), ('forces', tr('Forces (all atoms)')), ('free', tr('Force components on free degrees of freedom')), ('selected', tr('Forces on selected atoms')))


def folder_files(folder):
    """Names of the files in a folder (empty without a folder)."""
    try:
        return set(os.listdir(folder)) if folder and os.path.isdir(folder) else set()
    except OSError:
        return set()


def xml_system(document, what=tr('Convergence plot')):
    """The vasprun.xml system of a document: its own, or vasprun.xml beside it. Worker thread."""
    from p4vasp.SystemPM import XMLSystemPM
    system = document.get('system')
    if isinstance(system, XMLSystemPM):
        return system, document['path']
    if document.get('path'):
        path = os.path.join(os.path.dirname(document['path']), 'vasprun.xml')
        if os.path.isfile(path):
            return XMLSystemPM(path), path
    raise ValueError(tr('%s needs vasprun.xml (there is none next to the current file).') % what)


class AnalysisPage(ModelPage):
    """A page of one analysis: back to the list, the data file, data read once per document
    in a worker thread (cached in document['analysis'][key]), and the plot tab of plot_key."""
    key = plot_key = ''
    intro = ''

    def __init__(self, window, panel):
        super().__init__(window)
        self.panel = panel
        self.data, self.document, self.path, self.loading = None, None, None, None
        back = Gtk.Button(label=tr('← All analyses'), halign=Gtk.Align.START)
        back.add_css_class('flat')
        back.connect('clicked', lambda *_: panel.show('list'))
        self.box.prepend(back)
        self.box.append(caption(self.intro))
        self.source = caption('')
        self.box.append(self.source)
        self.connect('map', lambda *_: self.load())

    def read(self, document):
        """(data, path) for document; runs in a worker thread, raises with a Chinese message."""
        raise NotImplementedError

    def set_ready(self, ready):
        """Enable the page's buttons (data loaded) or not."""

    def load(self, force=False, document=None):
        """Read the current document's data in a worker thread."""
        if document is None:
            document = self.window.analysis_document()
        if document is None:
            self.document, self.data = None, None
            self.source.set_text(tr('Open the vasprun.xml of a calculation first (or the POSCAR / CONTCAR in its folder).'))
            self.cleared()
            self.set_ready(False)
            return
        cached = document.setdefault('analysis', {}).get(self.key)
        if document is self.document and self.data is not None and not force:
            return
        if cached is not None and not force:
            self.document, (self.data, self.path) = document, cached
            self.loaded()
            return
        self.document, self.data = document, None
        self.loading = document
        self.set_ready(False)
        self.cleared()
        self.source.set_text(tr('Reading the calculation data of %s…') % document['title'])

        def work():
            try:
                result, error = self.read(document), None
            except Exception as problem:  # shown on the page
                result, error = None, problem
            GLib.idle_add(self._read, document, result, error)
        threading.Thread(target=work, daemon=True).start()

    def _read(self, document, result, error):
        if document is not self.loading:
            return GLib.SOURCE_REMOVE  # the user moved on to another tab
        self.loading = None
        if error is not None:
            self.data = None
            self.source.set_text(tr('No data could be read: %s') % short_error(error))
            self.cleared()
            return GLib.SOURCE_REMOVE
        document['analysis'][self.key] = result
        self.data, self.path = result
        self.loaded()
        if self.window.plot_tab(document, self.plot_key) is not None:
            self.update_plot(select=False)  # 重新读取 refreshes an open plot
        return GLib.SOURCE_REMOVE

    def cleared(self):
        """No data: clear what the page shows."""

    def loaded(self):
        self.source.set_text(tr('Data: %s') % self.path)
        self.set_ready(True)

    def make_plot(self):
        raise NotImplementedError

    def plot_title(self):
        return '%s · %s' % (self.document['title'], self.title)

    def update_plot(self, select):
        """Draw into the plot tab of this document (created when select is True)."""
        if self.data is None or self.document is None:
            return None
        if not select and self.window.plot_tab(self.document, self.plot_key) is None:
            return None
        try:
            plot = self.make_plot()
        except ValueError as error:
            self.window.toast(str(error))
            return None
        return self.window.open_plot(self.document, self.plot_key, plot, self.plot_title(), select=select,
                                     keep_view=self.keep_view())

    def keep_view(self):
        """True when the next plot has the same axes as the shown one (keep the user's zoom)."""
        return False


class ConvergencePage(AnalysisPage):
    title = tr('Energy and force convergence')
    key = plot_key = 'convergence'
    intro = tr('Energies and forces of the ionic steps (vasprun.xml), as 1.x Energy / Forces / Selected forces convergence; plots open in a new tab in the middle.')

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading(tr('Curves'))
        group = self.boxed()
        self.curve = Gtk.DropDown.new_from_strings([label for _, label in CURVES])
        self.curve.connect('notify::selected', lambda *_: (self.update_note(), self.update_plot(select=False)))
        self.row(group, tr('What to plot'), self.curve)
        self.curve_note = caption('')
        self.box.append(self.curve_note)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        buttons = Gtk.Box(spacing=6)
        self.draw_button = Gtk.Button(label=tr('Plot'), hexpand=True)
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        buttons.append(self.draw_button)
        self.reload_button = Gtk.Button(label=tr('Reload file'), tooltip_text=tr('Reads the latest ionic steps while the calculation is still running'))
        self.reload_button.connect('clicked', lambda *_: self.load(force=True))
        buttons.append(self.reload_button)
        self.box.append(buttons)
        self.update_note()

    def read(self, document):
        system, path = xml_system(document)
        return convergence_data.read(system), path

    def set_ready(self, ready):
        self.draw_button.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')

    def loaded(self):
        super().loaded()
        self.summary.set_text(convergence_data.summary(self.data))

    def plot_title(self):
        return tr('%s · convergence') % self.document['title']

    def curve_key(self):
        return CURVES[self.curve.get_selected()][0]

    def update_note(self):
        notes = {
            'energy': tr('Free energy TOTEN of each ionic step (eV).'),
            'forces': tr('Mean and maximum of the total force |F| on each atom (eV/Å).'),
            'free': tr('Mean and maximum of the force components |Fx|, |Fy|, |Fz| on coordinates left free (T) in selective dynamics; without selective dynamics all coordinates are used. This is 1.x Selected forces; it has nothing to do with selected atoms.'),
            'selected': tr("Atoms selected in the structure tab: mean and maximum of the total force |F|. With no atoms selected, select some in that file's structure tab first."),
        }
        self.curve_note.set_text(notes[self.curve_key()])

    def selected_atoms(self):
        view = self.window.structure_view_of(self.document)
        return view.selected_atoms() if view is not None else []

    def make_plot(self):
        key, data, title = self.curve_key(), self.data, self.document['title']
        if key == 'energy':
            rows = convergence_data.energy_rows(data)
            series = [plot_model.Series(tr('Energy'), [r[0] for r in rows], [r[1] for r in rows])]
            return plot_model.Plot(tr('%s · energy convergence') % title, tr('Ionic steps'), tr('Energy (eV)'), series)
        if key == 'selected':
            atoms = self.selected_atoms()
            if not atoms:
                raise ValueError(tr('No atoms selected yet: select atoms in the structure tab of %s, then plot.') % title)
            rows = convergence_data.atom_forces(data, atoms)
            name, note = tr('selected atoms'), tr('atoms %s') % ' '.join(str(i+1) for i in atoms[:12]) + (' …' if len(atoms) > 12 else '')
        elif key == 'free':
            rows = convergence_data.free_components(data)
            name, note = tr('free degrees of freedom'), '' if data['selective'] is not None else tr('no selective dynamics: all coordinates')
        else:
            rows = convergence_data.atom_forces(data)
            name, note = tr('All atoms'), ''
        if not rows:
            raise ValueError(tr('This file has no forces for the ionic steps.'))
        steps = [r[0] for r in rows]
        series = [plot_model.Series(tr('Avg'), steps, [r[1] for r in rows]),
                  plot_model.Series(tr('Max'), steps, [r[2] for r in rows])]
        unit = tr('Force component (eV/Å)') if key == 'free' else tr('Force (eV/Å)')
        return plot_model.Plot(tr('%s · forces on %s') % (title, name), tr('Ionic steps'), unit, series, note)

class AnalysisPanel(Gtk.Box):
    """分析 section: the entry list, and the pages it opens."""

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.stack = Gtk.Stack(transition_type=Gtk.StackTransitionType.SLIDE_LEFT_RIGHT, vexpand=True)
        self.list_page = ModelPage(window)
        self.list_page.box.get_first_child().set_text(tr('Analysis'))
        self.source = caption('')
        self.list_page.box.append(self.source)
        self.rows = {}
        for group_title, entries in ENTRIES:
            self.list_page.heading(group_title)
            group = self.list_page.boxed()
            for key, title, files, batch, _ in entries:
                row = Adw.ActionRow(title=title if batch is None else punct('%s (%s)') % (title, batch))
                row.entry = (key, files, batch)
                if batch is None:
                    row.set_activatable(True)
                    from p4vasp.gtk4.suggestion_marks import badge
                    mark = badge(SUGGESTED.get(key, ''))
                    if mark is not None:   # developed from a user's suggestion (p4vasp.suggestions)
                        row.add_suffix(mark)
                    row.add_suffix(Gtk.Image(icon_name='go-next-symbolic'))
                    row.connect('activated', lambda r, k=key: self.show(k))
                else:
                    row.add_css_class('dim-label')
                group.append(row)
                self.rows[key] = row
        self.stack.add_named(self.list_page, 'list')
        self.convergence_page = ConvergencePage(window, self)
        self.stack.add_named(self.convergence_page, 'convergence')
        from p4vasp.gtk4.neb_results import NebResultsPage
        self.neb_results = NebResultsPage(window, self)
        self.stack.add_named(self.neb_results, 'neb_results')
        from p4vasp.gtk4.electronic_page import DbandPage, DosBandsPage
        self.dos_page = DosBandsPage(window, self)
        self.stack.add_named(self.dos_page, 'dos')
        self.dband_page = DbandPage(window, self)
        self.stack.add_named(self.dband_page, 'dband')
        from p4vasp.gtk4.reciprocal_view import ReciprocalPage
        self.reciprocal_page = ReciprocalPage(window, self)
        self.stack.add_named(self.reciprocal_page, 'kpoints')
        from p4vasp.gtk4.vibration_page import VibrationPage
        self.vibration_page = VibrationPage(window, self)
        self.stack.add_named(self.vibration_page, 'vibrations')
        from p4vasp.gtk4.potential_page import DielectricPage, LocpotPage
        self.locpot_page = LocpotPage(window, self)
        self.stack.add_named(self.locpot_page, 'locpot')
        self.dielectric_page = DielectricPage(window, self)
        self.stack.add_named(self.dielectric_page, 'dielectric')
        from p4vasp.gtk4.stm_page import StmPage
        self.stm_page = StmPage(window, self)
        self.stack.add_named(self.stm_page, 'stm')
        from p4vasp.gtk4.dynamics_page import PhononPage, VacPage
        self.phonon_page = PhononPage(window, self)
        self.stack.add_named(self.phonon_page, 'phonon')
        self.vac_page = VacPage(window, self)
        self.stack.add_named(self.vac_page, 'vac')
        window.connect('unrealize', lambda *_: (self.dband_page.shutdown(), self.vibration_page.shutdown()))  # stop workers
        self.append(self.stack)
        self.list_page.connect('map', lambda *_: None if window.community else self.refresh())

    def show(self, name):
        self.stack.set_visible_child_name(name)

    def analysis_pages(self):
        """Every AnalysisPage in the stack (重新读取 marks their data stale)."""
        pages, child = [], self.stack.get_first_child()
        while child is not None:
            if isinstance(child, AnalysisPage):
                pages.append(child)
            child = child.get_next_sibling()
        return pages

    def refresh(self):
        """The current tab changed: file hints of the list, or reload the open page."""
        page = self.stack.get_visible_child()
        if isinstance(page, AnalysisPage) and page.get_mapped():
            page.load()
        document = self.window.analysis_document()
        folder = self.window._folder(document) if document and (document.get('path') or document.get('folder')) else None
        names = folder_files(folder) if document and document.get('path') else set()
        self.source.set_text(tr('Folder: %s') % folder if names else
                             tr('The current tab has no calculation folder; open a vasprun.xml or a structure file in a calculation folder first.'))
        for key, row in self.rows.items():
            _, files, batch = row.entry
            if key == 'neb_results':
                row.set_subtitle('00/OUTCAR, 01/OUTCAR, …')
                continue
            present = [name for name in files if name in names or any(n.startswith(name+'.') for n in names)]
            if not names:
                hint = tr('Needs %s') % tr(' or ').join(files)
            elif present:
                hint = tr('Has %s') % enumeration().join(present)
            else:
                hint = tr('Needs %s (not in this folder)') % tr(' or ').join(files)
            row.set_subtitle(hint)

    def register(self, search):
        """Ctrl+K entries for 分析."""
        def go(key):
            self.window.select_section('analysis')
            self.show(key if self.rows[key].entry[2] is None else 'list')
        for _, entries in ENTRIES:
            for key, title, _, batch, words in entries:
                search.add(title if batch is None else punct('%s (%s)') % (title, batch), tr('Analysis'), lambda k=key: go(k), words)
