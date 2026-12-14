"""分析 (1.x Analysis applets): an entry list with file hints, then one page per analysis.

Decisions of 2026-12-13 (user: 按建议): the 1.x analysis overview becomes this
entry list, which says for the current tab's folder whether the needed file is
there; plots open as tabs in the centre (`plot_view`), controls stay here.
Batches 1–6 brought every entry (收敛, DOS / 能带 / d 带, 振动 + 热化学, 局域势 +
介电, STM 二维, 声子色散 + VAC); an entry with a batch name would be one still to
migrate, shown dimmed with a hint to use 1.x.
"""
import os
import threading

from p4vasp import convergence_data, plot_model
from p4vasp.gtk4 import Adw, GLib, Gtk
from p4vasp.gtk4.model_panel import ModelPage, caption, short_error

# (group, ((key, title, needed files (any one), batch or None when available, search words), ...))
ENTRIES = (
    ('电子结构', (('dos', 'DOS 与能带', ('vasprun.xml',), None,
                  'dos bands pdos ldos fat band 态密度 能带 局域态密度 投影 胖能带'),
                 ('dband', 'd 带中心', ('vasprun.xml', 'DOSCAR'), None, 'd-band center width filling pymatgen d带 带中心'))),
    ('结构优化', (('convergence', '能量与力收敛', ('vasprun.xml',), None,
                  'convergence energy forces relax 收敛 能量 力 离子步'),)),
    ('振动', (('vibrations', '振动模式与热化学', ('OUTCAR',), None,
              'vibrations frequency thermochemistry zpe 振动 频率 热化学 零点能'),)),
    ('势与介电', (('locpot', '局域势（平面平均）', ('LOCPOT',), None, 'local potential locpot work function 局域势 功函数'),
                 ('dielectric', '介电函数', ('vasprun.xml',), None, 'dielectric optics loptics epsilon 介电 光学'))),
    ('扫描隧道显微镜', (('stm', 'STM（二维）', ('PARCHG',), None, 'stm parchg constant current height 扫描隧道 恒流 恒高'),)),
    ('声子与动力学', (('phonon', '声子色散', ('vasprun.xml',), None, 'phonon dispersion dyna force constants 声子 色散 k 点路径'),
                    ('vac', '速度自相关（VAC）', ('vasprun.xml',), None, 'vac velocity autocorrelation md spectrum 速度自相关 分子动力学 振动谱'))),
)
CURVES = (('energy', '能量'), ('forces', '力（全部原子）'), ('free', '可动自由度的力分量'), ('selected', '选中原子的力'))


def folder_files(folder):
    """Names of the files in a folder (empty without a folder)."""
    try:
        return set(os.listdir(folder)) if folder and os.path.isdir(folder) else set()
    except OSError:
        return set()


def xml_system(document, what='收敛曲线'):
    """The vasprun.xml system of a document: its own, or vasprun.xml beside it. Worker thread."""
    from p4vasp.SystemPM import XMLSystemPM
    system = document.get('system')
    if isinstance(system, XMLSystemPM):
        return system, document['path']
    if document.get('path'):
        path = os.path.join(os.path.dirname(document['path']), 'vasprun.xml')
        if os.path.isfile(path):
            return XMLSystemPM(path), path
    raise ValueError('%s要用 vasprun.xml（当前文件旁边没有）。' % what)


class AnalysisPage(ModelPage):
    """A page of one analysis: back to the list, the data file, data read once per document
    in a worker thread (cached in document['analysis'][key]), and the plot tab of plot_key."""
    key = plot_key = ''
    intro = ''

    def __init__(self, window, panel):
        super().__init__(window)
        self.panel = panel
        self.data, self.document, self.path, self.loading = None, None, None, None
        back = Gtk.Button(label='← 全部分析', halign=Gtk.Align.START)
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

    def load(self, force=False):
        """Read the current document's data in a worker thread."""
        document = self.window.analysis_document()
        if document is None:
            self.document, self.data = None, None
            self.source.set_text('先打开一个计算的 vasprun.xml（或它所在文件夹里的 POSCAR / CONTCAR）。')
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
        self.source.set_text('正在读取 %s 的计算数据 …' % document['title'])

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
            self.source.set_text('读不到数据：%s' % short_error(error))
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
        self.source.set_text('数据：%s' % self.path)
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
    title = '能量与力收敛'
    key = plot_key = 'convergence'
    intro = '离子步的能量和力（vasprun.xml），和 1.x 的 Energy / Forces / Selected forces convergence 相同；图在中间的新标签里。'

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading('曲线')
        group = self.boxed()
        self.curve = Gtk.DropDown.new_from_strings([label for _, label in CURVES])
        self.curve.connect('notify::selected', lambda *_: (self.update_note(), self.update_plot(select=False)))
        self.row(group, '画什么', self.curve)
        self.curve_note = caption('')
        self.box.append(self.curve_note)
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        buttons = Gtk.Box(spacing=6)
        self.draw_button = Gtk.Button(label='画图', hexpand=True)
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        buttons.append(self.draw_button)
        self.reload_button = Gtk.Button(label='重新读取', tooltip_text='计算还在跑时读最新的离子步')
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
        return '%s · 收敛' % self.document['title']

    def curve_key(self):
        return CURVES[self.curve.get_selected()][0]

    def update_note(self):
        notes = {
            'energy': '每个离子步的自由能 TOTEN（eV）。',
            'forces': '每个原子的合力 |F| 的平均值和最大值（eV/Å）。',
            'free': '选择性动力学里没固定（T）的坐标上，力分量 |Fx|、|Fy|、|Fz| 的平均值和最大值；'
                    '没有选择性动力学时用全部坐标。1.x 的 Selected forces 就是这条曲线，与选中原子无关。',
            'selected': '在结构标签里选中的原子：合力 |F| 的平均值和最大值。没选原子时请先到该文件的结构标签里选。',
        }
        self.curve_note.set_text(notes[self.curve_key()])

    def selected_atoms(self):
        view = self.window.structure_view_of(self.document)
        return view.selected_atoms() if view is not None else []

    def make_plot(self):
        key, data, title = self.curve_key(), self.data, self.document['title']
        if key == 'energy':
            rows = convergence_data.energy_rows(data)
            series = [plot_model.Series('能量', [r[0] for r in rows], [r[1] for r in rows])]
            return plot_model.Plot('%s · 能量收敛' % title, '离子步', '能量 (eV)', series)
        if key == 'selected':
            atoms = self.selected_atoms()
            if not atoms:
                raise ValueError('还没有选中原子：到 %s 的结构标签里点选原子后再画。' % title)
            rows = convergence_data.atom_forces(data, atoms)
            name, note = '选中原子', '原子 %s' % ' '.join(str(i+1) for i in atoms[:12]) + (' …' if len(atoms) > 12 else '')
        elif key == 'free':
            rows = convergence_data.free_components(data)
            name, note = '可动自由度', '' if data['selective'] is not None else '没有选择性动力学：全部坐标'
        else:
            rows = convergence_data.atom_forces(data)
            name, note = '全部原子', ''
        if not rows:
            raise ValueError('这个文件没有离子步的力。')
        steps = [r[0] for r in rows]
        series = [plot_model.Series('平均', steps, [r[1] for r in rows]),
                  plot_model.Series('最大', steps, [r[2] for r in rows])]
        unit = '力分量 (eV/Å)' if key == 'free' else '力 (eV/Å)'
        return plot_model.Plot('%s · %s的力' % (title, name), '离子步', unit, series, note)

class AnalysisPanel(Gtk.Box):
    """分析 section: the entry list, and the pages it opens."""

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window = window
        self.stack = Gtk.Stack(transition_type=Gtk.StackTransitionType.SLIDE_LEFT_RIGHT, vexpand=True)
        self.list_page = ModelPage(window)
        self.list_page.box.get_first_child().set_text('分析')
        self.source = caption('')
        self.list_page.box.append(self.source)
        self.rows = {}
        for group_title, entries in ENTRIES:
            self.list_page.heading(group_title)
            group = self.list_page.boxed()
            for key, title, files, batch, _ in entries:
                row = Adw.ActionRow(title=title if batch is None else '%s（%s）' % (title, batch))
                row.entry = (key, files, batch)
                if batch is None:
                    row.set_activatable(True)
                    row.add_suffix(Gtk.Image(icon_name='go-next-symbolic'))
                    row.connect('activated', lambda r, k=key: self.show(k))
                else:
                    row.add_css_class('dim-label')
                group.append(row)
                self.rows[key] = row
        if any(batch for _, entries in ENTRIES for _, _, _, batch, _ in entries):
            self.list_page.box.append(caption('标“批次”的分析还没搬进 V2，现在请用 1.x 界面（p4v.py）。'))
        self.stack.add_named(self.list_page, 'list')
        self.convergence_page = ConvergencePage(window, self)
        self.stack.add_named(self.convergence_page, 'convergence')
        from p4vasp.gtk4.electronic_page import DbandPage, DosBandsPage
        self.dos_page = DosBandsPage(window, self)
        self.stack.add_named(self.dos_page, 'dos')
        self.dband_page = DbandPage(window, self)
        self.stack.add_named(self.dband_page, 'dband')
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
        self.list_page.connect('map', lambda *_: self.refresh())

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
        self.source.set_text('文件夹：%s' % folder if names else
                             '当前标签没有对应的计算文件夹；先打开 vasprun.xml 或计算文件夹里的结构文件。')
        for key, row in self.rows.items():
            _, files, batch = row.entry
            present = [name for name in files if name in names or any(n.startswith(name+'.') for n in names)]
            if not names:
                hint = '需要 %s' % ' 或 '.join(files)
            elif present:
                hint = '有 %s' % '、'.join(present)
            else:
                hint = '需要 %s（这个文件夹里没有）' % ' 或 '.join(files)
            row.set_subtitle(hint)

    def register(self, search):
        """Ctrl+K entries for 分析."""
        def go(key):
            self.window.select_section('analysis')
            self.show(key if self.rows[key].entry[2] is None else 'list')
        for _, entries in ENTRIES:
            for key, title, _, batch, words in entries:
                search.add(title if batch is None else '%s（%s）' % (title, batch), '分析', lambda k=key: go(k), words)
