"""建模 · 吸附 (1.x adsorption page), merged into the tab model (decision of 2026-12-13).

The substrate and the adsorbate are chosen among the open structure tabs (the frame
each tab shows); anchoring atoms and sites come from those tabs' current selection,
so selecting, editing and undo happen in the tabs themselves and the 1.x embedded
previews are gone. Single binding puts the anchor centroid at the given distance
above the site centroid along the surface normal (+c side); dual binding turns the
adsorbate rigidly so that its two anchors face two sites. The geometry is the 1.x
GTK-free `p4vasp.adsorption`; the result opens in a new unsaved tab.
"""
import re

from p4vasp.gtk4 import GLib, Gtk
from p4vasp.gtk4.model_panel import ModelPage, caption, short_error

SITES = {'Top': '顶位', 'Bridge': '桥位', 'Threefold hollow': '三重空位', 'Fourfold hollow': '四重空位'}


def indices(text):
    text = text.strip()
    try:
        return [int(token) for token in re.split(r'[\s,，]+', text)] if text else []
    except ValueError:
        raise ValueError('序号请用从 0 起的整数，空格或逗号分隔') from None


class TabChoice:
    """A dropdown of the open structure tabs (by title) with a 显示 button that selects the tab."""

    def __init__(self, page, title, role):
        self.page, self.role = page, role
        self.views = []
        page.heading(title)
        line = Gtk.Box(spacing=6)
        self.choice = Gtk.DropDown.new_from_strings([])
        self.choice.set_hexpand(True)
        self.choice.connect('notify::selected', lambda *_: page._syncing or page.source_changed(self))
        self.show_button = Gtk.Button(label='显示', tooltip_text='切到这个标签，在视图里选原子')
        self.show_button.connect('clicked', lambda *_: self.show())
        line.append(self.choice)
        line.append(self.show_button)
        page.box.append(line)

    def view(self):
        index = self.choice.get_selected()
        return self.views[index] if self.views and index < len(self.views) else None

    def update(self, views, titles):
        current = self.view()
        self.views = list(views)
        self.choice.set_model(Gtk.StringList.new(titles))
        if current in self.views:
            self.choice.set_selected(self.views.index(current))
        else:
            self.choice.set_selected(Gtk.INVALID_LIST_POSITION)
        self.show_button.set_sensitive(self.view() is not None)
        return current is not None and current not in self.views

    def select(self, view):
        if view in self.views:
            self.choice.set_selected(self.views.index(view))

    def show(self):
        view = self.view()
        if view is not None:
            self.page.window.tabs.set_selected_page(self.page.window.tabs.get_page(view))
            self.page.window.set_status('在这个标签里选%s（Space 选光标下的原子，Shift+拖框），再回“建模 · 吸附”点“取选择”。' %
                                        ('锚定原子' if self.role == 'species' else '吸附位原子'))

    def structure(self):
        view = self.view()
        return self.page.window.frame_structure(view) if view is not None else None


class AdsorptionPage(ModelPage):
    """吸附: substrate and adsorbate tabs, single / dual binding, distance, 放置."""
    title = '吸附'

    def __init__(self, window):
        super().__init__(window)
        self._syncing = False
        self.box.append(caption('把吸附物（分子）放到基底表面上。基底和吸附物都从已打开的标签里选，锚定原子和吸附位用那个标签'
                                '里选中的原子（序号从 0 起）。分子可在“分子”页用分子库或 SMILES 开成标签。结果开成新标签。'))
        self.substrate = TabChoice(self, '基底（表面）', 'substrate')
        self.species = TabChoice(self, '吸附物（分子）', 'species')
        go = Gtk.Button(label='去“分子”页开一个分子…', halign=Gtk.Align.START)
        go.add_css_class('flat')
        go.connect('clicked', lambda *_: self.window.model_panel.show('molecule'))
        self.box.append(go)

        self.heading('吸附方式')
        modes = Gtk.Box(homogeneous=True)
        modes.add_css_class('linked')
        self.single_mode = Gtk.ToggleButton(label='单点吸附', active=True)
        self.dual_mode = Gtk.ToggleButton(label='双点吸附', group=self.single_mode)
        self.dual_mode.connect('toggled', lambda *_: self.switch_mode())
        modes.append(self.single_mode)
        modes.append(self.dual_mode)
        self.box.append(modes)
        self.mode_note = caption('')
        self.box.append(self.mode_note)

        self.fields = Gtk.Stack(vhomogeneous=False)
        single = self.boxed_in(self.fields, 'single')
        self.anchors = self.index_row(single, '锚定原子（吸附物）', self.species, '一个或几个原子，取它们的几何中心')
        self.site = self.index_row(single, '吸附位（基底）', self.substrate, '1–4 个原子：顶位 / 桥位 / 三重 / 四重空位')
        dual = self.boxed_in(self.fields, 'dual')
        self.a1 = self.index_row(dual, '锚原子 A（吸附物）', self.species, '一个原子')
        self.b1 = self.index_row(dual, '锚原子 B（吸附物）', self.species, '一个原子')
        self.a2 = self.index_row(dual, '吸附位 A（基底）', self.substrate, '1–4 个原子')
        self.b2 = self.index_row(dual, '吸附位 B（基底）', self.substrate, '1–4 个原子')
        self.box.append(self.fields)

        group = self.boxed()
        self.distance = self.entry('2.0')
        self.row(group, '距离 (Å)', self.distance, subtitle='锚定中心到吸附位中心，沿表面法线（+c 一侧）')
        self.place_button = Gtk.Button(label='放置吸附物')
        self.place_button.add_css_class('suggested-action')
        self.place_button.connect('clicked', lambda *_: self.place())
        self.box.append(self.place_button)
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('caption')
        self.box.append(self.status)

        window.tabs.connect('notify::n-pages', lambda *_: self.refresh_tabs())
        self.connect('map', lambda *_: self.refresh_tabs())
        self.switch_mode()
        self.refresh_tabs()

    def boxed_in(self, stack, name):
        group = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
        group.add_css_class('boxed-list')
        stack.add_named(group, name)
        return group

    def index_row(self, group, title, source, subtitle):
        entry = self.entry('', 8, '如 0 3')
        entry.connect('changed', lambda *_: self.update())
        pick = Gtk.Button(label='取选择', tooltip_text='填入所选标签里当前选中的原子')
        pick.connect('clicked', lambda *_: self.capture(entry, source))
        row = self.row(group, title, entry, pick, subtitle=subtitle)
        entry.row, entry.subtitle, entry.source = row, subtitle, source
        return entry

    # ---- tabs ------------------------------------------------------------------------
    def refresh_tabs(self):
        """Offer the open structure tabs; keep each choice while its tab stays open."""
        from p4vasp.gtk4.structure_view import StructureView
        views, titles = [], []
        tabs = self.window.tabs
        for index in range(tabs.get_n_pages()):
            page = tabs.get_nth_page(index)
            child = page.get_child()
            if isinstance(child, StructureView):
                views.append(child)
                titles.append(page.get_title())
        self._syncing = True
        try:
            lost = [choice for choice in (self.substrate, self.species) if choice.update(views, titles)]
        finally:
            self._syncing = False
        for choice in lost:
            self.source_changed(choice)
        self.update()

    def source_changed(self, choice):
        """A different tab: its old indices no longer apply."""
        for entry in self.entries():
            if entry.source is choice:
                entry.set_text('')
        self.update()

    def entries(self):
        return (self.anchors, self.site, self.a1, self.b1, self.a2, self.b2)

    # ---- fields ----------------------------------------------------------------------
    def switch_mode(self):
        dual = self.dual_mode.get_active()
        self.fields.set_visible_child_name('dual' if dual else 'single')
        self.mode_note.set_text('分子整体转动，使锚原子 A→B 的方向对准吸附位 A→B，两者中点放在吸附位中点上方；分子几何不变。'
                                if dual else '锚定原子的中心放在吸附位中心正上方，分子只平移不转动。')
        self.update()

    def capture(self, entry, source):
        view = source.view()
        if view is None:
            self.set_status('先在上面选标签。', error=True)
            return None
        atoms = view.selected_atoms()
        if not atoms:
            self.set_status('标签 %s 里没有选中原子：点“显示”切过去，Space 选光标下的原子或 Shift+拖框。' %
                            self.window.tabs.get_page(view).get_title(), error=True)
            return None
        entry.set_text(' '.join(map(str, atoms)))
        return atoms

    def describe(self, entry):
        """Subtitle of a site row: the site type, or why the indices do not fit."""
        from p4vasp.adsorption import substrate_site
        structure = entry.source.structure()
        text = entry.get_text().strip()
        if not text or structure is None:
            entry.row.set_subtitle(entry.subtitle)
            return
        try:
            numbers = indices(text)
            if entry.source is self.substrate:
                kind = SITES[substrate_site(numbers, len(structure))[0]]
            else:
                if any(not 0 <= i < len(structure) for i in numbers):
                    raise ValueError('序号超出范围（0–%d）' % (len(structure)-1))
                kind = '%d 个原子' % len(set(numbers))
            entry.row.set_subtitle(kind)
        except ValueError as error:
            entry.row.set_subtitle(self.chinese(error))

    @staticmethod
    def chinese(error):
        text = short_error(error)
        if text.startswith('could not convert'):
            return '距离请填数字（Å）'
        return {'Choose 1–4 distinct substrate atoms.': '吸附位要 1–4 个不同的原子',
                'Select valid 0-based substrate site indices.': '吸附位序号超出范围',
                'Select valid 0-based anchoring atom indices.': '锚定原子没填或序号超出范围',
                'Enter a positive distance in angstrom.': '距离要是正数（Å）',
                'Choose two distinct anchor positions and two distinct site centers.': '两个锚原子、两个吸附位中心都要不同',
                'The substrate needs a non-singular periodic cell.': '基底需要有效的周期晶胞'}.get(text, text)

    def update(self):
        for entry in self.entries():
            self.describe(entry)
        ready = self.substrate.view() is not None and self.species.view() is not None
        self.place_button.set_sensitive(ready)
        if not ready:
            self.set_status('先选基底和吸附物的标签。')

    # ---- place -----------------------------------------------------------------------
    def species_atom(self, entry):
        numbers = indices(entry.get_text())
        if len(set(numbers)) != 1:
            raise ValueError('锚原子 A、B 各填一个吸附物原子')
        return numbers[0]

    def place(self):
        from p4vasp.adsorption import build_adsorption, build_dual_adsorption
        species, substrate = self.species.structure(), self.substrate.structure()
        if species is None or substrate is None:
            self.set_status('先选基底和吸附物的标签。', error=True)
            return None
        if self.species.view() is self.substrate.view():
            self.set_status('基底和吸附物要选不同的标签。', error=True)
            return None
        try:
            distance = float(self.distance.get_text())
            if self.dual_mode.get_active():
                anchors = [self.species_atom(entry) for entry in (self.a1, self.b1)]
                sites = [indices(entry.get_text()) for entry in (self.a2, self.b2)]
                structure, mismatch = build_dual_adsorption(species, substrate, anchors, sites, distance)
                text = '已双点吸附，分子几何不变。'
                if mismatch > 1e-6:
                    text = '两个锚原子的间距和两个吸附位的间距不同：每个锚原子离目标 %.3g Å。' % mismatch
            else:
                structure = build_adsorption(species, substrate, indices(self.anchors.get_text()),
                                             indices(self.site.get_text()), distance)
                text = '已沿表面法线（+c 一侧）放置。'
        except (ValueError, ArithmeticError) as error:
            self.set_status(self.chinese(error), error=True)
            return None
        titles = [self.window.tabs.get_page(choice.view()).get_title().lstrip('● ')
                  for choice in (self.species, self.substrate)]
        self.set_status(text+' 结果开在新标签里；用“另存为 POSCAR…”保存。')
        return self.window.open_structure(structure, '%s 吸附于 %s' % tuple(titles), self.directory)

    def shutdown(self):
        pass
