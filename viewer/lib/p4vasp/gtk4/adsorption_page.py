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
from p4vasp.i18n import tr

from p4vasp.gtk4 import GLib, Gtk
from p4vasp.gtk4.model_panel import ModelPage, caption, short_error

SITES = {'Top': tr('Top site'), 'Bridge': tr('Bridge site'), 'Threefold hollow': tr('Threefold hollow'), 'Fourfold hollow': tr('Fourfold hollow')}


def indices(text):
    text = text.strip()
    try:
        return [int(token) for token in re.split(r'[\s,，]+', text)] if text else []
    except ValueError:
        raise ValueError(tr('Use integer indices starting at 0, separated by spaces or commas')) from None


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
        self.show_button = Gtk.Button(label=tr('Show'), tooltip_text=tr('Switch to this tab and select atoms in the view'))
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
            self.page.window.set_status(tr('Select %s in this tab (Space selects the atom under the cursor, Shift+drag a box), then go back to “Modeling · Adsorption” and click “Take selection”.') %
                                        (tr('Anchoring atoms') if self.role == 'species' else tr('site atoms')))

    def structure(self):
        view = self.view()
        return self.page.window.frame_structure(view) if view is not None else None


class AdsorptionPage(ModelPage):
    """吸附: substrate and adsorbate tabs, single / dual binding, distance, 放置."""
    title = tr('adsorption').capitalize()

    def __init__(self, window):
        super().__init__(window)
        self._syncing = False
        self.box.append(caption(tr('Places an adsorbate (molecule) on a substrate surface. Both the substrate and the adsorbate come from open tabs; anchor atoms and sites use the atoms selected in those tabs (indices start at 0). Molecules can be opened as tabs from the library or SMILES on the “Molecule” page. The result opens in a new tab.')))
        self.substrate = TabChoice(self, tr('Substrate (surface)'), 'substrate')
        self.species = TabChoice(self, tr('Adsorbate (molecule)'), 'species')
        go = Gtk.Button(label=tr('Open a molecule on the “Molecule” page…'), halign=Gtk.Align.START)
        go.add_css_class('flat')
        go.connect('clicked', lambda *_: self.window.model_panel.show('molecule'))
        self.box.append(go)

        self.heading(tr('Adsorption mode'))
        modes = Gtk.Box(homogeneous=True)
        modes.add_css_class('linked')
        self.single_mode = Gtk.ToggleButton(label=tr('One-point adsorption'), active=True)
        self.dual_mode = Gtk.ToggleButton(label=tr('Two-point adsorption'), group=self.single_mode)
        self.dual_mode.connect('toggled', lambda *_: self.switch_mode())
        modes.append(self.single_mode)
        modes.append(self.dual_mode)
        self.box.append(modes)
        self.mode_note = caption('')
        self.box.append(self.mode_note)

        self.fields = Gtk.Stack(vhomogeneous=False)
        single = self.boxed_in(self.fields, 'single')
        self.anchors = self.index_row(single, tr('Anchor atoms (adsorbate)'), self.species, tr('One or more atoms; their geometric center is used'))
        self.site = self.index_row(single, tr('Site (substrate)'), self.substrate, tr('1–4 atoms: top / bridge / threefold / fourfold hollow'))
        dual = self.boxed_in(self.fields, 'dual')
        self.a1 = self.index_row(dual, tr('Anchor atom A (adsorbate)'), self.species, tr('One atom'))
        self.b1 = self.index_row(dual, tr('Anchor atom B (adsorbate)'), self.species, tr('One atom'))
        self.a2 = self.index_row(dual, tr('Site A (substrate)'), self.substrate, tr('1–4 atoms'))
        self.b2 = self.index_row(dual, tr('Site B (substrate)'), self.substrate, tr('1–4 atoms'))
        self.box.append(self.fields)

        group = self.boxed()
        self.distance = self.entry('2.0')
        self.row(group, tr('Distance (Å)'), self.distance, subtitle=tr('From the anchor center to the site center, along the surface normal (+c side)'))
        self.place_button = Gtk.Button(label=tr('Place adsorbate'))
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
        entry = self.entry('', 8, tr('e.g. 0 3'))
        entry.connect('changed', lambda *_: self.update())
        pick = Gtk.Button(label=tr('Take selection'), tooltip_text=tr('Fill in the atoms currently selected in the chosen tab'))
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
        self.mode_note.set_text(tr('The molecule is rotated as a whole so that anchor A→B points along site A→B, with the anchor midpoint above the site midpoint; the molecular geometry is unchanged.')
                                if dual else tr('The anchor center is placed directly above the site center; the molecule is only translated, not rotated.'))
        self.update()

    def capture(self, entry, source):
        view = source.view()
        if view is None:
            self.set_status(tr('Choose the tabs above first.'), error=True)
            return None
        atoms = view.selected_atoms()
        if not atoms:
            self.set_status(tr('No atoms selected in tab %s: click “Show” to switch there, then press Space on an atom or Shift+drag a box.') %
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
                    raise ValueError(tr('Index out of range (0–%d)') % (len(structure)-1))
                kind = tr('%d atoms') % len(set(numbers))
            entry.row.set_subtitle(kind)
        except ValueError as error:
            entry.row.set_subtitle(self.chinese(error))

    @staticmethod
    def chinese(error):
        text = short_error(error)
        if text.startswith('could not convert'):
            return tr('Enter a number for the distance (Å)')
        return {'Choose 1–4 distinct substrate atoms.': tr('A site needs 1–4 different atoms'),
                'Select valid 0-based substrate site indices.': tr('Site index out of range'),
                'Select valid 0-based anchoring atom indices.': tr('Anchor atoms missing or index out of range'),
                'Enter a positive distance in angstrom.': tr('The distance must be positive (Å)'),
                'Choose two distinct anchor positions and two distinct site centers.': tr('The two anchor atoms and the two site centers must each be different'),
                'The substrate needs a non-singular periodic cell.': tr('The substrate needs a valid periodic cell')}.get(text, text)

    def update(self):
        for entry in self.entries():
            self.describe(entry)
        ready = self.substrate.view() is not None and self.species.view() is not None
        self.place_button.set_sensitive(ready)
        if not ready:
            self.set_status(tr('Choose the substrate and adsorbate tabs first.'))

    # ---- place -----------------------------------------------------------------------
    def species_atom(self, entry):
        numbers = indices(entry.get_text())
        if len(set(numbers)) != 1:
            raise ValueError(tr('Enter one adsorbate atom each for anchors A and B'))
        return numbers[0]

    def place(self):
        from p4vasp.adsorption import build_adsorption, build_dual_adsorption
        species, substrate = self.species.structure(), self.substrate.structure()
        if species is None or substrate is None:
            self.set_status(tr('Choose the substrate and adsorbate tabs first.'), error=True)
            return None
        if self.species.view() is self.substrate.view():
            self.set_status(tr('The substrate and adsorbate must be different tabs.'), error=True)
            return None
        try:
            distance = float(self.distance.get_text())
            if self.dual_mode.get_active():
                anchors = [self.species_atom(entry) for entry in (self.a1, self.b1)]
                sites = [indices(entry.get_text()) for entry in (self.a2, self.b2)]
                structure, mismatch = build_dual_adsorption(species, substrate, anchors, sites, distance)
                text = tr('Placed with two-point adsorption; the molecular geometry is unchanged.')
                if mismatch > 1e-6:
                    text = tr('The anchor spacing differs from the site spacing: each anchor atom is %.3g Å from its target.') % mismatch
            else:
                structure = build_adsorption(species, substrate, indices(self.anchors.get_text()),
                                             indices(self.site.get_text()), distance)
                text = tr('Placed along the surface normal (+c side).')
        except (ValueError, ArithmeticError) as error:
            self.set_status(self.chinese(error), error=True)
            return None
        titles = [self.window.tabs.get_page(choice.view()).get_title().lstrip('● ')
                  for choice in (self.species, self.substrate)]
        self.set_status(text+tr(' The result is open in a new tab; save it with “Save as POSCAR…”.'))
        return self.window.open_structure(structure, tr('%s on %s') % tuple(titles), self.directory)

    def shutdown(self):
        pass
