"""Sidebar "Analysis": every analysis tool as a card, grouped, with a hint
whether the files it reads are in the current calculation folder.

GROUPS is the single list behind both this page and the Analysis menu
(p4v.py builds the menu order from it).  A card opens its tool through the
Analysis menu item of the same label, so both always do the same thing.
"""
import os

from p4vasp.gtk3 import Gtk
from p4vasp.gtk3.icons import Icon

# Cards with a ⓘ: the function was developed from a user's suggestion (p4vasp.suggestions).
FEATURES = {"DOS + bands": "dos_plot"}

# (group title, card icon, [(menu label, one-line description, files)])
# files: alternatives, the first one found counts; [] = no file check.
GROUPS = [
    ("Electronic structure", "dos", [
        ("DOS + bands", "Total and projected density of states, band structure", ["vasprun.xml", "DOSCAR"]),
        ("Local DOS+bands control", "Choose atoms, orbitals and spin for the local DOS", ["vasprun.xml", "DOSCAR"]),
        ("Local potential", "Plane-averaged electrostatic potential, work function", ["LOCPOT"]),
        ("Dielectric function", "Real and imaginary dielectric function (LOPTICS)", ["vasprun.xml"]),
    ]),
    ("Convergence", "convergence", [
        ("Energy convergence", "Total energy per ionic step", ["vasprun.xml"]),
        ("Forces convergence", "Average and maximal force per ionic step", ["vasprun.xml"]),
        ("Selected forces convergence", "Forces on the selected atoms per ionic step", ["vasprun.xml"]),
    ]),
    ("Vibrations and dynamics", "vibrations", [
        ("Vibrations", "Frequencies, mode animation, thermochemistry", ["OUTCAR"]),
        ("Phonon dispersion", "Phonon bands from force constants (IBRION 5-8)", ["vasprun.xml"]),
        ("VAC", "Velocity autocorrelation and its spectrum from MD", ["vasprun.xml"]),
    ]),
    ("STM", "stm", [
        ("STM", "Constant-height or constant-current STM image", ["PARCHG"]),
    ]),
    ("k-points (separate window)", "kpoints", [
        ("View k-points", "k-points in the Brillouin zone (needs freeglut)", ["vasprun.xml"]),
        ("Phonon k-points path", "Path through the Brillouin zone for phonons (needs freeglut)", ["vasprun.xml"]),
    ]),
]


def menu_order():
    """Analysis menu labels with None between groups (for p4v.py)."""
    order = []
    for _, _, items in GROUPS:
        if order:
            order.append(None)
        order.extend(label for label, _, _ in items)
    return order


def system_folder(system):
    """Folder of the current calculation, or None."""
    if system is None:
        return None
    for key in ("URL", "PATH"):
        try:
            value = system[key].get() if hasattr(system, "__getitem__") else getattr(system, key)
        except Exception:
            value = None
        if value:
            value = os.fspath(value)
            return value if os.path.isdir(value) else os.path.dirname(os.path.abspath(value))
    return None


def file_status(folder, files):
    """(found, text) for one card."""
    if not files:
        return True, ""
    if folder is None:
        return False, "No calculation open"
    for name in files:
        if os.path.isfile(os.path.join(folder, name)):
            return True, "✓ %s found" % name
    return False, "Needs %s" % " or ".join(files)


class AnalysisCard(Gtk.Button):
    def __init__(self, label, description, icon, files, on_open):
        super().__init__()
        self.label_text, self.files = label, files
        self.set_relief(Gtk.ReliefStyle.NONE)
        self.get_style_context().add_class("analysis-card")
        self.set_tooltip_text("Open %s" % label)
        box = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL, spacing=12)
        box.pack_start(Icon(icon, 40, tile=True), False, False, 0)
        text = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=2)
        title = Gtk.Label(xalign=0)
        title.set_markup("<b>%s</b>" % label.replace("&", "&amp;"))
        detail = Gtk.Label(label=description, xalign=0)
        detail.set_line_wrap(True); detail.set_max_width_chars(34)
        detail.get_style_context().add_class("dim-label")
        self.status = Gtk.Label(xalign=0)
        self.status.get_style_context().add_class("analysis-status")
        from p4vasp.gtk3.suggestion_marks import with_badge
        for widget in (with_badge(title, FEATURES.get(label, '')), detail, self.status):
            text.pack_start(widget, False, False, 0)
        box.pack_start(text, True, True, 0)
        self.add(box)
        self.connect("clicked", lambda *_: on_open(label))

    def set_folder(self, folder):
        found, text = file_status(folder, self.files)
        self.status.set_text(text)
        context = self.status.get_style_context()
        context.remove_class("found"); context.remove_class("missing")
        context.add_class("found" if found else "missing")
        self.found = found


class AnalysisHub(Gtk.Box):
    """All analysis tools as grouped cards; on_open(label) opens one."""

    def __init__(self, on_open):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        self.set_border_width(12)
        title = Gtk.Label(xalign=0); title.set_markup("<b>Analysis</b>")
        self.pack_start(title, False, False, 0)
        self.source = Gtk.Label(xalign=0)
        self.source.set_ellipsize(3)  # Pango.EllipsizeMode.END
        self.source.get_style_context().add_class("dim-label")
        self.pack_start(self.source, False, False, 0)
        scroll = Gtk.ScrolledWindow()
        scroll.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        body = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        self.cards = []
        for group, icon, items in GROUPS:
            heading = Gtk.Label(xalign=0); heading.set_markup("<b>%s</b>" % group)
            heading.get_style_context().add_class("analysis-heading")
            body.pack_start(heading, False, False, 0)
            flow = Gtk.FlowBox()
            flow.set_selection_mode(Gtk.SelectionMode.NONE)
            flow.set_homogeneous(True); flow.set_max_children_per_line(4)
            flow.set_min_children_per_line(1)
            flow.set_column_spacing(8); flow.set_row_spacing(8)
            for label, description, files in items:
                card = AnalysisCard(label, description, icon, files, on_open)
                self.cards.append(card)
                flow.add(card)
            body.pack_start(flow, False, False, 0)
        scroll.add(body)
        self.pack_start(scroll, True, True, 0)
        self.set_folder(None)

    def set_folder(self, folder, name=None):
        self.folder = folder
        if folder is None:
            self.source.set_text("No calculation open. Open a VASP folder or vasprun.xml first.")
        else:
            self.source.set_text("Files in %s" % folder)
        for card in self.cards:
            card.set_folder(folder)

    def card(self, label):
        return next(c for c in self.cards if c.label_text == label)
