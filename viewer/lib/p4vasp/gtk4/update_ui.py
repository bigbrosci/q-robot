"""Manual Q-Robot updates. The viewer is part of its parent checkout."""
from p4vasp.branding import HISTORY, INSTALL_GUIDE
from p4vasp.gtk4 import Adw, Gtk
from p4vasp.gtk4.suggestion_marks import with_badge
from p4vasp.i18n import tr


class UpdateDialog(Adw.Dialog):
    def __init__(self):
        super().__init__(title=tr('Q-Robot updates'), content_width=520)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=12, margin_top=12,
                      margin_bottom=24, margin_start=24, margin_end=24)
        self.heading = Gtk.LinkButton.new_with_label(HISTORY, tr('Recent changes'))
        box.append(with_badge(self.heading, 'update_check'))
        box.append(Gtk.Label(label=tr('For a Git checkout, save your work and run this in the Q-Robot folder.'),
                             wrap=True, xalign=0))
        command = Gtk.Label(label='git pull --ff-only', selectable=True)
        command.add_css_class('monospace')
        box.append(command)
        self.install = Gtk.LinkButton.new_with_label(INSTALL_GUIDE, tr('Installation'))
        box.append(self.install)
        view = Adw.ToolbarView(content=box)
        view.add_top_bar(Adw.HeaderBar())
        self.set_child(view)
