"""GTK4 + libadwaita interface for p4vasp V2 (branch ``gtk4``).

GTK3 and GTK4 cannot be loaded in one process, so nothing in this package may
import ``p4vasp.gtk3``, ``p4vasp.applet`` or any module that requires Gtk 3.0.
Shared non-GUI code (structures, file readers, analysis, ``p4vasp.ai``) is fine.
Plan: doc/GTK4-migration-plan-zh.md.
"""

import gi

MIN_GTK = (4, 14)
MIN_ADW = (1, 5)

try:
    gi.require_version('Gtk', '4.0')
    gi.require_version('Gdk', '4.0')
    gi.require_version('Adw', '1')
except ValueError as error:  # missing typelib, or GTK3 already loaded
    raise ImportError('p4vasp V2 needs GTK 4 and libadwaita 1 (GObject introspection). '
                      'Ubuntu/Debian: sudo apt-get install gir1.2-gtk-4.0 gir1.2-adw-1; '
                      'macOS Homebrew: brew install gtk4 libadwaita pygobject3. '
                      + str(error)) from error

from gi.repository import Adw, Gdk, Gio, GLib, Gtk  # noqa: E402


def versions():
    """(gtk, adw) version tuples of the loaded libraries."""
    return ((Gtk.get_major_version(), Gtk.get_minor_version(), Gtk.get_micro_version()),
            (Adw.get_major_version(), Adw.get_minor_version(), Adw.get_micro_version()))


def version_problem():
    """Text describing a too-old GTK/libadwaita, or '' when both are new enough."""
    gtk, adw = versions()
    problems = []
    if gtk[:2] < MIN_GTK:
        problems.append('GTK %d.%d.%d < %d.%d' % (gtk + MIN_GTK))
    if adw[:2] < MIN_ADW:
        problems.append('libadwaita %d.%d.%d < %d.%d' % (adw + MIN_ADW))
    return '; '.join(problems)


def gtk3_loaded():
    """True if a GTK3 module of 1.x was imported into this process (must never happen in V2).

    p4vasp.Selection imports the applet registry package (p4vasp.applet and its
    appletlist), which has no GTK; the applet modules themselves do.
    """
    import sys
    return 'p4vasp.gtk3' in sys.modules or any(
        name.startswith('p4vasp.applet.') and name != 'p4vasp.applet.appletlist' for name in sys.modules)


from p4vasp import i18n as _i18n  # noqa: E402
_i18n.prepare_gtk4(Gtk)

__all__ = ['gtk3_loaded', 'Adw', 'Gdk', 'Gio', 'GLib', 'Gtk', 'MIN_ADW', 'MIN_GTK', 'version_problem', 'versions']
