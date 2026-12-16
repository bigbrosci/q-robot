"""GTK4 + libadwaita interface for p4vasp V2 (branch ``gtk4``).

The 1.x GTK3 interface (``p4vasp.gtk3``, ``p4vasp.applet``, Glade) is not part of
this branch; it lives on ``p4vasp-py3``. Shared non-GUI code (structures, file
readers, analysis, ``p4vasp.ai``) is used by both. Plan: doc/GTK4-migration-plan-zh.md.
"""

import sys

import gi

from p4vasp.windows_text import apply_cjk_font, ensure_ime

ensure_ime()  # Windows: type Chinese through the system IME (before GTK starts; 2026-12-16)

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

if sys.platform == 'win32':
    try:
        gi.require_version('Pango', '1.0')
        from gi.repository import Pango
        apply_cjk_font(Gtk.Settings.get_default(), Pango)  # Chinese in a matching sans-serif font
        from p4vasp.windows_text import monospace_css
        _css = Gtk.CssProvider()
        _css.load_from_data(monospace_css().encode())  # monospace text views: Consolas, then Chinese fonts
        Gtk.StyleContext.add_provider_for_display(Gdk.Display.get_default(), _css,
                                                  Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION)
    except Exception:  # fonts are cosmetic: never stop p4vasp from starting
        pass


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


from p4vasp import i18n as _i18n  # noqa: E402
_i18n.prepare_gtk4(Gtk)

__all__ = ['Adw', 'Gdk', 'Gio', 'GLib', 'Gtk', 'MIN_ADW', 'MIN_GTK', 'version_problem', 'versions']
