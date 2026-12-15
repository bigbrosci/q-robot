"""The ⓘ next to functions developed from users' suggestions (1.x, GTK3).

badge(feature) is a small superscript ⓘ whose tooltip says who suggested the
function and what they asked for; with_badge(widget, feature) puts it right
after a widget.  Data and wording: p4vasp.suggestions.
"""
from p4vasp import suggestions
from p4vasp.gtk3 import Gtk
from p4vasp.i18n import tr

MARKUP = '<sup><span foreground="#3584e4" weight="bold">%s</span></sup>' % suggestions.MARK


def badge(feature):
    """The ⓘ label for feature, or None when it is not marked (no suggestion, or marks turned off)."""
    if not suggestions.marked(feature):
        return None
    label = Gtk.Label()
    label.set_markup(MARKUP)
    label.set_valign(Gtk.Align.START)
    label.set_tooltip_text(suggestions.tooltip(feature, tr))
    label.set_name('suggestion-'+feature)
    label.get_style_context().add_class('suggestion-mark')
    return label


def with_badge(widget, feature, spacing=2, expand=False):
    """widget followed by its ⓘ in a row; widget itself when there is no mark."""
    mark = badge(feature)
    if mark is None:
        return widget
    row = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL, spacing=spacing)
    row.pack_start(widget, expand, expand, 0)
    row.pack_start(mark, False, False, 0)
    row.suggestion_mark = mark
    return row
