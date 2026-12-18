"""The ⓘ next to functions developed from users' suggestions (V2, GTK4).

Same data and wording as 1.x (p4vasp.suggestions): a small superscript ⓘ whose
tooltip says who suggested the function and what they asked for.
"""
from p4vasp import suggestions
from p4vasp.gtk4 import Gtk
from p4vasp.i18n import tr

MARKUP = '<sup><span foreground="#3584e4" weight="bold">%s</span></sup>' % suggestions.MARK


def badge(feature):
    """The ⓘ label for feature, or None when it is not marked (no suggestion, or marks turned off)."""
    if not suggestions.marked(feature):
        return None
    label = Gtk.Label(valign=Gtk.Align.START, tooltip_text=suggestions.tooltip(feature, tr),
                      name='suggestion-'+feature)
    label.set_markup(MARKUP)
    label.add_css_class('suggestion-mark')
    return label


def with_badge(widget, feature, spacing=2, expand=False):
    """widget followed by its ⓘ in a row; widget itself when there is no mark."""
    mark = badge(feature)
    if mark is None:
        return widget
    widget.set_hexpand(expand)
    row = Gtk.Box(spacing=spacing)
    row.append(widget)
    row.append(mark)
    row.suggestion_mark = mark
    return row
