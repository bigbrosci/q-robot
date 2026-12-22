"""Shared desktop layout for preferences and element pickers."""
from p4vasp.gtk4 import Adw, Gtk
from p4vasp.i18n import tr


def install_styles(display):
    provider = Gtk.CssProvider()
    css = '''
    .periodic-table button {
        min-width: 0;
        min-height: 0;
        padding: 3px 0;
        border-radius: 5px;
        font-size: 12px;
    }
    '''
    if hasattr(provider, 'load_from_string'):
        provider.load_from_string(css)
    else:
        provider.load_from_data(css, -1)
    Gtk.StyleContext.add_provider_for_display(display, provider, Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION)


def use_dialog_width(child):
    """Use the dialog's own margins instead of a second narrow column."""
    # PreferencesPage currently uses an internal 600-unit clamp.
    clamp = child.get_ancestor(Adw.Clamp)
    if clamp is not None:
        if hasattr(clamp, 'set_unit'):
            clamp.set_unit(Adw.LengthUnit.PX)
        clamp.set_maximum_size(960)
        clamp.set_tightening_threshold(960)


def periodic_table(on_click):
    """All 18 columns share the available space, including the two f-block rows."""
    from p4vasp.element_data import NUMBERS, PERIODS
    grid = Gtk.Grid(column_spacing=2, row_spacing=2, column_homogeneous=True, hexpand=True)
    grid.add_css_class('periodic-table')
    buttons = {}
    for row, period in enumerate(PERIODS):
        for symbol, column in period:
            number = NUMBERS[symbol]
            label = Gtk.Label(use_markup=True, justify=Gtk.Justification.CENTER,
                              label=f'<span size="small">{number}</span>\n<b>{symbol}</b>')
            button = Gtk.Button(child=label, tooltip_text=tr('%s (No. %d)') % (symbol, number), vexpand=True)
            button.connect('clicked', lambda _, s=symbol: on_click(s))
            grid.attach(button, column, row + (1 if row >= 7 else 0), 1, 1)
            buttons[symbol] = button
    grid.attach(Gtk.Box(height_request=6), 0, 7, 1, 1)
    return grid, buttons
