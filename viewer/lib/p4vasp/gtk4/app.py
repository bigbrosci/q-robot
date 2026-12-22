"""Q-Robot viewer.

Start with ``p4v.py [files or folders]``; ``p4v.py --check`` opens the
window, reports the GTK/libadwaita versions and exits (used by tests and by
checks on other computers).
"""
import gc
import os
import sys

from p4vasp.gtk4 import Adw, Gio, GLib, version_problem, versions
from p4vasp.gtk4.window import TITLE, MainWindow  # noqa: F401  (TITLE re-exported)

from p4vasp.branding import APP_ID, ICON_DIR
ACCELS = {'app.quit': ['<Control>q'], 'win.open': ['<Control>o'], 'win.close-tab': ['<Control>w'],
          'win.search': ['<Control>k'], 'win.undo': ['<Control>z'], 'win.redo': ['<Control><Shift>z'],
          'win.save-as': ['<Control>s'], 'win.settings': ['<Control>comma'], 'win.help': ['F1'], 'win.reload': ['F5']}


def apply_appearance():
    """Settings › Appearance (light / dark / system), shared with 1.x."""
    try:
        from p4vasp.general_settings import appearance
        value = appearance()
    except Exception:
        value = 'system'
    scheme = {'light': Adw.ColorScheme.FORCE_LIGHT, 'dark': Adw.ColorScheme.FORCE_DARK}
    Adw.StyleManager.get_default().set_color_scheme(scheme.get(value, Adw.ColorScheme.DEFAULT))


_accent = {}


def apply_accent():
    """Settings › Appearance › accent color, shared with 1.x; blue keeps the libadwaita default."""
    from p4vasp.gtk4 import Gdk, Gtk
    display = Gdk.Display.get_default()
    if display is None:
        return None
    provider = _accent.get('provider')
    if provider is None:
        provider = _accent['provider'] = Gtk.CssProvider()
        Gtk.StyleContext.add_provider_for_display(display, provider, Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION)
    css = ''
    try:
        from p4vasp.general_settings import accent, dark_mode_active
        from p4vasp.gtk4.settings_dialog import accent_rgb, hex_color
        name = accent()
        if name != 'blue':
            color = hex_color(accent_rgb(name, dark_mode_active()))
            if (Adw.get_major_version(), Adw.get_minor_version()) >= (1, 6):
                css = ':root { --accent-bg-color: %s; --accent-color: %s; }' % (color, color)
            else:
                css = '@define-color accent_bg_color %s;\n@define-color accent_color %s;' % (color, color)
    except Exception:
        css = ''
    if hasattr(provider, 'load_from_string'):
        provider.load_from_string(css)
    else:
        provider.load_from_data(css, -1)
    _accent['css'] = css
    return css


def collect_on_main_thread(interval_ms=500):
    """Run Python's cyclic garbage collection only on the GTK thread.

    Background reads allocate a lot, so the collector would otherwise often run in a
    worker thread and free unreachable GTK objects there; GTK is not thread-safe and
    that crashed V2 now and then (double free in gdk_x11_display_error_trap_push).
    The automatic collector is switched off and the same thresholds are checked here.
    """
    if not gc.isenabled():
        return
    gc.disable()
    first, second, third = gc.get_threshold()
    ticks = {'young': 0, 'middle': 0}

    def collect():
        if gc.get_count()[0] < first:
            return True
        ticks['young'] += 1
        generation = 0
        if ticks['young'] >= second:
            ticks['young'], ticks['middle'] = 0, ticks['middle']+1
            generation = 1
            if ticks['middle'] >= third:
                ticks['middle'], generation = 0, 2
        gc.collect(generation)
        return True
    GLib.timeout_add(interval_ms, collect)


class P4vaspApp(Adw.Application):
    """One window per launch for now (NON_UNIQUE: no D-Bus needed in tests)."""

    def __init__(self, paths=(), *, community=True):
        from p4vasp import pilot
        self.pilot = pilot.configured() if community else None
        self.grant = None
        self.license_error = None
        if self.pilot:
            try:
                self.grant = self.pilot.check()
            except pilot.LicenseError as error:
                self.license_error = str(error)
        self.community = community and self.grant is None
        super().__init__(application_id=APP_ID, flags=Gio.ApplicationFlags.NON_UNIQUE)
        self.paths = list(paths)
        quit_action = Gio.SimpleAction.new('quit', None)
        quit_action.connect('activate', lambda *_: self.close_all())
        self.add_action(quit_action)
        for action, keys in ACCELS.items():
            self.set_accels_for_action(action, keys)
        self.window = None
        collect_on_main_thread()

    def close_all(self):
        """Ctrl+Q: asks first when a tab has unsaved structure edits."""
        def destroy():
            for window in self.get_windows():
                window.destroy()
            self.window = None
            self.quit()
        if self.window is not None:
            return self.window.confirm_quit(destroy)
        destroy()

    def dark_changed(self):
        apply_accent()
        if self.window is not None:
            from p4vasp.gtk4.settings_dialog import redraw
            redraw(self.window)

    def do_activate(self):
        if self.window is None:
            from p4vasp.gtk4 import Gdk, Gtk
            Gtk.IconTheme.get_for_display(Gdk.Display.get_default()).add_search_path(str(ICON_DIR))
            Gtk.Window.set_default_icon_name(APP_ID)
            from p4vasp.gtk4.layout import install_styles
            install_styles(Gdk.Display.get_default())
            apply_appearance()
            apply_accent()
            # “跟随系统”: the accent and the structure-view palette follow light / dark changes
            Adw.StyleManager.get_default().connect('notify::dark', lambda *_: self.dark_changed())
            self.window = MainWindow(self)
            if self.paths:
                self.window.open_paths(self.paths)
        self.window.present()
        if self.license_error == 'expired':
            self.license_error = None
            self.window.renew_license()


def _check(app, delay=500):
    """--check: the window maps and the GTK / libadwaita versions are new enough.

    The installers run the same check after about 2 s (P4VASP_INSTALL_PREVIEW=1).
    """
    def finish():
        gtk, adw = versions()
        problems = [p for p in (version_problem(),) if p]
        if app.window is None or not app.window.get_mapped():
            problems.append('main window not shown')
        print('Q-Robot check: GTK %d.%d.%d, libadwaita %d.%d.%d: %s'
              % (gtk + adw + ('; '.join(problems) or 'OK',)), flush=True)
        app.check_failed = bool(problems)
        app.quit()
        return GLib.SOURCE_REMOVE
    GLib.timeout_add(delay, finish)


def main(argv=()):
    GLib.set_prgname('q-robot')
    GLib.set_application_name(TITLE)
    argv = list(argv)
    preview = os.environ.get('P4VASP_INSTALL_PREVIEW') == '1'
    check = '--check' in argv or preview
    paths = [os.path.abspath(a) for a in argv if not a.startswith('--')]
    app = P4vaspApp(paths)
    app.check_failed = False
    if check:
        app.connect('activate', lambda a: _check(a, 2000 if preview else 500))
    status = app.run([sys.argv[0]])
    return 1 if check and app.check_failed else status


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
