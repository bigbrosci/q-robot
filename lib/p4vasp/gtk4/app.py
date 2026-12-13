"""p4vasp V2 application.

Start with ``p4v.py --v2 [files or folders]``; ``p4v.py --v2 --check`` opens the
window, reports the GTK/libadwaita versions and exits (used by tests and by
checks on other computers).
"""
import os
import sys

from p4vasp.gtk4 import Adw, Gio, GLib, gtk3_loaded, version_problem, versions
from p4vasp.gtk4.window import TITLE, MainWindow  # noqa: F401  (TITLE re-exported)

APP_ID = 'io.github.p4vasp.P4vasp'
ACCELS = {'app.quit': ['<Control>q'], 'win.open': ['<Control>o'], 'win.close-tab': ['<Control>w'],
          'win.search': ['<Control>k'], 'win.undo': ['<Control>z'], 'win.redo': ['<Control><Shift>z'],
          'win.save-as': ['<Control>s']}


def apply_appearance():
    """Settings › Appearance (light / dark / system), shared with 1.x."""
    try:
        from p4vasp.general_settings import appearance
        value = appearance()
    except Exception:
        value = 'system'
    scheme = {'light': Adw.ColorScheme.FORCE_LIGHT, 'dark': Adw.ColorScheme.FORCE_DARK}
    Adw.StyleManager.get_default().set_color_scheme(scheme.get(value, Adw.ColorScheme.DEFAULT))


class P4vaspApp(Adw.Application):
    """One window per launch for now (NON_UNIQUE: no D-Bus needed in tests)."""

    def __init__(self, paths=()):
        super().__init__(application_id=APP_ID, flags=Gio.ApplicationFlags.NON_UNIQUE)
        self.paths = list(paths)
        quit_action = Gio.SimpleAction.new('quit', None)
        quit_action.connect('activate', lambda *_: self.close_all())
        self.add_action(quit_action)
        for action, keys in ACCELS.items():
            self.set_accels_for_action(action, keys)
        self.window = None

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

    def do_activate(self):
        if self.window is None:
            apply_appearance()
            self.window = MainWindow(self)
            if self.paths:
                self.window.open_paths(self.paths)
        self.window.present()


def _check(app):
    """--check: the window maps, GTK3 is absent, versions are new enough."""
    def finish():
        gtk, adw = versions()
        problems = [p for p in (version_problem(),) if p]
        if app.window is None or not app.window.get_mapped():
            problems.append('main window not shown')
        if gtk3_loaded():
            problems.append('GTK3 modules loaded')
        print('p4vasp V2 check: GTK %d.%d.%d, libadwaita %d.%d.%d: %s'
              % (gtk + adw + ('; '.join(problems) or 'OK',)), flush=True)
        app.check_failed = bool(problems)
        app.quit()
        return GLib.SOURCE_REMOVE
    GLib.timeout_add(500, finish)


def main(argv=()):
    argv = list(argv)
    check = '--check' in argv
    paths = [os.path.abspath(a) for a in argv if not a.startswith('--')]
    app = P4vaspApp(paths)
    app.check_failed = False
    if check:
        app.connect('activate', lambda a: _check(a))
    status = app.run([sys.argv[0]])
    return 1 if check and app.check_failed else status


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
