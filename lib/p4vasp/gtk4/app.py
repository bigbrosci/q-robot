"""p4vasp V2 application and main window (phase 0: empty shell).

Start with ``p4v.py --v2``; ``p4v.py --v2 --check`` opens the window, reports the
GTK/libadwaita versions and exits (used by tests and by checks on other computers).
"""

import sys

from p4vasp.gtk4 import Adw, Gio, GLib, Gtk, version_problem, versions

APP_ID = 'io.github.p4vasp.P4vasp'
TITLE = 'p4vasp 2'


class MainWindow(Adw.ApplicationWindow):
    """Main window; the layout follows the V2 mockup and is filled in from phase 1."""

    def __init__(self, app):
        super().__init__(application=app, title=TITLE, default_width=1280, default_height=800)
        self.header = Adw.HeaderBar()
        self.header.set_title_widget(Adw.WindowTitle(title=TITLE, subtitle='开发版'))
        menu = Gio.Menu()
        menu.append('关闭窗口', 'window.close')
        menu.append('退出', 'app.quit')
        self.menu_button = Gtk.MenuButton(icon_name='open-menu-symbolic', menu_model=menu,
                                          tooltip_text='主菜单')
        self.header.pack_end(self.menu_button)
        self.status = Adw.StatusPage(title='欢迎使用 p4vasp 2',
                                     description='V2（GTK4）开发中。现在的功能请用 1.x 界面：p4v.py',
                                     icon_name='applications-science-symbolic')
        view = Adw.ToolbarView()
        view.add_top_bar(self.header)
        view.set_content(self.status)
        self.set_content(view)


class P4vaspApp(Adw.Application):
    """One window per launch for now (NON_UNIQUE: no D-Bus needed in tests)."""

    def __init__(self):
        super().__init__(application_id=APP_ID, flags=Gio.ApplicationFlags.NON_UNIQUE)
        quit_action = Gio.SimpleAction.new('quit', None)
        quit_action.connect('activate', lambda *_: self.close_all())
        self.add_action(quit_action)
        self.set_accels_for_action('app.quit', ['<Control>q'])
        self.set_accels_for_action('window.close', ['<Control>w'])
        self.window = None

    def close_all(self):
        for window in self.get_windows():
            window.destroy()
        self.window = None
        self.quit()

    def do_activate(self):
        if self.window is None:
            self.window = MainWindow(self)
        self.window.present()


def _check(app):
    """--check: the window maps, GTK3 is absent, versions are new enough."""
    def finish():
        gtk, adw = versions()
        problems = [p for p in (version_problem(),) if p]
        if app.window is None or not app.window.get_mapped():
            problems.append('main window not shown')
        if 'p4vasp.gtk3' in sys.modules or 'p4vasp.applet' in sys.modules:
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
    app = P4vaspApp()
    app.check_failed = False
    if check:
        app.connect('activate', lambda a: _check(a))
    status = app.run([sys.argv[0]])
    return 1 if check and app.check_failed else status


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
