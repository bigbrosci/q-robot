"""V2 新版本提示 (1.x gtk3/update_ui.py): header-bar button, main menu, Ctrl+K, update window.

Checking, settings and the Git update are the shared lib/p4vasp/update_check.py.  Until
2.0.0 is tagged the gtk4 branch carries the 1.x version number (every 1.x release is
merged into it), so V2 compares with the 1.x tags but pulls its own branch, gtk4.
"""
import threading
import webbrowser

from p4vasp import update_check as uc
from p4vasp.gtk4 import Adw, GLib, Gtk
from p4vasp.i18n import tr

SERVER_NAMES = (('auto', 'Auto (GitHub, then Gitee)'), ('github', 'GitHub'), ('gitee', 'Gitee (China)'))
START_DELAY = 8
LINE = '2.0.0'  # update_checkout pulls the branch of this line: gtk4


def _background(work, done):
    def run():
        try:
            result, error = work(), None
        except Exception as exc:  # shown in the window
            result, error = None, exc
        GLib.idle_add(lambda: done(result, error) and False)
    threading.Thread(target=run, daemon=True).start()


class UpdateDialog(Adw.Dialog):
    def __init__(self, notifier):
        super().__init__(title=tr('p4vasp updates'), content_width=620, content_height=520)
        self.notifier = notifier
        self.heading = Gtk.Label(xalign=0, wrap=True)
        self.heading.add_css_class('title-4')
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True, focusable=False)
        self.status.add_css_class('dim-label')
        self.changes = Gtk.TextView(editable=False, cursor_visible=False, wrap_mode=Gtk.WrapMode.WORD_CHAR,
                                    top_margin=8, bottom_margin=8, left_margin=8, right_margin=8)
        scroll = Gtk.ScrolledWindow(child=self.changes, vexpand=True)
        scroll.add_css_class('card')
        settings = uc.load()
        group = Adw.PreferencesGroup()
        self.auto = Adw.SwitchRow(title=tr('Check for new versions automatically (once a day)'), active=settings.enabled)
        self.server = Adw.ComboRow(title=tr('Server'),
                                   model=Gtk.StringList.new([tr(label) for _, label in SERVER_NAMES]))
        keys = [key for key, _ in SERVER_NAMES]
        self.server.set_selected(keys.index(settings.server) if settings.server in keys else 0)
        self.auto.connect('notify::active', lambda *_: self.save_options())
        self.server.connect('notify::selected', lambda *_: self.save_options())
        group.add(self.auto)
        group.add(self.server)

        self.check_button = Gtk.Button(label=tr('Check now'))
        self.skip_button = Gtk.Button(label=tr('Skip this version'))
        self.later_button = Gtk.Button(label=tr('Later'))
        self.update_button = Gtk.Button(label=tr('Update now'))
        self.restart_button = Gtk.Button(label=tr('Restart p4vasp'), visible=False)
        for button in (self.update_button, self.restart_button):
            button.add_css_class('suggested-action')
        self.check_button.connect('clicked', lambda *_: self.notifier.check(force=True))
        self.skip_button.connect('clicked', lambda *_: self.skip())
        self.later_button.connect('clicked', lambda *_: self.close())
        self.update_button.connect('clicked', lambda *_: self.update_now())
        self.restart_button.connect('clicked', lambda *_: uc.restart())
        buttons = Gtk.Box(spacing=8)
        buttons.append(self.check_button)
        buttons.append(Gtk.Box(hexpand=True))
        for button in (self.skip_button, self.later_button, self.update_button, self.restart_button):
            buttons.append(button)

        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin_start=16, margin_end=16,
                      margin_top=6, margin_bottom=14)
        for child in (self.heading, self.status, scroll, group, buttons):
            box.append(child)
        view = Adw.ToolbarView(content=box)
        view.add_top_bar(Adw.HeaderBar())
        self.set_child(view)

    def server_key(self):
        index = self.server.get_selected()
        return SERVER_NAMES[index][0] if 0 <= index < len(SERVER_NAMES) else 'auto'

    def save_options(self):
        settings = uc.load()
        settings.enabled = self.auto.get_active()
        settings.server = self.server_key()
        uc.save(settings)

    def show_found(self, found, error=None):
        current = uc.current_version()
        buffer = self.changes.get_buffer()
        self.restart_button.set_visible(False)
        if found is None:
            self.heading.set_text('p4vasp %s' % current)
            self.status.set_text(tr('Cannot reach GitHub or Gitee: %s') % (error or tr('no answer')) if error is not None
                                 else tr('Cannot reach GitHub or Gitee. Check the network, or choose the other server.'))
            buffer.set_text('')
        elif not found.version:
            self.heading.set_text('p4vasp %s' % current)
            self.status.set_text(tr('You have the latest version (checked on %s).') % found.server
                                 if found.server else tr('Checking for new versions…'))
            buffer.set_text('')
        else:
            self.heading.set_text(tr('p4vasp %s is available (you have %s)') % (found.version, current))
            self.status.set_text(tr('Update now pulls it into this Git checkout; you restart p4vasp afterwards.')
                                 if uc.install_kind() == 'git' else tr('Update now opens the download page.'))
            buffer.set_text(found.changes or tr('See the download page for what changed.'))
        has = bool(found and found.version)
        for button in (self.update_button, self.skip_button):
            button.set_visible(has)
            button.set_sensitive(True)

    def checking(self):
        self.status.set_text(tr('Checking for new versions…'))

    def skip(self):
        found = self.notifier.found
        if found and found.version:
            settings = uc.load()
            if found.version not in settings.skipped:
                settings.skipped.append(found.version)
            uc.save(settings)
            self.notifier.set_available(None)
        self.close()

    def update_now(self):
        found = self.notifier.found
        if found is None or not found.version:
            return
        if uc.install_kind() != 'git':
            webbrowser.open(found.page)
            return
        for button in (self.update_button, self.skip_button, self.check_button):
            button.set_sensitive(False)
        self.status.set_text(tr('Updating… (git pull)'))
        server = self.server_key()
        _background(lambda: uc.update_checkout(server=server, current=LINE), self.updated)

    def updated(self, result, error):
        self.check_button.set_sensitive(True)
        if error is not None:
            self.status.set_text(tr('Not updated: %s') % tr(str(error)))
            self.update_button.set_sensitive(True)
            self.skip_button.set_sensitive(True)
            return True
        lines = [tr('Updated. Restart p4vasp to use the new version.')]
        if result['rebuild']:
            lines.append(tr('The native part changed: run this in the p4vasp folder before restarting: %s')
                         % result['command'])
        self.status.set_text('\n'.join(lines))
        self.update_button.set_visible(False)
        self.skip_button.set_visible(False)
        self.restart_button.set_visible(True)
        self.notifier.set_available(None)
        return True


class UpdateNotifier:
    """The header-bar button, the background check and the window for one main window."""

    def __init__(self, window):
        self.window = window
        self.found = None
        self.dialog = None
        self.label = Gtk.Label()
        self.button = Gtk.Button(child=self.label, visible=False)
        self.button.add_css_class('flat')
        self.button.connect('clicked', lambda *_: self.show())
        window.header.pack_end(self.button)

    def start(self, delay=START_DELAY):
        if uc.automatic_off():
            return
        GLib.timeout_add_seconds(delay, lambda: self.check() and False)

    def check(self, force=False):
        if self.dialog is not None and force:
            self.dialog.checking()
        _background(lambda: uc.check(force=force), lambda found, error: self.checked(found, error, force))
        return False

    def check_now(self):
        """Main menu / Ctrl+K: open the window and ask the servers."""
        self.show()
        self.check(force=True)

    def checked(self, found, error, force):
        if found is not None:
            self.found = found
            settings = uc.load()
            self.set_available(found if found.version and found.version not in settings.skipped else None)
            if uc.should_announce(settings, found):
                settings.notified = found.version
                uc.save(settings)
                self.show()
        if self.dialog is not None and (force or found is not None):
            self.dialog.show_found(found, error)
        return True

    def set_available(self, found):
        if found is None:
            self.button.set_visible(False)
            return
        self.label.set_markup('<span foreground="#e5484d">●</span> %s' % GLib.markup_escape_text(
            tr('Update %s') % found.version))
        self.button.set_tooltip_text(tr('p4vasp %s is available') % found.version)
        self.button.set_visible(True)

    def show(self):
        if self.dialog is None:
            self.dialog = UpdateDialog(self)
            self.dialog.connect('closed', lambda *_: setattr(self, 'dialog', None))
            self.dialog.show_found(self.found if self.found is not None else uc.Found('', ''))
            if self.found is None:
                self.dialog.checking()
            self.dialog.present(self.window)


def install(window):
    notifier = UpdateNotifier(window)
    window.update_notifier = notifier
    notifier.start()
    return notifier
