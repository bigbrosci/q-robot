"""New-version notice for the 1.x window (logic in p4vasp.update_check, shared with V2).

- About › Check for updates… opens the update window at any time.
- A few seconds after start, a background check (at most once a day, off in the window);
  a newer 1.x version shows an "Update" item with a dot at the right of the menu bar,
  and the window opens once per version.
- The window: version, what changed (CHANGELOG), Update now / Later / Skip this version,
  automatic check on/off and the server (Auto, GitHub, Gitee).  Update now pulls a Git
  checkout (then Restart) or opens the download page for other installs.
Set P4VASP_NO_UPDATE_CHECK=1 to skip the automatic check (tests do).
"""
import os
import threading
import webbrowser

from p4vasp import update_check as uc
from p4vasp.gtk3 import Gtk, GLib
from p4vasp.i18n import tr

SERVER_NAMES = (('auto', 'Auto (GitHub, then Gitee)'), ('github', 'GitHub'), ('gitee', 'Gitee (China)'))
START_DELAY = 8


def _background(work, done):
    def run():
        try:
            result, error = work(), None
        except Exception as exc:  # shown in the window
            result, error = None, exc
        GLib.idle_add(lambda: done(result, error) and False)
    threading.Thread(target=run, daemon=True).start()


class UpdateDialog(Gtk.Dialog):
    def __init__(self, parent, notifier):
        super().__init__(title='p4vasp updates', transient_for=parent, modal=False)
        self.notifier = notifier
        self.set_default_size(620, 460)
        box = self.get_content_area()
        box.set_spacing(8)
        box.set_border_width(12)
        self.heading = Gtk.Label(xalign=0)
        self.heading.set_line_wrap(True)
        self.status = Gtk.Label(xalign=0)
        self.status.set_line_wrap(True)
        self.status.set_selectable(True)
        self.changes = Gtk.TextView(editable=False, cursor_visible=False, wrap_mode=Gtk.WrapMode.WORD_CHAR)
        scroller = Gtk.ScrolledWindow()
        scroller.set_shadow_type(Gtk.ShadowType.IN)
        scroller.add(self.changes)
        scroller.set_vexpand(True)
        settings = uc.load()
        options = Gtk.Box(spacing=8)
        self.auto = Gtk.CheckButton(label='Check for new versions automatically (once a day)')
        self.auto.set_active(settings.enabled)
        self.server = Gtk.ComboBoxText()
        for key, label in SERVER_NAMES:
            self.server.append(key, tr(label))
        self.server.set_active_id(settings.server)
        options.pack_start(self.auto, False, False, 0)
        options.pack_end(self.server, False, False, 0)
        options.pack_end(Gtk.Label(label='Server'), False, False, 0)
        self.auto.connect('toggled', lambda *_: self.save_options())
        self.server.connect('changed', lambda *_: self.save_options())
        for widget, expand in ((self.heading, False), (self.status, False), (scroller, True), (options, False)):
            box.pack_start(widget, expand, expand, 0)
        buttons = Gtk.Box(spacing=6)
        self.skip_button = Gtk.Button(label='Skip this version')
        self.later_button = Gtk.Button(label='Later')
        self.check_button = Gtk.Button(label='Check now')
        self.update_button = Gtk.Button(label='Update now')
        self.update_button.get_style_context().add_class('suggested-action')
        self.restart_button = Gtk.Button(label='Restart p4vasp')
        self.restart_button.get_style_context().add_class('suggested-action')
        buttons.pack_start(self.check_button, False, False, 0)
        for button in (self.restart_button, self.update_button, self.later_button, self.skip_button):
            buttons.pack_end(button, False, False, 0)
        box.pack_start(buttons, False, False, 0)
        self.skip_button.connect('clicked', lambda *_: self.skip())
        self.later_button.connect('clicked', lambda *_: self.hide())
        self.check_button.connect('clicked', lambda *_: self.notifier.check(force=True))
        self.update_button.connect('clicked', lambda *_: self.update_now())
        self.restart_button.connect('clicked', lambda *_: uc.restart())
        self.connect('delete-event', lambda *_: self.hide() or True)
        self.show_all()
        self.restart_button.hide()

    def save_options(self):
        settings = uc.load()
        settings.enabled = self.auto.get_active()
        settings.server = self.server.get_active_id() or 'auto'
        uc.save(settings)

    def show_found(self, found, error=None):
        current = uc.current_version()
        buffer = self.changes.get_buffer()
        self.restart_button.hide()
        if found is None:
            self.heading.set_markup('<b>%s</b>' % GLib.markup_escape_text(tr('p4vasp %s') % current))
            self.status.set_text(tr('Cannot reach GitHub or Gitee: %s') % (error or tr('no answer')) if error is not None
                                 else tr('Cannot reach GitHub or Gitee. Check the network, or choose the other server.'))
            buffer.set_text('')
        elif not found.version:
            self.heading.set_markup('<b>%s</b>' % GLib.markup_escape_text(tr('p4vasp %s') % current))
            self.status.set_text(tr('You have the latest version (checked on %s).') % found.server)
            buffer.set_text('')
        else:
            self.heading.set_markup('<b>%s</b>' % GLib.markup_escape_text(
                tr('p4vasp %s is available (you have %s)') % (found.version, current)))
            kind = uc.install_kind()
            self.status.set_text(tr('Update now pulls it into this Git checkout; you restart p4vasp afterwards.')
                                 if kind == 'git' else tr('Update now opens the download page.'))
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
        self.hide()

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
        server = self.server.get_active_id() or 'auto'
        _background(lambda: uc.update_checkout(server=server), self.updated)

    def updated(self, result, error):
        self.check_button.set_sensitive(True)
        if error is not None:
            self.status.set_text(tr('Not updated: %s') % error)
            self.update_button.set_sensitive(True)
            self.skip_button.set_sensitive(True)
            return True
        lines = [tr('Updated. Restart p4vasp to use the new version.')]
        if result['rebuild']:
            lines.append(tr('The native part changed: run this in the p4vasp folder before restarting: %s')
                         % result['command'])
        self.status.set_text('\n'.join(lines))
        self.update_button.hide()
        self.skip_button.hide()
        self.restart_button.show()
        self.notifier.set_available(None)
        return True


class UpdateNotifier:
    """Owns the menu items, the background check and the window for one main frame."""

    def __init__(self, frame):
        self.frame = frame
        self.found = None
        self.dialog = None
        self.item = Gtk.MenuItem(label='')
        self.item.set_name('Update')
        self.item.connect('activate', lambda *_: self.show())
        self.item.set_no_show_all(True)
        frame.menubar.append(self.item)
        menu = frame.getMenuItem(['About']).get_submenu()
        check = Gtk.MenuItem(label='Check for updates…')
        check.set_name('Check for updates')
        check.connect('activate', lambda *_: (self.show(), self.check(force=True)))
        menu.append(check)
        check.show()

    def start(self, delay=START_DELAY):
        if uc.automatic_off():
            return
        GLib.timeout_add_seconds(delay, lambda: self.check() and False)

    def check(self, force=False):
        if self.dialog is not None and force:
            self.dialog.checking()
        _background(lambda: uc.check(force=force), lambda found, error: self.checked(found, error, force))
        return False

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
            self.item.hide()
            return
        child = self.item.get_child()
        child.set_markup('<span foreground="#e5484d">●</span> %s' % GLib.markup_escape_text(
            tr('Update %s') % found.version))
        self.item.set_tooltip_text(tr('p4vasp %s is available') % found.version)
        self.item.show()

    def show(self):
        if self.dialog is None:
            self.dialog = UpdateDialog(self.frame.root_window, self)
            if self.found is not None:
                self.dialog.show_found(self.found)
            else:
                self.dialog.show_found(uc.Found('', ''))
                self.dialog.checking()
        self.dialog.present()


def install(frame):
    notifier = UpdateNotifier(frame)
    frame.update_notifier = notifier
    notifier.start()
    return notifier
