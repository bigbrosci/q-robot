"""Daily release notice and manual updates for Q-Robot."""
import threading
import webbrowser

from p4vasp import update_check as uc
from p4vasp.branding import HISTORY, INSTALL_GUIDE
from p4vasp.gtk4 import Adw, GLib, Gtk
from p4vasp.i18n import tr

START_DELAY = 8


def _background(work, done):
    def run():
        try:
            result, error = work(), None
        except Exception as exc:  # shown in the window
            result, error = None, exc
        GLib.idle_add(lambda: done(result, error) and False)
    threading.Thread(target=run, daemon=True).start()


class UpdateDialog(Adw.Dialog):
    def __init__(self, notifier=None):
        super().__init__(title=tr('Q-Robot updates'), content_width=620)
        self.notifier = notifier
        self.heading = Gtk.Label(xalign=0, wrap=True)
        self.heading.add_css_class('title-4')
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True, focusable=False)
        self.status.add_css_class('dim-label')
        self.changes = Gtk.TextView(editable=False, cursor_visible=False, wrap_mode=Gtk.WrapMode.WORD_CHAR,
                                    top_margin=8, bottom_margin=8, left_margin=8, right_margin=8)
        self.notes = Gtk.ScrolledWindow(child=self.changes, visible=False,
                                        propagate_natural_height=True, max_content_height=240)
        self.notes.add_css_class('card')
        group = Adw.PreferencesGroup()
        self.auto = Adw.SwitchRow(title=tr('Check for new versions automatically (once a day)'), active=uc.load().enabled)
        self.auto.connect('notify::active', lambda *_: self.save_options())
        group.add(self.auto)

        self.check_button = Gtk.Button(label=tr('Check now'))
        self.skip_button = Gtk.Button(visible=False, label=tr('Skip this version'))
        self.later_button = Gtk.Button(label=tr('Later'))
        self.page_button = Gtk.Button(label=tr('Open the download page'), visible=False)
        self.update_button = Gtk.Button(visible=False, label=tr('Update now'))
        self.restart_button = Gtk.Button(label=tr('Restart Q-Robot'), visible=False)
        for button in (self.update_button, self.restart_button):
            button.add_css_class('suggested-action')
        self.check_button.connect('clicked', lambda *_: self.notifier.check_now())
        self.skip_button.connect('clicked', lambda *_: self.skip())
        self.later_button.connect('clicked', lambda *_: self.close())
        self.update_button.connect('clicked', lambda *_: self.update_now())
        self.page_button.connect('clicked', lambda *_: self.open_page())
        self.restart_button.connect('clicked', lambda *_: self.notifier.restart())
        buttons = Gtk.Box(spacing=8)
        buttons.append(self.check_button)
        buttons.append(Gtk.Box(hexpand=True))
        for button in (self.page_button, self.skip_button, self.later_button, self.update_button, self.restart_button):
            buttons.append(button)

        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin_start=16, margin_end=16,
                      margin_top=6, margin_bottom=14)
        from p4vasp.gtk4.suggestion_marks import with_badge
        links = Gtk.Box(spacing=8, halign=Gtk.Align.CENTER)
        links.append(Gtk.LinkButton.new_with_label(HISTORY, tr('Recent changes')))
        links.append(Gtk.LinkButton.new_with_label(INSTALL_GUIDE, tr('Installation')))
        for child in (with_badge(self.heading, 'update_check', expand=True), self.status, self.notes, links, group, buttons):
            box.append(child)
        view = Adw.ToolbarView(content=box)
        view.add_top_bar(Adw.HeaderBar())
        self.set_child(view)

    def save_options(self):
        settings = uc.load()
        settings.enabled = self.auto.get_active()
        uc.save(settings)

    def show_found(self, found, error=None):
        current = uc.current_version()
        buffer = self.changes.get_buffer()
        self.auto.set_sensitive(True)
        self.restart_button.set_visible(False)
        self.page_button.set_visible(False)
        if found is None:
            self.heading.set_text('Q-Robot %s' % current)
            self.status.set_text(tr('Cannot reach GitHub: %s') % (error or tr('no answer')) if error is not None
                                 else tr('Cannot reach GitHub. Check the network and try again later.'))
            buffer.set_text('')
        elif not found.version:
            self.heading.set_text('Q-Robot %s' % current)
            self.status.set_text(tr('You have the latest version (checked on %s).') % 'GitHub'
                                 if found.server else tr('Checking for new versions…'))
            buffer.set_text('')
        else:
            self.heading.set_text(tr('Q-Robot %s is available (you have %s)') % (found.version, current))
            self.status.set_text(tr('Save your work before updating. Restart Q-Robot afterwards.')
                                 if uc.install_kind() == 'git' else tr('Update now opens the download page.'))
            buffer.set_text(found.changes or tr('See the download page for what changed.'))
        has = bool(found and found.version)
        self.notes.set_visible(has)
        for button in (self.update_button, self.skip_button):
            button.set_visible(has)
            button.set_sensitive(True)
        self.check_button.set_sensitive(True)

    def checking(self):
        self.notes.set_visible(False)
        self.auto.set_sensitive(False)
        self.busy(tr('Checking for new versions…'))

    def skip(self):
        found = self.notifier.found
        if found and found.version:
            settings = uc.load()
            if found.version not in settings.skipped:
                settings.skipped.append(found.version)
            uc.save(settings)
            self.notifier.set_available(None)
        self.close()

    def open_page(self):
        found = self.notifier.found
        webbrowser.open(found.page if found and found.page else uc.SERVERS['github']['page'] % '')

    def busy(self, text):
        for button in (self.update_button, self.skip_button, self.check_button):
            button.set_sensitive(False)
        self.page_button.set_visible(False)
        self.status.set_text(text)

    def update_now(self):
        found = self.notifier.found
        if found is None or not found.version:
            return
        if uc.install_kind() != 'git':
            self.open_page()
            return
        self.busy(tr('Updating… (git pull)'))
        self.later_button.set_sensitive(False)
        self.set_can_close(False)
        _background(lambda: uc.update_checkout(version=found.version), self.updated)

    def updated(self, result, error):
        self.later_button.set_sensitive(True)
        self.set_can_close(True)
        if error is not None:
            self.show_found(self.notifier.found)
            self.status.set_text(tr('Not updated: %s') % tr(str(error)))
            self.page_button.set_visible(True)
            return
        self.notifier.installed = result
        self.notifier.set_available(None)
        self.finished(result)

    def finished(self, result):
        self.heading.set_text(tr('Updated. Restart Q-Robot to use the new version.'))
        self.status.set_text(result['command'] if result['rebuild'] else '')
        for button in (self.check_button, self.update_button, self.skip_button, self.page_button):
            button.set_visible(False)
        self.restart_button.set_visible(not result['rebuild'])
        if result['rebuild']:
            self.heading.set_text(tr('Rebuild the viewer before restarting Q-Robot.'))


class UpdateNotifier:
    """The header-bar button, the background check and the window for one main window."""

    def __init__(self, window):
        self.window = window
        self.found = None
        self.installed = None
        self.checking = False
        self.manual = False
        self.label = Gtk.Label()
        self.button = Gtk.Button(child=self.label, visible=False)
        self.button.add_css_class('flat')
        self.button.connect('clicked', lambda *_: self.check_now())
        window.header.pack_end(self.button)

    def start(self, delay=START_DELAY):
        if uc.automatic_off():
            return
        GLib.timeout_add_seconds(delay, self.check)

    def check(self, force=False):
        if force:
            self.manual = True
        if self.installed or self.checking or (not force and self.manual):
            return False
        self.checking = True
        _background(lambda: uc.check(force=force), self.checked)
        return False

    def show(self):
        return self.window._single('update_dialog', lambda: UpdateDialog(self))

    def check_now(self):
        dialog = self.show()
        if self.installed:
            dialog.finished(self.installed)
        elif dialog.get_can_close():
            dialog.heading.set_text('Q-Robot ' + uc.current_version())
            dialog.checking()
            self.check(force=True)
        return dialog

    def checked(self, found, error):
        self.checking = False
        self.found = found
        if found is not None:
            settings = uc.load()
            self.set_available(found if found.version and found.version not in settings.skipped else None)
            if uc.should_announce(settings, found):
                settings.notified = found.version
                uc.save(settings)
                self.show()
        dialog = getattr(self.window, 'update_dialog', None)
        if dialog is not None:
            dialog.show_found(found, error)

    def restart(self):
        self.window.confirm_quit(uc.restart)

    def set_available(self, found):
        if found is None:
            self.button.set_visible(False)
            return
        self.label.set_markup('<span foreground="#e5484d">●</span> %s' % GLib.markup_escape_text(
            tr('Update %s') % found.version))
        self.button.set_tooltip_text(tr('Q-Robot %s is available') % found.version)
        self.button.set_visible(True)
