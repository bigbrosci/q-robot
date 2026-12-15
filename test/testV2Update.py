"""V2 (GTK4) new-version notice (1.x testUpdateGtk.py; shared code: testUpdateCheck.py).

No network: the check and the Git update are fakes. Checks the hidden header-bar button,
main menu and Ctrl+K entries, the window opening once per version, Later / Skip, a
refused and a finished update, and the saved options. HOME is a temporary folder.
Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import os
from pathlib import Path
import sys
import tempfile

from gi.repository import GLib  # noqa: E402
os.environ.setdefault('XDG_RUNTIME_DIR', GLib.get_user_runtime_dir())
os.environ['HOME'] = tempfile.mkdtemp(prefix='p4v-v2-update-home-')
os.environ['P4VASP_LANGUAGE'] = 'en'
from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app  # noqa: E402

gtk4 = gtk4_or_skip('testV2Update')
from p4vasp import update_check as uc  # noqa: E402
from p4vasp.gtk4 import documents, update_ui  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
BROADWAY = 'Broadway' in type(gtk4.Gdk.Display.get_default()).__name__


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        raise SystemExit(1)


def wait(done, seconds=3):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if done():
            return True
    return False


def closed(notifier):
    """AdwDialog reports 'closed' from its frame clock, which Broadway without a browser never runs."""
    if not wait(lambda: notifier.dialog is None, 1) and BROADWAY:
        notifier.dialog.emit('closed')
        pump(.1)
    return notifier.dialog is None


CHANGES = '## [1.7.0] - 2026-12-20\n- New: something useful.\n'
answers = []
uc.check = lambda force=False, **k: answers.pop(0)

app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1200, 760)
pump(.5)
notifier = window.update_notifier
check(not notifier.button.get_visible(), 'Update button shown before any check')
check(any(c.label == 'Check for updates…' for c in window.search.commands), 'no Ctrl+K entry')
check(window.lookup_action('check-updates') is not None, 'no main-menu action')

answers.append(uc.Found('1.7.0', 'github', CHANGES, 'https://github.com/p4vasp/p4vasp/releases/tag/v1.7.0'))
notifier.check()
check(wait(lambda: notifier.dialog is not None), 'window not opened for a new version')
dialog = notifier.dialog
check(notifier.button.get_visible() and 'Update 1.7.0' in notifier.label.get_text(), notifier.label.get_text())
check('1.7.0 is available' in dialog.heading.get_text(), dialog.heading.get_text())
buffer = dialog.changes.get_buffer()
check('something useful' in buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), True), 'changes')
check(dialog.update_button.get_visible() and dialog.skip_button.get_visible(), 'buttons')
check(uc.load().notified == '1.7.0', 'notified not saved')
if SHOTS:
    SHOTS.mkdir(parents=True, exist_ok=True)
    pump(.5)
    screenshot(window, SHOTS/'update_window.png')
print('PASS new version: header-bar button with a dot, window once, what changed')

dialog.later_button.emit('clicked')
check(closed(notifier) and notifier.button.get_visible(), 'Later keeps the button')
answers.append(uc.Found('1.7.0', 'github', CHANGES, ''))
notifier.check()
pump(1)
check(notifier.dialog is None, 'window shown again for the same version')
print('PASS Later: no second window for the same version, the button stays')

# Update now in a Git checkout: V2 pulls its own branch (gtk4), then Restart.
asked = []
uc.install_kind = lambda home=None: 'git'
uc.update_checkout = lambda current=None, **k: (asked.append(('github', current)) or
                                                                dict(old='a', new='b', files=3, rebuild=True,
                                                                     command='bash install/install.sh --skip-deps'))
notifier.button.emit('clicked')
check(wait(lambda: notifier.dialog is not None), 'button does not open the window')
dialog = notifier.dialog
dialog.update_button.emit('clicked')
check(wait(lambda: dialog.restart_button.get_visible()), 'restart button')
check(asked and uc.BRANCHES[uc.parse(asked[0][1])[0]] == 'gtk4', asked)
check('install.sh --skip-deps' in dialog.status.get_text() and not dialog.update_button.get_visible(),
      dialog.status.get_text())
check(not notifier.button.get_visible(), 'button kept after updating')
print('PASS Update now: git pull of gtk4, rebuild note, Restart')


def refuse(current=None, **k):
    raise uc.UpdateError('The checkout has local changes; commit or stash them first (git status shows them).')


uc.update_checkout = refuse
notifier.found = uc.Found('1.7.0', 'github', CHANGES, '')
dialog.show_found(notifier.found)
dialog.update_button.emit('clicked')
check(wait(lambda: 'Not updated' in dialog.status.get_text()), dialog.status.get_text())
check('local changes' in dialog.status.get_text() and dialog.update_button.get_sensitive(), dialog.status.get_text())
print('PASS a refused update says why')

dialog.skip_button.emit('clicked')
check(closed(notifier) and '1.7.0' in uc.load().skipped and not notifier.button.get_visible(), 'skip')
answers.append(uc.Found('', 'github'))
window.activate_action('win.check-updates', None)
check(wait(lambda: notifier.dialog is not None and 'latest version' in notifier.dialog.status.get_text()),
      'check from the main menu')
dialog = notifier.dialog
check(not dialog.update_button.get_visible(), 'Update now without a new version')
dialog.auto.set_active(False)
pump(.2)
check(uc.load().enabled is False, 'option not saved')
answers.append(None)
dialog.check_button.emit('clicked')
check(wait(lambda: 'Cannot reach' in dialog.status.get_text()), dialog.status.get_text())
print('PASS skip, check now (latest / unreachable), automatic check saved')

# Windows package: download with progress, ready, Restart starts the helper and quits through app.quit.
import time  # noqa: E402
import webbrowser  # noqa: E402
from p4vasp import package_update as pu  # noqa: E402
uc.install_kind = lambda home=None: 'windows-package'
folder = Path(tempfile.mkdtemp(prefix='p4v-v2-pkg-'))
plan = dict(install=folder/'p4vasp', staging=folder/'p4vasp.update-1.7.0', backup=folder/'p4vasp.previous-1.6.0',
            new=folder/'p4vasp.update-1.7.0'/'unpacked'/'p4vasp-1.7.0-x', log=folder/'update.log')
seen, finished, quit = [], [], []


def prepare(version, progress=None, **k):
    for stage, done, total in (('download', 50 << 20, 200 << 20), ('download', 200 << 20, 200 << 20),
                               ('verify', 0, 0), ('unpack', 0, 0)):
        progress(stage, done, total)
        time.sleep(.3)
        seen.append(notifier.dialog.status.get_text() if notifier.dialog else '')
    if version == 'broken':
        raise uc.UpdateError('The download is damaged (SHA-256 does not match); try again.')
    return plan


pu.prepare = prepare
pu.finish = lambda plan, messages, **k: finished.append((plan, messages))
app.remove_action('quit')
from p4vasp.gtk4 import Gio  # noqa: E402
fake_quit = Gio.SimpleAction.new('quit', None)
fake_quit.connect('activate', lambda *_: quit.append(1))
app.add_action(fake_quit)
notifier.found = uc.Found('1.7.0', 'github', CHANGES, 'https://github.com/p4vasp/p4vasp/releases/tag/v1.7.0')
notifier.show()
dialog = notifier.dialog
dialog.show_found(notifier.found)
check('replaces this p4vasp folder' in dialog.status.get_text(), dialog.status.get_text())
dialog.update_button.emit('clicked')
check(wait(lambda: dialog.restart_button.get_visible(), 4), 'not ready')
check(any('Downloading… 50 / 200 MB' in text for text in seen), seen)
check('previous version is kept as p4vasp.previous-1.6.0' in dialog.status.get_text(), dialog.status.get_text())
if SHOTS:
    pump(.5)
    screenshot(window, SHOTS/'update_windows_ready.png')
dialog.restart_button.emit('clicked')
pump(.2)
check(finished and finished[0][0] is plan and 'p4vasp.update-1.7.0' in finished[0][1][0] and quit, (finished, quit))
print('PASS Windows package: download progress, ready, Restart starts the helper and quits')

notifier.plan = None
notifier.found = uc.Found('broken', 'github', '', 'https://github.com/p4vasp/p4vasp/releases/tag/vbroken')
dialog.show_found(notifier.found)
dialog.update_button.emit('clicked')
check(wait(lambda: 'Not updated' in notifier.dialog.status.get_text(), 4), notifier.dialog.status.get_text())
dialog = notifier.dialog
check('damaged' in dialog.status.get_text() and dialog.page_button.get_visible() and dialog.update_button.get_sensitive(),
      'failed download')
opened = []
webbrowser.open = opened.append
dialog.page_button.emit('clicked')
check(opened == ['https://github.com/p4vasp/p4vasp/releases/tag/vbroken'], opened)
print('PASS a damaged download says why and offers the download page')
os._exit(0)
