"""New-version notice in the 1.x window (gtk3/update_ui.py); no network: the check and the
Git update are replaced by fakes (update_check itself: testUpdateCheck.py).  English only."""
import os, sys, time, tempfile, webbrowser
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'src')]
from gi.repository import GLib
os.environ.setdefault('XDG_RUNTIME_DIR', GLib.get_user_runtime_dir())
os.environ['HOME'] = tempfile.mkdtemp(prefix='p4v-update-home-')
os.environ['P4VASP_NO_UPDATE_CHECK'] = '1'
folder = Path(tempfile.mkdtemp(prefix='p4v-update-'))
(folder/'POSCAR').write_text('Cu\n3.6\n0 .5 .5\n.5 0 .5\n.5 .5 0\nCu\n1\nDirect\n0 0 0\n')
os.chdir(folder)
sys.argv = ['p4v.py', str(folder/'POSCAR')]

from p4vasp.gtk3 import Gtk, Gdk
from p4vasp import scheduler, update_check as uc
from p4vasp.applet import getAppletFrame
assert Gtk.init_check()[0], 'no display'
ns = {'__name__': 'update_test', '__file__': str(ROOT/'p4v.py')}
exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0], str(ROOT/'p4v.py'), 'exec'), ns)
ns['schedule'](ns['init']())


def pump(t=1.0, until=None):
    end = time.monotonic()+t
    while time.monotonic() < end:
        for _ in range(40):
            next(scheduler())
            if Gtk.events_pending():
                Gtk.main_iteration()
        if until is not None and until():
            return True
        time.sleep(.01)
    return False


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        os._exit(1)


def shot(window, name):
    if os.environ.get('P4VASP_TEST_SHOT'):
        pump(.4)
        Gdk.pixbuf_get_from_window(window.get_window(), 0, 0, window.get_allocated_width(),
                                   window.get_allocated_height()).savev(os.environ['P4VASP_TEST_SHOT']+name, 'png', [], [])


pump(4)
frame = getAppletFrame()
notifier = frame.update_notifier
check(not notifier.item.get_visible(), 'Update item shown before any check')
about = [i.get_name() for i in frame.getMenuItem(['About']).get_submenu().get_children()]
check('Check for updates' in about, about)

CHANGES = '## [1.6.0] - 2026-12-20\n- New: something useful.\n'
answers = []
uc.check = lambda force=False, **k: answers.pop(0)
answers.append(uc.Found('1.6.0', 'github', CHANGES, 'https://github.com/p4vasp/p4vasp/releases/tag/v1.6.0'))
notifier.check()
pump(2, until=lambda: notifier.dialog is not None and notifier.dialog.get_visible())
check(notifier.item.get_visible() and 'Update 1.6.0' in notifier.item.get_child().get_text(), 'Update item')
dialog = notifier.dialog
check(dialog is not None and dialog.get_visible(), 'window not opened for a new version')
check('1.6.0 is available' in dialog.heading.get_text(), dialog.heading.get_text())
buffer = dialog.changes.get_buffer()
check('something useful' in buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), True), 'changes')
check(dialog.update_button.get_visible() and dialog.skip_button.get_visible(), 'buttons')
check(uc.load().notified == '1.6.0', 'notified not saved')
shot(dialog, 'update-dialog.png')
shot(frame.root_window, 'update-menubar.png')
print('PASS new version: menu-bar item with a dot, window once, what changed')

dialog.later_button.clicked()
pump(.3)
check(not dialog.get_visible() and notifier.item.get_visible(), 'Later keeps the item')
answers.append(uc.Found('1.6.0', 'github', CHANGES, ''))
notifier.check()
pump(1)
check(not dialog.get_visible(), 'window shown again for the same version')
print('PASS Later: no second window for the same version, the item stays')

# Update now in a Git checkout: pull, rebuild note, Restart button.
uc.install_kind = lambda home=None: 'git'
uc.update_checkout = lambda **k: dict(old='a', new='b', files=3, rebuild=True,
                                                     command='bash install/install.sh --skip-deps')
notifier.show()
dialog.update_button.clicked()
pump(2, until=lambda: dialog.restart_button.get_visible())
check(dialog.restart_button.get_visible() and not dialog.update_button.get_visible(), 'restart button')
check('install.sh --skip-deps' in dialog.status.get_text(), dialog.status.get_text())
check(not notifier.item.get_visible(), 'item kept after updating')
print('PASS Update now: git pull, rebuild note, Restart')

# An update that stops: the reason is shown, nothing else changes.
def refuse(**k):
    raise uc.UpdateError('The checkout has local changes; commit or stash them first (git status shows them).')
uc.update_checkout = refuse
dialog.show_found(uc.Found('1.6.0', 'github', CHANGES, ''))
dialog.update_button.clicked()
pump(2, until=lambda: 'Not updated' in dialog.status.get_text())
check('local changes' in dialog.status.get_text() and dialog.update_button.get_sensitive(), dialog.status.get_text())
print('PASS a refused update says why')

# Skip, manual check with nothing new, options saved.
dialog.skip_button.clicked()
pump(.3)
check('1.6.0' in uc.load().skipped and not notifier.item.get_visible(), 'skip')
answers.append(uc.Found('', 'github'))
frame.getMenuItem(['About', 'Check for updates']).activate()
pump(2, until=lambda: 'latest version' in dialog.status.get_text())
check('latest version' in dialog.status.get_text() and not dialog.update_button.get_visible(), dialog.status.get_text())
dialog.auto.set_active(False)
pump(.2)
check(uc.load().enabled is False, 'option not saved')
answers.append(None)
dialog.check_button.clicked()
pump(2, until=lambda: 'Cannot reach' in dialog.status.get_text())
check('Cannot reach' in dialog.status.get_text(), dialog.status.get_text())
print('PASS skip, check now (latest / unreachable), automatic check saved')

# Windows package: download with progress, ready, Restart starts the helper and quits.
from p4vasp import package_update as pu  # noqa: E402
uc.install_kind = lambda home=None: 'windows-package'
plan = dict(install=folder/'p4vasp', staging=folder/'p4vasp.update-1.6.0', backup=folder/'p4vasp.previous-1.5.0',
            new=folder/'p4vasp.update-1.6.0'/'unpacked'/'p4vasp-1.6.0-x', log=folder/'update.log')
seen, finished, quit = [], [], []


def prepare(version, progress=None, **k):
    for stage, done, total in (('download', 50 << 20, 200 << 20), ('download', 200 << 20, 200 << 20),
                               ('verify', 0, 0), ('unpack', 0, 0)):
        progress(stage, done, total)
        time.sleep(.3)
        seen.append(dialog.status.get_text())
    if version == 'broken':
        raise uc.UpdateError('The download is damaged (SHA-256 does not match); try again.')
    return plan


pu.prepare = prepare
pu.finish = lambda plan, messages, **k: finished.append((plan, messages))
frame.quitNow = lambda widget: quit.append(1)
notifier.found = uc.Found('1.6.0', 'github', CHANGES, 'https://github.com/p4vasp/p4vasp/releases/tag/v1.6.0')
notifier.show()
dialog.show_found(notifier.found)
check('replaces this p4vasp folder' in dialog.status.get_text(), dialog.status.get_text())
dialog.update_button.clicked()
check(pump(4, until=lambda: dialog.restart_button.get_visible()), 'not ready')
check(any('Downloading… 50 / 200 MB' in text for text in seen), seen)
check('previous version is kept as p4vasp.previous-1.5.0' in dialog.status.get_text(), dialog.status.get_text())
dialog.restart_button.clicked()
pump(.2)
check(finished and finished[0][0] is plan and 'p4vasp.update-1.6.0' in finished[0][1][0] and quit, (finished, quit))
shot(dialog, 'update-windows.png')
print('PASS Windows package: download progress, ready, Restart starts the helper and quits')

notifier.plan = None
dialog.show_found(uc.Found('broken', 'github', '', 'https://github.com/p4vasp/p4vasp/releases/tag/vbroken'))
notifier.found = uc.Found('broken', 'github', '', 'https://github.com/p4vasp/p4vasp/releases/tag/vbroken')
dialog.update_button.clicked()
check(pump(4, until=lambda: 'Not updated' in dialog.status.get_text()), dialog.status.get_text())
check('damaged' in dialog.status.get_text() and dialog.page_button.get_visible() and dialog.update_button.get_sensitive(),
      'failed download')
opened = []
webbrowser.open = opened.append
dialog.page_button.clicked()
check(opened == ['https://github.com/p4vasp/p4vasp/releases/tag/vbroken'], opened)
print('PASS a damaged download says why and offers the download page')
os._exit(0)
