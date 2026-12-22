"""Exercise the desktop updater without touching real settings, GitHub or the checkout."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from gtk4_harness import gtk4_or_skip, pump, start_app

gtk4_or_skip('Q-Robot updates')
from p4vasp import update_check as uc
from p4vasp.gtk4.app import P4vaspApp


def wait_for_check():
    for _ in range(50):
        pump(.05)
        if not window.updates.checking:
            return
    raise AssertionError('update check timed out')


with TemporaryDirectory() as tmp, patch.object(uc, 'settings_path', return_value=Path(tmp)/'update.json'), \
        patch.object(uc, '_get', return_value='[{"name":"v1.1.0"}]') as fetch:
    app = start_app(P4vaspApp())
    window = app.window
    window.activate_action('win.check-updates', None)
    wait_for_check()
    dialog = window.update_dialog
    assert dialog.get_mapped() and dialog.get_title() == 'Q-Robot 更新'
    assert 'Q-Robot 1.1.0' in dialog.heading.get_text()
    assert window.updates.button.get_visible() and uc.load().notified == '1.1.0'
    assert 'bigbrosci/q-robot' in window.updates.found.page
    dialog.auto.set_active(False)
    assert not uc.load().enabled
    dialog.skip_button.emit('clicked')
    pump(.5)
    assert window.update_dialog is None and not window.updates.button.get_visible()
    assert uc.load().skipped == ['1.1.0']
    fetch.side_effect = OSError('offline')
    dialog = window.show_updates()
    wait_for_check()
    assert 'GitHub' in dialog.status.get_text() and not dialog.update_button.get_visible()
    fetch.side_effect = None
    assert window.show_updates() is dialog
    wait_for_check()
    with patch.object(uc, 'install_kind', return_value='git'), \
            patch.object(uc, 'update_checkout', return_value={'rebuild': False}) as update:
        dialog.update_button.emit('clicked')
        pump(.5)
        update.assert_called_once_with(version='1.1.0')
        assert dialog.restart_button.get_visible()
    dialog.close()
    pump(.4)
    app.activate_action('quit', None)
    pump()
print('Q-Robot updates: OK')
