"""Activation, offline restart and renewal with a disposable annual issuer."""
from datetime import datetime, timezone
from pathlib import Path
import sys
import os
import tempfile
import time
from unittest.mock import patch

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('License pilot')
from licensing.__main__ import init, register
from licensing.store import Store
from p4vasp.gtk4.app import P4vaspApp
from p4vasp.pilot import configured


with tempfile.TemporaryDirectory() as folder:
    home = Path(folder) / 'issuer'
    init(home)
    db = Store(home / 'licenses.sqlite3')
    config = dict(QROBOT_PILOT_PUBLIC_KEY=str(home / 'pilot.pub'),
                  QROBOT_PILOT_CLIENT=str(Path(folder) / 'client'))
    with patch.dict(os.environ, config):
        client = configured()
        renewal = '--renew' in sys.argv
        if renewal:
            with patch('time.time', return_value=time.time() - 370 * 86400):
                prior, _ = db.issue()
                client.activate(register(home, prior, client.registration_id()))
        app = start_app(P4vaspApp(), legacy_panels=False)
        w = app.window
        assert w.community
        if not renewal:
            w.select_section('model')
        pump(.5)
        dialog = w.upgrade_dialog
        assert dialog.key.get_sensitive()
        assert dialog.registration.get_text() == client.registration_id()
        if len(sys.argv) > 1 and not sys.argv[1].startswith('--'):
            Path(sys.argv[1]).mkdir(parents=True, exist_ok=True)
            filename = 'pilot-renew.png' if renewal else 'pilot-entry.png'
            screenshot(w, Path(sys.argv[1]) / filename)
        number, end = db.issue()
        dialog.key.set_text(register(home, number, dialog.registration.get_text()))
        assert dialog.get_response_enabled('activate')
        dialog.emit('response', 'activate')
        dialog.close()
        pump(.6)
        assert not w.community and w.grant['license'] == number
        assert not dialog.key.get_text() and all(not lock.get_visible() for lock in w.locks)
        if not renewal:
            assert w.panel.get_visible_child_name() == 'model'
        for section in ('model', 'input', 'run', 'analysis', 'ai'):
            assert w.panel.get_child_by_name(section) is not None
        assert not P4vaspApp().community
        settings = w.show_settings()
        pump(.5)
        assert datetime.fromtimestamp(end, timezone.utc).strftime('%Y-%m-%d') in settings.general.license_row.get_subtitle()
        settings.general.renew.emit('clicked')
        pump(.9)
        assert w.upgrade_dialog.get_mapped()
        assert w.upgrade_dialog.registration.get_text() == client.registration_id()
        w.upgrade_dialog.close()
        pump(.4)
        app.close_all()
        pump(.3)
print('License pilot: OK')
