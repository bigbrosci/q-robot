"""Run the actual activation dialog with a temporary loopback issuer."""
from pathlib import Path
import sys
import os
import tempfile
import threading
from unittest.mock import patch

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('License pilot')
from licensing.__main__ import init, server
from p4vasp.gtk4.app import P4vaspApp
from p4vasp.pilot import configured


def wait_for_request(window):
    for _ in range(60):
        pump(.1)
        if not getattr(window, 'license_busy', False):
            return
    raise AssertionError('Activation timed out')


with tempfile.TemporaryDirectory() as folder:
    home = Path(folder) / 'issuer'
    init(home)
    with server(home, 0) as service:
        config = dict(QROBOT_PILOT_PUBLIC_KEY=str(home / 'pilot.pub'),
                      QROBOT_PILOT_CLIENT=str(Path(folder) / 'client'),
                      QROBOT_PILOT_PORT=str(service.server_port))
        thread = threading.Thread(target=service.serve_forever, daemon=True)
        thread.start()
        try:
            number, key = service.store.issue()
            with patch.dict(os.environ, config):
                app = start_app(P4vaspApp(), legacy_panels=False)
                w = app.window
                assert w.community
                w.select_section('model')
                pump(.5)
                dialog = w.upgrade_dialog
                assert dialog.key.get_sensitive()
                if len(sys.argv) > 1:
                    Path(sys.argv[1]).mkdir(parents=True, exist_ok=True)
                    screenshot(w, Path(sys.argv[1]) / 'pilot-entry.png')
                dialog.key.set_text(key)
                assert dialog.get_response_enabled('activate')
                dialog.emit('response', 'activate')
                dialog.close()
                wait_for_request(w)
                pump(.6)
                assert not w.community and w.grant['license'] == number
                assert not dialog.key.get_text() and all(not lock.get_visible() for lock in w.locks)
                assert w.panel.get_visible_child_name() == 'model'
                for section in ('model', 'input', 'run', 'analysis', 'ai'):
                    assert w.panel.get_child_by_name(section) is not None
                assert not P4vaspApp().community
                settings = w.show_settings()
                pump(.5)
                assert settings.general.release.get_mapped()
                settings.general.release.emit('clicked')
                wait_for_request(w)
                assert service.store.records() == [(number, 0, 0)]
                assert P4vaspApp().community
                configured().request('activate', key)
                app.close_all()
                pump(.3)
        finally:
            service.shutdown()
            thread.join()
    with patch.dict(os.environ, config):
        app = P4vaspApp()
        assert app.community and app.license_error == 'offline'
print('License pilot: OK')
