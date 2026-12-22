"""Activation, offline restart and renewal with a disposable annual issuer."""
from datetime import datetime, timezone
from pathlib import Path
import sys
import os
import tempfile
import time
from unittest.mock import Mock, patch

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('License pilot')
from licensing.__main__ import init, register
from licensing.store import Store
from p4vasp.gtk4.app import P4vaspApp
from p4vasp.pilot import configured


def assert_sidebar(window, expected):
    assert list(window.section_rows) == expected
    assert [window.sections.get_row_at_index(i).section for i in range(len(expected))] == expected
    assert window.sections.get_row_at_index(len(expected)) is None
    assert window.sections.get_selected_row().section == window.active_section
    assert bool(window.search.search('activate license')) == ('activate' in expected)
    assert len(window.locks) == (5 if 'activate' in expected else 0)


locked = ['model', 'input', 'run', 'analysis', 'ai']
before = ['welcome', 'struct', 'scripts', 'shortcuts', 'resources', 'support', 'activate'] + locked
after = ['welcome', 'struct'] + locked + ['scripts', 'shortcuts', 'resources', 'support']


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
        assert_sidebar(w, before)
        if '--sidebar' in sys.argv:
            from p4vasp.gtk4 import documents
            path = Path(folder) / 'POSCAR'
            path.write_text('Cu\n1\n3 0 0\n0 3 0\n0 0 3\nCu\n1\nDirect\n0 0 0\n')
            documents.recent_file = lambda: path.parent / 'recent.json'
            w.open_paths([str(path)])
            for _ in range(100):
                pump(.1)
                if w.current_view() is not None and not w.loading:
                    break
            model = w.current_view()
            assert model is not None
            w.search.search('activate license')[0].run()
            pump(.5)
            page = w.activation
            assert page.get_mapped() and not page.submit.get_sensitive()
            assert page.registration.get_text() == client.registration_id()
            if not sys.argv[1].startswith('--'):
                Path(sys.argv[1]).mkdir(parents=True, exist_ok=True)
                screenshot(w, Path(sys.argv[1]) / 'v2-activate.png')
            page.code.set_text('invalid')
            page.submit.emit('clicked')
            pump(.2)
            assert w.community and page.error.get_mapped() and not page.code.get_text()
            assert_sidebar(w, before)
            number, end = db.issue()
            assert page.paste.get_mapped() and page.copy_id.get_mapped()
            # Keep these checks isolated from the user's real clipboard.
            clipboard = Mock()
            clipboard.read_text_async.side_effect = lambda _, callback: callback(clipboard, None)
            with patch.object(page.copy_id, 'get_clipboard', return_value=clipboard):
                page.copy_id.emit('clicked')
                clipboard.set.assert_called_once_with(client.registration_id())
            code = register(home, number, page.registration.get_text())
            with patch.object(page.paste, 'get_clipboard', return_value=clipboard):
                clipboard.read_text_finish.return_value = ' '
                page.paste.emit('clicked')
                assert page.error.get_visible() and not page.submit.get_sensitive()
                clipboard.read_text_finish.return_value = '  ' + code + '\n'
                page.paste.emit('clicked')
            assert page.code.get_text() == code and page.submit.get_sensitive()
            assert w.community and not page.error.get_visible()
            page.submit.emit('clicked')
            pump(.5)
            assert not w.community and w.grant['license'] == number
            assert_sidebar(w, after)
            assert w.active_section == 'struct' and w.current_view() is model
            assert not page.get_mapped() and not page.code.get_text()
            if not sys.argv[1].startswith('--'):
                screenshot(w, Path(sys.argv[1]) / 'v2-activated.png')
            w.activate_action('win.close-tab', None)
            pump(.3)
            app.close_all()
            pump(.3)
            restarted = start_app(P4vaspApp(), legacy_panels=False)
            assert not restarted.community
            assert_sidebar(restarted.window, after)
            restarted.close_all()
            pump(.3)
            print('Activation page: OK')
            raise SystemExit(0)
        number, end = db.issue()
        code = register(home, number, client.registration_id())
        if renewal:
            pump(.5)
            dialog = w.upgrade_dialog
            assert dialog.key.get_sensitive()
            assert dialog.registration.get_text() == client.registration_id()
            dialog.key.set_text(code)
            assert dialog.get_response_enabled('activate')
            dialog.emit('response', 'activate')
            dialog.close()
            assert not dialog.key.get_text()
        else:
            w.select_section('model')
            pump(.4)
            model_panel = w.model_panel
            assert not model_panel.is_sensitive()
            w.preview_activate.emit('clicked')
            pump(.4)
            assert w.activation.get_mapped()
            w.activation.code.set_text(code)
            w.activation.submit.emit('clicked')
        pump(.6)
        assert not w.community and w.grant['license'] == number
        assert not w.preview_bar.get_visible() and w.paned.is_sensitive()
        assert_sidebar(w, after)
        if not renewal:
            assert w.panel.get_visible_child_name() == 'model'
            assert w.model_panel is model_panel and model_panel.is_sensitive()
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
