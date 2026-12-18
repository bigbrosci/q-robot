"""Q-Robot update guidance opens locally and links to the parent project."""
from gtk4_harness import gtk4_or_skip, pump, start_app

gtk4_or_skip('Q-Robot updates')
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

app = start_app(P4vaspApp())
window = app.window
window.activate_action('win.check-updates', None); pump(.4)
dialog = window.update_dialog
assert dialog.get_mapped() and dialog.get_title() == 'Q-Robot 更新'
assert dialog.heading.get_uri() == 'https://github.com/bigbrosci/q-robot/commits/main/'
assert dialog.install.get_uri() == 'https://github.com/bigbrosci/q-robot/blob/main/install/INSTALL.md'
assert window.show_updates() is dialog
dialog.close(); pump(.4)
assert window.update_dialog is None
app.activate_action('quit', None); pump()
print('Q-Robot updates: OK')
