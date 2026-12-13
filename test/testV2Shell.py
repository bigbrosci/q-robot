"""V2 (GTK4) phase 0: the empty main window opens, has the header bar and main
menu, Ctrl+Q quits, and `p4v.py --v2 --check` starts without loading GTK3.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot path.
"""
import os
import subprocess
import sys

from gtk4_harness import ROOT, gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 shell')
from p4vasp.gtk4 import Adw, Gtk  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp, TITLE  # noqa: E402

assert gtk4.version_problem() == '', gtk4.version_problem()
assert 'p4vasp.gtk3' not in sys.modules and 'p4vasp.applet' not in sys.modules

app = start_app(P4vaspApp())
window = app.window
assert isinstance(window, Adw.ApplicationWindow) and window.get_mapped()
assert window.get_title() == TITLE
assert isinstance(window.header, Adw.HeaderBar)
assert window.header.get_title_widget().get_title() == TITLE
labels = [window.menu_button.get_menu_model().get_item_attribute_value(i, 'label').unpack()
          for i in range(window.menu_button.get_menu_model().get_n_items())]
assert labels == ['关闭窗口', '退出'], labels
assert window.status.get_title() == '欢迎使用 p4vasp 2'
assert app.get_accels_for_action('app.quit') == ['<Control>q']
assert app.get_accels_for_action('window.close') == ['<Control>w']

if len(sys.argv) > 1:
    pump(.5)
    screenshot(window, sys.argv[1])

app.activate_action('quit', None); pump()
assert app.get_windows() == [] and app.window is None

# Entry point: dispatched before p4v.py imports any GTK3 module.
env = dict(os.environ, PYTHONPATH=str(ROOT/'lib'))
run = subprocess.run([sys.executable, str(ROOT/'p4v.py'), '--v2', '--check'], env=env,
                     capture_output=True, text=True, timeout=60)
assert run.returncode == 0, (run.returncode, run.stdout, run.stderr[-2000:])
assert 'p4vasp V2 check: GTK 4.' in run.stdout and run.stdout.rstrip().endswith(': OK'), run.stdout
print('V2 shell: OK', flush=True)
