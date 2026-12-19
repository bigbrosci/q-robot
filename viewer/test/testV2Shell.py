"""V2 (GTK4): the main window opens with the header bar and main menu, shortcuts
are set, Ctrl+Q quits, and `p4v.py --check` (and the older `p4v.py --v2 --check`) start the V2 window.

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

app = start_app(P4vaspApp())

# Cyclic garbage collection runs on the GTK thread only (a worker thread freeing
# GTK objects crashed V2): automatic collection is off, the main loop collects.
import gc  # noqa: E402
import threading  # noqa: E402
assert not gc.isenabled()


class Cycle:
    pass


def garbage(count=5000):
    for _ in range(count):
        a, b = Cycle(), Cycle()
        a.other, b.other = b, a


collected = []
gc.callbacks.append(lambda phase, info: phase == 'stop' and collected.append(threading.current_thread()))
worker = threading.Thread(target=garbage)
worker.start(); worker.join()
assert not collected, 'the collector ran in a worker thread'
garbage(); pump(1.2)
assert collected and all(t is threading.main_thread() for t in collected), collected
gc.callbacks.pop()
window = app.window
assert isinstance(window, Adw.ApplicationWindow) and window.get_mapped()
assert window.get_title() == TITLE == 'Q-Robot'
assert app.get_application_id() == 'io.github.bigbrosci.QRobot'
from p4vasp.gtk4.community import about_dialog, HINT
assert 'qr POSCAR' in HINT
dialog = about_dialog()
assert dialog.get_application_name() == TITLE
assert dialog.get_application_icon() == app.get_application_id()
assert Gtk.IconTheme.get_for_display(window.get_display()).has_icon(app.get_application_id())
assert Gtk.Window.get_default_icon_name() == app.get_application_id()
assert window.welcome.logo_box and window.welcome.get_mapped()
assert dialog.get_website() == 'https://github.com/bigbrosci/q-robot'
assert dialog.get_issue_url() == dialog.get_website() + '/issues'
assert isinstance(window.header, Adw.HeaderBar)
model = window.menu_button.get_menu_model()
labels = [model.get_item_link(i, 'section').get_item_attribute_value(j, 'label').unpack()
          for i in range(model.get_n_items())
          for j in range(model.get_item_link(i, 'section').get_n_items())]
assert labels == ['打开文件…', '另存为 POSCAR…', '重新读取', '导出图片…', '复制给 AI 的结构摘要…', '关闭标签', '设置…', '帮助与快捷键', '资源（数据库、工具、链接）', '帮助与社区', '使用教程', 'Q-Robot 更新', '关于 Q-Robot', '退出'], labels
assert app.get_accels_for_action('app.quit') == ['<Control>q']
assert app.get_accels_for_action('win.close-tab') == ['<Control>w']
assert app.get_accels_for_action('win.open') == ['<Control>o']
assert app.get_accels_for_action('win.search') == ['<Control>k']

if len(sys.argv) > 1:
    pump(.5)
    screenshot(window, sys.argv[1])

window.select_section('run'); pump(.4)
assert window.run_panel.get_mapped() and not window.run_panel.vasp.start.get_sensitive()
app.activate_action('quit', None); pump()
assert app.get_windows() == [] and app.window is None

# Entry point: p4v.py starts V2; `--v2` is still accepted.
env = dict(os.environ, PYTHONPATH=str(ROOT/'lib'))
for args in (['--check'], ['--v2', '--check']):
    run = subprocess.run([sys.executable, str(ROOT/'p4v.py')]+args, env=env,
                         capture_output=True, text=True, timeout=60)
    assert run.returncode == 0, (args, run.returncode, run.stdout, run.stderr[-2000:])
    assert 'Q-Robot check: GTK 4.' in run.stdout and run.stdout.rstrip().endswith(': OK'), (args, run.stdout)
# The installers' startup check (install/finish-install.sh): the window shows for about 2 s, then quits.
run = subprocess.run([sys.executable, str(ROOT/'p4v.py')], env=dict(env, P4VASP_INSTALL_PREVIEW='1'),
                     capture_output=True, text=True, timeout=60)
assert run.returncode == 0 and run.stdout.rstrip().endswith(': OK'), (run.returncode, run.stdout, run.stderr[-2000:])
print('V2 shell: OK', flush=True)
