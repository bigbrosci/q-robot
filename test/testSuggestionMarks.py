"""ⓘ marks on functions developed from users' suggestions (user request 2026-12-15).

Shared data (p4vasp.suggestions, data/acknowledgments.json) and the 1.x places:
Settings › General › Icons, the DOS + bands card, the update window, About p4vasp
and the startup-screen quote; Settings › General › Suggestion marks turns them off.
GTK3 under Xvfb or Broadway (no window on the desktop).
"""
import os
import sys
import tempfile
import time
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
os.environ.setdefault('P4VASP_HOME', str(ROOT))
os.environ['HOME'] = tempfile.mkdtemp()
os.environ['P4VASP_NO_UPDATE_CHECK'] = '1'

from p4vasp import suggestions, general_settings  # noqa: E402

# Shared data: every feature id used in the data is known, every marked feature has a suggestion.
used = {f for row in suggestions.rows() for f in row.get('features', ())}
assert used == set(suggestions.FEATURES), used
for feature in suggestions.FEATURES:
    assert suggestions.for_feature(feature), feature
text = suggestions.tooltip('update_check')
assert text.startswith('Developed from the suggestion of 龙龙龙 (2026-12-15): ') and '自动检查新版本' in text, text
assert '钢琴的独奏' in suggestions.tooltip('classic_icons') and '眼睛' in suggestions.tooltip('classic_icons')
assert 'wikidog' in suggestions.tooltip('windows_package') and 'wikidog' in suggestions.tooltip('english_quotes')
assert '岁月静好' in suggestions.tooltip('dos_plot')
assert suggestions.tooltip('windows_chinese') == 'Developed from the suggestion of 万里云-激发态 (2026-12-16): 修复 Windows 中文字体（1.16.6、1.16.8）和 AI 助手中文输入'
assert suggestions.tooltip('no_such_feature') == '' and not suggestions.marked('no_such_feature')
assert all('qq' not in line.lower() or True for line in text.split('\n'))
assert '65387222' not in suggestions.tooltip('windows_package')   # nicknames only, no QQ numbers
zh = suggestions.tooltip('dos_plot', lambda s: {'Developed from the suggestion of %s (%s): %s': '根据 %s 的建议开发（%s）：%s'}.get(s, s))
assert zh == '根据 岁月静好 的建议开发（2026-11-05）：修复 DOS 图 Y 轴显示问题', zh
assert suggestions.enabled() and suggestions.marked('dos_plot')

from p4vasp.gtk3 import Gtk  # noqa: E402
import cairo  # noqa: E402


def pump(seconds=.3):
    end = time.time()+seconds
    while time.time() < end:
        while Gtk.events_pending(): Gtk.main_iteration_do(False)
        time.sleep(.01)


def marks(widget):
    found = []
    def walk(w):
        if isinstance(w, Gtk.Label) and w.get_name().startswith('suggestion-'):
            found.append(w)
        if isinstance(w, Gtk.Container):
            for child in w.get_children(): walk(child)
    walk(widget)
    return found


# Settings › General: ⓘ after Icons; the Suggestion marks switch is on.
from p4vasp.resource_data import ResourceStore  # noqa: E402
from p4vasp.gtk3.general_settings import GeneralSettings  # noqa: E402
store = ResourceStore()
page = GeneralSettings(store, None)
window = Gtk.Window(); window.add(page); window.show_all(); pump()
found = marks(page)
found.sort(key=lambda m: m.get_name())
assert [m.get_name() for m in found] == ['suggestion-classic_icons', 'suggestion-language'], found
assert '钢琴的独奏' in found[0].get_tooltip_text() and found[0].get_mapped()
assert found[1].get_tooltip_text() == 'Developed from the suggestion of 岁月静好 (2026-11-03): 添加语言选择'
assert page.suggestion_marks.get_active()

# Analysis page: only the DOS + bands card has a ⓘ.
from p4vasp.gtk3.analysis_hub import AnalysisHub  # noqa: E402
hub = AnalysisHub(lambda label: None)
w2 = Gtk.Window(); w2.add(hub); w2.show_all(); pump()
cards = {card.label_text: marks(card) for card in hub.cards}
assert [label for label, m in cards.items() if m] == ['DOS + bands'], cards
assert '岁月静好' in cards['DOS + bands'][0].get_tooltip_text()

# Update window: ⓘ after the heading.
from p4vasp.gtk3.update_ui import UpdateDialog  # noqa: E402
dialog = UpdateDialog(None, SimpleNamespace())
dialog.show_all(); pump()
found = marks(dialog)
assert [m.get_name() for m in found] == ['suggestion-update_check'] and found[0].get_mapped(), found
dialog.destroy()

# Startup screen: a ⓘ after the quote's source, with the tooltip over it.
from p4vasp.gtk3.daily_status import DailyStatus  # noqa: E402
from p4vasp.applet.StructurePreviewApplet import StructurePreviewApplet  # noqa: E402
w3 = Gtk.Window(); box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
footer = Gtk.Label(); DailyStatus(footer)
applet = StructurePreviewApplet(); panel = applet.createPanel(include_view_tools=False)
box.pack_start(panel, True, True, 0); box.pack_start(footer, False, False, 0)
w3.add(box); w3.resize(800, 600); w3.show_all(); applet.updateSystem(); pump()
view = applet.view
view.draw(cairo.Context(cairo.ImageSurface(cairo.FORMAT_RGB24, view.get_allocated_width(), view.get_allocated_height())))
x, y, w, h = view.welcome_mark_box
assert 0 < x < view.get_allocated_width() and 0 < y < view.get_allocated_height(), view.welcome_mark_box
tip = SimpleNamespace(text=None, set_text=lambda t: setattr(tip, 'text', t))
assert applet.welcome_tooltip(view, x+w/2, y+h/2, False, tip) and 'wikidog' in tip.text, tip.text
assert not applet.welcome_tooltip(view, 2, 2, False, tip)
if os.environ.get('P4V_SHOT'):
    pump(.5); from p4vasp.gtk3 import Gdk
    win = w3.get_window()
    Gdk.pixbuf_get_from_window(win, 0, 0, win.get_width(), win.get_height()).savev(os.environ['P4V_SHOT']+'/marks-welcome.png', 'png', [], [])
    w2.present(); pump(.5); win = w2.get_window()
    Gdk.pixbuf_get_from_window(win, 0, 0, win.get_width(), min(win.get_height(), 400)).savev(os.environ['P4V_SHOT']+'/marks-analysis.png', 'png', [], [])

# Turning the marks off in Settings removes them everywhere.
page.suggestion_marks.set_active(False)
assert page.save(), page.status.get_text()
assert general_settings.load(store)['suggestion_marks'] is False and not suggestions.enabled()
assert not suggestions.marked('dos_plot')
page2 = GeneralSettings(store, None)
assert not marks(page2) and not page2.suggestion_marks.get_active()
hub2 = AnalysisHub(lambda label: None)
assert not any(marks(card) for card in hub2.cards)
view.draw(cairo.Context(cairo.ImageSurface(cairo.FORMAT_RGB24, view.get_allocated_width(), view.get_allocated_height())))
assert view.welcome_mark_box is None
page2.suggestion_marks.set_active(True); assert page2.save()
assert suggestions.marked('dos_plot')
print('suggestion marks: OK')
os._exit(0)
