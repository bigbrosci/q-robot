"""V2 ⓘ marks on functions developed from users' suggestions (user request 2026-12-15):
the startup-screen quote, the update window, the DOS and Bands analysis row, and the
Settings › General › Suggestion marks switch.  Same data as 1.x (p4vasp.suggestions).

Under Broadway or Xvfb only (see gtk4_harness.py); HOME is a temporary folder.
"""
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace

os.environ.setdefault('XDG_RUNTIME_DIR', os.environ.get('XDG_CACHE_HOME') or str(Path.home()/'.cache'))
HOME = Path(tempfile.mkdtemp(prefix='p4v-v2-marks-home-')).resolve()
os.environ['HOME'] = str(HOME)
os.environ['P4VASP_NO_UPDATE_CHECK'] = '1'

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app  # noqa: E402

gtk4 = gtk4_or_skip('V2 suggestion marks')
Gtk = gtk4.Gtk
from p4vasp import general_settings, suggestions  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

documents.recent_file = lambda: HOME/'v2_recent.json'
SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None


def marks(widget):
    found, child = [], widget.get_first_child()
    if isinstance(widget, Gtk.Label) and (widget.get_name() or '').startswith('suggestion-'):
        found.append(widget)
    while child is not None:
        found += marks(child)
        child = child.get_next_sibling()
    return found


assert suggestions.marked('english_quotes') and suggestions.marked('dos_plot')
app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1200, 800)
pump(.8)

# Startup screen: a ⓘ after the quote source, its tooltip names wikidog.
welcome = window.welcome
welcome.queue_draw(); pump(.5)
assert welcome.welcome_mark_box, 'no ⓘ drawn after the quote'
x, y, w, h = welcome.welcome_mark_box
assert 0 < x < welcome.get_width() and 0 < y < welcome.get_height()
assert 'wikidog' in welcome.mark_tooltip(x+w/2, y+h/2)
assert welcome.mark_tooltip(2, 2) is None
if SHOTS:
    SHOTS.mkdir(parents=True, exist_ok=True); screenshot(window, SHOTS/'v2-marks-welcome.png')

# Analysis list: only DOS and Bands has a ⓘ.
panel = window.analysis_panel
marked = [key for key, row in panel.rows.items() if marks(row)]
assert marked == ['dos'], marked
assert '岁月静好' in marks(panel.rows['dos'])[0].get_tooltip_text()

# Update window: ⓘ after the heading.
from p4vasp.gtk4.update_ui import UpdateDialog  # noqa: E402
dialog = UpdateDialog(SimpleNamespace(check=lambda **k: None))
found = marks(dialog.heading.get_parent())
assert [m.get_name() for m in found] == ['suggestion-update_check'] and '龙龙龙' in found[0].get_tooltip_text(), found

# AI assistant: ⓘ after the question box (Windows Chinese input, 万里云-激发态, 2026-12-16).
mark = window.ai_panel.suggestion_mark
assert mark is not None and mark.get_parent() is window.ai_panel.entry.get_parent(), mark
assert mark.get_prev_sibling() is window.ai_panel.entry and '万里云-激发态' in mark.get_tooltip_text()

# Settings › General › Suggestion marks: on by default; off removes the marks.
window.activate_action('win.settings', None); pump(.5)
general = window.settings_dialog.general
assert general.marks_row.get_active()
assert general.language_mark is not None and '岁月静好' in general.language_mark.get_tooltip_text()
general.marks_row.set_active(False); pump(.3)
assert general_settings.load(refresh=True)['suggestion_marks'] is False and not suggestions.enabled()
welcome.queue_draw(); pump(.5)
assert welcome.welcome_mark_box is None
off = UpdateDialog(SimpleNamespace(check=lambda **k: None))
assert not marks(off.heading.get_parent())
general.marks_row.set_active(True); pump(.3)
assert suggestions.enabled()
window.settings_dialog.close(); pump(.2)
app.activate_action('quit', None); pump()
print('V2 suggestion marks: OK')
