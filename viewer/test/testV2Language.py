#!/usr/bin/env python3
"""V2 interface language: English source text and Arabic (right to left).

The other V2 tests run in Chinese (gtk4_harness default) and so check the
zh_CN catalog.  This one starts the window in English and walks every widget
(all sections, panels and their pages, also hidden ones): no visible text,
tooltip or placeholder may still be Chinese, apart from contributor names and submissions, community names
and the daily quote, which are not translated by design.  Run with the
argument ``ar`` it checks the Arabic window: right-to-left, labels translated.
"""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

LANGUAGE = sys.argv[1] if len(sys.argv) > 1 else 'en'
os.environ['P4VASP_LANGUAGE'] = LANGUAGE
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app  # noqa: E402

gtk4_or_skip('V2 language')
from p4vasp import i18n, suggestions  # noqa: E402
from p4vasp.gtk4 import Adw, Gtk  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

SHOTS = Path(os.environ['P4VASP_V2_SHOTS']) if os.environ.get('P4VASP_V2_SHOTS') else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-language-'))
(work/'POSCAR').write_text('CO on Cu\n1.0\n 5 0 0\n 0 5 0\n 0 0 12\n Cu C O\n 1 1 1\n'
                           'Direct\n 0 0 0\n 0 0 .15\n 0 0 .25\n')
CJK = re.compile(r'[぀-ヿ㐀-鿿！-｠]')
# Shown as written in every language: community and group names, the daily quote.
ALLOWED = ('QQ', '公众号', '微信', '大师兄', '每日', '简体中文', '繁體中文', '日本語')


def texts(widget):
    """(kind, text) for a widget and all its descendants, hidden ones included."""
    found = []
    for name, getter in (('label', 'get_label'), ('title', 'get_title'), ('subtitle', 'get_subtitle'),
                         ('tooltip', 'get_tooltip_text'), ('placeholder', 'get_placeholder_text')):
        method = getattr(widget, getter, None)
        if method is None:
            continue
        try:
            value = method()
        except TypeError:
            continue
        if isinstance(value, str) and value:
            if name == 'tooltip' and widget.has_css_class('suggestion-mark'):
                # The attribution template is translated. Names and quoted
                # suggestions come verbatim from the acknowledgments.
                feature = widget.get_name().removeprefix('suggestion-')
                assert value == suggestions.tooltip(feature, i18n.tr)
                for row in suggestions.for_feature(feature):
                    value = value.replace(row['who'], '').replace(row['suggestion'], '')
            found.append(('%s %s' % (type(widget).__name__, name), value))
    child = widget.get_first_child()
    while child is not None:
        found += texts(child)
        child = child.get_next_sibling()
    return found


def chinese(found):
    return sorted({(kind, text) for kind, text in found
                   if CJK.search(text) and not any(word in text for word in ALLOWED)})


app = start_app(P4vaspApp())
window = app.window
assert i18n.language() == LANGUAGE
window.open_file(str(work/'POSCAR'))
for _ in range(100):
    pump(.1)
    if window.loading == 0 and window.current_view() is not None:
        break
assert window.current_view() is not None
for section in ('welcome', 'struct', 'model', 'input', 'run', 'analysis', 'ai', 'shortcuts', 'resources', 'support'):
    window.select_section(section)
    pump(.2)
window.select_section('struct')
pump(.3)
found = texts(window)
assert len(found) > 300, len(found)

if LANGUAGE == 'en':
    left = chinese(found)
    assert not left, 'Chinese left in the English window:\n' + '\n'.join('  %s: %r' % item for item in left[:40])
    labels = {text for _, text in found}
    for english in ('Welcome', 'Structure', 'Modeling', 'Inputs Prep.', 'Run', 'Analysis', 'Shortcuts', 'Resources', 'Support'):
        assert english in labels, english
    assert Gtk.Widget.get_default_direction() != Gtk.TextDirection.RTL
    if SHOTS:
        screenshot(window, SHOTS/'v2_language_en.png')
    print('PASS English window: %d texts, none left in Chinese' % len(found), flush=True)
    # Arabic in its own process: language and text direction are set once per process.
    run = subprocess.run([sys.executable, __file__, 'ar'], capture_output=True, text=True, timeout=300,
                         env=dict(os.environ))
    assert run.returncode == 0 and 'PASS Arabic window' in run.stdout, (run.returncode, run.stdout[-1500:],
                                                                        run.stderr[-3000:])
    print(run.stdout.strip().splitlines()[-1], flush=True)
    print('V2 language: PASS', flush=True)
else:
    assert Gtk.Widget.get_default_direction() == Gtk.TextDirection.RTL
    labels = {text for _, text in found}
    for english in ('Welcome', 'Structure', 'Modeling', 'Inputs Prep.', 'Run', 'Analysis', 'Shortcuts', 'Resources', 'Support'):
        assert i18n.tr(english) != english and i18n.tr(english) in labels, english
    arabic = sum(1 for text in labels if re.search(r'[؀-ۿ]', text))
    assert arabic > 200, arabic
    left = chinese(found)
    assert not left, 'Chinese left in the Arabic window:\n' + '\n'.join('  %s: %r' % item for item in left[:40])
    if SHOTS:
        screenshot(window, SHOTS/'v2_language_ar.png')
    print('PASS Arabic window: right to left, %d texts in Arabic' % arabic, flush=True)
