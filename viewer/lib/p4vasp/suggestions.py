"""Functions developed from users' suggestions: the ⓘ marks (user request 2026-12-15).

The suggestions live in data/acknowledgments.json; a row's "features" names the
functions it led to.  Each interface puts a small ⓘ next to such a function and
shows tooltip(feature) when the mouse rests on it.  Settings › General ›
Suggestion marks turns the marks off (general.json "suggestion_marks").
GTK-free: shared by 1.x (GTK3) and V2 (GTK4).
"""
import json
from pathlib import Path

import p4vasp

MARK = 'ⓘ'
# Feature id -> where the mark sits (for maintainers; the interfaces use the ids).
FEATURES = {
    'update_check': 'the update window (About › Check for updates…)',
    'windows_package': 'About p4vasp: the Windows package line',
    'dos_plot': 'the DOS + bands card on the Analysis page',
    'english_quotes': 'the daily quote on the startup screen',
    'classic_icons': 'Settings › General › Icons',
    'language': 'Settings › General › Language',
    'windows_chinese': 'the AI assistant question box (Windows Chinese input and font, 1.16.6 and 1.16.8)',
}
_rows = None


def rows(refresh=False):
    """All acknowledgment rows (donations and suggestions)."""
    global _rows
    if _rows is None or refresh:
        try:
            path = Path(p4vasp.p4vasp_home)/'data/acknowledgments.json'
            _rows = json.loads(path.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            _rows = []
    return _rows


def for_feature(feature):
    """The suggestions that led to this function, oldest first."""
    found = [row for row in rows() if feature in row.get('features', ()) and row.get('suggestion')]
    return sorted(found, key=lambda row: row.get('date', ''))


def enabled():
    """Settings › General › Suggestion marks (default on)."""
    try:
        from p4vasp import general_settings
        return bool(general_settings.load().get('suggestion_marks', True))
    except Exception:
        return True


def tooltip(feature, tr=lambda text: text):
    """Text for the ⓘ of this function, or '' when there is no suggestion for it."""
    lines = []
    for row in for_feature(feature):
        if row.get('date'):
            lines.append(tr('Developed from the suggestion of %s (%s): %s') % (row['who'], row['date'], row['suggestion']))
        else:
            lines.append(tr('Developed from the suggestion of %s: %s') % (row['who'], row['suggestion']))
    return '\n'.join(lines)


def marked(feature):
    """True when the ⓘ of this function should be shown."""
    return enabled() and bool(for_feature(feature))
