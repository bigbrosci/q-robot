"""Global p4vasp settings (personal overrides in ~/.p4vasp/resources/general.json)."""
import json

DEFAULT_SPHERE_SIZE = 2.
DEFAULT_CELL_LINE_WIDTH = 2.   # px; 1.2 before 1.14.0, too faint once cells are repeated
CELL_LINE_WIDTH_RANGE = (.5, 6.)
APPEARANCES = ('light', 'dark', 'system')
DEFAULT_APPEARANCE = 'light'
ACCENTS = ('blue', 'pink', 'purple', 'green', 'orange', 'teal')
DEFAULT_ACCENT = 'blue'
ICON_STYLES = ('modern', 'classic')   # current vector icons, or the original p4vasp pictures
DEFAULT_ICON_STYLE = 'modern'
_cache = None


def load(store=None, *, refresh=False):
    """Effective settings; falls back to built-in defaults if the file is unreadable."""
    global _cache
    if _cache is not None and store is None and not refresh:
        return dict(_cache)
    try:
        from p4vasp.resource_data import ResourceStore
        data = json.loads((store or ResourceStore()).read('general')[0])
    except Exception:
        data = dict(version=1, sphere_size=DEFAULT_SPHERE_SIZE)
    if store is None: _cache = dict(data)
    return data


def sphere_size():
    """Default Sphere multiplier for structure views (radius factor = 0.5 × size)."""
    return float(load().get('sphere_size', DEFAULT_SPHERE_SIZE))


def cell_line_width(data=None):
    """Settings › General › Cell line width in pixels (structure views)."""
    value = (load() if data is None else data).get('cell_line_width', DEFAULT_CELL_LINE_WIDTH)
    low, high = CELL_LINE_WIDTH_RANGE
    try:
        value = float(value)
    except (TypeError, ValueError):
        return DEFAULT_CELL_LINE_WIDTH
    return min(high, max(low, value))


def appearance():
    """Settings › General › Appearance: 'light', 'dark' or 'system'."""
    value = load().get('appearance', DEFAULT_APPEARANCE)
    return value if value in APPEARANCES else DEFAULT_APPEARANCE


def accent():
    """Settings › General › Appearance › Accent color (one of ACCENTS)."""
    value = load().get('accent', DEFAULT_ACCENT)
    return value if value in ACCENTS else DEFAULT_ACCENT


def icon_style():
    """Settings › General › Appearance › Icons: 'modern' (vector, app tiles) or 'classic' (original p4vasp)."""
    value = load().get('icon_style', DEFAULT_ICON_STYLE)
    return value if value in ICON_STYLES else DEFAULT_ICON_STYLE


def dark_mode_active():
    """True when p4vasp draws in dark mode (Appearance dark, or system and the platform is dark)."""
    value = appearance()
    if value == 'system':
        import sys
        if 'p4vasp.gtk4' in sys.modules:  # only ask GTK when the interface is running
            from p4vasp.gtk4 import Adw
            return Adw.StyleManager.get_default().get_dark()
        return False
    return value == 'dark'


def save(store, values):
    """Merge values into the general settings, validate, save; returns the backup path."""
    global _cache
    text, original = store.read('general')
    data = json.loads(text)
    data.update(values)
    result = store.save('general', json.dumps(data, ensure_ascii=False, indent=2)+'\n', original)
    _cache = None
    return result[1]
