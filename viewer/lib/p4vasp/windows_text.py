"""Chinese text on Windows (user report 2026-12-16: Chinese looked like a mismatched fallback font,
and Chinese could not be typed into the AI assistant).  GTK-free, shared by 1.x and V2.

- GTK has the Windows IME built in, but picks it by default only when Windows runs in a
  Chinese/Japanese/Korean locale; on an English Windows with a Chinese input method it falls back
  to its simple input method, which cannot take IME text.  ensure_ime() asks for the IME.
- The interface font (e.g. "Segoe UI 9") has no Chinese glyphs and the fallback Windows picks
  can look mismatched; cjk_families() appends Microsoft YaHei UI (in every Windows 10/11) and the
  bundled Noto Sans SC to the family list so Chinese uses a matching sans-serif font.
"""
import os
import sys

# Segoe UI Symbol last: neither Segoe UI nor YaHei has ⓘ (U+24D8, suggestion marks) or some other
# symbols; with the list above Windows drew them as a box with the code (user report 2026-12-16).
SYMBOL_FAMILIES = ('Segoe UI Symbol', 'Segoe UI Emoji')
CJK_FAMILIES = ('Microsoft YaHei UI', 'Microsoft YaHei', 'Noto Sans SC') + SYMBOL_FAMILIES


def ensure_ime(environ=None, platform=None):
    """On Windows, default GTK_IM_MODULE to the built-in IME; a value the user set wins."""
    environ = os.environ if environ is None else environ
    if (platform or sys.platform) == 'win32' and not environ.get('GTK_IM_MODULE'):
        environ['GTK_IM_MODULE'] = 'ime'
        return True
    return False


def cjk_families(family):
    """'Segoe UI' -> 'Segoe UI, Microsoft YaHei UI, Microsoft YaHei, Noto Sans SC' (no duplicates)."""
    names = [name.strip() for name in (family or '').split(',') if name.strip()] or ['Segoe UI']
    lower = {name.lower() for name in names}
    return ', '.join(names + [name for name in CJK_FAMILIES if name.lower() not in lower])


def ui_family(base='Sans', platform=None):
    """Family list for text drawn with an explicit family (startup screen, labels in the structure
    view): on Windows the Chinese fonts follow, so Chinese does not fall back to mixed fonts."""
    return cjk_families(base) if (platform or sys.platform) == 'win32' else base


def monospace_css(platform=None):
    """GTK CSS for monospace text views (INCAR preview, summaries) on Windows, or None elsewhere:
    Consolas for Latin text, then the same Chinese fonts."""
    if (platform or sys.platform) != 'win32':
        return None
    families = ', '.join('"%s"' % name for name in ('Consolas',)+CJK_FAMILIES)
    return '.monospace, textview.monospace { font-family: %s, monospace; }' % families


def apply_cjk_font(settings, pango, platform=None):
    """Append the Chinese fonts to GtkSettings:gtk-font-name on Windows.  Returns the new name or None."""
    if (platform or sys.platform) != 'win32' or settings is None:
        return None
    description = pango.FontDescription.from_string(settings.get_property('gtk-font-name') or 'Segoe UI 9')
    family = cjk_families(description.get_family())
    if family.split(', ') == [name.strip() for name in (description.get_family() or '').split(',')]:
        return None   # already there (Pango writes the list without spaces)
    description.set_family(family)
    name = description.to_string()
    settings.set_property('gtk-font-name', name)
    return name
