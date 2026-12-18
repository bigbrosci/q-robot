"""Community contact details, font support and tutorial links."""
import ctypes
import ctypes.util
import sys
from pathlib import Path

import gi

import p4vasp

_font_loaded = False


def load_chinese_font():
    """Register the bundled OFL font for this process, without installing it."""
    global _font_loaded
    if _font_loaded:
        return
    if sys.platform == 'darwin':
        # Quartz uses PangoCoreTextFontMap, not PangoFcFontMap. Passing it to
        # pango_fc_* can crash the process; use macOS's system CJK fonts.
        _font_loaded = True
        return
    path = Path(p4vasp.p4vasp_home)/'data/fonts/NotoSansSC-Regular.otf'
    try:
        if not path.is_file():
            return
        if sys.platform == 'win32':
            loaded = ctypes.windll.gdi32.AddFontResourceExW(str(path), 0x10, None)
        else:
            library = ctypes.util.find_library('fontconfig')
            if not library:
                return
            fc = ctypes.CDLL(library)
            fc.FcConfigGetCurrent.restype = ctypes.c_void_p
            fc.FcConfigAppFontAddFile.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
            fc.FcConfigAppFontAddFile.restype = ctypes.c_int
            fc.FcConfigBuildFonts.argtypes = [ctypes.c_void_p]
            config = fc.FcConfigGetCurrent()
            loaded = fc.FcConfigAppFontAddFile(config, bytes(path))
            if loaded:
                fc.FcConfigBuildFonts(config)
        if loaded:
            import gi
            gi.require_version('PangoCairo', '1.0')
            from gi.repository import PangoCairo
            font_map = PangoCairo.FontMap.get_default()
            if sys.platform != 'win32':
                # Pango may own a separate FcConfig once GTK has rendered text.
                # Register against that config too, then invalidate its font cache.
                cairo = ctypes.CDLL(ctypes.util.find_library('pangocairo-1.0'))
                cairo.pango_cairo_font_map_get_default.restype = ctypes.c_void_p
                native_map = cairo.pango_cairo_font_map_get_default()
                pango_fc = ctypes.CDLL(ctypes.util.find_library('pangoft2-1.0'))
                pango_fc.pango_fc_font_map_get_config.argtypes = [ctypes.c_void_p]
                pango_fc.pango_fc_font_map_get_config.restype = ctypes.c_void_p
                pango_fc.pango_fc_font_map_config_changed.argtypes = [ctypes.c_void_p]
                pango_config = pango_fc.pango_fc_font_map_get_config(native_map)
                if pango_config and pango_config != config:
                    fc.FcConfigAppFontAddFile(pango_config, bytes(path))
                    fc.FcConfigBuildFonts(pango_config)
                pango_fc.pango_fc_font_map_config_changed(native_map)
            else:
                font_map.changed()
            _font_loaded = True
    except (OSError, AttributeError):
        pass  # Existing system font fallback remains available.


# Display name, contact details and optional group number to copy.
CONTACTS = (
    ('QQ群', 'p4vasp', '1131610080'),
    ('QQ群 VI', '大师兄科研群-VI', '1140206432'),
    ('QQ群 I', '大师兄科研群-I', '217821116'),
    ('微信', 'BigBroSci', None),
    ('微信公众号', '大师兄科研网', None),
)


# 使用教程 right of 微信群 (user request 2026-12-12): the author's website with
# p4vasp tutorials.  .com and .cn mirror each other; .cn for users in China.
TUTORIAL_LABEL = '使用教程'
WEBSITES = (
    ('https://www.bigbrosci.com', 'www.bigbrosci.com'),
    ('https://www.bigbrosci.cn', 'www.bigbrosci.cn（国内访问）'),
)
