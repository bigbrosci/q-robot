"""Community contacts and QR images, without GTK (shared by 1.x GTK3 and V2 GTK4).

Moved out of gtk3/community.py on 2026-12-13; the user's original images in
figures/ are never rewritten.
"""
import ctypes
import ctypes.util
import sys
from pathlib import Path

import gi
gi.require_version('GdkPixbuf', '2.0')
from gi.repository import GdkPixbuf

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


CONTACTS = (
    ('QQ群', 'p4vasp · 群号 1131610080', 'QQ.jpg', (215, 850, 855, 855)),
    ('QQ群 V', '大师兄科研群-V · 群号 1012023869', 'QQgroup_V.jpg', (200, 740, 885, 885)),
    ('QQ群 VI', '大师兄科研群-VI · 群号 1140206432', 'QQgroup_VI.jpg', (125, 565, 605, 605)),
    ('QQ群 I', '大师兄科研群-I · 群号 217821116', 'QQgroup_I.jpg', (215, 850, 855, 855)),
    ('微信', 'BigBroSci · 扫码添加微信', 'WeChat.jpg', (120, 360, 870, 870)),
    ('微信公众号', '扫码关注公众号', 'public-account.jpg', None),
)


# Group numbers for the 复制群号 buttons, by image file.
QQ_NUMBERS = {'QQ.jpg': '1131610080', 'QQgroup_V.jpg': '1012023869', 'QQgroup_VI.jpg': '1140206432',
              'QQgroup_I.jpg': '217821116'}


def qr_image(original, crop):
    return original.new_subpixbuf(*crop) if crop else original


# Menu bar shortcuts right of About (user request 2026-12-12): one click
# opens the QR code(s).  label -> CONTACTS titles; QQ群 shows the QQ groups, newest
# 大师兄科研群 (VI, 2026-12-13) before V.
MENU_SHORTCUTS = (('公众号', ('微信公众号',)), ('QQ群', ('QQ群', 'QQ群 VI', 'QQ群 V', 'QQ群 I')), ('微信群', ('微信',)))


# Startup screen, under the daily quote (user request 2026-12-13): CONTACTS title -> caption.
WELCOME_CONTACTS = (('QQ群', 'QQ群\n1131610080'), ('微信公众号', '公众号'),
                    ('QQ群 VI', '大师兄科研群\n1140206432'))


def welcome_qr_codes():
    """Cropped QR pixbufs for the startup screen; an unreadable image is left out."""
    load_chinese_font()
    codes = []
    for title, caption in WELCOME_CONTACTS:
        for name, detail, filename, crop in CONTACTS:
            if name != title: continue
            try:
                original = GdkPixbuf.Pixbuf.new_from_file(str(Path(p4vasp.p4vasp_home)/'figures'/filename))
            except Exception:
                continue
            codes.append({'title': title, 'label': caption, 'pixbuf': qr_image(original, crop)})
    return codes


# 使用教程 right of 微信群 (user request 2026-12-12): the author's website with
# p4vasp tutorials.  .com and .cn mirror each other; .cn for users in China.
TUTORIAL_LABEL = '使用教程'
WEBSITES = (
    ('https://www.bigbrosci.com', 'www.bigbrosci.com'),
    ('https://www.bigbrosci.cn', 'www.bigbrosci.cn（国内访问）'),
)
