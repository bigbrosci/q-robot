"""Interface language for the 1.x GTK3 and the V2 GTK4 interfaces: English (built in) and ten translations.

Settings › General › Language stores a code from LANGUAGES in the general settings
(~/.p4vasp/resources/general.json); the environment variable P4VASP_LANGUAGE
overrides it (tests, one-off runs). The choice applies at the next start.

Translations are data/i18n/<code>.json: {"strings": {English: shown text}};
zh_CN.json holds every key, zh_TW.json is made from it with OpenCC (s2twp) and
the others are written per entry; a missing entry stays English. The
English text in the code and Glade files stays the source; install_gtk3()
translates text when GTK widgets receive it (labels, buttons, menu items,
window titles, tooltips, combo entries, dialog buttons), so English needs no
change anywhere. A string with %s / %d / %g / %.3f ... placeholders, or one
ending in ': ' (a prefix joined to a value), also matches the filled-in text.
Text the user types (entries, text views) and file contents are never touched.

V2 (p4vasp.gtk4) calls tr('English text') explicitly where it shows text, with
the same catalogs and setting; prepare_gtk4() only loads the font and sets the
text direction (GTK4 widgets are not wrapped).

P4VASP_I18N_MISSING=path appends shown English text without a translation to
that file (one per line), to find what still needs translating.
"""
import json
import os
import re
from pathlib import Path

# Code and native name, as offered in Settings › General › Language.
LANGUAGES = (('en', 'English'), ('zh_CN', '简体中文'), ('zh_TW', '繁體中文'),
             ('es', 'Español'), ('hi', 'हिन्दी'), ('ar', 'العربية'), ('fr', 'Français'),
             ('pt', 'Português'), ('ru', 'Русский'), ('ja', '日本語'), ('de', 'Deutsch'))
RIGHT_TO_LEFT = ('ar',)
ALIASES = {'zh': 'zh_CN', 'zh-CN': 'zh_CN', 'cn': 'zh_CN', 'zh_Hans': 'zh_CN', 'zh-Hans': 'zh_CN',
           'zh-TW': 'zh_TW', 'zh_HK': 'zh_TW', 'zh-HK': 'zh_TW', 'zh_Hant': 'zh_TW', 'zh-Hant': 'zh_TW', 'tw': 'zh_TW'}
DEFAULT = 'en'
_state = {}


def language():
    """A code from LANGUAGES (environment first, then Settings › General)."""
    if 'language' in _state:
        return _state['language']
    value = os.environ.get('P4VASP_LANGUAGE', '').strip()
    if not value:
        try:
            from p4vasp.general_settings import load
            value = load().get('language', DEFAULT)
        except Exception:
            value = DEFAULT
    codes = [code for code, _ in LANGUAGES]
    if value not in codes:
        value = ALIASES.get(value, ALIASES.get(value.split('.')[0], value.split('.')[0].split('_')[0]))
        if value not in codes:
            value = DEFAULT
    _state['language'] = value
    return value


def active():
    """True when the interface is translated (not English)."""
    return language() != 'en'


def reset():
    """Forget the cached language and catalog (tests, after saving settings)."""
    _state.clear()


def list_separator():
    """Separator for a short list shown in a sentence (Saved A and B)."""
    return {'en': ' and ', 'zh_CN': '、', 'zh_TW': '、', 'ja': '、', 'ar': '، '}.get(language(), ', ')


def enumeration():
    """Separator between items of a short list (.png、.svg in Chinese, .png, .svg in English)."""
    return {'zh_CN': '、', 'zh_TW': '、', 'ja': '、', 'ar': '، '}.get(language(), ', ')


_FULLWIDTH = (('; ', '；'), (': ', '：'), (', ', '，'), (' (', '（'), (')', '）'))


def punct(text):
    """A format made only of placeholders and punctuation ('%s: %s'), with Chinese
    full-width punctuation in Chinese; not a catalog entry, so it never matches other text."""
    if language() in ('zh_CN', 'zh_TW'):
        for ascii_text, wide in _FULLWIDTH:
            text = text.replace(ascii_text, wide)
    elif language() == 'ar':
        text = text.replace('; ', '؛ ').replace(', ', '، ')
    return text


def sentence(text):
    """End a sentence with the language's full stop (。 in Chinese and Japanese)."""
    return text + ('。' if language() in ('zh_CN', 'zh_TW', 'ja') else '.')


def catalog_path(code='zh_CN'):
    import p4vasp
    return Path(p4vasp.p4vasp_home)/'data'/'i18n'/(code+'.json')


PLACEHOLDER = re.compile(r'%(?:\.\d+)?[sdgfr]|%%')


def _pattern(english):
    """Regex for an English template with %-placeholders or a ': ' prefix, or None."""
    if PLACEHOLDER.search(english):
        parts = PLACEHOLDER.split(english)
        marks = PLACEHOLDER.findall(english)
        regex = ''
        for index, part in enumerate(parts):
            regex += re.escape(part)
            if index < len(marks):
                regex += '%' if marks[index] == '%%' else '(.*?)'
        return re.compile('^'+regex+'$', re.S)
    if english.endswith(': ') or english.endswith(' — '):
        return re.compile('^'+re.escape(english)+'(.*)$', re.S)
    return None


def _fill(template, values):
    """Put the matched values into the translated template, in order."""
    values = list(values)
    if not PLACEHOLDER.search(template):
        return template+''.join(values)
    out, index = [], 0
    pieces = PLACEHOLDER.split(template)
    marks = PLACEHOLDER.findall(template)
    for i, piece in enumerate(pieces):
        out.append(piece)
        if i < len(marks):
            if marks[i] == '%%':
                out.append('%')
            else:
                out.append(values[index] if index < len(values) else '')
                index += 1
    return ''.join(out)


def catalog():
    """(exact dict, [(regex, translation)], reverse dict) for the active language."""
    if 'catalog' not in _state:
        strings = {}
        if active():
            try:
                strings = json.loads(catalog_path(language()).read_text(encoding='utf-8'))['strings']
            except Exception:
                strings = {}
        patterns = []
        for english, shown in strings.items():
            regex = _pattern(english)
            if regex is not None:
                patterns.append((regex, shown, len(english)))
        patterns.sort(key=lambda item: -item[2])  # most specific first
        _state['catalog'] = (strings, [(r, c) for r, c, _ in patterns], {v: k for k, v in strings.items()})
    return _state['catalog']


TAG = re.compile(r'(<[^>]+>)')
LATIN = re.compile('[A-Za-z]{2}')


def _missing(text):
    path = os.environ.get('P4VASP_I18N_MISSING')
    if path and LATIN.search(text):
        try:
            with open(path, 'a', encoding='utf-8') as stream:
                stream.write(json.dumps(text, ensure_ascii=False)+'\n')
        except OSError:
            pass


def tr(text, log=True):
    """Translated text (unchanged in English or when no translation is known)."""
    if not text or not isinstance(text, str) or not active():
        return text
    strings, patterns, reverse = catalog()
    if text in reverse:
        return text  # already translated (a subclass passes it on again)
    found = strings.get(text)
    if found is not None:
        return found
    stripped = text.strip()
    if stripped != text and stripped in strings:
        return text.replace(stripped, strings[stripped])
    for regex, shown in patterns:
        match = regex.match(text)
        if match:
            # A captured value that is itself a catalog entry (an applet
            # name in 'Open %s', say) is translated too; file names are not.
            return _fill(shown, [strings.get(value, value) for value in match.groups()])
    if log:
        _missing(text)
    return text


def tr_markup(text):
    """Translate the text between Pango markup tags (whole string first)."""
    if not text or not isinstance(text, str) or not active():
        return text
    whole = tr(text, log=False)
    if whole != text:
        return whole
    parts = TAG.split(text)
    changed = [part if TAG.fullmatch(part) or not part.strip() else tr(part) for part in parts]
    return ''.join(changed)


def source(text):
    """English original of a shown (possibly translated) text; for code that looks labels up."""
    if not active() or not isinstance(text, str):
        return text
    return catalog()[2].get(text, text)


_ = tr


# ---- GTK3 --------------------------------------------------------------------------------
def _font_and_direction(Gtk):
    try:
        from p4vasp.community_data import load_chinese_font
        load_chinese_font()  # bundled Noto Sans SC (also kana) on Linux / Windows; macOS has system CJK fonts
    except Exception:
        pass
    try:
        if language() in RIGHT_TO_LEFT:
            Gtk.Widget.set_default_direction(Gtk.TextDirection.RTL)
    except Exception:
        pass


def prepare_gtk4(Gtk):
    """V2: font and right-to-left direction for the chosen language, once per process."""
    if _state.get('prepared') or not active():
        return False
    _state['prepared'] = True
    _font_and_direction(Gtk)
    return True


def install_gtk3(Gtk):
    """Translate text given to GTK3 widgets, once per process; nothing happens in English."""
    if _state.get('installed') or not active():
        return False
    _state['installed'] = True
    _font_and_direction(Gtk)

    def wrap_setter(cls, name, translate=tr):
        original = cls.__dict__.get(name) or getattr(cls, name, None)
        if original is None or getattr(original, '_p4v_i18n', False):
            return

        def setter(self, text, *args, **kwargs):
            return original(self, translate(text), *args, **kwargs)
        setter._p4v_i18n = True
        setattr(cls, name, setter)

    def wrap_init(cls, keys=('label', 'title', 'text', 'tooltip_text'), first=False):
        original = cls.__init__
        if getattr(original, '_p4v_i18n', False):
            return

        def init(self, *args, **kwargs):
            for key in keys:
                if isinstance(kwargs.get(key), str):
                    kwargs[key] = tr(kwargs[key])
            if first and args and isinstance(args[0], str):
                args = (tr(args[0]),)+tuple(args[1:])
            return original(self, *args, **kwargs)
        init._p4v_i18n = True
        cls.__init__ = init

    for cls in (Gtk.Label,):
        wrap_setter(cls, 'set_text')
        wrap_setter(cls, 'set_label')
        wrap_setter(cls, 'set_markup', tr_markup)
        wrap_init(cls, first=True)
    for cls in (Gtk.Button, Gtk.MenuItem, Gtk.ToolButton, Gtk.Frame, Gtk.Expander):
        wrap_setter(cls, 'set_label')
        wrap_init(cls, first=cls in (Gtk.MenuItem, Gtk.Frame, Gtk.Expander))
    for cls in (Gtk.CheckButton, Gtk.RadioButton, Gtk.ToggleButton, Gtk.CheckMenuItem, Gtk.RadioMenuItem):
        if '__init__' in cls.__dict__:
            wrap_init(cls, first=cls in (Gtk.CheckMenuItem,))
    for cls in (Gtk.Window, Gtk.Dialog, Gtk.MessageDialog, Gtk.FileChooserDialog):
        wrap_setter(cls, 'set_title')
        if '__init__' in cls.__dict__ or cls is Gtk.Window:
            wrap_init(cls)
    wrap_setter(Gtk.Widget, 'set_tooltip_text')
    wrap_setter(Gtk.Widget, 'set_tooltip_markup', tr_markup)
    wrap_setter(Gtk.Dialog, 'add_button')
    # Code reads a combo's choice back as data (crystal type, cell, geometry,
    # ...), so get_active_text() returns the English text the code added.
    def remember(combo, text):
        shown = tr(text)
        if shown != text:
            try:
                combo._i18n_source[shown] = text
            except AttributeError:
                combo._i18n_source = {shown: text}
        return shown
    for name in ('append_text', 'prepend_text'):
        def make(original):
            def setter(self, text):
                return original(self, remember(self, text))
            return setter
        setattr(Gtk.ComboBoxText, name, make(getattr(Gtk.ComboBoxText, name)))
    original_append = Gtk.ComboBoxText.append

    def append(self, id, text):
        return original_append(self, id, remember(self, text))
    Gtk.ComboBoxText.append = append
    original_insert = Gtk.ComboBoxText.insert_text

    def insert_text(self, position, text):
        return original_insert(self, position, remember(self, text))
    Gtk.ComboBoxText.insert_text = insert_text
    original_active = Gtk.ComboBoxText.get_active_text

    def get_active_text(self):
        text = original_active(self)
        return getattr(self, '_i18n_source', {}).get(text, text)
    Gtk.ComboBoxText.get_active_text = get_active_text
    wrap_setter(Gtk.MessageDialog, 'format_secondary_text')
    wrap_setter(Gtk.MessageDialog, 'format_secondary_markup', tr_markup)
    wrap_setter(Gtk.TreeViewColumn, 'set_title')
    original_column = Gtk.TreeViewColumn.__init__

    def column_init(self, *args, **kwargs):
        if args and isinstance(args[0], str):
            args = (tr(args[0]),)+tuple(args[1:])
        if isinstance(kwargs.get('title'), str):
            kwargs['title'] = tr(kwargs['title'])
        return original_column(self, *args, **kwargs)
    Gtk.TreeViewColumn.__init__ = column_init
    wrap_setter(Gtk.Notebook, 'set_tab_label_text')
    wrap_setter(Gtk.Entry, 'set_placeholder_text')
    wrap_setter(Gtk.AboutDialog, 'set_comments')
    return True
