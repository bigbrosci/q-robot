"""Chinese input and font on Windows (p4vasp.windows_text, 1.16.6): IME default and CJK font list."""
import unittest

import gi
gi.require_version('Pango', '1.0')
from gi.repository import Pango

from p4vasp.windows_text import CJK_FAMILIES, apply_cjk_font, cjk_families, ensure_ime


class FakeSettings:
    def __init__(self, name):
        self.values = {'gtk-font-name': name}

    def get_property(self, key):
        return self.values[key]

    def set_property(self, key, value):
        self.values[key] = value


class WindowsTextTest(unittest.TestCase):
    def test_ime_default_only_on_windows_and_not_over_user_choice(self):
        env = {}
        self.assertTrue(ensure_ime(env, 'win32'))
        self.assertEqual(env, {'GTK_IM_MODULE': 'ime'})
        env = {'GTK_IM_MODULE': 'simple'}
        self.assertFalse(ensure_ime(env, 'win32'))
        self.assertEqual(env['GTK_IM_MODULE'], 'simple')
        for platform in ('linux', 'darwin'):
            env = {}
            self.assertFalse(ensure_ime(env, platform))
            self.assertEqual(env, {})

    def test_family_list(self):
        self.assertEqual(cjk_families('Segoe UI'), 'Segoe UI, Microsoft YaHei UI, Microsoft YaHei, Noto Sans SC')
        self.assertEqual(cjk_families(''), 'Segoe UI, ' + ', '.join(CJK_FAMILIES))
        self.assertEqual(cjk_families('Microsoft YaHei UI'), 'Microsoft YaHei UI, Microsoft YaHei, Noto Sans SC')

    def test_settings_font_keeps_size_and_style(self):
        settings = FakeSettings('Segoe UI Semibold 10')
        name = apply_cjk_font(settings, Pango, 'win32')
        description = Pango.FontDescription.from_string(name)
        self.assertEqual(description.get_size(), 10*Pango.SCALE)
        self.assertEqual(description.get_weight(), Pango.Weight.SEMIBOLD)
        self.assertEqual(description.get_family().split(','), ['Segoe UI', 'Microsoft YaHei UI', 'Microsoft YaHei', 'Noto Sans SC'])
        self.assertIsNone(apply_cjk_font(settings, Pango, 'win32'))   # applying twice changes nothing
        other = FakeSettings('Ubuntu 11')
        self.assertIsNone(apply_cjk_font(other, Pango, 'linux'))
        self.assertEqual(other.values['gtk-font-name'], 'Ubuntu 11')
        self.assertIsNone(apply_cjk_font(None, Pango, 'win32'))


if __name__ == '__main__':
    unittest.main()
