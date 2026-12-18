"""Authorship roles, retained original notice and escaped About metadata."""
from types import SimpleNamespace
import unittest
import xml.etree.ElementTree as ET
from p4vasp.about import about_markup, ORIGINAL_NOTICE

class Credits(unittest.TestCase):
    def test_development_roles_and_original_notice(self):
        markup=about_markup(SimpleNamespace(p4vasp_home='/tmp/p4vasp'))
        text=''.join(ET.fromstring('<root>'+markup+'</root>').itertext())
        self.assertIn(ORIGINAL_NOTICE,text)
        self.assertIn('Primary contributors: Bigbrosci and Whitehare2023',text)
        self.assertIn('Maintained and further developed by Bigbrosci',text)
        self.assertIn('Copyright (C) 2026 Bigbrosci, for new contributions.',text)
        from p4vasp.version import VERSION, RELEASE_DATE
        self.assertIn('p4vasp '+VERSION,text)
        self.assertIn('Released: '+RELEASE_DATE if RELEASE_DATE else 'Pre-release',text)
        self.assertNotIn('development version',text)
        self.assertIn('About › License agreement',text)
        self.assertIn('Homepage: https://p4vasp.github.io',text)
        self.assertIn('Source code: https://github.com/p4vasp/p4vasp',text)
        self.assertNotIn('bigbrosci/p4vasp',markup)
        self.assertIn('Original project website: http://www.p4vasp.at',text)

    def test_version_and_path_markup_escape(self):
        markup=about_markup(SimpleNamespace(name='Fork <A&B>',version='3',release='1',build_date='2026-11-01',p4vasp_home='/tmp/A&B/<fork>'))
        text=''.join(ET.fromstring('<root>'+markup+'</root>').itertext())
        self.assertIn('Fork <A&B> v3r1',text)
        self.assertIn('/tmp/A&B/<fork>',text)
        self.assertNotIn('development version',text)

    def test_version_is_semantic_and_listed_in_changelog(self):
        import re
        from pathlib import Path
        from p4vasp.version import VERSION, RELEASE_DATE, version_text
        self.assertRegex(VERSION,r'^\d+\.\d+\.\d+(-dev)?$')
        changelog=(Path(__file__).resolve().parents[1]/'CHANGELOG.md').read_text(encoding='utf-8')
        first=re.search(r'^## \[([^\]]+)\](?: - (\S+))?',changelog,re.M)
        if VERSION.endswith('-dev'):
            # Unreleased: no date, changes collect under [Unreleased] at the top.
            self.assertIsNone(RELEASE_DATE)
            self.assertEqual(version_text(),'p4vasp %s (pre-release)'%VERSION)
            self.assertEqual(first.group(1),'Unreleased')
        else:
            # Released: the newest heading must match lib/p4vasp/version.py.
            self.assertRegex(RELEASE_DATE,r'^\d{4}-\d{2}-\d{2}$')
            self.assertEqual(version_text(),'p4vasp %s (%s)'%(VERSION,RELEASE_DATE))
            self.assertEqual(first.groups(),(VERSION,RELEASE_DATE))

if __name__=='__main__':unittest.main()
