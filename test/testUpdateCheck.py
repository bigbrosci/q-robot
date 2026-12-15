"""Update check (lib/p4vasp/update_check.py): versions, servers, once a day, the CHANGELOG
part to show, and the Git update of a checkout (real git, local repositories, no network)."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
from p4vasp import update_check as uc  # noqa: E402

CHANGELOG = '''# Changelog

## Rules
text

## [2.0.0] - 2027-01-01
V2 only.

## [1.6.0] - 2026-12-20
- New: something.

## [1.5.1] - 2026-12-16
- Fix: other.

## [1.5.0] - 2026-12-15
- old.
'''


class Home(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.old_home = os.environ.get('HOME')
        os.environ['HOME'] = self.tmp.name
        self.addCleanup(os.environ.__setitem__, 'HOME', self.old_home)


class Versions(Home):
    def test_newest_on_the_same_line(self):
        tags = ['v1.4.0', 'v1.6.0', 'v1.5.1', 'v2.0.0', 'v1.10.0-rc', 'nightly']
        self.assertEqual(uc.newest(tags, '1.5.0'), '1.6.0')
        self.assertEqual(uc.newest(tags, '1.6.0'), '')
        self.assertEqual(uc.newest(tags, '2.0.0'), '')
        self.assertEqual(uc.newest(['v1.10.0', 'v1.9.0'], '1.9.0'), '1.10.0')  # numeric, not text order

    def test_changes_since(self):
        text = uc.changes_since(CHANGELOG, '1.5.0')
        self.assertTrue(text.startswith('## [1.6.0]'))
        self.assertIn('## [1.5.1]', text)
        self.assertNotIn('2.0.0', text)
        self.assertNotIn('old.', text)

    def test_check_servers_and_once_a_day(self):
        asked = []

        def fetch(url):
            asked.append(url)
            if 'github' in url:
                raise OSError('blocked')
            if 'tags' in url:
                return json.dumps([{'name': 'v1.6.0'}, {'name': 'v2.0.0'}])
            return CHANGELOG
        settings = uc.load()
        found = uc.check(settings, '1.5.0', fetch, now=1000.0)
        self.assertEqual((found.version, found.server), ('1.6.0', 'gitee'))   # GitHub failed: Gitee answered
        self.assertIn('## [1.6.0]', found.changes)
        self.assertTrue(found.page.endswith('/tree/v1.6.0'))
        self.assertEqual(uc.load().latest, '1.6.0')
        asked.clear()
        self.assertIsNone(uc.check(uc.load(), '1.5.0', fetch, now=1000.0+3600))   # checked today
        self.assertEqual(asked, [])
        self.assertIsNotNone(uc.check(uc.load(), '1.5.0', fetch, now=1000.0+3600, force=True))
        settings = uc.load()
        settings.server = 'github'
        self.assertIsNone(uc.check(settings, '1.5.0', fetch, force=True))       # only GitHub, unreachable
        settings.enabled = False
        self.assertIsNone(uc.check(settings, '1.5.0', fetch, now=10**9))         # automatic check off

    def test_announce_once_and_skip(self):
        settings = uc.UpdateSettings()
        found = uc.Found('1.6.0', 'github')
        self.assertTrue(uc.should_announce(settings, found))
        settings.notified = '1.6.0'
        self.assertFalse(uc.should_announce(settings, found))
        self.assertTrue(uc.should_announce(settings, uc.Found('1.7.0', 'github')))
        settings.skipped.append('1.7.0')
        self.assertFalse(uc.should_announce(settings, uc.Found('1.7.0', 'github')))
        self.assertFalse(uc.should_announce(settings, uc.Found('', 'github')))

    def test_settings_file(self):
        uc.save(uc.UpdateSettings(enabled=False, server='gitee', skipped=['1.6.0']))
        settings = uc.load()
        self.assertEqual((settings.enabled, settings.server, settings.skipped), (False, 'gitee', ['1.6.0']))
        uc.settings_path().write_text('{"server": "elsewhere", "unknown": 1}')
        self.assertEqual(uc.load().server, 'auto')


def git(folder, *args):
    return subprocess.run(['git', '-C', str(folder), *args], check=True, capture_output=True, text=True).stdout.strip()


class GitUpdate(Home):
    def setUp(self):
        super().setUp()
        base = Path(self.tmp.name)
        self.server = base/'server'
        self.server.mkdir()
        git(self.server, 'init', '-q', '-b', 'p4vasp-py3')
        git(self.server, 'config', 'user.email', 't@example.invalid')
        git(self.server, 'config', 'user.name', 't')
        (self.server/'README').write_text('1\n')
        git(self.server, 'add', '.')
        git(self.server, 'commit', '-qm', 'one')
        git(base, 'clone', '-q', str(self.server), 'checkout')
        self.home = base/'checkout'
        self.urls = {'github': str(self.server), 'gitee': str(self.server)}

    def commit(self, path, text):
        (self.server/path).parent.mkdir(parents=True, exist_ok=True)
        (self.server/path).write_text(text)
        git(self.server, 'add', '.')
        git(self.server, 'commit', '-qm', path)

    def update(self, **kwargs):
        return uc.update_checkout(self.home, current='1.5.0', urls=self.urls, **kwargs)

    def test_fast_forward_and_rebuild_note(self):
        self.commit('lib/p4vasp/new.py', 'x')
        result = self.update()
        self.assertTrue((self.home/'lib/p4vasp/new.py').is_file())
        self.assertFalse(result['rebuild'])
        self.commit('src/Structure.cpp', 'y')
        result = self.update()
        self.assertTrue(result['rebuild'])
        self.assertEqual(result['command'], 'bash install/install.sh --skip-deps')
        self.assertEqual(self.update()['files'], 0)   # already up to date

    def test_stops_on_local_changes_branch_and_divergence(self):
        (self.home/'README').write_text('mine\n')
        with self.assertRaisesRegex(uc.UpdateError, 'local changes'):
            self.update()
        git(self.home, 'checkout', '-q', 'README')
        (self.home/'notes.txt').write_text('untracked files do not block')
        self.commit('a.txt', 'a')
        self.update()
        git(self.home, 'checkout', '-q', '-b', 'mine')
        with self.assertRaisesRegex(uc.UpdateError, 'not on branch p4vasp-py3'):
            self.update()
        git(self.home, 'checkout', '-q', 'p4vasp-py3')
        git(self.home, 'config', 'user.email', 't@example.invalid')
        git(self.home, 'config', 'user.name', 't')
        (self.home/'local.txt').write_text('l')
        git(self.home, 'add', 'local.txt')
        git(self.home, 'commit', '-qm', 'local')
        self.commit('b.txt', 'b')
        with self.assertRaisesRegex(uc.UpdateError, 'not on the server'):
            self.update()
        self.urls = {'github': str(self.server)+'-missing'}
        with self.assertRaisesRegex(uc.UpdateError, 'Cannot reach'):
            self.update(server='github')

    def test_kind(self):
        self.assertEqual(uc.install_kind(self.home), 'git')
        self.assertEqual(uc.install_kind(self.tmp.name), 'other')


    def test_automatic_off(self):
        # This file lives in test/, so a window it starts never checks by itself.
        self.assertTrue(uc.automatic_off())
        main = sys.modules['__main__']
        saved = getattr(main, '__file__', None)
        try:
            main.__file__ = os.path.join(self.home, 'p4v.py')
            os.environ.pop('P4VASP_NO_UPDATE_CHECK', None)
            self.assertFalse(uc.automatic_off())
            os.environ['P4VASP_NO_UPDATE_CHECK'] = '1'
            self.assertTrue(uc.automatic_off())
        finally:
            os.environ.pop('P4VASP_NO_UPDATE_CHECK', None)
            if saved is not None:
                main.__file__ = saved


if __name__ == '__main__':
    unittest.main()
