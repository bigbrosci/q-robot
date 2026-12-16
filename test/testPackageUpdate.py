"""Windows package one-click update (lib/p4vasp/package_update.py), without Windows.

Release lookup with fake servers; download, SHA-256, unpack and refusals with file:// URLs
and temporary folders; the PowerShell helper runs for real when pwsh is installed (it waits
for a process, swaps the folders, keeps the old one and starts the new p4vasp.exe; a failed
move puts the old folder back).  Real Windows (PowerShell 5.1, Explorer locks): not here.
"""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import zipfile

os.environ['POWERSHELL_TELEMETRY_OPTOUT'] = '1'
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
from p4vasp import package_update as pu, update_check as uc  # noqa: E402


def portable(folder, version, start_script=''):
    folder.mkdir(parents=True)
    (folder/'_internal').mkdir()
    (folder/'_internal'/'data.txt').write_text(version)
    exe = folder/'p4vasp.exe'
    exe.write_text('#!/bin/sh\n%s\n' % start_script)
    exe.chmod(0o755)
    (folder/'VERSION.txt').write_text('p4vasp %s (2026-12-20)\n' % version)
    return folder


def release(tmp, version, sha=None, extra=None, inside=None):
    """A release ZIP like install/windows/update_build.py makes, plus its .sha256.
    inside: the version written into the package (default: version)."""
    tmp = Path(tempfile.mkdtemp(dir=tmp))
    name = 'p4vasp-%s-20261220-101010-abcdef12-x1.zip' % version
    source = Path(tempfile.mkdtemp(dir=tmp))
    portable(source/name[:-4], inside or version, 'echo started > "$(dirname "$0")/STARTED"')
    archive = Path(tmp)/name
    with zipfile.ZipFile(archive, 'w') as bundle:
        for path in sorted(source.rglob('*')):
            bundle.write(path, path.relative_to(source).as_posix())
        if extra:
            bundle.writestr(extra, 'x')
    digest = sha or hashlib.sha256(archive.read_bytes()).hexdigest()
    (Path(tmp)/(name+'.sha256')).write_text('%s  %s\n' % (digest, name))
    assets = [dict(name=name, size=archive.stat().st_size, browser_download_url=archive.as_uri()),
              dict(name=name+'.sha256', size=80, browser_download_url=(Path(tmp)/(name+'.sha256')).as_uri())]
    return dict(assets=assets)


class Release(unittest.TestCase):
    def test_find_package(self):
        asked = []
        answers = [dict(assets=[dict(name='p4vasp-1.7.0-x.zip', browser_download_url='z')]),  # no .sha256
                   dict(assets=[dict(name='Source.zip', browser_download_url='s'),
                                dict(name='p4vasp-1.7.0-y.zip', size=5, browser_download_url='https://g/z'),
                                dict(name='p4vasp-1.7.0-y.zip.sha256', browser_download_url='https://g/s')])]

        def fetch(url):
            asked.append(url)
            return answers.pop(0)
        with self.assertRaisesRegex(uc.UpdateError, 'github: no Windows package'):
            pu.find_package('1.7.0', fetch=fetch)
        package = pu.find_package('1.7.0', fetch=fetch)
        self.assertEqual((package.server, package.name, package.url, package.sha_url, package.size),
                         ('github', 'p4vasp-1.7.0-y.zip', 'https://g/z', 'https://g/s', 5))
        self.assertEqual(asked, ['https://api.github.com/repos/p4vasp/p4vasp/releases/tags/v1.7.0']*2)

        def down(url):
            raise OSError('no route')
        with self.assertRaisesRegex(uc.UpdateError, 'github: no route'):
            pu.find_package('1.7.0', fetch=down)

    def test_expected_sha(self):
        digest = 'a'*64
        self.assertEqual(pu.expected_sha('%s  p.zip\n' % digest, 'p.zip'), digest)
        self.assertEqual(pu.expected_sha('%s *p.zip\n' % digest.upper(), 'p.zip'), digest)
        with self.assertRaises(uc.UpdateError):
            pu.expected_sha('nothing', 'p.zip')


class Prepare(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix='p4v-pkg-'))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.folder = portable(self.tmp/'apps'/'p4vasp-1.6.0-x', '1.6.0')
        self.server = self.tmp/'server'
        self.server.mkdir()

    def prepare(self, answer, **kw):
        steps = []
        plan = pu.prepare('1.7.0', '1.6.0', self.folder, 'github', lambda *a: steps.append(a[0]),
                          fetch=lambda url: answer, **kw)
        return plan, steps

    def untouched(self):
        self.assertEqual((self.folder/'_internal'/'data.txt').read_text(), '1.6.0')
        self.assertEqual(sorted(p.name for p in self.folder.parent.iterdir()), ['p4vasp-1.6.0-x'])

    def test_download_check_unpack(self):
        plan, steps = self.prepare(release(self.server, '1.7.0'))
        self.assertEqual(steps[0], 'download')
        self.assertEqual(steps[-2:], ['verify', 'unpack'])
        self.assertEqual(plan['staging'].name, 'p4v-up-1.7.0')
        self.assertEqual(plan['backup'].name, 'p4vasp-1.6.0-x.previous-1.6.0')
        self.assertEqual((plan['new']/'_internal'/'data.txt').read_text(), '1.7.0')
        self.assertEqual(sorted(p.name for p in plan['staging'].iterdir()), ['u'])  # ZIP removed
        self.assertEqual((self.folder/'_internal'/'data.txt').read_text(), '1.6.0')

    def test_refusals_change_nothing(self):
        for answer, reason in ((release(self.server, '1.7.0', sha='0'*64), 'damaged'),
                               (release(self.server, '1.7.0', extra='../evil.txt'), 'outside'),
                               (release(self.server, '1.7.0', inside='1.6.0'), 'not version 1.7.0'),
                               (dict(assets=[]), 'No Windows package')):
            with self.assertRaisesRegex(uc.UpdateError, reason):
                self.prepare(answer)
            self.untouched()
        with self.assertRaisesRegex(uc.UpdateError, 'not a p4vasp portable folder'):
            pu.prepare('1.7.0', '1.6.0', self.tmp, 'github', fetch=lambda url: {})

    def test_helper_command(self):
        plan = dict(install=Path("C:/Users/O'Neil/p4vasp 中文"), new=Path('C:/n'), staging=Path('C:/s'),
                    backup=Path('C:/b'), log=Path('C:/l.log'))
        script = pu.helper_script(plan, 4321, ('still open', "in use, it's", 'not started'))
        self.assertIn("$install = 'C:/Users/O''Neil/p4vasp 中文'", script)
        self.assertIn('$oldPid = 4321', script)
        self.assertIn("'in use, it''s'", script)
        command = pu.helper_command(script)
        self.assertEqual(command[:2], ['powershell.exe', '-NoProfile'])
        import base64
        self.assertEqual(base64.b64decode(command[-1]).decode('utf-16-le'), script)


@unittest.skipUnless(shutil.which('pwsh'), 'pwsh not installed')
class Helper(Prepare):
    def run_helper(self, plan, pid):
        started = pu.finish(plan, ('still open', 'in use', 'not started'), pid=pid, shell='pwsh')
        return started.wait(120)

    def test_swap_and_start(self):
        plan, _ = self.prepare(release(self.server, '1.7.0'))
        plan['log'] = self.tmp/'update.log'
        (plan['new']/'p4vasp.exe').chmod(0o755)  # ZIP drops the Unix x bit; Windows has none
        old = subprocess.Popen(['sleep', '2'])
        threading.Thread(target=old.wait, daemon=True).start()  # reaped when it ends, as on Windows
        begin = time.monotonic()
        code = self.run_helper(plan, old.pid)
        self.assertEqual(code, 0, plan['log'].read_text() if plan['log'].exists() else 'no log')
        self.assertGreater(time.monotonic()-begin, 1.5)  # waited for p4vasp to close
        self.assertEqual((self.folder/'_internal'/'data.txt').read_text(), '1.7.0')
        self.assertEqual((plan['backup']/'_internal'/'data.txt').read_text(), '1.6.0')
        self.assertFalse(plan['staging'].exists())
        for _ in range(50):
            if (self.folder/'STARTED').exists():
                break
            time.sleep(.1)
        self.assertTrue((self.folder/'STARTED').exists(), 'new p4vasp.exe not started')
        self.assertIn('started', plan['log'].read_text())

    def test_failed_move_puts_the_old_folder_back(self):
        plan, _ = self.prepare(release(self.server, '1.7.0'))
        plan['log'] = self.tmp/'update.log'
        shutil.rmtree(plan['new'])  # the new folder vanished
        (self.folder.with_name(self.folder.name+'.previous-1.5.0')).mkdir()  # an older backup is removed
        self.assertEqual(self.run_helper(plan, 999999), 1)
        self.assertEqual((self.folder/'_internal'/'data.txt').read_text(), '1.6.0')
        self.assertFalse(plan['backup'].exists())
        self.assertIn('FAILED', plan['log'].read_text())


class LongPathTest(unittest.TestCase):
    def test_long_path(self):
        """Windows \\\\?\\ paths for unpacking deep files (user report 2026-12-16, 261 characters)."""
        from p4vasp.package_update import long_path, paths
        self.assertEqual(long_path('/tmp/x', 'linux'), '/tmp/x')
        self.assertEqual(long_path(r'C:\Users\a\opt\p4v-up-1.0.0', 'win32'), '\\\\?\\C:\\Users\\a\\opt\\p4v-up-1.0.0')
        self.assertEqual(long_path('\\\\?\\C:\\x', 'win32'), '\\\\?\\C:\\x')
        self.assertEqual(long_path(r'\\server\share\p', 'win32'), '\\\\?\\UNC\\server\\share\\p')
        # The reported path, rebuilt with the new staging layout, stays well under 260.
        folder = 'C:/Users/lqlhz/opt/p4vasp-1.7.1-20261214-224844-be723e9c-zv56oolu'
        deep = 'model-worker/_internal/pymatgen/analysis/chemenv/coordination_environments/coordination_geometries_files/O#6_explicit.json'
        staging = paths(folder, '1.16.10', '1.7.1')['staging']
        self.assertLess(len(str(staging/'u'/'p4vasp-1.16.10-20261216-054102-fa376b2e-an9f9oyg'/deep)), 220)


if __name__ == '__main__':
    unittest.main()
