"""One-click update of the Windows package (portable folder with p4vasp.exe); no GTK.

Step 2 of the new-version notice (step 1, the check and the Git update: update_check.py).

prepare() downloads the release ZIP of the new version from GitHub, checks its SHA-256 against the .sha256 file published with it, and unpacks it next
to the running folder:

    <parent>/<folder>                      running version (p4vasp.exe, _internal, ...)
    <parent>/p4v-up-X.Y.Z/u/<top>          new version, ready (short: Windows 260-character limit)

finish() starts a hidden PowerShell helper (given as -EncodedCommand, so the execution policy
for script files does not apply) and the window then quits.  The helper waits until this
p4vasp has closed, renames <folder> to <folder>.previous-<old version>, moves the new version
to <folder> (same path, so shortcuts and PATH keep working) and starts p4vasp.exe.  If a step
fails it moves the old folder back, says so in a message box and in the log, and the new
version stays ready in the .update folder.  User settings live in ~/.p4vasp and are not in the
folder; the previous version is kept (one copy) until the next update.
"""
import base64
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

from p4vasp import update_check as uc

# Legacy p4vasp.exe packages are separate from the Q-Robot viewer's release feed.
RELEASE = {'github': 'https://api.github.com/repos/p4vasp/p4vasp/releases/tags/%s'}
GUI_EXE = 'p4vasp.exe'
CHUNK = 1 << 20
TIMEOUT = 60


class Package:
    def __init__(self, version, server, name, url, sha_url, size=0):
        self.version, self.server, self.name, self.url, self.sha_url, self.size = version, server, name, url, sha_url, size

    def __repr__(self):
        return 'Package(%s from %s: %s)' % (self.version, self.server, self.name)


def install_folder():
    """The portable folder this p4vasp runs from (frozen builds only)."""
    return Path(sys.executable).resolve().parent


def check_folder(folder):
    folder = Path(folder)
    if not ((folder/GUI_EXE).is_file() and (folder/'_internal').is_dir()):
        raise uc.UpdateError('This is not a p4vasp portable folder (p4vasp.exe and _internal not found): %s' % folder)
    return folder


def _json(url):
    return json.loads(uc._get(url))


def find_package(version, server='github', fetch=_json):
    """The Windows ZIP of version (vX.Y.Z release) and its .sha256, from the first server that has both."""
    pattern = re.compile(r'^p4vasp-%s-.+\.zip$' % re.escape(version))
    errors = []
    for name in uc.CHOICES:
        try:
            release = fetch(RELEASE[name] % ('v'+version))
        except Exception as error:
            errors.append('%s: %s' % (name, error))
            continue
        assets = {a.get('name', ''): a for a in release.get('assets') or [] if isinstance(a, dict)}
        zips = sorted(n for n in assets if pattern.match(n))
        for zip_name in zips:
            sha = assets.get(zip_name+'.sha256')
            if sha:
                asset = assets[zip_name]
                return Package(version, name, zip_name, asset['browser_download_url'],
                               sha['browser_download_url'], int(asset.get('size') or 0))
        errors.append('%s: no Windows package (p4vasp-%s-*.zip with .sha256) in release v%s' % (name, version, version))
    raise uc.UpdateError('No Windows package found. ' + ' | '.join(errors))


def download(url, path, progress=None, opener=None):
    """url -> path (via path.part); progress(done, total) after every chunk.  Returns bytes."""
    path = Path(path)
    part = path.with_name(path.name+'.part')
    request = urllib.request.Request(url, headers={'User-Agent': 'p4vasp-update-check'})
    with (opener or urllib.request.urlopen)(request, timeout=TIMEOUT) as answer, part.open('wb') as out:
        total = int(answer.headers.get('Content-Length') or 0) if getattr(answer, 'headers', None) else 0
        done = 0
        while True:
            block = answer.read(CHUNK)
            if not block:
                break
            out.write(block)
            done += len(block)
            if progress:
                progress(done, total)
    os.replace(part, path)
    return done


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(CHUNK), b''):
            digest.update(block)
    return digest.hexdigest()


def expected_sha(text, name):
    """The hash for name in a 'hex  name' file (as install/windows/update_build.py writes it)."""
    for line in text.splitlines():
        parts = line.split()
        if parts and re.fullmatch(r'[0-9a-fA-F]{64}', parts[0]) and (len(parts) == 1 or parts[-1].lstrip('*') == name):
            return parts[0].lower()
    raise uc.UpdateError('The .sha256 file of %s has no SHA-256.' % name)


def long_path(path, platform=None):
    """On Windows, the \\\\?\\ form of an absolute path, so files deeper than 260 characters can be
    written (user report 2026-12-16: a pymatgen data file in the model worker failed with Errno 2)."""
    text = str(path)
    if (platform or sys.platform) != 'win32' or text.startswith('\\\\?\\'):
        return text
    import ntpath
    text = ntpath.abspath(text)
    return '\\\\?\\UNC\\' + text[2:] if text.startswith('\\\\') else '\\\\?\\' + text


def unpack(archive, target, version):
    """Extract into target; returns the version folder (holds p4vasp.exe and VERSION.txt)."""
    target = Path(target)
    root = target.resolve()
    with zipfile.ZipFile(archive) as bundle:
        for member in bundle.infolist():
            destination = (target/member.filename).resolve()
            if root != destination and root not in destination.parents:
                raise uc.UpdateError('The package holds a path outside its folder: %s' % member.filename)
        bundle.extractall(long_path(target))
    folders = [p for p in target.iterdir() if p.is_dir()]
    if len(folders) != 1:
        raise uc.UpdateError('The package should hold one folder, found %d.' % len(folders))
    folder = check_folder(folders[0])
    stamp = (folder/'VERSION.txt').read_text(encoding='utf-8', errors='replace') if (folder/'VERSION.txt').exists() else ''
    if version not in stamp.split():
        raise uc.UpdateError('The package is not version %s (VERSION.txt: %s).' % (version, stamp.strip() or 'missing'))
    return folder


def paths(folder, version, current):
    folder = Path(folder)
    # Short staging name: the package's own folder and its deepest files already need ~170
    # characters, so '<long folder>.update-X/unpacked/...' went past Windows' 260 (2026-12-16).
    return dict(install=folder, staging=folder.with_name('p4v-up-%s' % version),
                backup=folder.with_name('%s.previous-%s' % (folder.name, current)))


def prepare(version, current=None, folder=None, server='github', progress=None, fetch=_json, opener=None):
    """Download, check and unpack version next to the running folder.  Returns the plan for finish().

    progress(stage, done, total): stage is 'download', 'verify' or 'unpack'."""
    current = current or uc.current_version()
    folder = check_folder(folder or install_folder())
    package = find_package(version, server, fetch)
    plan = paths(folder, version, current)
    staging = plan['staging']
    try:
        if staging.exists():
            shutil.rmtree(long_path(staging))
        staging.mkdir()
    except OSError as error:
        raise uc.UpdateError('Cannot write next to the p4vasp folder (%s): %s' % (folder.parent, error))
    need = (package.size or 300 << 20) * 3
    free = shutil.disk_usage(staging).free
    if free < need:
        shutil.rmtree(staging, ignore_errors=True)
        raise uc.UpdateError('Not enough free disk space: %d MB needed, %d MB free.' % (need >> 20, free >> 20))
    try:
        archive = staging/package.name
        download(package.url, archive, progress and (lambda done, total: progress('download', done, total or package.size)),
                 opener)
        if progress:
            progress('verify', 0, 0)
        sha_file = staging/(package.name+'.sha256')
        download(package.sha_url, sha_file, None, opener)
        wanted = expected_sha(sha_file.read_text(encoding='utf-8', errors='replace'), package.name)
        if sha256(archive) != wanted:
            raise uc.UpdateError('The download is damaged (SHA-256 does not match); try again.')
        if progress:
            progress('unpack', 0, 0)
        new = unpack(archive, staging/'u', version)
        archive.unlink()
        sha_file.unlink()
    except BaseException:
        shutil.rmtree(long_path(staging), ignore_errors=True)
        raise
    plan.update(new=new, version=version, current=current, server=package.server,
                log=Path(tempfile.gettempdir())/'p4vasp-update.log')
    return plan


def _quote(value):
    return "'" + str(value).replace("'", "''") + "'"


HELPER = r'''$ErrorActionPreference = 'Stop'
$oldPid = __PID__
$install = __INSTALL__
$new = __NEW__
$staging = __STAGING__
$backup = __BACKUP__
$exe = __EXE__
$log = __LOG__
$stillOpen = __STILL_OPEN__
$inUse = __IN_USE__
$notStarted = __NOT_STARTED__
function Log([string]$text) {
    try { Add-Content -LiteralPath $log -Value ((Get-Date -Format s) + ' ' + $text) -Encoding UTF8 } catch {}
}
function Fail([string]$text) {
    Log ('FAILED: ' + $text)
    try {
        Add-Type -AssemblyName System.Windows.Forms
        [System.Windows.Forms.MessageBox]::Show($text, 'p4vasp') | Out-Null
    } catch {}
    exit 1
}
Log ('update to ' + $new)
try { Wait-Process -Id $oldPid -Timeout 1800 -ErrorAction SilentlyContinue } catch {}
if (Get-Process -Id $oldPid -ErrorAction SilentlyContinue) { Fail $stillOpen }
$pattern = [System.IO.Path]::GetFileName($install) + '.previous-*'
Get-ChildItem -LiteralPath ([System.IO.Path]::GetDirectoryName($install)) -Directory -Filter $pattern -ErrorAction SilentlyContinue |
    ForEach-Object { try { Remove-Item -LiteralPath $_.FullName -Recurse -Force } catch { Log ('kept ' + $_.FullName) } }
$moved = $false
for ($i = 0; $i -lt 60 -and -not $moved; $i++) {
    try { Move-Item -LiteralPath $install -Destination $backup; $moved = $true } catch { Start-Sleep -Seconds 1 }
}
if (-not $moved) { Fail $inUse }
try {
    Move-Item -LiteralPath $new -Destination $install
} catch {
    try { Move-Item -LiteralPath $backup -Destination $install } catch {}
    Fail ($inUse + ' ' + $_.Exception.Message)
}
try { Remove-Item -LiteralPath $staging -Recurse -Force } catch {}
Log 'replaced'
try {
    Start-Process -FilePath (Join-Path $install $exe) -WorkingDirectory $install
} catch {
    Fail ($notStarted + ' ' + $_.Exception.Message)
}
Log 'started'
'''


def helper_script(plan, pid, messages, exe=GUI_EXE):
    """messages: (still open, in use, not started), already translated."""
    still_open, in_use, not_started = messages
    values = dict(PID=str(int(pid)), INSTALL=plan['install'], NEW=plan['new'], STAGING=plan['staging'],
                  BACKUP=plan['backup'], EXE=exe, LOG=plan['log'], STILL_OPEN=still_open, IN_USE=in_use,
                  NOT_STARTED=not_started)
    script = HELPER
    for key, value in values.items():
        script = script.replace('__%s__' % key, value if key == 'PID' else _quote(value))
    return script


def helper_command(script, shell='powershell.exe'):
    encoded = base64.b64encode(script.encode('utf-16-le')).decode('ascii')
    hidden = ['-WindowStyle', 'Hidden'] if shell.lower().endswith('powershell.exe') else []  # pwsh on Linux refuses it
    return [shell, '-NoProfile', '-NonInteractive', *hidden, '-EncodedCommand', encoded]


def finish(plan, messages, pid=None, shell='powershell.exe', popen=subprocess.Popen):
    """Start the helper; the caller then quits p4vasp.  messages: see helper_script."""
    script = helper_script(plan, pid or os.getpid(), messages)
    flags = 0
    if os.name == 'nt':
        flags = subprocess.CREATE_NO_WINDOW | subprocess.CREATE_NEW_PROCESS_GROUP  # no console, survives p4vasp
    return popen(helper_command(script, shell), cwd=str(Path(plan['install']).parent), creationflags=flags,
                 stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, close_fds=True)


# ---- texts shared by the V1 and V2 windows (translate: p4vasp.i18n.tr) ------------------------
def helper_messages(translate, plan):
    """What the helper shows when it cannot finish (it runs after p4vasp has closed)."""
    return (translate('p4vasp did not close, so the update was not installed. The new version is ready in %s.')
            % plan['staging'],
            translate('The p4vasp folder is in use (another p4vasp window, or an Explorer window open in it?), '
                      'so the update was not installed. Close it and choose Update now again.'),
            translate('The new version is installed but did not start:'))


def progress_text(translate, stage, done=0, total=0):
    if stage == 'download':
        if total:
            return translate('Downloading… %d / %d MB') % (done >> 20, max(1, total >> 20))
        return translate('Downloading… %d MB') % (done >> 20)
    if stage == 'verify':
        return translate('Checking the download (SHA-256)…')
    return translate('Unpacking…')


def ready_text(translate, plan):
    return (translate('Ready. Restart p4vasp to finish: p4vasp closes, the new version takes the place of this '
                      'folder and opens. The previous version is kept as %s.') % Path(plan['backup']).name)
