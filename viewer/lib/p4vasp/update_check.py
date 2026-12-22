"""Check Q-Robot release tags and fast-forward a clean main checkout on request."""
from dataclasses import asdict, dataclass, field
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import urllib.request

OWNER_REPO = 'bigbrosci/q-robot'
SERVERS = {
    'github': dict(tags='https://api.github.com/repos/%s/tags?per_page=100' % OWNER_REPO,
                   changelog='https://raw.githubusercontent.com/%s/%%s/CHANGELOG.md' % OWNER_REPO,
                   page='https://github.com/%s/releases/tag/%%s' % OWNER_REPO,
                   releases='https://api.github.com/repos/%s/releases?per_page=30' % OWNER_REPO,
                   git='https://github.com/%s.git' % OWNER_REPO),
}
CHOICES = ('github',)
DAY = 24*3600
TIMEOUT = 6
NATIVE = ('viewer/src/', 'viewer/include/', 'viewer/ext/', 'viewer/odpdom/', 'viewer/install/build-')   # changed -> rebuild
BRANCH = 'main'
TAG = re.compile(r'^v(\d+)\.(\d+)\.(\d+)$')
PACKAGE = re.compile(r'^q-robot-(\d+\.\d+\.\d+)-.+\.zip$')   # Windows release ZIP (install/windows/update_build.py)


def parse(version):
    match = TAG.match(version if version.startswith('v') else 'v'+version)
    return tuple(map(int, match.groups())) if match else None


def current_version():
    from p4vasp.qrobot_version import VERSION
    return VERSION


@dataclass
class UpdateSettings:
    enabled: bool = True
    server: str = 'github'        # kept for older files; GitHub is the only server
    last_check: float = 0.0
    latest: str = ''              # newest version found by the last check
    notified: str = ''            # version the window already showed once
    skipped: list = field(default_factory=list)


def settings_path():
    return Path.home()/'.q-robot'/'update.json'


def load():
    try:
        data = json.loads(settings_path().read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return UpdateSettings()
    known = {k: v for k, v in data.items() if k in UpdateSettings.__dataclass_fields__} if isinstance(data, dict) else {}
    settings = UpdateSettings(**known)
    if settings.server not in CHOICES:
        settings.server = 'github'
    return settings


def save(settings):
    path = settings_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(asdict(settings), indent=1), encoding='utf-8')


def _get(url):
    request = urllib.request.Request(url, headers={'User-Agent': 'q-robot-update-check', 'Accept': 'application/json'})
    with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
        return response.read().decode('utf-8', errors='replace')


@dataclass
class Found:
    version: str          # newest newer version on this line, '' if none
    server: str
    changes: str = ''     # CHANGELOG sections newer than the running version
    page: str = ''


def newest(tag_names, current):
    """Highest tag of the running major version that is newer than current, or ''."""
    mine = parse(current)
    best = None
    for name in tag_names:
        version = parse(name)
        if version and version[0] == mine[0] and version > mine and (best is None or version > best):
            best = version
    return '%d.%d.%d' % best if best else ''


def changes_since(changelog, current, limit=12000):
    """The CHANGELOG sections (## [X.Y.Z]) newer than current, newest first."""
    mine = parse(current)
    sections, keep = [], False
    for line in changelog.splitlines():
        match = re.match(r'^## \[(\d+\.\d+\.\d+)\]', line)
        if match:
            version = parse(match.group(1))
            keep = version is not None and version[0] == mine[0] and version > mine
        elif line.startswith('## '):
            keep = False
        if keep:
            sections.append(line)
    return '\n'.join(sections).strip()[:limit]


def packaged_tags(releases):
    """Tags of published releases that carry a Windows ZIP and its .sha256."""
    tags = []
    for release in releases if isinstance(releases, list) else []:
        if not isinstance(release, dict) or release.get('draft') or release.get('prerelease'):
            continue
        names = {a.get('name', '') for a in release.get('assets') or [] if isinstance(a, dict)}
        for name in names:
            match = PACKAGE.match(name)
            if match and name+'.sha256' in names and release.get('tag_name') == 'v'+match.group(1):
                tags.append(release['tag_name'])
                break
    return tags


def check(settings=None, current=None, fetch=None, force=False, now=None, packaged=None):
    """Ask the servers.  Returns Found, or None when skipped (off / checked today) or unreachable.

    packaged (default: running from the Windows package): only versions with a Windows ZIP count."""
    settings = settings or load()
    current = current or current_version()
    now = time.time() if now is None else now
    if not force:
        if not settings.enabled or (settings.last_check and 0 <= now-settings.last_check < DAY):
            return None
        settings.last_check = now
        save(settings)  # Offline starts should not retry on every launch.
    fetch = fetch or _get
    for server in CHOICES:
        urls = SERVERS[server]
        try:
            if packaged if packaged is not None else install_kind() == 'windows-package':
                tags = packaged_tags(json.loads(fetch(urls['releases'])))
            else:
                tags = [item.get('name', '') for item in json.loads(fetch(urls['tags'])) if isinstance(item, dict)]
        except Exception:
            continue
        version = newest(tags, current)
        found = Found(version, server, page=urls['page'] % ('v'+version) if version else '')
        if version:
            try:
                found.changes = changes_since(fetch(urls['changelog'] % ('v'+version)), current)
            except Exception:
                found.changes = ''
        settings.last_check, settings.latest = now, version
        save(settings)
        return found
    return None


def should_announce(settings, found):
    """Pop the window once per version (unless skipped); the icon stays until updated."""
    return bool(found and found.version and found.version != settings.notified and found.version not in settings.skipped)


# ---- updating -------------------------------------------------------------------------------
def install_kind(home=None):
    if getattr(sys, 'frozen', False):
        return 'other'
    home = Path(home or _home())
    return 'git' if (home/'.git').exists() else 'other'


def _home():
    return Path(__file__).resolve().parents[3]


class UpdateError(Exception):
    """Shown to the user as the reason the update stopped; nothing was changed."""


def _git(home, *args, timeout=300):
    done = subprocess.run(['git', '-C', str(home), *args], capture_output=True, text=True, timeout=timeout)
    if done.returncode:
        raise UpdateError((done.stderr or done.stdout).strip()[-1500:] or 'git %s failed' % args[0])
    return done.stdout.strip()


def update_checkout(home=None, urls=None, version=None):
    """Fast-forward main to the selected release (or main for a maintenance check).  Returns dict(old, new, rebuild, command).

    urls: {server: git URL} overrides (tests)."""
    urls = urls or {}
    home = Path(home or _home())
    branch = BRANCH
    if version is not None and (not version or newest(['v' + version], current_version()) != version):
        raise UpdateError('Invalid Q-Robot release.')
    target = 'refs/tags/v' + version if version else branch
    if not (home/'.git').exists():
        raise UpdateError('This Q-Robot is not a Git checkout.')
    if _git(home, 'rev-parse', '--abbrev-ref', 'HEAD') != branch:
        raise UpdateError('The checkout is not on branch %s; switch with: git checkout %s' % (branch, branch))
    if _git(home, 'status', '--porcelain', '--untracked-files=no'):
        raise UpdateError('The checkout has local changes; commit or stash them first (git status shows them).')
    old = _git(home, 'rev-parse', 'HEAD')
    errors = []
    for name in CHOICES:
        try:
            _git(home, 'fetch', '--no-tags', urls.get(name, SERVERS[name]['git']), target, timeout=120)
            break
        except (UpdateError, subprocess.TimeoutExpired) as error:
            errors.append('%s: %s' % (name, error))
    else:
        raise UpdateError('Cannot reach GitHub. ' + ' | '.join(errors))
    commit = _git(home, 'rev-parse', 'FETCH_HEAD^{commit}')
    if (_git(home, 'rev-parse', '--abbrev-ref', 'HEAD') != branch
            or _git(home, 'rev-parse', 'HEAD') != old
            or _git(home, 'status', '--porcelain', '--untracked-files=no')):
        raise UpdateError('The checkout changed while downloading. Check your work and try again.')
    if version and (old == commit or _git(home, 'merge-base', old, commit) != old):
        raise UpdateError('Cannot fast-forward to this release. Check the current branch and restart Q-Robot.')
    try:
        _git(home, 'merge', '--ff-only', commit)
    except UpdateError as error:
        raise UpdateError('Your branch has commits that are not on the server; update by hand (git pull). %s' % error)
    new = _git(home, 'rev-parse', 'HEAD')
    changed = _git(home, 'diff', '--name-only', old, new).splitlines() if old != new else []
    rebuild = any(path.startswith(NATIVE) for path in changed)
    platform = 'macos' if sys.platform == 'darwin' else 'windows' if sys.platform == 'win32' else 'ubuntu'
    return dict(old=old, new=new, files=len(changed), rebuild=rebuild,
                command=f'bash viewer/install/build-{platform}-py3.sh' if rebuild else '')


def restart_command():
    """How to start Q-Robot again (same Python, same arguments)."""
    return [sys.executable, *sys.argv] if not getattr(sys, 'frozen', False) else [sys.executable, *sys.argv[1:]]


def restart():
    command = restart_command()
    os.execv(command[0], command)

def automatic_off():
    """No automatic check: P4VASP_NO_UPDATE_CHECK is set, or a script in test/ started the window."""
    if os.environ.get('QROBOT_NO_UPDATE_CHECK') or os.environ.get('P4VASP_NO_UPDATE_CHECK'):
        return True
    main = getattr(sys.modules.get('__main__'), '__file__', '') or ''
    return os.path.basename(os.path.dirname(os.path.abspath(main))) == 'test' if main else False
