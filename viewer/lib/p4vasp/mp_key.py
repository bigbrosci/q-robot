"""Materials Project API key: one owner-only file, never in resources, backups or Git.

Order: ~/.p4vasp/mp_api_key, then the MP_API_KEY or PMG_MAPI_KEY environment variable.
Standard library only, so the GTK process can read it without pymatgen.
"""
import os
from pathlib import Path
import re
import tempfile

KEY_PATTERN = re.compile(r'[A-Za-z0-9_-]{8,128}')
ENVIRONMENT = ('MP_API_KEY', 'PMG_MAPI_KEY')


def key_path():
    return Path.home()/'.p4vasp'/'mp_api_key'


def saved_key():
    try: return key_path().read_text(encoding='utf-8').strip()
    except OSError: return ''


def load():
    """(key, source): source is 'settings', an environment variable name, or '' if unset."""
    key = saved_key()
    if key: return key, 'settings'
    for name in ENVIRONMENT:
        value = os.environ.get(name, '').strip()
        if value: return value, name
    return '', ''


def validate(key):
    key = str(key).strip()
    if not KEY_PATTERN.fullmatch(key):
        raise ValueError('A Materials Project API key has 8–128 letters, digits, "-" or "_".')
    return key


def save(key):
    """Save (owner-only, atomic) or, for an empty key, remove the saved key."""
    path = key_path()
    if not str(key).strip():
        path.unlink(missing_ok=True)
        return None
    key = validate(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(prefix='.mp_api_key-', dir=path.parent)
    try:
        os.chmod(temporary, 0o600)
        with os.fdopen(descriptor, 'w', encoding='utf-8', newline='\n') as stream:
            stream.write(key+'\n')
        os.replace(temporary, path)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
    return path


def masked(key):
    return '…'+key[-4:] if len(key) > 4 else ''
