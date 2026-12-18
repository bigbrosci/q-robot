"""AI assistant settings: ~/.p4vasp/ai_settings.json (no secrets in it).

No key is stored here.  The Anthropic SDK finds credentials itself
(ANTHROPIC_API_KEY, or a profile from `ant auth login`); an optional owner-only file
~/.p4vasp/anthropic_api_key is passed to the SDK when present.  Keys for OpenAI-compatible
services (DeepSeek, Qwen ...) come from an environment variable or the owner-only file
~/.p4vasp/api_keys.json (one key per server host).
"""
from dataclasses import asdict, dataclass, fields
import json
import os
from pathlib import Path
import tempfile

PROVIDERS = ('anthropic', 'openai', 'ollama')
CHEAPEST_CLAUDE = 'claude-haiku-5-5'
# Claude models offered before 1.11.0; a saved one is moved to the cheapest model on load.
OLD_CLAUDE = {'claude-opus-5-5', 'claude-sonnet-5-5', 'claude-fable-5-2'}
EFFORTS = ('low', 'medium', 'high', 'xhigh', 'max')


@dataclass
class AISettings:
    enabled: bool = False                 # off until the user turns it on
    provider: str = 'anthropic'           # 'anthropic' (Claude), 'openai' (compatible API) or 'ollama' (local)
    anthropic_model: str = CHEAPEST_CLAUDE  # always the cheapest Claude tier
    effort: str = 'medium'                # Claude: output_config.effort
    openai_url: str = 'https://api.deepseek.com'  # any OpenAI-compatible /chat/completions server
    openai_model: str = 'deepseek-chat'
    ollama_url: str = 'http://localhost:11434'
    ollama_model: str = 'qwen3'           # any local model with tool calling
    ollama_context: int = 16384           # num_ctx: the tool list alone is ~7000 tokens
    max_tool_rounds: int = 12             # stop a runaway tool loop

    def validate(self):
        if self.provider not in PROVIDERS:
            raise ValueError('provider must be one of %s' % ', '.join(PROVIDERS))
        if self.effort not in EFFORTS:
            raise ValueError('effort must be one of %s' % ', '.join(EFFORTS))
        if not self.ollama_url.startswith(('http://', 'https://')):
            raise ValueError('ollama_url must start with http:// or https://')
        if not self.openai_url.startswith(('http://', 'https://')):
            raise ValueError('openai_url must start with http:// or https://')
        if not str(self.openai_model).strip():
            raise ValueError('openai_model must not be empty')
        if not 4096 <= int(self.ollama_context) <= 262144:
            raise ValueError('ollama_context must be 4096-262144')
        if not 1 <= int(self.max_tool_rounds) <= 50:
            raise ValueError('max_tool_rounds must be 1-50')
        return self

    @property
    def model(self):
        return {'anthropic': self.anthropic_model, 'openai': self.openai_model}.get(self.provider, self.ollama_model)


def settings_path():
    return Path.home()/'.p4vasp'/'ai_settings.json'


def key_path():
    return Path.home()/'.p4vasp'/'anthropic_api_key'


def load(path=None):
    path = Path(path) if path else settings_path()
    try:
        data = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return AISettings()
    known = {f.name for f in fields(AISettings)}
    if data.get('anthropic_model') in OLD_CLAUDE:
        data['anthropic_model'] = CHEAPEST_CLAUDE
    try:
        return AISettings(**{k: v for k, v in data.items() if k in known}).validate()
    except (TypeError, ValueError):
        return AISettings()


def save(settings, path=None):
    settings.validate()
    path = Path(path) if path else settings_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent, delete=False) as handle:
        json.dump(asdict(settings), handle, indent=2, sort_keys=True)
    os.replace(handle.name, path)
    return path


def saved_api_key():
    """The optional key file's content, or '' (then the SDK resolves credentials itself)."""
    try:
        return key_path().read_text(encoding='utf-8').strip()
    except OSError:
        return ''


# ---- keys of OpenAI-compatible services ---------------------------------------------------
KEY_ENV = (('deepseek.com', 'DEEPSEEK_API_KEY'), ('dashscope', 'DASHSCOPE_API_KEY'),
           ('aliyuncs.com', 'DASHSCOPE_API_KEY'), ('moonshot', 'MOONSHOT_API_KEY'),
           ('bigmodel.cn', 'ZHIPUAI_API_KEY'))


def keys_path():
    return Path.home()/'.p4vasp'/'api_keys.json'


def key_host(url):
    import urllib.parse
    return (urllib.parse.urlsplit(url).hostname or '').lower()


def key_env(url):
    """The environment variable read for this server (OPENAI_API_KEY when none is known)."""
    host = key_host(url)
    for part, name in KEY_ENV:
        if part in host:
            return name
    return 'OPENAI_API_KEY'


def _keys():
    try:
        data = json.loads(keys_path().read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def saved_key(url):
    """The key saved for this server's host, or ''."""
    value = _keys().get(key_host(url))
    return value.strip() if isinstance(value, str) else ''


def save_key(url, key):
    """Save (or with an empty key remove) the key of this server's host; the file is owner-only."""
    host = key_host(url)
    if not host:
        raise ValueError('openai_url has no host')
    keys = _keys()
    if key.strip():
        keys[host] = key.strip()
    else:
        keys.pop(host, None)
    path = keys_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent, delete=False) as handle:
        json.dump(keys, handle, indent=2, sort_keys=True)
    os.chmod(handle.name, 0o600)
    os.replace(handle.name, path)
    return path


def openai_key(url):
    """(key, source): the environment variable wins over the saved file; ('', '') when none."""
    name = key_env(url)
    if os.environ.get(name, '').strip():
        return os.environ[name].strip(), name
    key = saved_key(url)
    return (key, str(keys_path())) if key else ('', '')


def key_entry_hint(url):
    """Text for the empty key box: says a key is stored (user request 2026-12-16: after Apply the
    box was empty and nothing in it told the user the key had been saved). Never the whole key."""
    from p4vasp.i18n import tr
    key, source = openai_key(url)
    if not key:
        return tr('Paste a new key here, then Apply')
    tail = '…'+key[-4:] if len(key) > 8 else '…'
    if source == key_env(url):
        return tr('Using %s (%s) — paste a key to save your own') % (source, tail)
    return tr('✓ Key saved (%s) — paste a new one to replace it') % tail
